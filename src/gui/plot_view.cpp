#include "plot_view.h"

#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>

#include <algorithm>
#include <cmath>
#include <utility>

#include "text.h"
#include "units.h"

namespace {

constexpr double LEGEND_WIDTH = 176.0;
constexpr double LOG_DECADES = 8.0;     // how far down a logarithmic axis goes

// 1, 2 or 5 times a power of ten, giving about `count` steps.
double niceStep(double range, double count) {
    const double rough = range / count;
    const double power = std::pow(10.0, std::floor(std::log10(rough)));
    for (double factor : {1.0, 2.0, 5.0}) {
        if (factor * power >= rough) return factor * power;
    }
    return 10.0 * power;
}

QColor faded(QColor color, double opacity) {
    color.setAlphaF(static_cast<float>(opacity));
    return color;
}

}  // namespace

PlotView::PlotView(const QString& title, Formatter formatter, QWidget* parent)
    : QWidget(parent), title_(title), formatter_(std::move(formatter)) {
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
}

void PlotView::setData(const std::vector<double>& times, bool logarithmicTime,
                       std::vector<PlotSeries> series) {
    times_ = times;
    logTime_ = logarithmicTime;
    series_ = std::move(series);
    cursor_ = std::clamp(cursor_, 0,
                         std::max(0, static_cast<int>(times_.size()) - 1));
    updateRange();
    update();
}

void PlotView::setLogarithmicValues(bool on) {
    logValues_ = on;
    updateRange();
    update();
}

void PlotView::setRunVisible(bool on) {
    runVisible_ = on;
    update();
}

void PlotView::setCursor(int index) {
    cursor_ = index;
    update();
}

void PlotView::setHighlighted(const QString& name) {
    highlighted_ = name;
    update();
}

void PlotView::updateRange() {

    std::vector<double> peaks;
    double highest = 0.0;
    for (const PlotSeries& series : series_) {
        const double peak = series.average.empty()
            ? 0.0
            : *std::max_element(series.average.begin(), series.average.end());
        peaks.push_back(peak);
        highest = std::max(highest, peak);
    }

    visible_.clear();
    const double smallest =
        highest * (logValues_ ? std::pow(10.0, 1.0 - LOG_DECADES) : 0.005);
    for (std::size_t i = 0; i < series_.size(); i++) {
        if (peaks[i] > 0.0 && peaks[i] >= smallest) visible_.push_back(i);
    }

    if (highest <= 0.0) highest = 1.0;
    if (logValues_) {
        high_ = std::pow(10.0, std::ceil(std::log10(highest * 1.2)));
        low_ = high_ * std::pow(10.0, -LOG_DECADES);
    } else {
        high_ = highest * 1.15;
        low_ = 0.0;
    }
}

QRectF PlotView::plotArea() const {
    return QRectF(rect()).adjusted(78, 12, -LEGEND_WIDTH - 12, -44);
}

double PlotView::xOf(double time) const {

    const QRectF area = plotArea();
    const double last = times_.back();
    if (!logTime_) return area.left() + area.width() * time / last;

    const double first = times_[1];
    if (time <= first) return area.left();
    return area.left() +
           area.width() * std::log(time / first) / std::log(last / first);
}

double PlotView::yOf(double value) const {

    const QRectF area = plotArea();
    if (!logValues_) {
        return area.bottom() - area.height() * (value - low_) / (high_ - low_);
    }
    // Zero has no place on a logarithmic axis, so keep it just below.
    const double shown = std::max(value, low_ * 0.1);
    return area.bottom() -
           area.height() * std::log(shown / low_) / std::log(high_ / low_);
}

void PlotView::drawAxes(QPainter& painter) const {

    const QRectF area = plotArea();
    const QColor text = palette().color(QPalette::WindowText);
    const QPen grid(faded(text, 0.13), 1);
    const QPen label(faded(text, 0.8));
    const double line = painter.fontMetrics().height();

    const auto horizontal = [&](double value) {
        const double y = yOf(value);
        painter.setPen(grid);
        painter.drawLine(QPointF(area.left(), y), QPointF(area.right(), y));
        painter.setPen(label);
        painter.drawText(QRectF(0, y - line, area.left() - 8, 2 * line),
                         Qt::AlignRight | Qt::AlignVCenter, formatter_(value));
    };

    if (logValues_) {
        const int top = static_cast<int>(std::lround(std::log10(high_)));
        const int bottom = static_cast<int>(std::lround(std::log10(low_)));
        const int step = area.height() < 9 * line * 1.4 ? 2 : 1;
        for (int e = top; e >= bottom; e -= step) horizontal(std::pow(10.0, e));
    } else {
        const double step =
            niceStep(high_, std::max(2.0, area.height() / (2.6 * line)));
        for (int i = 0; i * step <= high_; i++) horizontal(i * step);
    }

    const TimeUnit unit = suitableTimeUnit(times_.back());
    const auto vertical = [&](double value, const QString& name) {
        const double x = xOf(value * unit.seconds);
        painter.setPen(grid);
        painter.drawLine(QPointF(x, area.top()), QPointF(x, area.bottom()));
        painter.setPen(label);
        painter.drawText(QRectF(x - 60, area.bottom() + 3, 120, line),
                         Qt::AlignCenter, name);
    };

    const double last = times_.back() / unit.seconds;
    if (logTime_) {
        const double first = times_[1] / unit.seconds;
        for (int e = static_cast<int>(std::ceil(std::log10(first) - 1e-9));
             std::pow(10.0, e) <= last * 1.0001; e++) {
            vertical(std::pow(10.0, e), powerOfTen(e));
        }
    } else {
        const double step = niceStep(last, std::max(2.0, area.width() / 90.0));
        for (int i = 0; i * step <= last * 1.0001; i++) {
            vertical(i * step, QString::number(i * step, 'g', 6));
        }
    }

    painter.setPen(label);
    painter.drawText(QRectF(area.left(), area.bottom() + 4 + line,
                            area.width(), line),
                     Qt::AlignCenter,
                     tr("Time (%1)").arg(toText(unit.name)));

    painter.setPen(QPen(faded(text, 0.45), 1));
    painter.drawLine(area.bottomLeft(), area.bottomRight());
    painter.drawLine(area.topLeft(), area.bottomLeft());
}

void PlotView::drawLine(QPainter& painter,
                        const std::vector<double>& values) const {

    // A logarithmic time axis has no place for time zero.
    QPainterPath path;
    for (std::size_t i = logTime_ ? 1 : 0; i < times_.size(); i++) {
        const QPointF point(xOf(times_[i]), yOf(values[i]));
        if (path.elementCount() == 0) path.moveTo(point);
        else path.lineTo(point);
    }
    painter.drawPath(path);
}

void PlotView::drawLegend(QPainter& painter) const {

    const QRectF area = plotArea();
    const QColor text = palette().color(QPalette::WindowText);
    const double left = area.right() + 14;
    const double right = width() - 8;
    const double line = painter.fontMetrics().height() * 1.15;
    double y = area.top();

    const auto index = static_cast<std::size_t>(cursor_);
    painter.setPen(faded(text, 0.7));
    painter.drawText(QRectF(left, y, right - left, line), Qt::AlignVCenter,
                     tr("at %1").arg(toText(
                         times_[index] > 0.0 ? formatTime(times_[index])
                                             : "the start")));
    y += line * 1.15;

    // The highlighted line comes first, so that it is always in view.
    std::vector<std::size_t> order = visible_;
    std::stable_partition(order.begin(), order.end(), [this](std::size_t i) {
        return series_[i].name == highlighted_;
    });

    for (std::size_t k = 0; k < order.size(); k++) {

        if (y + 2 * line > height() && k + 1 < order.size()) {
            painter.setPen(faded(text, 0.7));
            painter.drawText(QRectF(left, y, right - left, line),
                             Qt::AlignVCenter,
                             tr("and %1 more").arg(order.size() - k));
            return;
        }

        const PlotSeries& series = series_[order[k]];
        const bool dimmed =
            !highlighted_.isEmpty() && series.name != highlighted_;
        painter.setPen(QPen(faded(series.color, dimmed ? 0.35 : 1.0), 3));
        painter.drawLine(QPointF(left, y + line / 2),
                         QPointF(left + 14, y + line / 2));
        painter.setPen(faded(text, dimmed ? 0.45 : 1.0));
        painter.drawText(QRectF(left + 20, y, right - left - 20, line),
                         Qt::AlignVCenter, series.name);
        painter.drawText(QRectF(left + 20, y, right - left - 20, line),
                         Qt::AlignVCenter | Qt::AlignRight,
                         formatter_(series.average[index]));
        y += line;
    }
}

void PlotView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing);

    if (times_.size() < 2) return;

    drawAxes(painter);

    const QRectF area = plotArea();
    painter.save();
    painter.setClipRect(area.adjusted(0, -2, 2, 1));

    const auto isDimmed = [this](const PlotSeries& series) {
        return !highlighted_.isEmpty() && series.name != highlighted_;
    };

    if (runVisible_) {
        for (std::size_t i : visible_) {
            if (isDimmed(series_[i])) continue;
            painter.setPen(QPen(faded(series_[i].color, 0.3), 1));
            drawLine(painter, series_[i].run);
        }
    }
    for (std::size_t i : visible_) {
        const bool dimmed = isDimmed(series_[i]);
        painter.setPen(QPen(faded(series_[i].color, dimmed ? 0.25 : 1.0),
                            dimmed || highlighted_.isEmpty() ? 2.0 : 3.0));
        drawLine(painter, series_[i].average);
    }

    const double x = xOf(times_[static_cast<std::size_t>(cursor_)]);
    painter.setPen(QPen(faded(palette().color(QPalette::WindowText), 0.6), 1,
                        Qt::DashLine));
    painter.drawLine(QPointF(x, area.top()), QPointF(x, area.bottom()));
    painter.restore();

    drawLegend(painter);
}

void PlotView::moveCursorTo(double x) {

    if (times_.size() < 2) return;

    std::size_t best = 0;
    for (std::size_t i = 1; i < times_.size(); i++) {
        if (std::abs(xOf(times_[i]) - x) < std::abs(xOf(times_[best]) - x)) {
            best = i;
        }
    }
    emit cursorMoved(static_cast<int>(best));
}

void PlotView::mousePressEvent(QMouseEvent* event) {
    if (event->button() == Qt::LeftButton &&
        event->position().x() <= plotArea().right() + 6) {
        moveCursorTo(event->position().x());
    }
}

void PlotView::mouseMoveEvent(QMouseEvent* event) {
    if (event->buttons() & Qt::LeftButton) {
        moveCursorTo(event->position().x());
    }
}
