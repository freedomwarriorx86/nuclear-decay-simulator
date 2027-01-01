#include "nuclide_chart.h"

#include <QHBoxLayout>
#include <QLabel>
#include <QMouseEvent>
#include <QPainter>
#include <QPushButton>
#include <QVBoxLayout>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>

#include "text.h"
#include "units.h"

namespace {

constexpr int MOST_NEUTRONS = 180;
constexpr int MOST_PROTONS = 119;

ChainMember asMember(const Nuclide& nuclide) {
    ChainMember member{nuclide.name(), nuclide.decayConstant(), &nuclide, {}};
    for (const DecayMode& mode : nuclide.decays) {
        member.links.push_back({0, mode.name, mode.fraction});
    }
    return member;
}

// Has to fit in a cell, which "2.01e+10 Gy" does not.
QString shortHalfLife(const Nuclide& nuclide) {
    const double years = nuclide.halfLife / parseTime("1y");
    if (years > 1e12) {
        return "~" +
               powerOfTen(static_cast<int>(std::round(
                   std::log10(years)))) +
               " y";
    }
    return toText(describeHalfLife(&nuclide))
        .replace(QObject::tr("half-life not measured"), "?");
}

QColor lighter(const QColor& color, double share) {
    const auto mix = [share](int part) {
        return static_cast<int>(part * share + 255 * (1.0 - share));
    };
    return QColor(mix(color.red()), mix(color.green()), mix(color.blue()));
}

}  // namespace

ChartView::ChartView(const NuclideTable& table, QWidget* parent)
    : QWidget(parent), table_(table) {
    setMouseTracking(true);
    setMinimumSize(400, 260);
}

void ChartView::fitAll() {
    cell_ = std::min((width() - 50.0) / MOST_NEUTRONS,
                     (height() - 50.0) / MOST_PROTONS);
    origin_ = QPointF(35, height() - 30);
}

void ChartView::resizeEvent(QResizeEvent*) {
    if (fitted_) fitAll();
}

void ChartView::setSelected(const Nuclide* nuclide) {
    selected_ = nuclide;
    update();
}

QRectF ChartView::cellOf(const Nuclide& nuclide) const {
    return QRectF(origin_.x() + (nuclide.a - nuclide.z) * cell_,
                  origin_.y() - (nuclide.z + 1) * cell_, cell_, cell_);
}

const Nuclide* ChartView::nuclideAt(const QPointF& position) const {
    const int n =
        static_cast<int>(std::floor((position.x() - origin_.x()) / cell_));
    const int z =
        static_cast<int>(std::floor((origin_.y() - position.y()) / cell_));
    return n < 0 || z < 1 ? nullptr : table_.find(z, z + n);
}

void ChartView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.fillRect(rect(), Qt::white);

    // Closed shells, which is where the most stable nuclides are.
    painter.setPen(QPen(QColor(0xb0, 0xb0, 0xb0), 1, Qt::DotLine));
    for (int magic : {2, 8, 20, 28, 50, 82, 126}) {
        const double x = origin_.x() + (magic + 0.5) * cell_;
        const double y = origin_.y() - (magic + 0.5) * cell_;
        painter.drawLine(QPointF(x, 0), QPointF(x, height()));
        if (magic < 120) painter.drawLine(QPointF(0, y), QPointF(width(), y));
    }

    for (const auto& [key, nuclide] : table_.nuclides()) {

        if (nuclide.state != 0) continue;
        const QRectF cell = cellOf(nuclide);
        if (!cell.intersects(rect())) continue;

        const QColor color = nuclide.stable || nuclide.decays.empty()
            ? (nuclide.stable ? QColor(Qt::black) : QColor(0xa0, 0xa0, 0xa0))
            : decayColor(asMember(nuclide));
        if (cell_ < 14.0) {
            painter.fillRect(cell.adjusted(0, 0, cell_ > 4 ? -1 : 0,
                                           cell_ > 4 ? -1 : 0),
                             nuclide.stable ? color : lighter(color, 0.65));
            continue;
        }

        painter.setPen(color);
        painter.setBrush(nuclide.stable ? color : QColor(Qt::white));
        painter.drawRect(cell.adjusted(1, 1, -1, -1));
        if (cell_ >= 26.0) {
            QFont font = painter.font();
            font.setPixelSize(static_cast<int>(std::min(13.0, cell_ * 0.3)));
            painter.setFont(font);
            painter.setPen(nuclide.stable ? Qt::white : Qt::black);
            const QString name = QString::fromStdString(nuclide.name());
            if (cell_ >= 52.0) {
                painter.drawText(
                    cell, Qt::AlignCenter,
                    name + "\n" + shortHalfLife(nuclide));
            } else {
                painter.drawText(cell, Qt::AlignCenter, name);
            }
        }
    }

    if (selected_ != nullptr) {
        painter.setBrush(Qt::NoBrush);
        painter.setPen(QPen(QColor(0xff, 0x80, 0x00), 2));
        painter.drawRect(cellOf(*selected_).adjusted(-1, -1, 1, 1));
    }

    painter.setFont(font());
    painter.setPen(Qt::black);
    const auto label = [&](int place, const QString& text) {
        QRect box = fontMetrics().boundingRect(
            rect().adjusted(8, 6, -8, -6), place, text);
        painter.fillRect(box.adjusted(-4, -2, 4, 2), Qt::white);
        painter.drawText(box, Qt::AlignCenter, text);
    };
    label(Qt::AlignBottom | Qt::AlignRight, tr("neutrons (N)"));
    label(Qt::AlignTop | Qt::AlignLeft, tr("protons (Z)"));
    painter.setPen(QColor(0x80, 0x80, 0x80));
    painter.setBrush(Qt::NoBrush);
    painter.drawRect(rect().adjusted(0, 0, -1, -1));
}

void ChartView::zoom(double factor, const QPointF& fixed) {
    const double cell = std::clamp(cell_ * factor, 2.0, 90.0);
    origin_ = fixed + (origin_ - fixed) * (cell / cell_);
    cell_ = cell;
    fitted_ = false;
    update();
}

void ChartView::wheelEvent(QWheelEvent* event) {
    zoom(std::pow(1.0015, event->angleDelta().y()), event->position());
    event->accept();
}

void ChartView::mousePressEvent(QMouseEvent* event) {
    pressed_ = last_ = event->position();
    dragging_ = false;
}

void ChartView::mouseMoveEvent(QMouseEvent* event) {

    if (event->buttons() & Qt::LeftButton) {
        if ((event->position() - pressed_).manhattanLength() > 5) {
            dragging_ = true;
        }
        if (dragging_) {
            origin_ += event->position() - last_;
            fitted_ = false;
            update();
        }
        last_ = event->position();
        return;
    }
    emit hovered(nuclideAt(event->position()));
}

void ChartView::mouseReleaseEvent(QMouseEvent* event) {
    if (dragging_ || event->button() != Qt::LeftButton) return;
    setSelected(nuclideAt(event->position()));
    emit clicked(selected_);
}

void ChartView::mouseDoubleClickEvent(QMouseEvent* event) {
    if (const Nuclide* nuclide = nuclideAt(event->position())) {
        emit doubleClicked(nuclide);
    }
}

NuclideChart::NuclideChart(const NuclideTable& table, QWidget* parent)
    : QDialog(parent) {

    setWindowTitle(tr("Nuclide chart"));
    view_ = new ChartView(table);
    facts_ = new QLabel;
    add_ = new QPushButton(tr("Add to sample"));
    auto* close = new QPushButton(tr("Close"));

    auto* row = new QHBoxLayout;
    row->addWidget(facts_, 1);
    row->addWidget(add_);
    row->addWidget(close);
    auto* column = new QVBoxLayout(this);
    column->addWidget(new QLabel(
        tr("Scroll to zoom, drag to move, click to choose. Black is stable, "
           "red decays by alpha, blue by beta, purple in other ways.")));
    column->addWidget(view_, 1);
    column->addLayout(row);

    const auto choose = [this](const Nuclide* nuclide) {
        if (nuclide != nullptr && nuclide->decaysMeasurably()) {
            emit chosen(QString::fromStdString(nuclide->name()));
        }
    };
    connect(view_, &ChartView::hovered, this, [this](const Nuclide* nuclide) {
        showFacts(nuclide != nullptr ? nuclide : view_->selected());
    });
    connect(view_, &ChartView::clicked, this, &NuclideChart::showFacts);
    connect(view_, &ChartView::doubleClicked, this, choose);
    connect(add_, &QPushButton::clicked, this,
            [this, choose] { choose(view_->selected()); });
    connect(close, &QPushButton::clicked, this, &QDialog::close);
    showFacts(nullptr);
}

void NuclideChart::showFacts(const Nuclide* nuclide) {

    const Nuclide* selected = view_->selected();
    add_->setEnabled(selected != nullptr && selected->decaysMeasurably());
    if (nuclide == nullptr) {
        facts_->setText(" ");
        return;
    }
    QStringList modes;
    for (const DecayMode& mode : nuclide->decays) {
        modes << QString("%1 %2%").arg(
            QString::fromStdString(mode.name),
            QString::number(mode.fraction * 100.0, 'g', 4));
    }
    facts_->setText(QString::fromStdString(nuclide->name()) + ":  " +
                    toText(describeHalfLife(nuclide)) +
                    (modes.isEmpty() ? "" : ",  " + modes.join(", ")));
}
