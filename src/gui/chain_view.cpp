#include "chain_view.h"

#include <QHelpEvent>
#include <QMouseEvent>
#include <QPainter>
#include <QToolTip>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>

#include "text.h"
#include "units.h"

namespace {

// Members that fewer than 1 in 100 nuclei pass through count as rare.
constexpr double RARE = 0.01;
constexpr double MARGIN = 10.0;
constexpr double RULER_TOP = 20.0;
constexpr double RULER_LEFT = 46.0;
// Rows lower than this only have room for the name.
constexpr double TIGHT = 24.0;

// Where the line from the center of a box to a target leaves the box.
QPointF edgePoint(const QRectF& box, const QPointF& target) {
    const QPointF center = box.center();
    const QPointF d = target - center;
    const double sx = d.x() == 0.0 ? 1e9 : box.width() / 2 / std::abs(d.x());
    const double sy = d.y() == 0.0 ? 1e9 : box.height() / 2 / std::abs(d.y());
    return center + d * std::min({sx, sy, 1.0});
}

}  // namespace

ChainView::ChainView(QWidget* parent) : QWidget(parent) {
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
}

void ChainView::setChain(const DecayChain* chain) {
    chain_ = chain;
    reach_ = chain ? chain->reachProbability() : std::vector<double>();
    activities_.assign(reach_.size(), 0.0);
    layOut();
    update();
}

void ChainView::setActivities(std::vector<double> activities) {
    activities_ = std::move(activities);
    update();
}

void ChainView::setRareVisible(bool on) {
    rareVisible_ = on;
    layOut();
    update();
}

void ChainView::setSelected(const QString& name) {
    selected_ = name;
    update();
}

void ChainView::setSampleText(const QStringList& lines) {
    sampleText_ = lines;
    update();
}

void ChainView::setMomentText(const QStringList& lines) {
    momentText_ = lines;
    update();
}

void ChainView::setWarning(const QString& text) {
    warning_ = text;
    update();
}

void ChainView::resizeEvent(QResizeEvent*) {
    layOut();
}

void ChainView::layOut() {

    boxes_.assign(reach_.size(), QRectF());
    massTicks_.clear();
    chargeTicks_.clear();
    hidden_ = 0;
    if (chain_ == nullptr) return;

    // Untracked products go right below the member that most of them come
    // from.
    const auto& members = chain_->members();
    double most = 0.0;
    int sourceMass = 0;
    for (std::size_t i = 0; i < members.size(); i++) {
        for (const ChainLink& link : members[i].links) {
            if (members[link.target].nuclide == nullptr &&
                reach_[i] * link.fraction > most) {
                most = reach_[i] * link.fraction;
                sourceMass = members[i].nuclide->a;
            }
        }
    }
    const auto massOf = [&](std::size_t i) {
        return members[i].nuclide ? members[i].nuclide->a : sourceMass;
    };
    int lowestCharge = 1000;
    for (std::size_t i = 0; i < members.size(); i++) {
        const bool shown = i == 0 || rareVisible_ || reach_[i] >= RARE;
        if (members[i].nuclide && shown && massOf(i) == sourceMass) {
            lowestCharge = std::min(lowestCharge, members[i].nuclide->z);
        }
    }
    const auto chargeOf = [&](std::size_t i) {
        return members[i].nuclide ? members[i].nuclide->z : lowestCharge - 1;
    };

    // Only masses and charges that occur get a column or row. Different
    // states of one nuclide sit side by side.
    std::map<int, int, std::greater<int>> statesInColumn;
    std::set<int, std::greater<int>> rows;
    std::map<std::pair<int, int>, int> used;
    std::vector<int> slot(members.size(), -1);

    for (std::size_t i = 0; i < members.size(); i++) {
        const bool tracked = members[i].nuclide != nullptr;
        if (i > 0 && reach_[i] < RARE && !(rareVisible_ && tracked)) {
            if (tracked) hidden_++;
            continue;
        }
        slot[i] = used[{massOf(i), chargeOf(i)}]++;
        int& states = statesInColumn[massOf(i)];
        states = std::max(states, slot[i] + 1);
        rows.insert(chargeOf(i));
    }

    std::map<int, int> firstColumn;
    int columns = 0;
    for (const auto& [mass, states] : statesInColumn) {
        firstColumn[mass] = columns;
        columns += states;
    }
    std::map<int, int> rowOf;
    for (int charge : rows) {
        const int row = static_cast<int>(rowOf.size());
        rowOf[charge] = row;
    }

    // A few boxes stay together in the middle instead of spreading out.
    const double bottom = fontMetrics().height() + 8.0;
    const double availableWidth = width() - RULER_LEFT - 2 * MARGIN;
    const double availableHeight = height() - RULER_TOP - 2 * MARGIN - bottom;
    const double cellWidth = std::min(availableWidth / columns, 210.0);
    const double cellHeight = std::min(
        availableHeight / static_cast<double>(rowOf.size()), 96.0);
    const double boxWidth = std::min(cellWidth * 0.78, 118.0);
    const double boxHeight = std::min(
        cellHeight * (cellHeight < TIGHT ? 0.88 : 0.70), 46.0);
    const double left = RULER_LEFT + MARGIN + (availableWidth - columns * cellWidth) / 2;
    const double top =
        RULER_TOP + MARGIN + (availableHeight -
                  static_cast<double>(rowOf.size()) * cellHeight) / 2;

    for (const auto& [mass, states] : statesInColumn) {
        massTicks_.push_back(
            {left + (firstColumn[mass] + states / 2.0) * cellWidth,
             QString::number(mass)});
    }
    std::map<int, QString> symbols;
    for (std::size_t i = 0; i < members.size(); i++) {
        if (slot[i] >= 0 && members[i].nuclide) {
            symbols[chargeOf(i)] =
                QString::fromStdString(members[i].nuclide->symbol);
        }
    }
    for (const auto& [charge, symbol] : symbols) {
        chargeTicks_.push_back({top + (rowOf[charge] + 0.5) * cellHeight,
                                QStringLiteral("%1 %2").arg(charge).arg(symbol)});
    }

    for (std::size_t i = 0; i < members.size(); i++) {
        if (slot[i] < 0) continue;
        const QPointF center(
            left + (firstColumn[massOf(i)] + slot[i] + 0.5) * cellWidth,
            top + (rowOf[chargeOf(i)] + 0.5) * cellHeight);
        boxes_[i] = QRectF(center.x() - boxWidth / 2,
                           center.y() - boxHeight / 2, boxWidth, boxHeight);
    }
}

void ChainView::drawRulers(QPainter& painter) const {

    painter.fillRect(QRectF(0, 0, width(), RULER_TOP),
                     palette().color(QPalette::Window));
    painter.fillRect(QRectF(0, 0, RULER_LEFT, height()),
                     palette().color(QPalette::Window));
    painter.setPen(Qt::black);
    painter.drawLine(QPointF(RULER_LEFT, RULER_TOP),
                     QPointF(width(), RULER_TOP));
    painter.drawLine(QPointF(RULER_LEFT, RULER_TOP),
                     QPointF(RULER_LEFT, height()));
    painter.drawText(QRectF(0, 0, RULER_LEFT, RULER_TOP), Qt::AlignCenter,
                     QStringLiteral("Z / A"));

    for (const Tick& tick : massTicks_) {
        const double x = std::round(tick.position);
        painter.drawLine(QPointF(x, RULER_TOP - 4), QPointF(x, RULER_TOP));
        painter.drawText(QRectF(x - 30, 0, 60, RULER_TOP - 4), Qt::AlignCenter,
                         tick.label);
    }
    for (const Tick& tick : chargeTicks_) {
        const double y = std::round(tick.position);
        painter.drawLine(QPointF(RULER_LEFT - 4, y), QPointF(RULER_LEFT, y));
        painter.drawText(QRectF(0, y - 10, RULER_LEFT - 7, 20),
                         Qt::AlignRight | Qt::AlignVCenter, tick.label);
    }
}

void ChainView::drawTexts(QPainter& painter) const {

    const double line = painter.fontMetrics().height();
    const double left = RULER_LEFT + 8;
    const double wide = width() - left - 8;

    // The chain runs from the top left to the bottom right, which leaves the
    // other two corners free.
    double y = RULER_TOP + 6;
    painter.setPen(Qt::black);
    for (const QString& text : sampleText_) {
        painter.drawText(QRectF(left, y, wide, line), Qt::AlignRight, text);
        y += line;
    }
    if (!warning_.isEmpty()) {
        painter.setPen(alphaColor());
        painter.drawText(QRectF(left + wide / 2, y + 4, wide / 2, 6 * line),
                         Qt::AlignRight | Qt::TextWordWrap, warning_);
    }

    y = height() - line - 10 -
        static_cast<double>(momentText_.size()) * line - 4;
    painter.setPen(betaColor());
    for (const QString& text : momentText_) {
        painter.drawText(QRectF(left, y, wide, line), Qt::AlignLeft, text);
        y += line;
    }

    // Key to the colors.
    double x = left;
    y = height() - line - 4;
    const std::pair<QColor, QString> keys[] = {
        {alphaColor(), tr("alpha")},
        {betaColor(), tr("beta or electron capture")},
        {gammaColor(), tr("gamma (excited state)")},
        {decayColor(ChainMember{}), tr("stable")},
    };
    for (const auto& [color, label] : keys) {
        painter.setPen(color);
        painter.setBrush(Qt::NoBrush);
        painter.drawRect(QRectF(std::round(x), std::round(y + line / 2 - 4),
                                8, 8));
        painter.setPen(Qt::black);
        painter.drawText(QPointF(x + 13, y + painter.fontMetrics().ascent()),
                         label);
        x += 13 + painter.fontMetrics().horizontalAdvance(label) + 14;
    }
    if (hidden_ > 0) {
        const QString note = hidden_ == 1
            ? tr("1 rare member hidden")
            : tr("%1 rare members hidden").arg(hidden_);
        const QRectF space(x, y, width() - 8 - x, line);
        if (painter.fontMetrics().horizontalAdvance(note) <= space.width()) {
            painter.drawText(space, Qt::AlignRight | Qt::AlignVCenter, note);
        }
    }
}

void ChainView::drawLinks(QPainter& painter) const {

    for (std::size_t i = 0; i < boxes_.size(); i++) {

        if (boxes_[i].isEmpty()) continue;

        for (const ChainLink& link : chain_->members()[i].links) {

            const QRectF& target = boxes_[link.target];
            if (target.isEmpty()) continue;
            // Nearly every heavy nuclide has a tiny chance of fission.
            if (chain_->members()[link.target].nuclide == nullptr &&
                link.fraction < RARE) {
                continue;
            }

            const QPointF from = edgePoint(boxes_[i], target.center());
            const QPointF to = edgePoint(target, boxes_[i].center());
            const QPointF d = to - from;
            const double length = std::hypot(d.x(), d.y());
            if (length < 1.0) continue;

            // Rare branches are dashed.
            const bool rare = link.fraction < RARE;
            const QColor color = rare ? QColor(0x80, 0x80, 0x80) : Qt::black;
            painter.setPen(QPen(color, 1, rare ? Qt::DashLine : Qt::SolidLine));
            painter.drawLine(from, to);

            const QPointF u = d / length;
            const QPointF side(-u.y(), u.x());
            const double size = std::min(8.0, length * 0.6);
            painter.setPen(QPen(color, 1));
            painter.drawLine(to, to - u * size + side * size * 0.4);
            painter.drawLine(to, to - u * size - side * size * 0.4);
        }
    }
}

void ChainView::drawMember(QPainter& painter, std::size_t index) const {

    const ChainMember& member = chain_->members()[index];
    const QColor color = decayColor(member);
    const QString name = QString::fromStdString(member.name);
    const bool tight = boxes_[index].height() < 18.0;

    // Whole pixels, so that the thin lines stay sharp.
    const QRectF box(boxes_[index].toRect());

    painter.setRenderHint(QPainter::Antialiasing, false);
    painter.setPen(QPen(color, name == selected_ ? 3 : 1));
    painter.setBrush(Qt::white);
    painter.drawRect(box);

    // The bar at the bottom compares the activities at this moment.
    const double highest =
        *std::max_element(activities_.begin(), activities_.end());
    if (!tight && member.decayConstant > 0.0) {
        const double share =
            highest > 0.0 ? std::min(1.0, activities_[index] / highest) : 0.0;
        const double barTop = box.bottom() - 4;
        painter.setPen(QPen(color, 1));
        painter.drawLine(QPointF(box.left(), barTop),
                         QPointF(box.right(), barTop));
        painter.fillRect(QRectF(box.left(), barTop, box.width() * share, 4),
                         color);
    }
    painter.setRenderHint(QPainter::Antialiasing, true);

    const QFont before = painter.font();
    QFont font = before;
    const QRectF inside =
        tight ? box.adjusted(2, 0, -2, 0) : box.adjusted(2, 1, -2, -4);

    const auto fitted = [&](const QString& content, double pixels) {
        for (double size = pixels; size >= 7.0; size -= 1.0) {
            font.setPixelSize(static_cast<int>(size));
            if (QFontMetricsF(font).horizontalAdvance(content) <=
                inside.width()) {
                break;
            }
        }
        painter.setFont(font);
    };

    painter.setPen(Qt::black);
    if (box.height() >= 32.0) {
        const double half = inside.height() / 2;
        fitted(name, std::min(14.0, half * 0.9));
        painter.drawText(QRectF(inside.left(), inside.top(), inside.width(),
                                half),
                         Qt::AlignCenter, name);
        const QString life = member.nuclide
            ? toText(describeHalfLife(member.nuclide))
            : tr("not tracked");
        fitted(life, std::min(11.0, half * 0.8));
        painter.drawText(QRectF(inside.left(), inside.top() + half,
                                inside.width(), half),
                         Qt::AlignCenter, life);
    } else {
        fitted(name, std::min(13.0, inside.height() * 0.85));
        painter.drawText(inside, Qt::AlignCenter, name);
    }
    painter.setFont(before);
}

void ChainView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.fillRect(rect(), Qt::white);
    drawRulers(painter);

    if (chain_ != nullptr) {
        painter.setRenderHint(QPainter::Antialiasing);
        drawLinks(painter);
        for (std::size_t i = 0; i < boxes_.size(); i++) {
            if (!boxes_[i].isEmpty()) drawMember(painter, i);
        }
        painter.setRenderHint(QPainter::Antialiasing, false);
    }
    drawTexts(painter);

    painter.setPen(QColor(0x80, 0x80, 0x80));
    painter.setBrush(Qt::NoBrush);
    painter.drawRect(rect().adjusted(0, 0, -1, -1));
}

int ChainView::memberAt(const QPointF& position) const {
    for (std::size_t i = 0; i < boxes_.size(); i++) {
        if (boxes_[i].contains(position)) return static_cast<int>(i);
    }
    return -1;
}

QString ChainView::describe(std::size_t index) const {

    const ChainMember& member = chain_->members()[index];
    QString text =
        QStringLiteral("<b>%1</b><br>%2")
            .arg(QString::fromStdString(member.name).toHtmlEscaped(),
                 toText(describeHalfLife(member.nuclide))
                     .toHtmlEscaped());
    for (const ChainLink& link : member.links) {
        text += tr("<br>%1 to %2: %3%")
                    .arg(QString::fromStdString(link.mode).toHtmlEscaped(),
                         QString::fromStdString(
                             chain_->members()[link.target].name),
                         QString::number(link.fraction * 100.0, 'g', 4));
    }
    if (member.decayConstant > 0.0) {
        text += tr("<br>Activity now: %1")
                    .arg(toText(
                        formatActivity(activities_[index])));
    }
    return text;
}

void ChainView::mousePressEvent(QMouseEvent* event) {
    if (chain_ == nullptr || event->button() != Qt::LeftButton) return;
    const int index = memberAt(event->position());
    emit memberClicked(
        index < 0 ? QString()
                  : QString::fromStdString(
                        chain_->members()[static_cast<std::size_t>(index)]
                            .name));
}

bool ChainView::event(QEvent* event) {

    if (event->type() == QEvent::ToolTip && chain_ != nullptr) {
        const auto* help = static_cast<QHelpEvent*>(event);
        const int index = memberAt(help->pos());
        if (index >= 0) {
            QToolTip::showText(help->globalPos(),
                               describe(static_cast<std::size_t>(index)), this);
        } else {
            QToolTip::hideText();
        }
        return true;
    }
    return QWidget::event(event);
}
