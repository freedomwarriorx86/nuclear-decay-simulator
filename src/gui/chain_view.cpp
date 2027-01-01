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
// Rows lower than this only have room for the name.
constexpr double TIGHT = 24.0;

QColor mixed(const QColor& x, const QColor& y, double share) {
    const auto mix = [share](int a, int b) {
        return static_cast<int>(std::lround(a * share + b * (1.0 - share)));
    };
    return QColor(mix(x.red(), y.red()), mix(x.green(), y.green()),
                  mix(x.blue(), y.blue()));
}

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

void ChainView::resizeEvent(QResizeEvent*) {
    layOut();
}

void ChainView::layOut() {

    boxes_.assign(reach_.size(), QRectF());
    hidden_ = 0;
    if (chain_ == nullptr) return;

    // Untracked products go to the bottom, below the member that most of them
    // come from.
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
    const auto chargeOf = [&](std::size_t i) {
        return members[i].nuclide ? members[i].nuclide->z : 0;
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
    const double availableWidth = width() - 2 * MARGIN;
    const double availableHeight = height() - 2 * MARGIN - bottom;
    const double cellWidth = std::min(availableWidth / columns, 210.0);
    const double cellHeight = std::min(
        availableHeight / static_cast<double>(rowOf.size()), 96.0);
    const double boxWidth = std::min(cellWidth * 0.78, 118.0);
    const double boxHeight = std::min(
        cellHeight * (cellHeight < TIGHT ? 0.88 : 0.70), 46.0);
    const double left = MARGIN + (availableWidth - columns * cellWidth) / 2;
    const double top =
        MARGIN + (availableHeight -
                  static_cast<double>(rowOf.size()) * cellHeight) / 2;

    for (std::size_t i = 0; i < members.size(); i++) {
        if (slot[i] < 0) continue;
        const QPointF center(
            left + (firstColumn[massOf(i)] + slot[i] + 0.5) * cellWidth,
            top + (rowOf[chargeOf(i)] + 0.5) * cellHeight);
        boxes_[i] = QRectF(center.x() - boxWidth / 2,
                           center.y() - boxHeight / 2, boxWidth, boxHeight);
    }
}

void ChainView::drawLinks(QPainter& painter) const {

    const QColor text = palette().color(QPalette::WindowText);
    const QColor back = palette().color(QPalette::Window);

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

            const QPointF from =
                edgePoint(boxes_[i], target.center());
            const QPointF to = edgePoint(target, boxes_[i].center());
            const QPointF d = to - from;
            const double length = std::hypot(d.x(), d.y());
            if (length < 1.0) continue;

            // Rare branches are thinner and lighter.
            const bool rare = link.fraction < RARE;
            const QColor color = mixed(text, back, rare ? 0.3 : 0.6);
            painter.setPen(QPen(color, rare ? 1.0 : 1.6));
            painter.drawLine(from, to);

            const QPointF u = d / length;
            const QPointF side(-u.y(), u.x());
            const double size = std::min(7.0, length * 0.5);
            painter.setPen(Qt::NoPen);
            painter.setBrush(color);
            painter.drawPolygon(QPolygonF(
                {to, to - u * size + side * size * 0.5,
                 to - u * size - side * size * 0.5}));
        }
    }
}

void ChainView::drawMember(QPainter& painter, std::size_t index) const {

    const ChainMember& member = chain_->members()[index];
    const QRectF& box = boxes_[index];
    const QColor color = decayColor(member);
    const QColor base = palette().color(QPalette::Base);
    const QColor text = palette().color(QPalette::Text);
    const QString name = QString::fromStdString(member.name);
    const bool selected = name == selected_;

    painter.setPen(QPen(selected ? palette().color(QPalette::Highlight)
                                 : color,
                        selected ? 3.0 : 1.4));
    painter.setBrush(mixed(color, base, 0.16));
    painter.drawRoundedRect(box, 6, 6);

    // The bar at the bottom compares the activities at this moment.
    const double highest =
        *std::max_element(activities_.begin(), activities_.end());
    const bool tight = box.height() < 18.0;
    if (!tight && highest > 0.0 && activities_[index] > 0.0) {
        const double full = box.width() - 12;
        painter.setPen(Qt::NoPen);
        painter.setBrush(color);
        painter.drawRoundedRect(
            QRectF(box.left() + 6, box.bottom() - 5,
                   full * std::min(1.0, activities_[index] / highest), 3),
            1.5, 1.5);
    }

    QFont font = painter.font();
    const QFont before = font;
    const bool twoLines = box.height() >= 32.0;
    const QRectF inside =
        tight ? box.adjusted(2, 0, -2, 0) : box.adjusted(2, 2, -2, -6);

    const auto fitted = [&](const QString& content, double pixels, bool bold) {
        font.setBold(bold);
        for (double size = pixels; size >= 7.0; size -= 0.5) {
            font.setPixelSize(static_cast<int>(size));
            if (QFontMetricsF(font).horizontalAdvance(content) <=
                inside.width()) {
                break;
            }
        }
        painter.setFont(font);
    };

    painter.setPen(text);
    if (twoLines) {
        const double half = inside.height() / 2;
        fitted(name, std::min(14.0, half * 0.9), true);
        painter.drawText(QRectF(inside.left(), inside.top(), inside.width(),
                                half),
                         Qt::AlignCenter, name);
        const QString life = member.nuclide
            ? toText(describeHalfLife(member.nuclide))
            : tr("not tracked");
        fitted(life, std::min(11.0, half * 0.8), false);
        painter.setPen(mixed(text, base, 0.75));
        painter.drawText(QRectF(inside.left(), inside.top() + half,
                                inside.width(), half),
                         Qt::AlignCenter, life);
    } else {
        fitted(name, std::min(13.0, inside.height() * 0.85), true);
        painter.drawText(inside, Qt::AlignCenter, name);
    }
    painter.setFont(before);
}

void ChainView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.setRenderHint(QPainter::Antialiasing);
    if (chain_ == nullptr) return;

    drawLinks(painter);
    for (std::size_t i = 0; i < boxes_.size(); i++) {
        if (!boxes_[i].isEmpty()) drawMember(painter, i);
    }

    // Key to the colors.
    const double line = painter.fontMetrics().height();
    const QColor text = palette().color(QPalette::WindowText);
    double x = MARGIN;
    const double y = height() - line - 4;
    const std::pair<QColor, QString> keys[] = {
        {alphaColor(), tr("alpha")},
        {betaColor(), tr("beta or electron capture")},
        {gammaColor(), tr("gamma (excited state)")},
        {decayColor(ChainMember{}), tr("stable")},
    };
    for (const auto& [color, label] : keys) {
        painter.setPen(Qt::NoPen);
        painter.setBrush(color);
        painter.drawRoundedRect(QRectF(x, y + line / 2 - 5, 10, 10), 2, 2);
        painter.setPen(mixed(text, palette().color(QPalette::Window), 0.75));
        painter.drawText(QPointF(x + 15, y + painter.fontMetrics().ascent()),
                         label);
        x += 15 + painter.fontMetrics().horizontalAdvance(label) + 16;
    }
    if (hidden_ > 0) {
        const QString note = hidden_ == 1
            ? tr("1 rare member hidden")
            : tr("%1 rare members hidden").arg(hidden_);
        const QRectF space(x, y, width() - MARGIN - x, line);
        if (painter.fontMetrics().horizontalAdvance(note) <= space.width()) {
            painter.drawText(space, Qt::AlignRight | Qt::AlignVCenter, note);
        }
    }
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
