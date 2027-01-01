#include "detector_view.h"

#include <QCheckBox>
#include <QComboBox>
#include <QFormLayout>
#include <QGridLayout>
#include <QGroupBox>
#include <QGuiApplication>
#include <QHBoxLayout>
#include <QLabel>
#include <QMouseEvent>
#include <QPainter>
#include <QTimer>
#include <QVBoxLayout>

#ifdef OPENDECAY_SOUND
#include <QSoundEffect>
#endif

#include <algorithm>
#include <cmath>
#include <numeric>

#include "text.h"

namespace {

constexpr int TICK_MS = 100;
constexpr std::size_t TICKS_SHOWN = 100;        // ten seconds
constexpr std::size_t MOST_LABELS = 12;

}  // namespace

// Several players, because clicks can follow each other faster than one of
// them lasts.
class ClickSound : public QObject {
public:
    explicit ClickSound(QObject* parent) : QObject(parent) {
#ifdef OPENDECAY_SOUND
        for (int i = 0; i < 6; i++) {
            auto* effect = new QSoundEffect(this);
            effect->setSource(QUrl("qrc:/detector/click.wav"));
            effect->setVolume(0.5);
            effects_.push_back(effect);
        }
#endif
    }

    static bool available() {
#ifdef OPENDECAY_SOUND
        return QGuiApplication::platformName() != "offscreen";
#else
        return false;
#endif
    }

    void play() {
#ifdef OPENDECAY_SOUND
        effects_[next_++ % effects_.size()]->play();
#endif
    }

private:
#ifdef OPENDECAY_SOUND
    std::vector<QSoundEffect*> effects_;
    std::size_t next_ = 0;
#endif
};

PulseView::PulseView(QWidget* parent) : QWidget(parent) {
    setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Fixed);
}

void PulseView::add(double counts) {
    counts_.push_back(counts);
    if (counts_.size() > TICKS_SHOWN) counts_.pop_front();
    update();
}

void PulseView::clear() {
    counts_.clear();
    update();
}

double PulseView::perSecond() const {
    if (counts_.empty()) return 0.0;
    return std::accumulate(counts_.begin(), counts_.end(), 0.0) /
           (static_cast<double>(counts_.size()) * TICK_MS / 1000.0);
}

void PulseView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.fillRect(rect(), Qt::white);
    painter.setPen(QColor(0x80, 0x80, 0x80));
    painter.drawRect(rect().adjusted(0, 0, -1, -1));

    const double most = counts_.empty()
        ? 1.0
        : std::max(3.0, *std::max_element(counts_.begin(), counts_.end()));
    const double step = (width() - 8.0) / TICKS_SHOWN;
    painter.setPen(QPen(Qt::black, 1));
    for (std::size_t i = 0; i < counts_.size(); i++) {
        if (counts_[i] <= 0.0) continue;
        const double x =
            width() - 4 - static_cast<double>(counts_.size() - i) * step;
        painter.drawLine(
            QPointF(x, height() - 3),
            QPointF(x, height() - 3 - (height() - 8) * counts_[i] / most));
    }
}

SpectrumView::SpectrumView(QWidget* parent) : QWidget(parent) {
    setMouseTracking(true);
}

void SpectrumView::setSpectrum(std::vector<double> counts, double binWidth,
                               std::vector<Peak> peaks,
                               const QString& message) {
    counts_ = std::move(counts);
    binWidth_ = binWidth;
    peaks_ = std::move(peaks);
    message_ = message;
    update();
}

void SpectrumView::setLogarithmic(bool on) {
    logarithmic_ = on;
    update();
}

QRectF SpectrumView::plotArea() const {
    return QRectF(rect()).adjusted(
        fontMetrics().horizontalAdvance(QStringLiteral("1.00 × 10¹⁰")) + 10,
        2.5 * fontMetrics().height(), -10, -2.4 * fontMetrics().height());
}

void SpectrumView::mouseMoveEvent(QMouseEvent* event) {
    mouse_ = event->position().x();
    update();
}

void SpectrumView::leaveEvent(QEvent*) {
    mouse_ = -1.0;
    update();
}

void SpectrumView::paintEvent(QPaintEvent*) {

    QPainter painter(this);
    painter.fillRect(rect(), Qt::white);
    painter.setPen(QColor(0x80, 0x80, 0x80));
    painter.drawRect(rect().adjusted(0, 0, -1, -1));

    const double most = counts_.empty()
        ? 0.0
        : *std::max_element(counts_.begin(), counts_.end());
    if (most <= 0.0) {
        painter.drawText(rect(), Qt::AlignCenter, message_);
        return;
    }

    const QRectF area = plotArea();
    const int line = fontMetrics().height();

    // Show everything up to the last bin that matters.
    std::size_t last = counts_.size();
    while (last > 1 && counts_[last - 1] <= most * 1e-5) last--;
    const double highestEnergy = std::min(
        static_cast<double>(counts_.size()) * binWidth_,
        std::max(100.0, 1.08 * static_cast<double>(last) * binWidth_));
    const auto x = [&](double energy) {
        return area.left() + energy / highestEnergy * area.width();
    };

    const double top = logarithmic_ ? std::log10(most * 2.0) : most * 1.1;
    const double bottom =
        logarithmic_ ? std::max(-0.3, std::floor(std::log10(most)) - 5.0) : 0.0;
    const auto y = [&](double count) {
        const double value = logarithmic_
            ? std::max(bottom, count > 0.0 ? std::log10(count) : bottom)
            : count;
        return area.bottom() -
               (value - bottom) / std::max(1e-9, top - bottom) * area.height();
    };

    // Rulers.
    const QColor grid(0xdd, 0xdd, 0xdd);
    const auto row = [&](double count) {
        painter.setPen(grid);
        painter.drawLine(QPointF(area.left(), y(count)),
                         QPointF(area.right(), y(count)));
        painter.setPen(Qt::black);
        painter.drawText(QRectF(0, y(count) - line, area.left() - 6, 2 * line),
                         Qt::AlignRight | Qt::AlignVCenter,
                         formatCount(count));
    };
    if (logarithmic_) {
        for (int power = static_cast<int>(std::ceil(bottom)); power <= top;
             power++) {
            row(std::pow(10.0, power));
        }
    } else {
        for (int i = 0; i <= 3; i++) row(std::round(most * i / 3.0));
    }
    double step = 1.0;
    for (const double size : {10.0, 20.0, 50.0, 100.0, 200.0, 500.0}) {
        step = size;
        if (highestEnergy / size * 45.0 < area.width()) break;
    }
    for (double energy = 0.0; energy <= highestEnergy; energy += step) {
        painter.setPen(grid);
        painter.drawLine(QPointF(x(energy), area.top()),
                         QPointF(x(energy), area.bottom()));
        painter.setPen(Qt::black);
        painter.drawText(QRectF(x(energy) - 50, area.bottom() + 2, 100, line),
                         Qt::AlignCenter, QString::number(energy));
    }
    painter.drawText(QRectF(area.left(), area.bottom() + 1.2 * line,
                            area.width(), line),
                     Qt::AlignRight, tr("keV"));

    // One step per bin, or per pixel if there are more bins than that. Peaks
    // are narrower than a pixel sometimes, so the highest bin counts.
    painter.save();
    painter.setClipRect(area.adjusted(0, -1, 1, 1));
    painter.setPen(QPen(QColor(0x20, 0x40, 0xa0), 1));
    QPolygonF outline;
    const double perPixel =
        std::max(1.0, highestEnergy / binWidth_ / area.width());
    for (double at = 0.0; at < static_cast<double>(counts_.size());
         at += perPixel) {
        const auto from = static_cast<std::size_t>(at);
        const auto to = std::min(
            counts_.size(),
            std::max(from + 1, static_cast<std::size_t>(at + perPixel)));
        const double count =
            *std::max_element(counts_.begin() + static_cast<long>(from),
                              counts_.begin() + static_cast<long>(to));
        outline << QPointF(x(at * binWidth_), y(count))
                << QPointF(x((at + perPixel) * binWidth_), y(count));
    }
    painter.drawPolyline(outline);
    painter.restore();

    // Names, strongest first. Those that do not fit are left out.
    std::vector<QRectF> taken;
    painter.setPen(Qt::black);
    for (const Peak& peak : peaks_) {
        if (taken.size() >= MOST_LABELS) break;
        const auto bin = static_cast<std::size_t>(peak.energy / binWidth_);
        if (bin >= counts_.size() || x(peak.energy) > area.right()) continue;
        const QString text =
            peak.name + "\n" + QString::number(peak.energy, 'f', 0);
        const double wide =
            fontMetrics().horizontalAdvance(peak.name) + 6.0;
        double height = counts_[bin];
        for (std::size_t i = bin > 3 ? bin - 3 : 0;
             i <= std::min(bin + 3, counts_.size() - 1); i++) {
            height = std::max(height, counts_[i]);
        }
        const QRectF box(x(peak.energy) - wide / 2,
                         y(height) - 2.0 * line - 3, wide, 2.0 * line);
        // A name on top of a higher peak next to it would look like its name.
        const auto binAt = [&](double position) {
            const double energy =
                (position - area.left()) / area.width() * highestEnergy;
            return std::min(counts_.size() - 1,
                            static_cast<std::size_t>(
                                std::max(0.0, energy / binWidth_)));
        };
        const double around = *std::max_element(
            counts_.begin() + static_cast<long>(binAt(box.left())),
            counts_.begin() + static_cast<long>(binAt(box.right()) + 1));
        if (box.right() > width() || around > height * 1.01 ||
            std::any_of(taken.begin(), taken.end(), [&box](const QRectF& o) {
                return o.intersects(box);
            })) {
            continue;
        }
        painter.drawText(box, Qt::AlignCenter, text);
        taken.push_back(box);
    }

    if (mouse_ >= area.left() && mouse_ <= area.right()) {
        const double energy =
            (mouse_ - area.left()) / area.width() * highestEnergy;
        const auto bin = std::min(
            counts_.size() - 1, static_cast<std::size_t>(energy / binWidth_));
        painter.setPen(QPen(QColor(0x80, 0x80, 0x80), 1, Qt::DotLine));
        painter.drawLine(QPointF(mouse_, area.top()),
                         QPointF(mouse_, area.bottom()));
        painter.setPen(Qt::black);
        painter.drawText(
            QRectF(area.left(), area.bottom() + 1.2 * line, area.width(), line),
            Qt::AlignLeft,
            tr("%1 keV: %2 counts").arg(energy, 0, 'f', 0)
                .arg(formatCount(counts_[bin])));
    }
}

DetectorView::DetectorView(QWidget* parent) : Extension(parent) {

    pulses_ = new PulseView;
    rate_ = new QLabel;
    rate_->setMinimumHeight(2 * fontMetrics().lineSpacing());
    rate_->setMinimumWidth(
        fontMetrics().horizontalAdvance(QStringLiteral("M")) * 20);
    sound_ = new QCheckBox(tr("Sound"));
    sound_->setChecked(ClickSound::available());
    sound_->setEnabled(ClickSound::available());
    if (!ClickSound::available()) {
        sound_->setToolTip(tr("This version was built without sound"));
    }

    auto* counter = new QGroupBox(tr("Geiger counter"));
    auto* counterColumn = new QVBoxLayout(counter);
    counterColumn->addWidget(pulses_);
    counterColumn->addWidget(rate_);
    counterColumn->addWidget(sound_);

    detector_ = new QComboBox;
    for (const Detector& detector : spectrumDetectors()) {
        detector_->addItem(tr(detector.name));
    }
    duration_ = new QComboBox;
    duration_->addItem(tr("10 seconds"), 10.0);
    duration_->addItem(tr("10 minutes"), 600.0);
    duration_->addItem(tr("1 hour"), 3600.0);
    duration_->addItem(tr("1 day"), 86400.0);
    duration_->addItem(tr("30 days"), 2592000.0);
    duration_->setCurrentIndex(1);
    auto* logarithmic = new QCheckBox(tr("Logarithmic counts"));
    logarithmic->setChecked(true);

    auto* settings = new QGroupBox(tr("Gamma spectrum"));
    auto* form = new QFormLayout(settings);
    form->addRow(tr("Crystal"), detector_);
    form->addRow(tr("Measure for"), duration_);
    form->addRow(logarithmic);

    auto* note = new QLabel(tr("A simplified detector, for gamma rays only."));
    note->setWordWrap(true);

    auto* left = new QVBoxLayout;
    left->addWidget(counter);
    left->addWidget(settings);
    left->addWidget(note);
    left->addStretch(1);

    spectrum_ = new SpectrumView;
    auto* row = new QHBoxLayout(this);
    row->setContentsMargins(4, 4, 4, 4);
    row->addLayout(left);
    row->addWidget(spectrum_, 1);

    click_ = new ClickSound(this);
    timer_ = new QTimer(this);
    timer_->setInterval(TICK_MS);
    timer_->setTimerType(Qt::PreciseTimer);
    connect(timer_, &QTimer::timeout, this, &DetectorView::tick);
    connect(detector_, &QComboBox::currentIndexChanged, this, [this] {
        responses_.clear();
        measure();
    });
    connect(duration_, &QComboBox::currentIndexChanged, this,
            &DetectorView::measure);
    connect(logarithmic, &QCheckBox::toggled, spectrum_,
            &SpectrumView::setLogarithmic);
}

DetectorView::~DetectorView() = default;

void DetectorView::setData(const ExtensionData& data) {

    data_ = data;
    moment_ = 0;
    responses_.clear();
    geigerPerDecay_.clear();
    geigerRate_ = 0.0;
    pulses_->clear();
    rate_->clear();

    if (data_.result != nullptr) {
        for (const ChainMember& member : data_.result->chain.members()) {
            geigerPerDecay_.push_back(
                geigerCountsPerDecay(data_.gammas->lines(member.nuclide),
                                     *data_.materials, data_.geometry));
        }
    } else {
        spectrum_->setSpectrum({}, 1.0, {}, {});
    }
}

void DetectorView::setMoment(int index) {

    if (data_.result == nullptr) return;
    moment_ = index;

    const DecayChain& chain = data_.result->chain;
    const Sample& sample =
        data_.result->samples[static_cast<std::size_t>(index)];
    geigerRate_ = 0.0;
    for (std::size_t i = 0; i < chain.size(); i++) {
        geigerRate_ += chain.members()[i].decayConstant * sample.expected[i] *
                       geigerPerDecay_[i];
    }
    measure();
}

void DetectorView::measure() {

    // Nobody is looking, and showEvent() catches up.
    if (data_.result == nullptr || !isVisible()) return;

    const DecayChain& chain = data_.result->chain;
    const Sample& sample =
        data_.result->samples[static_cast<std::size_t>(moment_)];
    const Detector& detector =
        spectrumDetectors()[static_cast<std::size_t>(
            detector_->currentIndex())];
    const double seconds = duration_->currentData().toDouble();

    std::vector<double> mean(detector.bins, 0.0);
    std::vector<std::pair<double, SpectrumView::Peak>> candidates;

    for (std::size_t i = 0; i < chain.size(); i++) {

        const ChainMember& member = chain.members()[i];
        const double decays =
            member.decayConstant * sample.expected[i] * seconds;
        const std::vector<GammaLine>& lines =
            data_.gammas->lines(member.nuclide);
        // A millionth of a count in total is not worth the work.
        if (decays <= 1e-6 || lines.empty()) continue;

        auto known = responses_.find(i);
        if (known == responses_.end()) {
            known = responses_.emplace(
                i, detectorResponse(detector, lines, *data_.materials,
                                    data_.geometry)).first;
        }
        for (std::size_t bin = 0; bin < mean.size(); bin++) {
            mean[bin] += decays * known->second[bin];
        }
        for (const GammaLine& line : lines) {
            const auto bin =
                static_cast<std::size_t>(line.energy / detector.binWidth);
            if (bin >= mean.size()) continue;
            candidates.push_back({decays * known->second[bin],
                                  {line.energy, toText(member.name)}});
        }
    }

    // Name a peak only if it stands out: clearly more counts than on both
    // sides, and mostly from this nuclide.
    std::vector<SpectrumView::Peak> peaks;
    std::sort(candidates.begin(), candidates.end(),
              [](const auto& a, const auto& b) { return a.first > b.first; });
    for (const auto& [counts, peak] : candidates) {
        const auto bin =
            static_cast<std::size_t>(peak.energy / detector.binWidth);
        const auto away = static_cast<std::size_t>(
            1.5 * peakWidth(detector, peak.energy) / detector.binWidth) + 1;
        const double left = bin >= away ? mean[bin - away] : 0.0;
        const double right = bin + away < mean.size() ? mean[bin + away] : 0.0;
        const double above = mean[bin] - std::max(left, right);
        if (counts < 0.5 * mean[bin] || above < 4.0 * std::sqrt(mean[bin])) {
            continue;
        }
        peaks.push_back(peak);
        if (peaks.size() >= 4 * MOST_LABELS) break;
    }

    for (double& count : mean) {
        count = drawPoisson(count, rng_);
    }
    spectrum_->setSpectrum(std::move(mean), detector.binWidth,
                           std::move(peaks),
                           tr("No gamma rays were counted in this time"));
}

void DetectorView::showEvent(QShowEvent* event) {
    Extension::showEvent(event);
    clock_.start();
    timer_->start();
    measure();
}

void DetectorView::hideEvent(QHideEvent* event) {
    Extension::hideEvent(event);
    timer_->stop();
    pulses_->clear();
}

void DetectorView::tick() {

    const double elapsed =
        std::min(1.0, static_cast<double>(clock_.restart()) / 1000.0);
    const double average = withDeadTime(geigerRate_ + GEIGER_BACKGROUND);
    const double counts = drawPoisson(average * elapsed, rng_);
    pulses_->add(counts);

    // More than a few clicks in one tick would only be noise.
    if (sound_->isChecked()) {
        for (int i = 0; i < std::min(3.0, counts); i++) {
            const int wait =
                std::uniform_int_distribution<int>(0, TICK_MS - 1)(rng_);
            QTimer::singleShot(wait, click_, [this] { click_->play(); });
        }
    }

    const bool saturated = average * GEIGER_DEAD_TIME > 0.5;
    rate_->setText(
        tr("%1 counts per minute\n%2")
            .arg(formatCount(std::round(pulses_->perSecond() * 60.0)),
                 saturated ? tr("Too much: the counter misses most of it")
                           : tr("Background: %1 per minute")
                                 .arg(GEIGER_BACKGROUND * 60.0)));
}
