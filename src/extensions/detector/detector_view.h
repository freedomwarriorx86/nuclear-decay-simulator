// A Geiger counter and a gamma spectrometer next to the sample.
#pragma once

#include <QColor>
#include <QElapsedTimer>

#include <deque>
#include <map>
#include <random>
#include <vector>

#include "detector.h"
#include "extension.h"

class QCheckBox;
class QComboBox;
class QLabel;
class QTimer;

// The counts of the last seconds, one line for each tenth of a second.
class PulseView : public QWidget {
    Q_OBJECT

public:
    explicit PulseView(QWidget* parent = nullptr);
    void add(double counts);
    void clear();
    double perSecond() const;
    QSize sizeHint() const override { return {220, 50}; }
    QSize minimumSizeHint() const override { return {120, 40}; }

protected:
    void paintEvent(QPaintEvent* event) override;

private:
    std::deque<double> counts_;
};

class SpectrumView : public QWidget {
    Q_OBJECT

public:
    struct Peak {
        double energy;
        QString name;
    };

    explicit SpectrumView(QWidget* parent = nullptr);
    void setSpectrum(std::vector<double> counts, double binWidth,
                     std::vector<Peak> peaks, const QString& message);
    void setLogarithmic(bool on);
    const std::vector<double>& counts() const { return counts_; }
    const std::vector<Peak>& peaks() const { return peaks_; }
    QSize minimumSizeHint() const override { return {260, 120}; }

protected:
    void paintEvent(QPaintEvent* event) override;
    void mouseMoveEvent(QMouseEvent* event) override;
    void leaveEvent(QEvent* event) override;

private:
    QRectF plotArea() const;

    std::vector<double> counts_;
    double binWidth_ = 1.0;
    std::vector<Peak> peaks_;       // strongest first
    QString message_;
    bool logarithmic_ = true;
    double mouse_ = -1.0;
};

class ClickSound;

class DetectorView : public Extension {
    Q_OBJECT

public:
    explicit DetectorView(QWidget* parent = nullptr);
    ~DetectorView() override;

    void setData(const ExtensionData& data) override;
    void setMoment(int index) override;

protected:
    void showEvent(QShowEvent* event) override;
    void hideEvent(QHideEvent* event) override;

private:
    void measure();     // a new spectrum
    void tick();        // the Geiger counter

    ExtensionData data_;
    int moment_ = 0;
    std::vector<double> geigerPerDecay_;
    // Response to each chain member, worked out when first needed.
    std::map<std::size_t, std::vector<double>> responses_;
    double geigerRate_ = 0.0;
    std::mt19937_64 rng_{std::random_device{}()};

    PulseView* pulses_ = nullptr;
    QLabel* rate_ = nullptr;
    QCheckBox* sound_ = nullptr;
    QComboBox* detector_ = nullptr;
    QComboBox* duration_ = nullptr;
    SpectrumView* spectrum_ = nullptr;
    QTimer* timer_ = nullptr;
    QElapsedTimer clock_;
    ClickSound* click_ = nullptr;
};
