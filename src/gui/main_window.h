#pragma once

#include <QMainWindow>

#include <memory>
#include <vector>

#include "decay_chain.h"
#include "nuclide.h"
#include "simulation.h"

class ChainView;
class PlotView;
class QCheckBox;
class QComboBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QSlider;
class QSpinBox;
class QTableWidget;
class QTabWidget;
class QTimer;

class MainWindow : public QMainWindow {
    Q_OBJECT

public:
    explicit MainWindow(NuclideTable table, QWidget* parent = nullptr);

    // Fills in the form and runs the simulation. Time may be empty for five
    // half-lives. Units must be ones that the form offers.
    void setSample(const QString& nuclide, const QString& amount,
                   const QString& amountUnit, const QString& time = {},
                   const QString& timeUnit = {}, bool logarithmic = false);

    bool hasResult() const { return !samples_.empty(); }
    const std::vector<Sample>& samples() const { return samples_; }
    QString message() const;    // the error or warning shown, if any

    void showMoment(int index);
    void select(const QString& name);

private:
    QWidget* createForm();
    QWidget* createResults();
    void createMenus();

    void nuclideEdited();
    void useFiveHalfLives();
    void simulateSample();
    void showResult(bool logarithmic);
    void clearResult(const QString& message);
    void setWarning(const QString& text);
    void fillTable();
    void togglePlaying();
    void exportData();
    void exportPicture();
    void showAbout();

    NuclideTable table_;
    const Nuclide* parent_ = nullptr;
    std::unique_ptr<DecayChain> chain_;
    std::vector<Sample> samples_;

    QLineEdit* nuclide_ = nullptr;
    QLabel* facts_ = nullptr;
    QLineEdit* amount_ = nullptr;
    QComboBox* amountUnit_ = nullptr;
    QLineEdit* time_ = nullptr;
    QComboBox* timeUnit_ = nullptr;
    QCheckBox* logTime_ = nullptr;
    QSpinBox* seed_ = nullptr;

    QWidget* results_ = nullptr;
    ChainView* chainView_ = nullptr;
    QTabWidget* tabs_ = nullptr;
    PlotView* activityPlot_ = nullptr;
    PlotView* powerPlot_ = nullptr;
    PlotView* nucleiPlot_ = nullptr;
    QTableWidget* members_ = nullptr;
    QPushButton* play_ = nullptr;
    QSlider* moment_ = nullptr;
    QLabel* momentText_ = nullptr;
    QTimer* playing_ = nullptr;
    QAction* exportData_ = nullptr;
    QAction* exportPicture_ = nullptr;
    QString selected_;
    QString warning_;
};
