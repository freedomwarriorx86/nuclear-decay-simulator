#pragma once

#include <QMainWindow>

#include <map>
#include <memory>
#include <vector>

#include "extension.h"
#include "gamma.h"
#include "nuclide.h"
#include "scenario.h"

class ChainView;
class PlotView;
class SampleForm;
class QLabel;
class QPushButton;
class QSlider;
class QTableWidget;
class QTabWidget;
class QTimer;

struct ProgramData {
    NuclideTable nuclides;
    GammaTable gammas;
    MaterialTable materials;
};

class MainWindow : public QMainWindow {
    Q_OBJECT

public:
    explicit MainWindow(ProgramData data, QWidget* parent = nullptr);
    ~MainWindow() override;

    void setScenario(const Scenario& scenario);

    // Show their own message if it does not work, and return false.
    bool openFile(const QString& path);
    bool saveFile(const QString& path);

    const Result* result() const { return result_.get(); }
    QString message() const { return warning_; }    // error or warning shown

    void showMoment(int index);
    void select(const QString& name);
    void setExtensionEnabled(const QString& id, bool on);

protected:
    void closeEvent(QCloseEvent* event) override;

private:
    QWidget* createResults();
    void createMenus();
    void createExampleMenu();
    void createExtensionMenu();

    void runSimulation();
    void showResult(bool logarithmic);
    void clearResult(const QString& message);
    void setWarning(const QString& text);
    std::vector<PlotView*> plots() const;
    void updateExtensions();
    void fillTable(int index);
    void togglePlaying();

    void setEdited(bool edited);
    void setFile(const QString& path);
    bool mayDiscard();
    void newSample();
    void chooseFileToOpen();
    bool save();
    bool saveAs();
    void exportData();
    void exportPicture();
    void showChart();
    void showDating();
    void showAbout();

    ProgramData data_;
    std::unique_ptr<Result> result_;
    Geometry geometry_;
    std::vector<GammaDose> dosePerDecay_;   // of each chain member
    QString file_;
    QString selected_;
    QString warning_;

    SampleForm* form_ = nullptr;
    QWidget* results_ = nullptr;
    ChainView* chainView_ = nullptr;
    QTabWidget* tabs_ = nullptr;
    PlotView* activityPlot_ = nullptr;
    PlotView* powerPlot_ = nullptr;
    PlotView* nucleiPlot_ = nullptr;
    PlotView* dosePlot_ = nullptr;
    QTableWidget* members_ = nullptr;
    QPushButton* play_ = nullptr;
    QSlider* moment_ = nullptr;
    QLabel* momentText_ = nullptr;
    QTimer* playing_ = nullptr;
    QAction* exportData_ = nullptr;
    QAction* exportPicture_ = nullptr;
    std::map<QString, QAction*> extensionActions_;
    std::map<QString, Extension*> extensions_;
    QWidget* chart_ = nullptr;
};
