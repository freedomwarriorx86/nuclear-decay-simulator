#include "main_window.h"

#include <QAction>
#include <QCheckBox>
#include <QCloseEvent>
#include <QDir>
#include <QFile>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QMenuBar>
#include <QMessageBox>
#include <QPushButton>
#include <QScrollArea>
#include <QSettings>
#include <QSignalBlocker>
#include <QSlider>
#include <QSplitter>
#include <QStatusBar>
#include <QTabWidget>
#include <QTableWidget>
#include <QTimer>
#include <QVBoxLayout>

#include <algorithm>
#include <exception>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "chain_view.h"
#include "dating_dialog.h"
#include "export.h"
#include "nuclide_chart.h"
#include "plot_view.h"
#include "radiation.h"
#include "sample_form.h"
#include "text.h"
#include "units.h"

namespace {

constexpr int STEPS = 300;
constexpr int FRAME_MS = 30;
const char* const FILE_TYPES = "OpenDecay samples (*.opendecay)";

PlotSeries sumOf(const std::vector<PlotSeries>& parts, const QString& name) {
    PlotSeries sum{name, Qt::black, {}, {}};
    for (const PlotSeries& part : parts) {
        sum.average.resize(part.average.size());
        sum.run.resize(part.run.size());
        for (std::size_t i = 0; i < part.average.size(); i++) {
            sum.average[i] += part.average[i];
            sum.run[i] += part.run[i];
        }
    }
    return sum;
}

}  // namespace

MainWindow::MainWindow(ProgramData data, QWidget* parent)
    : QMainWindow(parent), data_(std::move(data)) {

    form_ = new SampleForm(data_.nuclides);
    connect(form_, &SampleForm::edited, this, [this] { setEdited(true); });
    connect(form_, &SampleForm::submitted, this, &MainWindow::runSimulation);

    // Small screens can scroll the form.
    auto* scroll = new QScrollArea;
    scroll->setWidget(form_);
    scroll->setWidgetResizable(true);
    scroll->setFrameShape(QFrame::NoFrame);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setMinimumWidth(form_->minimumSizeHint().width() + 20);

    auto* split = new QSplitter(Qt::Horizontal);
    split->addWidget(scroll);
    split->addWidget(createResults());
    split->setStretchFactor(0, 0);
    split->setStretchFactor(1, 1);
    split->setChildrenCollapsible(false);
    setCentralWidget(split);

    createMenus();
    statusBar()->addWidget(new QLabel(
        tr("Click a nuclide to select it     Rest the mouse on it for details"
           "     Drag in a graph to move through time")));
    resize(1280, 900);
    setMinimumSize(1060, 560);

    playing_ = new QTimer(this);
    playing_->setInterval(FRAME_MS);
    connect(playing_, &QTimer::timeout, this, [this] {
        if (moment_->value() >= moment_->maximum()) togglePlaying();
        else moment_->setValue(moment_->value() + 1);
    });

    setFile({});
    clearResult({});
}

MainWindow::~MainWindow() {
    // The views point into the result, which goes first.
    clearResult({});
}

std::vector<PlotView*> MainWindow::plots() const {
    return {activityPlot_, powerPlot_, nucleiPlot_, dosePlot_};
}

QWidget* MainWindow::createResults() {

    chainView_ = new ChainView;

    activityPlot_ = new PlotView([](double value) {
        return toText(formatActivity(value));
    });
    powerPlot_ = new PlotView([](double value) {
        return toText(formatPower(value));
    });
    nucleiPlot_ = new PlotView(formatCount);
    dosePlot_ = new PlotView([](double value) {
        return toText(formatDoseRate(value));
    });

    const QStringList columns = {tr("Nuclide"), tr("Half-life"),
                                 tr("Random run"),
                                 tr("Average"), tr("Activity"),
                                 tr("Dose rate")};
    members_ = new QTableWidget;
    members_->setColumnCount(static_cast<int>(columns.size()));
    members_->setHorizontalHeaderLabels(columns);
    members_->horizontalHeader()->setSectionResizeMode(QHeaderView::Stretch);
    members_->verticalHeader()->hide();
    members_->setEditTriggers(QAbstractItemView::NoEditTriggers);
    members_->setSelectionBehavior(QAbstractItemView::SelectRows);
    members_->setSelectionMode(QAbstractItemView::SingleSelection);
    members_->setAlternatingRowColors(true);

    tabs_ = new QTabWidget;
    tabs_->addTab(activityPlot_, tr("Activity"));
    tabs_->addTab(powerPlot_, tr("Power"));
    tabs_->addTab(nucleiPlot_, tr("Nuclei"));
    tabs_->addTab(dosePlot_, tr("Dose"));
    tabs_->addTab(members_, tr("Table"));

    auto* options = new QWidget;
    auto* optionRow = new QHBoxLayout(options);
    optionRow->setContentsMargins(0, 0, 4, 2);
    auto* rare = new QCheckBox(tr("Rare branches"));
    auto* logValues = new QCheckBox(tr("Logarithmic values"));
    auto* randomRun = new QCheckBox(tr("Random run"));
    randomRun->setChecked(true);
    randomRun->setToolTip(tr("The faint line: one simulated run. The solid "
                             "line is the exact average."));
    optionRow->addWidget(rare);
    optionRow->addWidget(logValues);
    optionRow->addWidget(randomRun);
    tabs_->setCornerWidget(options);

    play_ = new QPushButton(tr("Play"));
    play_->setToolTip(tr("Play (Ctrl+Space)"));
    play_->setShortcut(QKeySequence(Qt::CTRL | Qt::Key_Space));
    moment_ = new QSlider(Qt::Horizontal);
    momentText_ = new QLabel;
    momentText_->setMinimumWidth(
        fontMetrics().horizontalAdvance(QStringLiteral("0000.000 min")));

    auto* timeBar = new QHBoxLayout;
    timeBar->addWidget(play_);
    timeBar->addWidget(moment_, 1);
    timeBar->addWidget(momentText_);

    auto* split = new QSplitter(Qt::Vertical);
    split->addWidget(chainView_);
    split->addWidget(tabs_);
    split->setStretchFactor(0, 5);
    split->setStretchFactor(1, 4);
    split->setChildrenCollapsible(false);

    results_ = new QWidget;
    auto* column = new QVBoxLayout(results_);
    column->addWidget(split, 1);
    column->addLayout(timeBar);
    column->setContentsMargins(0, 4, 6, 2);

    connect(rare, &QCheckBox::toggled, chainView_, &ChainView::setRareVisible);
    for (PlotView* plot : plots()) {
        connect(logValues, &QCheckBox::toggled, plot,
                &PlotView::setLogarithmicValues);
        connect(randomRun, &QCheckBox::toggled, plot,
                &PlotView::setRunVisible);
        connect(plot, &PlotView::cursorMoved, moment_, &QSlider::setValue);
    }
    connect(chainView_, &ChainView::memberClicked, this, &MainWindow::select);
    connect(members_, &QTableWidget::cellClicked, this, [this](int row, int) {
        select(members_->item(row, 0)->text());
    });
    connect(moment_, &QSlider::valueChanged, this, &MainWindow::showMoment);
    connect(play_, &QPushButton::clicked, this, &MainWindow::togglePlaying);

    return results_;
}

void MainWindow::createMenus() {

    QMenu* file = menuBar()->addMenu(tr("&File"));
    file->addAction(tr("&New"), this, &MainWindow::newSample)
        ->setShortcut(QKeySequence::New);
    file->addAction(tr("&Open..."), this, &MainWindow::chooseFileToOpen)
        ->setShortcut(QKeySequence::Open);
    file->addAction(tr("&Save"), this, &MainWindow::save)
        ->setShortcut(QKeySequence::Save);
    file->addAction(tr("Save &as..."), this, &MainWindow::saveAs)
        ->setShortcut(QKeySequence(Qt::CTRL | Qt::SHIFT | Qt::Key_S));
    file->addSeparator();
    exportData_ = file->addAction(tr("&Export data..."), this,
                                  &MainWindow::exportData);
    exportPicture_ = file->addAction(tr("Save &picture..."), this,
                                     &MainWindow::exportPicture);
    file->addSeparator();
    file->addAction(tr("&Quit"), this, &QWidget::close)
        ->setShortcut(QKeySequence::Quit);

    createExampleMenu();

    QMenu* tools = menuBar()->addMenu(tr("&Tools"));
    tools->addAction(tr("&Nuclide chart..."), this, &MainWindow::showChart);
    tools->addAction(tr("&Dating..."), this, &MainWindow::showDating);

    createExtensionMenu();

    QMenu* help = menuBar()->addMenu(tr("&Help"));
    help->addAction(tr("&About"), this, &MainWindow::showAbout);
}

void MainWindow::createExampleMenu() {

    QMenu* menu = menuBar()->addMenu(tr("E&xamples"));
    const QDir folder(":/examples");
    for (const QString& name : folder.entryList(QDir::Files, QDir::Name)) {

        QFile file(folder.filePath(name));
        if (!file.open(QIODevice::ReadOnly)) continue;
        std::istringstream text(file.readAll().toStdString());
        const Scenario scenario = readScenario(text);

        menu->addAction(QString::fromStdString(scenario.name), this,
                        [this, scenario] {
                            if (!mayDiscard()) return;
                            setScenario(scenario);
                        });
    }
}

void MainWindow::createExtensionMenu() {

    QMenu* menu = menuBar()->addMenu(tr("Ex&tensions"));
    const QSettings settings;
    for (const ExtensionInfo& info : availableExtensions()) {
        QAction* action = menu->addAction(info.title);
        action->setCheckable(true);
        action->setStatusTip(info.description);
        extensionActions_[info.id] = action;
        connect(action, &QAction::toggled, this, [this, id = info.id](bool on) {
            setExtensionEnabled(id, on);
        });
        if (settings.value("extensions/" + info.id, false).toBool()) {
            action->setChecked(true);
        }
    }
    if (menu->isEmpty()) menu->addAction(tr("None"))->setEnabled(false);
}

void MainWindow::setExtensionEnabled(const QString& id, bool on) {

    QAction* action = extensionActions_.at(id);
    if (action->isChecked() != on) {
        action->setChecked(on);     // comes back here
        return;
    }
    QSettings().setValue("extensions/" + id, on);

    const auto found = extensions_.find(id);
    if (on && found == extensions_.end()) {
        for (const ExtensionInfo& info : availableExtensions()) {
            if (info.id != id) continue;
            Extension* extension = info.create();
            extensions_[id] = extension;
            const int tab = tabs_->addTab(extension, info.title);
            if (isVisible()) tabs_->setCurrentIndex(tab);
        }
        updateExtensions();
    } else if (!on && found != extensions_.end()) {
        tabs_->removeTab(tabs_->indexOf(found->second));
        delete found->second;
        extensions_.erase(found);
    }
}

void MainWindow::updateExtensions() {
    const ExtensionData data{result_.get(), &data_.gammas, &data_.materials,
                             geometry_};
    for (const auto& [id, extension] : extensions_) {
        extension->setData(data);
        if (result_) extension->setMoment(moment_->value());
    }
}

void MainWindow::setScenario(const Scenario& scenario) {
    form_->setScenario(scenario);
    setFile({});
    runSimulation();
}

void MainWindow::runSimulation() {

    try {
        const Scenario scenario = form_->scenario();

        Geometry geometry;
        geometry.distance = parseLength(scenario.distance);
        geometry.shield = scenario.shield;
        geometry.thickness =
            scenario.shield.empty() ? 0.0 : parseLength(scenario.thickness);

        auto result = std::make_unique<Result>(
            simulate(data_.nuclides, scenario, STEPS));

        std::vector<GammaDose> doses;
        for (const ChainMember& member : result->chain.members()) {
            doses.push_back(gammaDose(data_.gammas.lines(member.nuclide),
                                      data_.materials, geometry));
        }

        // The views point into the old result, so that has to stay until
        // they have the new one.
        std::swap(result_, result);
        geometry_ = geometry;
        dosePerDecay_ = std::move(doses);
        showResult(scenario.logarithmic);
    } catch (const std::exception& error) {
        clearResult(toText(error.what()));
    }
}

void MainWindow::setWarning(const QString& text) {
    warning_ = text;
    chainView_->setWarning(text);
}

void MainWindow::clearResult(const QString& message) {

    if (playing_->isActive()) togglePlaying();
    chainView_->setChain(nullptr);
    for (PlotView* plot : plots()) plot->setData({}, false, {});
    const std::unique_ptr<Result> old = std::move(result_);
    updateExtensions();

    members_->setRowCount(0);
    momentText_->clear();
    chainView_->setSampleText({});
    chainView_->setMomentText({});
    setWarning(message);
    results_->setEnabled(false);
    exportData_->setEnabled(false);
    exportPicture_->setEnabled(false);
}

void MainWindow::showResult(bool logarithmic) {

    if (playing_->isActive()) togglePlaying();

    const DecayChain& chain = result_->chain;
    const std::vector<Sample>& samples = result_->samples;
    std::vector<double> times;
    for (const Sample& sample : samples) times.push_back(sample.time);

    // The common members get the first colors, so that the lines that matter
    // differ. A nuclide has the same color in all graphs.
    const std::vector<double> reach = chain.reachProbability();
    std::vector<QColor> colors(chain.size());
    int used = 0;
    for (const bool common : {true, false}) {
        for (std::size_t i = 0; i < chain.size(); i++) {
            if ((reach[i] >= 0.01) != common) continue;
            colors[i] = chain.members()[i].nuclide == nullptr
                            ? QColor(0xa0, 0xa0, 0xa0)
                            : seriesColor(used++);
        }
    }

    std::vector<PlotSeries> nuclei;
    std::vector<PlotSeries> activity;
    std::vector<PlotSeries> dose;
    for (std::size_t i = 0; i < chain.size(); i++) {
        const ChainMember& member = chain.members()[i];
        PlotSeries count{toText(member.name), colors[i], {}, {}};
        for (const Sample& sample : samples) {
            count.average.push_back(sample.expected[i]);
            count.run.push_back(sample.nuclei[i]);
        }
        const auto scaled = [&count](double factor) {
            PlotSeries series = count;
            for (double& value : series.average) value *= factor;
            for (double& value : series.run) value *= factor;
            return series;
        };
        if (member.decayConstant > 0.0) {
            activity.push_back(scaled(member.decayConstant));
        }
        if (dosePerDecay_[i].direct > 0.0) {
            dose.push_back(
                scaled(member.decayConstant * dosePerDecay_[i].direct));
        }
        nuclei.push_back(std::move(count));
    }
    if (chain.parents().size() > 1) {
        activity.insert(activity.begin(), sumOf(activity, tr("total")));
    }
    if (dose.size() > 1) dose.insert(dose.begin(), sumOf(dose, tr("total")));

    std::vector<PlotSeries> power = {{tr("alpha"), alphaColor(), {}, {}},
                                     {tr("beta"), betaColor(), {}, {}},
                                     {tr("gamma"), gammaColor(), {}, {}}};
    for (const Sample& sample : samples) {
        const RadiatedPower average = radiatedPower(chain, sample.expected);
        const RadiatedPower run = radiatedPower(chain, sample.nuclei);
        power[0].average.push_back(average.alpha);
        power[1].average.push_back(average.beta);
        power[2].average.push_back(average.gamma);
        power[0].run.push_back(run.alpha);
        power[1].run.push_back(run.beta);
        power[2].run.push_back(run.gamma);
    }

    activityPlot_->setData(times, logarithmic, std::move(activity));
    powerPlot_->setData(times, logarithmic, std::move(power));
    nucleiPlot_->setData(times, logarithmic, std::move(nuclei));
    dosePlot_->setData(times, logarithmic, std::move(dose));

    chainView_->setChain(&chain);
    select({});

    QStringList warnings;
    for (const Sample* sample : {&samples.front(), &samples.back()}) {
        for (const std::string& reason :
             missingPower(chain, sample->expected)) {
            const QString text =
                tr("The radiated power is too low: %1.").arg(toText(reason));
            if (!warnings.contains(text)) warnings << text;
        }
    }
    setWarning(warnings.join('\n'));

    QStringList sampleText = {form_->sampleName()};
    sampleText << tr("Time %1").arg(toText(formatTime(times.back())));
    if (geometry_.shield.empty()) {
        sampleText << tr("Dose at %1 m, no shield").arg(geometry_.distance);
    } else {
        sampleText << tr("Dose at %1 m behind %2 mm of %3")
                          .arg(geometry_.distance)
                          .arg(geometry_.thickness * 1000.0)
                          .arg(tr(geometry_.shield.c_str()));
    }
    chainView_->setSampleText(sampleText);

    results_->setEnabled(true);
    exportData_->setEnabled(true);
    exportPicture_->setEnabled(true);

    {
        const QSignalBlocker blocker(moment_);
        moment_->setRange(0, static_cast<int>(samples.size()) - 1);
        moment_->setValue(moment_->maximum());
    }
    updateExtensions();
    showMoment(moment_->maximum());
}

void MainWindow::showMoment(int index) {

    if (!result_ || index < 0 ||
        index >= static_cast<int>(result_->samples.size())) {
        return;
    }
    if (moment_->value() != index) {
        moment_->setValue(index);   // comes back here
        return;
    }

    const DecayChain& chain = result_->chain;
    const Sample& sample = result_->samples[static_cast<std::size_t>(index)];
    for (PlotView* plot : plots()) plot->setCursor(index);
    for (const auto& [id, extension] : extensions_) extension->setMoment(index);

    std::vector<double> activities;
    double total = 0.0;
    GammaDose dose;
    for (std::size_t i = 0; i < chain.size(); i++) {
        const double activity =
            chain.members()[i].decayConstant * sample.expected[i];
        activities.push_back(activity);
        total += activity;
        dose.direct += activity * dosePerDecay_[i].direct;
        dose.withScatter += activity * dosePerDecay_[i].withScatter;
    }
    chainView_->setActivities(activities);

    momentText_->setText(sample.time > 0.0 ? toText(formatTime(sample.time))
                                           : tr("start"));
    QStringList lines;
    lines << tr("At %1").arg(momentText_->text())
          << tr("Total activity: %1").arg(toText(formatActivity(total)))
          << tr("Radiated power: %1")
                 .arg(toText(formatPower(
                     radiatedPower(chain, sample.expected).total())));
    if (dose.withScatter > dose.direct * 1.05) {
        lines << tr("Gamma dose rate: %1, about %2 with scatter")
                     .arg(toText(formatDoseRate(dose.direct)),
                          toText(formatDoseRate(dose.withScatter)));
    } else {
        lines << tr("Gamma dose rate: %1")
                     .arg(toText(formatDoseRate(dose.direct)));
    }

    // The last collection up to this moment.
    const Collected* last = nullptr;
    for (const Collected& taken : result_->collected) {
        if (taken.time <= sample.time) last = &taken;
    }
    if (last != nullptr) {
        double activity = 0.0;
        for (std::size_t i = 0; i < chain.size(); i++) {
            activity += chain.members()[i].decayConstant * last->expected[i];
        }
        lines << tr("Collected at %1: %2")
                     .arg(toText(formatTime(last->time)),
                          toText(formatActivity(activity)));
    }
    chainView_->setMomentText(lines);
    fillTable(index);
}

void MainWindow::fillTable(int index) {

    const Sample& sample = result_->samples[static_cast<std::size_t>(index)];
    const DecayChain& chain = result_->chain;
    members_->setRowCount(static_cast<int>(chain.size()));

    for (std::size_t i = 0; i < chain.size(); i++) {
        const ChainMember& member = chain.members()[i];
        const double activity = member.decayConstant * sample.expected[i];
        const QString cells[] = {
            toText(member.name),
            toText(describeHalfLife(member.nuclide)),
            formatCount(sample.nuclei[i]),
            formatCount(sample.expected[i]),
            member.decayConstant > 0.0 ? toText(formatActivity(activity))
                                       : QStringLiteral("-"),
            dosePerDecay_[i].direct > 0.0
                ? toText(formatDoseRate(activity * dosePerDecay_[i].direct))
                : QStringLiteral("-"),
        };
        for (int column = 0; column < members_->columnCount(); column++) {
            const int row = static_cast<int>(i);
            QTableWidgetItem* item = members_->item(row, column);
            if (item == nullptr) {
                item = new QTableWidgetItem;
                if (column > 1) {
                    item->setTextAlignment(Qt::AlignRight | Qt::AlignVCenter);
                }
                members_->setItem(row, column, item);
            }
            item->setText(cells[column]);
        }
    }
}

// Clicking the selected nuclide again clears the selection.
void MainWindow::select(const QString& name) {

    selected_ = name == selected_ ? QString() : name;
    chainView_->setSelected(selected_);
    for (PlotView* plot : {activityPlot_, nucleiPlot_, dosePlot_}) {
        plot->setHighlighted(selected_);
    }

    members_->clearSelection();
    for (int row = 0; row < members_->rowCount(); row++) {
        const QTableWidgetItem* item = members_->item(row, 0);
        if (item != nullptr && !selected_.isEmpty() &&
            item->text() == selected_) {
            members_->selectRow(row);
        }
    }
}

void MainWindow::togglePlaying() {

    if (playing_->isActive()) {
        playing_->stop();
    } else if (result_) {
        if (moment_->value() == moment_->maximum()) moment_->setValue(0);
        playing_->start();
    }
    play_->setText(playing_->isActive() ? tr("Pause") : tr("Play"));
}

void MainWindow::setEdited(bool edited) {
    setWindowModified(edited);
}

void MainWindow::setFile(const QString& path) {
    file_ = path;
    const QString name =
        path.isEmpty() ? form_->sampleName() : QFileInfo(path).fileName();
    setWindowTitle(name + QStringLiteral("[*] - OpenDecay"));
    setEdited(false);
}

// Asks what to do with changes that are not saved.
bool MainWindow::mayDiscard() {

    if (!isWindowModified()) return true;
    const auto answer = QMessageBox::question(
        this, tr("OpenDecay"), tr("Save the changes to this sample?"),
        QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel);
    if (answer == QMessageBox::Save) return save();
    return answer == QMessageBox::Discard;
}

void MainWindow::closeEvent(QCloseEvent* event) {
    if (mayDiscard()) event->accept();
    else event->ignore();
}

void MainWindow::newSample() {
    if (!mayDiscard()) return;
    form_->setScenario({});
    setFile({});
    clearResult(tr("Add an isotope to start."));
}

void MainWindow::chooseFileToOpen() {
    if (!mayDiscard()) return;
    const QString path =
        QFileDialog::getOpenFileName(this, tr("Open"), {}, tr(FILE_TYPES));
    if (!path.isEmpty()) openFile(path);
}

bool MainWindow::openFile(const QString& path) {
    try {
        QFile file(path);
        if (!file.open(QIODevice::ReadOnly)) {
            throw std::runtime_error(file.errorString().toStdString());
        }
        std::istringstream text(file.readAll().toStdString());
        const Scenario scenario = readScenario(text);
        form_->setScenario(scenario);
        setFile(path);
        runSimulation();
        return true;
    } catch (const std::exception& error) {
        QMessageBox::warning(this, tr("Open"),
                             tr("Could not open %1:\n%2")
                                 .arg(path, toText(error.what())));
        return false;
    }
}

bool MainWindow::save() {
    return file_.isEmpty() ? saveAs() : saveFile(file_);
}

bool MainWindow::saveAs() {
    QString name = form_->sampleName();
    name.replace(QChar('/'), QChar('-'));
    QString path = QFileDialog::getSaveFileName(
        this, tr("Save"), file_.isEmpty() ? name + ".opendecay" : file_,
        tr(FILE_TYPES));
    if (path.isEmpty()) return false;
    if (QFileInfo(path).suffix().isEmpty()) path += ".opendecay";
    return saveFile(path);
}

bool MainWindow::saveFile(const QString& path) {
    try {
        std::ostringstream text;
        writeScenario(text, form_->scenario());
        QFile file(path);
        const QByteArray bytes = QByteArray::fromStdString(text.str());
        if (!file.open(QIODevice::WriteOnly) ||
            file.write(bytes) != bytes.size() || !file.flush()) {
            throw std::runtime_error(file.errorString().toStdString());
        }
        setFile(path);
        statusBar()->showMessage(tr("Saved %1").arg(path), 5000);
        return true;
    } catch (const std::exception& error) {
        QMessageBox::warning(this, tr("Save"),
                             tr("Could not save %1:\n%2")
                                 .arg(path, toText(error.what())));
        return false;
    }
}

void MainWindow::exportData() {

    if (!result_) return;
    const QString path =
        QFileDialog::getSaveFileName(this, tr("Export data"), "simulation.csv",
                                     tr("CSV files (*.csv)"));
    if (path.isEmpty()) return;

    try {
        exportCSV(QFile::encodeName(path).toStdString(), result_->chain,
                  result_->samples);
        statusBar()->showMessage(tr("Saved %1").arg(path), 5000);
    } catch (const std::exception& error) {
        QMessageBox::warning(this, tr("Export data"), toText(error.what()));
    }
}

void MainWindow::exportPicture() {

    if (!result_) return;
    const QString path =
        QFileDialog::getSaveFileName(this, tr("Save picture"), "simulation.png",
                                     tr("PNG images (*.png)"));
    if (path.isEmpty()) return;

    if (results_->grab().save(path, "PNG")) {
        statusBar()->showMessage(tr("Saved %1").arg(path), 5000);
    } else {
        QMessageBox::warning(this, tr("Save picture"),
                             tr("Could not write %1").arg(path));
    }
}

void MainWindow::showChart() {

    if (chart_ == nullptr) {
        auto* chart = new NuclideChart(data_.nuclides, this);
        connect(chart, &NuclideChart::chosen, this,
                [this](const QString& name) {
                    form_->addComponent({name.toStdString(), "1 MBq"});
                    runSimulation();
                });
        chart_ = chart;
    }
    chart_->show();
    chart_->raise();
    chart_->activateWindow();
}

void MainWindow::showDating() {
    DatingDialog dialog(data_.nuclides, this);
    dialog.exec();
}

void MainWindow::showAbout() {
    QMessageBox::about(
        this, tr("About"),
        tr("<h3>OpenDecay</h3>"
           "<p>An early version, still in progress. MIT license.</p>"
           "<p>Ground states: IAEA LiveChart of Nuclides (ENSDF).<br>"
           "Excited states, energies and gamma rays: ENDF/B-VIII.1, NNDC.<br>"
           "Shielding: NIST X-Ray Mass Attenuation Coefficients, ANS-6.4.3.</p>"
           "<p>For learning only. Do not use it for radiation safety.</p>"));
}
