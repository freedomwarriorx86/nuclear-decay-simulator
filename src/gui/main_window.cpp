#include "main_window.h"

#include <QAction>
#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QCompleter>
#include <QFileDialog>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMenuBar>
#include <QMessageBox>
#include <QPushButton>
#include <QRandomGenerator>
#include <QScrollArea>
#include <QSignalBlocker>
#include <QSlider>
#include <QSpinBox>
#include <QSplitter>
#include <QStatusBar>
#include <QTabWidget>
#include <QTableWidget>
#include <QTimer>
#include <QVBoxLayout>

#include <algorithm>
#include <cstdint>
#include <exception>
#include <random>
#include <stdexcept>
#include <utility>

#include "chain_view.h"
#include "export.h"
#include "plot_view.h"
#include "radiation.h"
#include "text.h"
#include "units.h"

namespace {

constexpr int STEPS = 300;
constexpr int FRAME_MS = 30;

struct Example {
    const char* title;
    const char* nuclide;
    const char* amount;
    const char* amountUnit;
    const char* time;
    const char* timeUnit;
    bool logarithmic;
};

const Example EXAMPLES[] = {
    {"Radon gas and its daughters", "Rn-222", "1", "MBq", "5", "h", false},
    {"Hospital technetium generator", "Mo-99", "1", "GBq", "4", "d", false},
    {"Space probe power source", "Pu-238", "1", "kg", "50", "y", false},
    {"Caesium gamma source", "Cs-137", "1", "MBq", "30", "min", false},
    {"Radiocarbon dating", "C-14", "1000000", "nuclei", "50", "ky", false},
    {"Uranium over the age of the Earth", "U-238", "1", "g", "4.5", "Gy", true},
};

const char* const AMOUNT_UNITS[] = {
    "nuclei", "ug", "mg", "g", "kg", "Bq", "kBq", "MBq", "GBq", "TBq",
    "uCi", "mCi", "Ci"};
const char* const TIME_UNITS[] = {
    "ns", "us", "ms", "s", "min", "h", "d", "y", "ky", "My", "Gy"};

// "ug" is easy to type, "µg" is how it should look.
void addUnit(QComboBox* box, const QString& unit) {
    QString shown = unit;
    if (shown.startsWith('u')) shown.replace(0, 1, QStringLiteral("µ"));
    box->addItem(shown, unit);
}

void chooseUnit(QComboBox* box, const QString& unit) {
    const int index = box->findData(unit);
    if (index >= 0) box->setCurrentIndex(index);
}

// A number and its unit in the form that the core reads. Accepts a decimal
// comma, which is what many keyboards have.
std::string quantity(const QLineEdit* number, const QComboBox* unit) {
    QString text = number->text().trimmed();
    text.replace(',', '.');
    bool valid = false;
    text.toDouble(&valid);
    if (!valid) {
        throw std::invalid_argument("\"" + number->text().toStdString() +
                                    "\" is not a number");
    }
    const QString name = unit->currentData().toString();
    return (name == "nuclei" ? text : text + name).toStdString();
}

}  // namespace

MainWindow::MainWindow(NuclideTable table, QWidget* parent)
    : QMainWindow(parent), table_(std::move(table)) {

    setWindowTitle(tr("Nuclear Decay Simulator"));

    auto* split = new QSplitter(Qt::Horizontal);
    split->addWidget(createForm());
    split->addWidget(createResults());
    split->setStretchFactor(0, 0);
    split->setStretchFactor(1, 1);
    split->setChildrenCollapsible(false);
    setCentralWidget(split);
    createMenus();
    statusBar()->addWidget(new QLabel(
        tr("Click a nuclide to select it     Rest the mouse on it for details"
           "     Drag in a graph to move through time")));
    resize(1240, 860);
    setMinimumSize(940, 560);

    playing_ = new QTimer(this);
    playing_->setInterval(FRAME_MS);
    connect(playing_, &QTimer::timeout, this, [this] {
        if (moment_->value() >= moment_->maximum()) togglePlaying();
        else moment_->setValue(moment_->value() + 1);
    });

    clearResult({});
}

QWidget* MainWindow::createForm() {

    nuclide_ = new QLineEdit;
    nuclide_->setPlaceholderText(tr("for example Rn-222"));
    QStringList names;
    for (const auto& [key, nuclide] : table_.nuclides()) {
        names << toText(nuclide.name());
    }
    auto* completer = new QCompleter(names, this);
    completer->setCaseSensitivity(Qt::CaseInsensitive);
    completer->setMaxVisibleItems(12);
    nuclide_->setCompleter(completer);

    facts_ = new QLabel;
    // Room for three lines, so that the form does not jump.
    facts_->setMinimumHeight(3 * fontMetrics().lineSpacing() + 2);
    facts_->setAlignment(Qt::AlignTop);

    amount_ = new QLineEdit(QStringLiteral("1"));
    amountUnit_ = new QComboBox;
    for (const char* unit : AMOUNT_UNITS) addUnit(amountUnit_, unit);
    chooseUnit(amountUnit_, "MBq");

    time_ = new QLineEdit;
    timeUnit_ = new QComboBox;
    for (const char* unit : TIME_UNITS) addUnit(timeUnit_, unit);

    auto* fiveHalfLives = new QPushButton(tr("Use five half-lives"));
    logTime_ = new QCheckBox(tr("Logarithmic time"));
    logTime_->setToolTip(tr("Shows early and late changes in one graph. "
                            "Useful when half-lives are very different."));

    seed_ = new QSpinBox;
    seed_->setRange(0, 2147483647);
    seed_->setValue(QRandomGenerator::global()->bounded(1000000));
    seed_->setToolTip(tr("The same seed always gives the same random run."));
    auto* newRun = new QPushButton(tr("New"));
    newRun->setToolTip(tr("Repeat with different random numbers"));

    auto* run = new QPushButton(tr("Simulate"));
    run->setDefault(true);
    run->setShortcut(QKeySequence(Qt::CTRL | Qt::Key_Return));

    const auto pair = [](QWidget* first, QWidget* second) {
        auto* row = new QHBoxLayout;
        row->addWidget(first, 1);
        row->addWidget(second);
        return row;
    };

    auto* sample = new QGroupBox(tr("Sample"));
    auto* sampleForm = new QFormLayout(sample);
    sampleForm->addRow(tr("Nuclide"), nuclide_);
    sampleForm->addRow(facts_);
    sampleForm->addRow(tr("Amount"), pair(amount_, amountUnit_));

    auto* simulation = new QGroupBox(tr("Simulation"));
    auto* simulationForm = new QFormLayout(simulation);
    simulationForm->addRow(tr("Time"), pair(time_, timeUnit_));
    simulationForm->addRow(fiveHalfLives);
    simulationForm->addRow(logTime_);
    simulationForm->addRow(tr("Seed"), pair(seed_, newRun));

    auto* form = new QWidget;
    auto* column = new QVBoxLayout(form);
    column->addWidget(sample);
    column->addWidget(simulation);
    column->addWidget(run);
    column->addStretch();

    connect(nuclide_, &QLineEdit::textEdited, this,
            &MainWindow::nuclideEdited);
    connect(completer, qOverload<const QString&>(&QCompleter::activated), this,
            [this](const QString& name) {
                nuclide_->setText(name);
                nuclideEdited();
                simulateSample();
            });
    for (QLineEdit* edit : {nuclide_, amount_, time_}) {
        connect(edit, &QLineEdit::returnPressed, this,
                &MainWindow::simulateSample);
    }
    connect(fiveHalfLives, &QPushButton::clicked, this, [this] {
        useFiveHalfLives();
        simulateSample();
    });
    connect(logTime_, &QCheckBox::clicked, this, &MainWindow::simulateSample);
    connect(newRun, &QPushButton::clicked, this, [this] {
        seed_->setValue(QRandomGenerator::global()->bounded(1000000));
        simulateSample();
    });
    connect(run, &QPushButton::clicked, this, &MainWindow::simulateSample);

    // Small screens can scroll the form.
    auto* scroll = new QScrollArea;
    scroll->setWidget(form);
    scroll->setWidgetResizable(true);
    scroll->setFrameShape(QFrame::NoFrame);
    scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    scroll->setMinimumWidth(form->minimumSizeHint().width() + 24);
    return scroll;
}

QWidget* MainWindow::createResults() {

    chainView_ = new ChainView;

    activityPlot_ = new PlotView(tr("Activity"), [](double value) {
        return toText(formatActivity(value));
    });
    powerPlot_ = new PlotView(tr("Power"), [](double value) {
        return toText(formatPower(value));
    });
    nucleiPlot_ = new PlotView(tr("Nuclei"), formatCount);

    members_ = new QTableWidget;
    members_->setColumnCount(5);
    members_->setHorizontalHeaderLabels({tr("Nuclide"), tr("Half-life"),
                                         tr("Nuclei (random run)"),
                                         tr("Nuclei (average)"),
                                         tr("Activity")});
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
    for (PlotView* plot : {activityPlot_, powerPlot_, nucleiPlot_}) {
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
    exportData_ = file->addAction(tr("&Export data..."), this,
                                  &MainWindow::exportData);
    exportData_->setShortcut(QKeySequence::Save);
    exportPicture_ = file->addAction(tr("Save &picture..."), this,
                                     &MainWindow::exportPicture);
    file->addSeparator();
    QAction* quit = file->addAction(tr("&Quit"), this, &QWidget::close);
    quit->setShortcut(QKeySequence::Quit);

    QMenu* examples = menuBar()->addMenu(tr("E&xamples"));
    for (const Example& example : EXAMPLES) {
        examples->addAction(tr(example.title), this, [this, &example] {
            setSample(example.nuclide, example.amount, example.amountUnit,
                      example.time, example.timeUnit, example.logarithmic);
        });
    }

    QMenu* help = menuBar()->addMenu(tr("&Help"));
    help->addAction(tr("&About"), this, &MainWindow::showAbout);
}

void MainWindow::setSample(const QString& nuclide, const QString& amount,
                           const QString& amountUnit, const QString& time,
                           const QString& timeUnit, bool logarithmic) {
    nuclide_->setText(nuclide);
    nuclideEdited();
    amount_->setText(amount);
    chooseUnit(amountUnit_, amountUnit);
    if (!time.isEmpty()) {
        time_->setText(time);
        chooseUnit(timeUnit_, timeUnit);
    }
    logTime_->setChecked(logarithmic);
    simulateSample();
}

QString MainWindow::message() const {
    return warning_;
}

void MainWindow::setWarning(const QString& text) {
    warning_ = text;
    chainView_->setWarning(text);
}

// Runs on every key press, so an unfinished name is not an error yet.
void MainWindow::nuclideEdited() {

    const Nuclide* before = parent_;
    try {
        parent_ = &table_.parse(nuclide_->text().trimmed().toStdString());
    } catch (const std::invalid_argument&) {
        parent_ = nullptr;
    }

    if (parent_ == nullptr) {
        facts_->clear();
        return;
    }

    QString text = tr("Half-life: %1").arg(toText(describeHalfLife(parent_)));
    if (parent_->atomicMass > 0.0) {
        text += tr("\nAtomic mass: %1 u").arg(parent_->atomicMass, 0, 'f', 4);
    }
    if (parent_->decaysMeasurably()) {
        text += tr("\nOne gram: %1")
                    .arg(toText(formatActivity(parseAmount("1g", *parent_) *
                                               parent_->decayConstant())));
    }
    facts_->setText(text);
    if (parent_ != before) useFiveHalfLives();
}

void MainWindow::useFiveHalfLives() {
    if (parent_ == nullptr || !parent_->decaysMeasurably()) return;
    const double seconds = 5.0 * parent_->halfLife;
    const TimeUnit unit = suitableTimeUnit(seconds);
    time_->setText(QString::number(seconds / unit.seconds, 'g', 4));
    chooseUnit(timeUnit_, toText(unit.name));
}

void MainWindow::simulateSample() {

    try {
        const Nuclide& parent =
            table_.parse(nuclide_->text().trimmed().toStdString());
        if (!parent.decaysMeasurably()) {
            throw std::invalid_argument(
                parent.name() + (parent.stable
                                     ? " is stable: it does not decay"
                                     : " has no measured half-life"));
        }

        const double nuclei =
            parseAmount(quantity(amount_, amountUnit_), parent);
        if (nuclei < 1.0) {
            throw std::invalid_argument("That is less than one nucleus");
        }
        const double duration = parseTime(quantity(time_, timeUnit_));
        const bool logarithmic = logTime_->isChecked();

        auto chain = std::make_unique<DecayChain>(table_, parent);
        std::mt19937_64 rng(static_cast<std::uint64_t>(seed_->value()));
        std::vector<Sample> samples = simulate(
            *chain, nuclei, timeSteps(duration, STEPS, logarithmic), rng);

        // The view points into the old chain, so let go of that first.
        chainView_->setChain(nullptr);
        chain_ = std::move(chain);
        samples_ = std::move(samples);
        showResult(logarithmic);
    } catch (const std::exception& error) {
        clearResult(toText(error.what()));
    }
}

void MainWindow::clearResult(const QString& message) {

    if (playing_->isActive()) togglePlaying();
    chainView_->setChain(nullptr);
    chain_.reset();
    samples_.clear();
    for (PlotView* plot : {activityPlot_, powerPlot_, nucleiPlot_}) {
        plot->setData({}, false, {});
    }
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

    std::vector<double> times;
    for (const Sample& sample : samples_) times.push_back(sample.time);

    std::vector<PlotSeries> activity;
    std::vector<PlotSeries> nuclei;
    for (std::size_t i = 0; i < chain_->size(); i++) {
        const ChainMember& member = chain_->members()[i];
        PlotSeries count{toText(member.name), {}, {}, {}};
        for (const Sample& sample : samples_) {
            count.average.push_back(sample.expected[i]);
            count.run.push_back(sample.nuclei[i]);
        }
        PlotSeries rate = count;
        for (double& value : rate.average) value *= member.decayConstant;
        for (double& value : rate.run) value *= member.decayConstant;
        nuclei.push_back(std::move(count));
        if (member.decayConstant > 0.0) activity.push_back(std::move(rate));
    }

    // The common members get the first colors, so that the lines that matter
    // differ. A nuclide has the same color in both graphs.
    const std::vector<double> reach = chain_->reachProbability();
    int color = 0;
    for (std::size_t i = 0; i < nuclei.size(); i++) {
        if (reach[i] >= 0.01) nuclei[i].color = seriesColor(color++);
    }
    for (std::size_t i = 0; i < nuclei.size(); i++) {
        if (chain_->members()[i].nuclide == nullptr) {
            nuclei[i].color = QColor(0xa0, 0xa0, 0xa0);
        }
    }
    for (PlotSeries& series : nuclei) {
        if (!series.color.isValid()) series.color = seriesColor(color++);
    }
    for (PlotSeries& series : activity) {
        for (const PlotSeries& other : nuclei) {
            if (other.name == series.name) series.color = other.color;
        }
    }

    std::vector<PlotSeries> power = {{tr("alpha"), alphaColor(), {}, {}},
                                     {tr("beta"), betaColor(), {}, {}},
                                     {tr("gamma"), gammaColor(), {}, {}}};
    for (const Sample& sample : samples_) {
        const RadiatedPower average = radiatedPower(*chain_, sample.expected);
        const RadiatedPower run = radiatedPower(*chain_, sample.nuclei);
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

    chainView_->setChain(chain_.get());
    select({});

    QStringList notes;
    std::vector<std::string> reasons =
        missingPower(*chain_, samples_.front().expected);
    for (const std::string& reason :
         missingPower(*chain_, samples_.back().expected)) {
        if (std::find(reasons.begin(), reasons.end(), reason) ==
            reasons.end()) {
            reasons.push_back(reason);
        }
    }
    for (const std::string& reason : reasons) {
        notes << tr("The radiated power is too low: %1.").arg(toText(reason));
    }
    setWarning(notes.join('\n'));

    const Nuclide& parent = *chain_->members()[0].nuclide;
    chainView_->setSampleText(
        {toText(parent.name()),
         tr("Half-life %1").arg(toText(describeHalfLife(&parent))),
         tr("Amount %1 %2").arg(amount_->text().trimmed(),
                               amountUnit_->currentText()),
         tr("Time %1").arg(toText(formatTime(samples_.back().time)))});

    results_->setEnabled(true);
    exportData_->setEnabled(true);
    exportPicture_->setEnabled(true);

    const QSignalBlocker blocker(moment_);
    moment_->setRange(0, static_cast<int>(samples_.size()) - 1);
    moment_->setValue(moment_->maximum());
    showMoment(moment_->maximum());
}

void MainWindow::showMoment(int index) {

    if (index < 0 || index >= static_cast<int>(samples_.size())) return;
    if (moment_->value() != index) {
        moment_->setValue(index);   // comes back here
        return;
    }

    const Sample& sample = samples_[static_cast<std::size_t>(index)];
    for (PlotView* plot : {activityPlot_, powerPlot_, nucleiPlot_}) {
        plot->setCursor(index);
    }

    std::vector<double> activities;
    double total = 0.0;
    for (std::size_t i = 0; i < chain_->size(); i++) {
        activities.push_back(chain_->members()[i].decayConstant *
                             sample.expected[i]);
        total += activities.back();
    }
    chainView_->setActivities(activities);

    momentText_->setText(sample.time > 0.0 ? toText(formatTime(sample.time))
                                           : tr("start"));
    chainView_->setMomentText(
        {tr("At %1").arg(momentText_->text()),
         tr("Total activity: %1").arg(toText(formatActivity(total))),
         tr("Radiated power: %1")
             .arg(toText(formatPower(
                 radiatedPower(*chain_, sample.expected).total()))),
         tr("%1 left: %2%")
             .arg(toText(chain_->members()[0].name),
                  QString::number(100.0 * sample.expected[0] /
                                      samples_.front().expected[0],
                                  'g', 4))});
    fillTable();
}

void MainWindow::fillTable() {

    const Sample& sample =
        samples_[static_cast<std::size_t>(moment_->value())];
    members_->setRowCount(static_cast<int>(chain_->size()));

    for (std::size_t i = 0; i < chain_->size(); i++) {
        const ChainMember& member = chain_->members()[i];
        const QString cells[] = {
            toText(member.name),
            toText(describeHalfLife(member.nuclide)),
            formatCount(sample.nuclei[i]),
            formatCount(sample.expected[i]),
            member.decayConstant > 0.0
                ? toText(formatActivity(member.decayConstant *
                                        sample.expected[i]))
                : QStringLiteral("-"),
        };
        for (int column = 0; column < 5; column++) {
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
    activityPlot_->setHighlighted(selected_);
    nucleiPlot_->setHighlighted(selected_);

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
    } else if (hasResult()) {
        if (moment_->value() == moment_->maximum()) moment_->setValue(0);
        playing_->start();
    }
    play_->setText(playing_->isActive() ? tr("Pause") : tr("Play"));
}

void MainWindow::exportData() {

    if (!hasResult()) return;
    const QString path = QFileDialog::getSaveFileName(
        this, tr("Export data"),
        toText(chain_->members()[0].name) + ".csv", tr("CSV files (*.csv)"));
    if (path.isEmpty()) return;

    try {
        exportCSV(path.toStdString(), *chain_, samples_);
        statusBar()->showMessage(tr("Saved %1").arg(path), 5000);
    } catch (const std::exception& error) {
        QMessageBox::warning(this, tr("Export data"), toText(error.what()));
    }
}

void MainWindow::exportPicture() {

    if (!hasResult()) return;
    const QString path = QFileDialog::getSaveFileName(
        this, tr("Save picture"),
        toText(chain_->members()[0].name) + ".png", tr("PNG images (*.png)"));
    if (path.isEmpty()) return;

    if (results_->grab().save(path, "PNG")) {
        statusBar()->showMessage(tr("Saved %1").arg(path), 5000);
    } else {
        QMessageBox::warning(this, tr("Save picture"),
                             tr("Could not write %1").arg(path));
    }
}

void MainWindow::showAbout() {
    QMessageBox::about(
        this, tr("About"),
        tr("<h3>Nuclear Decay Simulator</h3>"
           "<p>An early version, still in progress. MIT license.</p>"
           "<p>Ground states: IAEA LiveChart of Nuclides (ENSDF).<br>"
           "Excited states and energies: ENDF/B-VIII.1, NNDC.</p>"
           "<p>For learning only. Do not use it for radiation safety.</p>"));
}
