// Runs the window without a screen. With a folder as argument it also saves
// pictures there.

#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QDir>
#include <QElapsedTimer>
#include <QFile>
#include <QLineEdit>
#include <QMenuBar>
#include <QPushButton>
#include <QSettings>
#include <QSlider>
#include <QTabWidget>
#include <QTableWidget>
#include <QTemporaryDir>
#include <QTreeWidget>

#include <algorithm>
#include <clocale>
#include <cmath>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>

#include "dating_dialog.h"
#include "main_window.h"
#include "nuclide_chart.h"
#include "sample_form.h"
#include "text.h"

#ifdef OPENDECAY_DETECTOR
#include "detector/detector_view.h"
#endif

namespace {

int failures = 0;
QString pictureFolder;

void check(bool passed, const std::string& what) {
    if (!passed) failures++;
    std::cout << (passed ? "ok    " : "FAIL  ") << what << '\n';
}

void picture(QWidget& widget, const QString& name) {
    QApplication::processEvents();
    const QPixmap image = widget.grab();
    if (!pictureFolder.isEmpty()) {
        image.save(pictureFolder + "/" + name + ".png");
    }
}

Scenario sample(const std::string& nuclide, const std::string& amount,
                const std::string& time = "", bool logarithmic = false) {
    Scenario scenario;
    scenario.name = nuclide;
    scenario.components = {{nuclide, amount}};
    scenario.time = time;
    scenario.logarithmic = logarithmic;
    return scenario;
}

QPushButton* button(QWidget& widget, const QString& text) {
    for (QPushButton* found : widget.findChildren<QPushButton*>()) {
        if (found->text() == text) return found;
    }
    return nullptr;
}

void testSimulations(MainWindow& window) {

    auto* slider = window.findChild<QSlider*>();
    auto* tabs = window.findChild<QTabWidget*>();
    auto* table = window.findChild<QTableWidget*>();

    check(window.result() == nullptr, "starts empty");
    picture(window, "empty");

    window.setScenario(sample("Rn-222", "1 MBq", "5 h"));
    check(window.result() != nullptr && window.message().isEmpty(),
          "simulates radon");
    check(window.result()->samples.size() == 301, "has every time step");
    check(slider->value() == slider->maximum(), "shows the last moment");
    picture(window, "radon");

    window.showMoment(0);
    check(table->item(0, 4)->text() == "1 MBq", "table shows the start");
    window.select("Pb-214");
    window.showMoment(60);
    picture(window, "selected");
    check(table->selectedItems().size() == 6, "selecting marks the table row");
    window.select("Pb-214");
    check(table->selectedItems().isEmpty(), "selecting again clears it");

    window.setScenario(sample("U-238", "1g", "4.5 Gy", true));
    check(window.result() != nullptr, "simulates uranium");
    picture(window, "uranium");
    for (QCheckBox* box : window.findChildren<QCheckBox*>()) {
        if (box->text() == "Rare branches" ||
            box->text() == "Logarithmic values") {
            box->setChecked(true);
        }
    }
    tabs->setCurrentIndex(2);
    picture(window, "uranium-rare");
    tabs->setCurrentIndex(4);
    picture(window, "table");
    for (QCheckBox* box : window.findChildren<QCheckBox*>()) {
        if (box->text() == "Rare branches" ||
            box->text() == "Logarithmic values") {
            box->setChecked(false);
        }
    }

    tabs->setCurrentIndex(1);
    window.setScenario(sample("Cf-252", "1 mg"));
    check(window.message().contains("fission"), "warns about fission energy");
    picture(window, "californium");
    tabs->setCurrentIndex(0);
    window.setScenario(sample("Mo-99", "1,5 GBq", "4 d"));
    check(window.result() != nullptr, "accepts a decimal comma");
    window.setScenario(sample("Hf-178m2", "1 ug"));
    check(window.result() != nullptr, "simulates an excited state");

    window.setScenario(sample("Pb-206", "1 g"));
    check(window.result() == nullptr && window.message().contains("decays"),
          "explains that lead is stable");
    window.setScenario(sample("Rn-222", "abc g"));
    check(window.message().contains("not a number"), "explains a bad amount");
    window.setScenario(sample("Rn-222", "-1 g"));
    check(!window.message().isEmpty(), "explains a negative amount");
    window.setScenario(sample("Xx-1", "1 g"));
    check(window.result() == nullptr && !window.message().isEmpty(),
          "explains an unknown nuclide");
    picture(window, "error");
}

void testForm(MainWindow& window) {

    auto* form = window.findChild<SampleForm*>();
    auto* tree = window.findChild<QTreeWidget*>();

    // What goes into the form has to come out again.
    Scenario full;
    full.name = "Everything";
    full.components = {{"U-238", "1 kg"}, {"Cs-137", "3.5 uCi"},
                       {"C-14", "1000 nuclei"}};
    full.production = {{"Mo-99", 2.5e9, "7 d"}};
    full.collectElement = "Tc";
    full.collectInterval = "12 h";
    full.time = "3 ky";
    full.logarithmic = true;
    full.seed = 77;
    full.distance = "20 cm";
    full.shield = "iron";
    full.thickness = "15 mm";
    form->setScenario(full);
    std::ostringstream before;
    std::ostringstream after;
    writeScenario(before, full);
    writeScenario(after, form->scenario());
    check(before.str() == after.str(), "the form keeps every setting");

    window.setScenario(sample("Rn-222", "1 MBq", "5 h"));
    check(!window.isWindowModified(), "a new sample has no changes");

    button(window, "Add isotope")->click();
    check(window.isWindowModified(), "adding an isotope is a change");
    check(form->findChild<QLineEdit*>() != nullptr, "there is a name field");
    for (QLineEdit* field : form->findChildren<QLineEdit*>()) {
        if (!field->placeholderText().isEmpty()) {
            field->setText("Cs-137");
            emit field->textEdited("Cs-137");
        }
    }
    button(window, "Simulate")->click();
    check(window.result() != nullptr &&
              window.result()->chain.parents().size() == 2,
          "simulates a mixture");
    check(tree->topLevelItem(0)->child(1)->text(0) == "Cs-137, 1 MBq",
          "the list shows what was typed");
    picture(window, "mixture");

    button(window, "Remove")->click();
    check(window.result() != nullptr &&
              window.result()->chain.parents().size() == 1,
          "removes an isotope");
    button(window, "Remove")->click();
    check(window.result() == nullptr && !window.message().isEmpty(),
          "explains an empty sample");
}

void testFiles(MainWindow& window) {

    const QTemporaryDir folder;
    const QString path = folder.filePath(QString::fromUtf8("örnek.opendecay"));

    window.setScenario(sample("Co-60", "2 GBq", "10 y"));
    const std::vector<double> nuclei = window.result()->samples.back().nuclei;
    check(window.saveFile(path), "saves a file");
    check(window.windowTitle().startsWith(QString::fromUtf8("örnek")),
          "shows the name of the file");
    window.setScenario(sample("H-3", "1 g"));
    check(window.openFile(path) &&
              window.result()->samples.back().nuclei == nuclei,
          "opens it again with the same result");

    int examples = 0;
    const QDir source(DATA_FOLDER "/../examples");
    for (const QString& name : source.entryList({"*.opendecay"})) {
        window.openFile(source.filePath(name));
        check(window.result() != nullptr && window.message().isEmpty(),
              "example: " + name.toStdString());
        picture(window, "example-" + name.section('.', 0, 0));
        examples++;
    }
    check(examples >= 10, "there are examples");
}

void testDose(MainWindow& window) {

    Scenario caesium = sample("Cs-137", "1 MBq", "1 h");
    window.setScenario(caesium);
    auto* table = window.findChild<QTableWidget*>();
    auto* tabs = window.findChild<QTabWidget*>();
    check(table->item(1, 0)->text() == "Ba-137m" &&
              table->item(1, 5)->text().endsWith("nGy/h"),
          "barium gives the gamma dose of a caesium source");
    caesium.shield = "lead";
    caesium.thickness = "5 cm";
    window.setScenario(caesium);
    tabs->setCurrentIndex(3);
    picture(window, "dose");
    tabs->setCurrentIndex(0);
}

#ifdef OPENDECAY_DETECTOR

void testDetectorModel(const ProgramData& data) {

    const auto lines = [&data](const char* name) {
        return data.gammas.lines(&data.nuclides.parse(name));
    };
    const Geometry geometry{0.1, "", 0.0};

    for (const Detector& detector : spectrumDetectors()) {
        const std::vector<GammaLine> single = {{661.7, 1.0}};
        const std::vector<double> counts =
            detectorResponse(detector, single, data.materials, geometry);
        const double total =
            std::accumulate(counts.begin(), counts.end(), 0.0);

        // The peak: everything within three widths.
        const double width = peakWidth(detector, 661.7);
        double peak = 0.0;
        double compton = 0.0;
        for (std::size_t i = 0; i < counts.size(); i++) {
            const double energy =
                (static_cast<double>(i) + 0.5) * detector.binWidth;
            if (std::abs(energy - 661.7) < 1.5 * width) peak += counts[i];
            else if (energy < 477.0 + width) compton += counts[i];
        }
        std::cout << "      " << detector.name << ": peak to total "
                  << peak / total << '\n';
        check(peak / total > 0.25 && peak / total < 0.45,
              "a reasonable part of the counts is in the peak");
        check((peak + compton) / total > 0.97,
              "the rest is below the Compton edge");

        // Never more counts than photons that enter the crystal.
        check(total < solidAngleShare(0.1, detector.radius),
              "no counts appear from nowhere");
    }

    check(std::abs(solidAngleShare(0.0, 1.0) - 0.5) < 1e-12 &&
              std::abs(solidAngleShare(100.0, 1.0) * 4e4 - 1.0) < 1e-3,
          "solid angle near and far");
    check(geigerCountsPerDecay(lines("H-3"), data.materials, geometry) == 0.0,
          "a Geiger counter does not see tritium");
    check(std::abs(withDeadTime(1e4) - 5000.0) < 1e-6 &&
              withDeadTime(1e12) < 1.0 / GEIGER_DEAD_TIME * 1.0001,
          "dead time limits the count rate");
}

void testDetector(MainWindow& window) {

    auto* tabs = window.findChild<QTabWidget*>();
    const int count = tabs->count();
    check(window.findChild<DetectorView*>() == nullptr,
          "the detector is off at first");

    Scenario caesium = sample("Cs-137", "1 MBq", "1 h");
    caesium.distance = "10 cm";
    window.setScenario(caesium);
    window.setExtensionEnabled("detector", true);
    auto* spectrum = window.findChild<SpectrumView*>();
    check(tabs->count() == count + 1 && spectrum != nullptr,
          "switching it on adds a tab");

    QElapsedTimer timer;
    timer.start();
    while (timer.elapsed() < 1500) {
        QApplication::processEvents(QEventLoop::WaitForMoreEvents, 50);
    }
    check(window.findChild<PulseView*>()->perSecond() > 0.0,
          "the counter counts");
    picture(window, "detector");
    bool found = false;
    for (const auto& peak : spectrum->peaks()) {
        if (peak.name == "Ba-137m" && std::abs(peak.energy - 661.7) < 0.1) {
            found = true;
        }
    }
    check(found, "the 662 keV peak of caesium is there");

    for (QComboBox* box : window.findChild<DetectorView*>()
                              ->findChildren<QComboBox*>()) {
        box->setCurrentIndex(box->count() - 1);
    }
    window.setScenario(sample("Ra-226", "5 kBq", "100 y"));
    timer.start();
    window.showMoment(299);
    picture(window, "detector-radium");
    found = false;
    for (const auto& peak : spectrum->peaks()) {
        if (peak.name == "Bi-214" && std::abs(peak.energy - 609.3) < 0.2) {
            found = true;
        }
    }
    check(found, "old radium shows the 609 keV peak of bismuth");

    window.setScenario(sample("H-3", "1 GBq", "1 y"));
    picture(window, "detector-tritium");
    check(spectrum->counts().empty() ||
              *std::max_element(spectrum->counts().begin(),
                                spectrum->counts().end()) == 0.0,
          "tritium has no gamma spectrum");
    window.setScenario({});
    window.setExtensionEnabled("detector", false);
    check(tabs->count() == count &&
              window.findChild<DetectorView*>() == nullptr,
          "switching it off removes it");
}

#endif

void testTools(const ProgramData& data) {

    DatingDialog dating(data.nuclides);
    dating.setMeasurement(0, "50", "0");
    check(dating.answer().contains("5.7 ky"),
          "half of the carbon is one half-life");
    picture(dating, "dating");
    dating.setMeasurement(1, "1", "0,01");
    check(dating.answer().contains("4.46") || dating.answer().contains("4.47"),
          "as much lead as uranium is 4.5 billion years");
    dating.setMeasurement(0, "0.1", "0.2");
    check(dating.answer().contains("no upper limit"), "an age without a limit");
    dating.setMeasurement(0, "x", "0");
    check(!dating.answer().contains("Age"), "explains a bad measurement");

    NuclideChart chart(data.nuclides);
    chart.resize(1000, 700);
    chart.show();
    picture(chart, "chart");
    ChartView* view = chart.view();
    const Nuclide* lead = &data.nuclides.parse("Pb-208");
    view->setSelected(lead);
    for (int i = 0; i < 400 && view->nuclideAt({500, 300}) != lead; i++) {
        // Find it on the map, and zoom in there.
        for (int x = 0; x < view->width(); x += 2) {
            for (int y = 0; y < view->height(); y += 2) {
                if (view->nuclideAt(QPointF(x, y)) == lead) {
                    view->zoom(12.0, QPointF(x, y));
                    x = view->width();
                    i = 400;
                    break;
                }
            }
        }
    }
    picture(chart, "chart-zoomed");
    bool visible = false;
    for (int x = 0; x < view->width() && !visible; x += 10) {
        for (int y = 0; y < view->height(); y += 10) {
            if (view->nuclideAt(QPointF(x, y)) == lead) visible = true;
        }
    }
    check(visible, "zooming keeps the same place under the mouse");
}

}  // namespace

int main(int argc, char* argv[]) {

    QApplication application(argc, argv);
    usePlainLook();
    std::setlocale(LC_NUMERIC, "C");
    if (argc > 1) pictureFolder = argv[1];

    // Keep away from the settings of the real program.
    const QTemporaryDir settings;
    QSettings::setDefaultFormat(QSettings::IniFormat);
    QSettings::setPath(QSettings::IniFormat, QSettings::UserScope,
                       settings.path());
    QApplication::setOrganizationName("OpenDecayTests");
    QApplication::setApplicationName("OpenDecayTests");

    const ProgramData data{
        NuclideTable::fromFile(DATA_FOLDER "/nuclides.csv"),
        GammaTable::fromFile(DATA_FOLDER "/gammas.csv"),
        MaterialTable::fromFiles(DATA_FOLDER "/attenuation.csv",
                                 DATA_FOLDER "/buildup.csv")};
    MainWindow window(data);
    window.show();

    testSimulations(window);
    testForm(window);
    testFiles(window);
    testDose(window);
#ifdef OPENDECAY_DETECTOR
    testDetectorModel(data);
    testDetector(window);
#endif
    testTools(data);

    // A small window.
    window.resize(1060, 600);
    window.setScenario(sample("Ra-226", "1 mg", "100 y"));
    window.select("Pb-210");
    picture(window, "small");
    window.select("Pb-210");

    check(formatCount(2.52977e21) == QString::fromUtf8("2.53 × 10²¹"),
          "writes large numbers");
    check(formatCount(9.999e9) == QString::fromUtf8("1.00 × 10¹⁰"),
          "rounds up to the next power");
    check(toText("3.4 uW") == QString::fromUtf8("3.4 µW"), "writes micro as µ");

    // The slowest case there is.
    QElapsedTimer timer;
    timer.start();
    window.setScenario(sample("Au-173m", "1000 nuclei", "1 Gy", true));
    check(window.result() != nullptr, "simulates the longest chain");
    std::cout << "      took " << timer.elapsed() << " ms\n";

    std::cout << '\n' << failures << " failed\n";
    return failures == 0 ? 0 : 1;
}
