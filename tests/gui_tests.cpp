// Runs the window without a screen. With a folder as argument it also saves
// pictures there.

#include <QApplication>
#include <QCheckBox>
#include <QElapsedTimer>
#include <QPalette>
#include <QSlider>
#include <QTabWidget>
#include <QTableWidget>

#include <clocale>
#include <iostream>
#include <string>

#include "main_window.h"
#include "text.h"

namespace {

int failures = 0;

void check(bool passed, const std::string& what) {
    if (!passed) failures++;
    std::cout << (passed ? "ok    " : "FAIL  ") << what << '\n';
}

}  // namespace

int main(int argc, char* argv[]) {

    QApplication application(argc, argv);
    std::setlocale(LC_NUMERIC, "C");
    const QString folder = argc > 1 ? argv[1] : "";

    MainWindow window(NuclideTable::fromFile(NUCLIDE_DATA_FILE));
    window.show();

    const auto picture = [&](const QString& name) {
        QApplication::processEvents();
        const QPixmap image = window.grab();
        if (!folder.isEmpty()) image.save(folder + "/" + name + ".png");
    };

    check(!window.hasResult(), "starts empty");
    picture("empty");

    auto* slider = window.findChild<QSlider*>();
    auto* tabs = window.findChild<QTabWidget*>();
    auto* table = window.findChild<QTableWidget*>();

    window.setSample("Rn-222", "1", "MBq", "5", "h");
    check(window.hasResult() && window.message().isEmpty(), "simulates radon");
    check(window.samples().size() == 301, "has every time step");
    check(slider->value() == slider->maximum(), "shows the last moment");
    picture("radon");

    window.showMoment(0);
    check(table->item(0, 4)->text() == "1 MBq", "table shows the start");
    window.select("Pb-214");
    window.showMoment(60);
    picture("selected");
    check(table->selectedItems().size() == 5, "selecting marks the table row");
    window.select("Pb-214");
    check(table->selectedItems().isEmpty(), "selecting again clears it");

    window.setSample("U-238", "1", "g", "4.5", "Gy", true);
    check(window.hasResult(), "simulates uranium");
    picture("uranium");
    for (QCheckBox* box : window.findChildren<QCheckBox*>()) {
        if (box->text() != "Logarithmic time") box->setChecked(true);
    }
    tabs->setCurrentIndex(2);
    picture("uranium-rare");
    tabs->setCurrentIndex(3);
    picture("table");
    for (QCheckBox* box : window.findChildren<QCheckBox*>()) {
        if (box->text() == "Rare branches" ||
            box->text() == "Logarithmic values") {
            box->setChecked(false);
        }
    }

    tabs->setCurrentIndex(1);
    window.setSample("Cf-252", "1", "mg");
    check(window.message().contains("fission"), "warns about fission energy");
    picture("californium");
    tabs->setCurrentIndex(0);
    window.setSample("Mo-99", "1,5", "GBq", "4", "d");
    check(window.hasResult(), "accepts a decimal comma");
    picture("molybdenum");
    window.setSample("Hf-178m2", "1", "ug");
    check(window.hasResult(), "simulates an excited state");
    picture("hafnium");

    window.setSample("Pb-206", "1", "g");
    check(!window.hasResult() && window.message().contains("stable"),
          "explains that lead is stable");
    window.setSample("Rn-222", "abc", "g");
    check(window.message().contains("not a number"), "explains a bad amount");
    window.setSample("Rn-222", "-1", "g");
    check(!window.message().isEmpty(), "explains a negative amount");
    window.setSample("Xx-1", "1", "g");
    check(!window.hasResult() && !window.message().isEmpty(),
          "explains an unknown nuclide");
    picture("error");

    // A small window in dark colors.
    QPalette dark;
    dark.setColor(QPalette::Window, QColor(0x2a, 0x2c, 0x30));
    dark.setColor(QPalette::Base, QColor(0x1d, 0x1f, 0x22));
    dark.setColor(QPalette::Button, QColor(0x38, 0x3b, 0x40));
    for (auto role : {QPalette::WindowText, QPalette::Text,
                      QPalette::ButtonText}) {
        dark.setColor(role, QColor(0xe6, 0xe6, 0xe6));
    }
    QApplication::setPalette(dark);
    window.resize(940, 600);
    window.setSample("Ra-226", "1", "mg", "100", "y");
    window.select("Pb-210");
    picture("dark");
    window.select("Pb-210");

    check(formatCount(2.52977e21) == QString::fromUtf8("2.53 × 10²¹"),
          "writes large numbers");
    check(formatCount(9.999e9) == QString::fromUtf8("1.00 × 10¹⁰"),
          "rounds up to the next power");

    check(toText("3.4 uW") == QString::fromUtf8("3.4 µW"), "writes micro as µ");

    // The largest chains must still feel instant.
    QElapsedTimer timer;
    timer.start();
    window.setSample("Au-173m", "1000", "nuclei", "1", "Gy", true);
    check(window.hasResult(), "simulates the longest chain");
    check(timer.elapsed() < 3000, "is fast enough");
    picture("longest");

    std::cout << '\n' << failures << " failed\n";
    return failures == 0 ? 0 : 1;
}
