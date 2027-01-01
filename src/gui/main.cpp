// The graphical program. All the physics is in src/core.

#include <QApplication>
#include <QFile>
#include <QMessageBox>

#include <clocale>
#include <exception>
#include <sstream>
#include <stdexcept>

#include "main_window.h"
#include "text.h"

namespace {

std::istringstream openData(const QString& name) {
    QFile file(":/data/" + name);
    if (!file.open(QIODevice::ReadOnly)) {
        throw std::runtime_error(name.toStdString() + " is missing");
    }
    return std::istringstream(file.readAll().toStdString());
}

}  // namespace

int main(int argc, char* argv[]) {

    QApplication application(argc, argv);
    QApplication::setApplicationName("OpenDecay");
    QApplication::setOrganizationName("OpenDecay");

    usePlainLook();

    // Qt switches to the language of the system. In Turkish, among others,
    // that makes the core expect "0,5" instead of "0.5" in the nuclide data.
    std::setlocale(LC_NUMERIC, "C");

    try {
        std::istringstream nuclides = openData("nuclides.csv");
        std::istringstream gammas = openData("gammas.csv");
        std::istringstream attenuation = openData("attenuation.csv");
        std::istringstream buildup = openData("buildup.csv");

        MainWindow window({NuclideTable::fromStream(nuclides),
                           GammaTable::fromStream(gammas),
                           MaterialTable::fromStreams(attenuation, buildup)});
        window.show();

        // Opened with a file, or start with something to look at.
        const QStringList arguments = QApplication::arguments();
        if (arguments.size() < 2 || !window.openFile(arguments[1])) {
            Scenario radon;
            radon.name = "Radon gas and its daughters";
            radon.components = {{"Rn-222", "1 MBq"}};
            radon.time = "5 h";
            window.setScenario(radon);
        }
        return QApplication::exec();
    } catch (const std::exception& error) {
        QMessageBox::critical(nullptr, "OpenDecay",
                              QString::fromStdString(error.what()));
        return 1;
    }
}
