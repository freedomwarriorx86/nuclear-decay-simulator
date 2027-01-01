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

int main(int argc, char* argv[]) {

    QApplication application(argc, argv);
    QApplication::setApplicationName("Nuclear Decay Simulator");

    usePlainLook();

    // Qt switches to the language of the system. In Turkish, among others,
    // that makes the core expect "0,5" instead of "0.5" in the nuclide data.
    std::setlocale(LC_NUMERIC, "C");

    try {
        QFile file(":/data/nuclides.csv");
        if (!file.open(QIODevice::ReadOnly)) {
            throw std::runtime_error("the nuclide data is missing");
        }
        std::istringstream data(file.readAll().toStdString());

        MainWindow window(NuclideTable::fromStream(data));
        window.setSample("Rn-222", "1", "MBq", "5", "h");
        window.show();
        return QApplication::exec();
    } catch (const std::exception& error) {
        QMessageBox::critical(nullptr, "Nuclear Decay Simulator",
                              QString::fromStdString(error.what()));
        return 1;
    }
}
