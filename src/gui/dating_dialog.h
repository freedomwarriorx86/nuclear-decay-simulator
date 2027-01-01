// Works out an age from a measurement, for the usual dating methods.
#pragma once

#include <QDialog>

#include "nuclide.h"

class QComboBox;
class QLabel;
class QLineEdit;

class DatingDialog : public QDialog {
    Q_OBJECT

public:
    explicit DatingDialog(const NuclideTable& table, QWidget* parent = nullptr);

    void setMeasurement(int method, const QString& value,
                        const QString& uncertainty);
    QString answer() const;

private:
    void update();

    const NuclideTable& table_;
    QComboBox* method_ = nullptr;
    QLabel* valueName_ = nullptr;
    QLineEdit* value_ = nullptr;
    QLineEdit* uncertainty_ = nullptr;
    QLabel* answer_ = nullptr;
    QLabel* note_ = nullptr;
};
