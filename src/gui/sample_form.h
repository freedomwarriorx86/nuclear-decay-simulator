// The left side of the window: what is in the sample, how long to simulate it,
// and where the dose is measured.
#pragma once

#include <QWidget>

#include "nuclide.h"
#include "scenario.h"

class QCheckBox;
class QComboBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QSpinBox;
class QStackedWidget;
class QTreeWidget;
class QTreeWidgetItem;

class SampleForm : public QWidget {
    Q_OBJECT

public:
    // The table must outlive the form.
    explicit SampleForm(const NuclideTable& table, QWidget* parent = nullptr);

    // Throws std::invalid_argument if a field is not a number.
    Scenario scenario() const;
    void setScenario(const Scenario& scenario);

    void addComponent(const Component& component);
    QString sampleName() const;

signals:
    void edited();      // something changed
    void submitted();   // simulate now

private:
    struct Quantity {   // a number with a unit
        QLineEdit* number = nullptr;
        QComboBox* unit = nullptr;
    };

    Quantity createQuantity(const QStringList& units, const QString& unit);
    QWidget* createSampleBox();
    QWidget* createTimeBox();
    QWidget* createDoseBox();

    QTreeWidgetItem* addItem(bool produced, const QString& nuclide,
                             const QString& amount, const QString& time);
    void removeItem();
    void showItem();            // from the tree into the fields below it
    void storeItem();           // and back
    void showFacts();
    void showUsualTime();
    void changed();

    const NuclideTable& table_;
    bool loading_ = false;      // the program is filling in the fields

    QTreeWidget* tree_ = nullptr;
    QTreeWidgetItem* root_ = nullptr;
    QPushButton* remove_ = nullptr;

    QStackedWidget* editor_ = nullptr;
    QLineEdit* nuclide_ = nullptr;
    QLabel* facts_ = nullptr;
    Quantity amount_;
    QLineEdit* rate_ = nullptr;
    Quantity rateTime_;

    Quantity time_;
    QCheckBox* usualTime_ = nullptr;
    QCheckBox* logTime_ = nullptr;
    QSpinBox* seed_ = nullptr;
    QCheckBox* collect_ = nullptr;
    QLineEdit* collectElement_ = nullptr;
    Quantity collectInterval_;

    Quantity distance_;
    QComboBox* shield_ = nullptr;
    Quantity thickness_;
};
