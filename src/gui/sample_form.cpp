#include "sample_form.h"

#include <QCheckBox>
#include <QComboBox>
#include <QCompleter>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QLocale>
#include <QPushButton>
#include <QRandomGenerator>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QStackedWidget>
#include <QTreeWidget>
#include <QVBoxLayout>

#include <algorithm>
#include <stdexcept>

#include "text.h"
#include "units.h"

namespace {

// What an item of the tree stands for.
enum Role { Produced = Qt::UserRole, NuclideName, Amount, Time };

const QStringList AMOUNT_UNITS = {
    "nuclei", "ug", "mg", "g", "kg", "Bq", "kBq", "MBq", "GBq", "TBq",
    "PBq", "uCi", "mCi", "Ci"};
const QStringList TIME_UNITS = {
    "ns", "us", "ms", "s", "min", "h", "d", "y", "ky", "My", "Gy"};
const QStringList LENGTH_UNITS = {"mm", "cm", "m"};

// A decimal comma is what many keyboards have.
QString checkedNumber(const QString& text) {
    QString number = text.trimmed();
    number.replace(',', '.');
    bool valid = false;
    number.toDouble(&valid);
    if (!valid) {
        throw std::invalid_argument("\"" + text.toStdString() +
                                    "\" is not a number");
    }
    return number;
}

// "1e10" instead of "10000000000" or "1e+10".
QString shortRate(double rate) {
    QString text = rate < 1e6
        ? QString::number(rate, 'g', 12)
        : QString::number(rate, 'e', QLocale::FloatingPointShortest);
    text.replace("e+0", "e");
    text.replace("e+", "e");
    return text;
}

QHBoxLayout* inRow(std::initializer_list<QWidget*> widgets) {
    auto* row = new QHBoxLayout;
    row->setContentsMargins(0, 0, 0, 0);
    for (QWidget* widget : widgets) row->addWidget(widget);
    return row;
}

}  // namespace

SampleForm::SampleForm(const NuclideTable& table, QWidget* parent)
    : QWidget(parent), table_(table) {

    auto* run = new QPushButton(tr("Simulate"));
    run->setShortcut(QKeySequence(Qt::CTRL | Qt::Key_Return));
    connect(run, &QPushButton::clicked, this, &SampleForm::submitted);

    auto* column = new QVBoxLayout(this);
    column->addWidget(createSampleBox(), 1);
    column->addWidget(createTimeBox());
    column->addWidget(createDoseBox());
    column->addWidget(run);

    setScenario({});
}

SampleForm::Quantity SampleForm::createQuantity(const QStringList& units,
                                                const QString& unit) {
    Quantity quantity{new QLineEdit(QStringLiteral("1")), new QComboBox};
    for (const QString& name : units) {
        // "ug" is easy to type, "µg" is how it should look.
        QString shown = name;
        if (shown.startsWith('u')) shown[0] = QChar(0xB5);
        quantity.unit->addItem(shown, name);
    }
    quantity.unit->setCurrentIndex(static_cast<int>(units.indexOf(unit)));
    connect(quantity.number, &QLineEdit::textEdited, this,
            &SampleForm::changed);
    connect(quantity.number, &QLineEdit::returnPressed, this,
            &SampleForm::submitted);
    connect(quantity.unit, &QComboBox::activated, this, &SampleForm::changed);
    return quantity;
}

namespace {

QString quantityText(const QLineEdit* number, const QComboBox* unit) {
    return number->text().trimmed() + " " + unit->currentData().toString();
}

std::string checkedQuantity(const QLineEdit* number, const QComboBox* unit) {
    return (checkedNumber(number->text()) + " " +
            unit->currentData().toString()).toStdString();
}

// Splits "1 g", and also "1g", over the two fields.
void showQuantity(QLineEdit* number, QComboBox* unit, const QString& text) {
    qsizetype split = text.indexOf(' ');
    if (split < 0) {
        split = 0;
        while (split < text.size() &&
               (text[split].isDigit() || QString(".,+-eE").contains(text[split])))
            split++;
    }
    number->setText(text.left(split).trimmed());
    const QString name = text.mid(split).trimmed();
    const int index = unit->findData(name.isEmpty() ? "nuclei" : name);
    if (index >= 0) unit->setCurrentIndex(index);
}

}  // namespace

QWidget* SampleForm::createSampleBox() {

    tree_ = new QTreeWidget;
    tree_->setHeaderHidden(true);
    tree_->setMinimumHeight(110);
    root_ = new QTreeWidgetItem(tree_);
    root_->setFlags(root_->flags() | Qt::ItemIsEditable);
    root_->setToolTip(0, tr("Double-click to change the name"));
    root_->setExpanded(true);

    auto* add = new QPushButton(tr("Add isotope"));
    auto* make = new QPushButton(tr("Add production"));
    make->setToolTip(tr("An isotope that is made at a steady rate, as in a "
                        "reactor or cyclotron"));
    remove_ = new QPushButton(tr("Remove"));

    nuclide_ = new QLineEdit;
    nuclide_->setPlaceholderText(tr("for example Rn-222"));
    QStringList names;
    for (const auto& [key, nuclide] : table_.nuclides()) {
        names << QString::fromStdString(nuclide.name());
    }
    auto* completer = new QCompleter(names, this);
    completer->setCaseSensitivity(Qt::CaseInsensitive);
    completer->setMaxVisibleItems(12);
    nuclide_->setCompleter(completer);

    // Room for three lines, so that the form does not jump.
    facts_ = new QLabel;
    facts_->setMinimumHeight(3 * fontMetrics().lineSpacing() + 2);
    facts_->setAlignment(Qt::AlignTop);

    amount_ = createQuantity(AMOUNT_UNITS, "MBq");
    auto* amountPage = new QWidget;
    auto* amountForm = new QFormLayout(amountPage);
    amountForm->setContentsMargins(0, 0, 0, 0);
    amountForm->addRow(tr("Amount"), inRow({amount_.number, amount_.unit}));

    rate_ = new QLineEdit;
    rateTime_ = createQuantity(TIME_UNITS, "d");
    auto* ratePage = new QWidget;
    auto* rateForm = new QFormLayout(ratePage);
    rateForm->setContentsMargins(0, 0, 0, 0);
    rateForm->addRow(tr("Nuclei per second"), rate_);
    rateForm->addRow(tr("Stop after"), inRow({rateTime_.number,
                                              rateTime_.unit}));

    editor_ = new QStackedWidget;
    editor_->addWidget(amountPage);
    editor_->addWidget(ratePage);

    auto* fields = new QFormLayout;
    fields->addRow(tr("Nuclide"), nuclide_);
    fields->addRow(facts_);

    auto* box = new QGroupBox(tr("Sample"));
    auto* column = new QVBoxLayout(box);
    column->addWidget(tree_, 1);
    column->addLayout(inRow({add, make, remove_}));
    column->addLayout(fields);
    column->addWidget(editor_);

    connect(add, &QPushButton::clicked, this, [this] {
        tree_->setCurrentItem(addItem(false, "", "1 MBq", ""));
        nuclide_->setFocus();
        emit edited();
    });
    connect(make, &QPushButton::clicked, this, [this] {
        tree_->setCurrentItem(addItem(true, "", "1e9", "7 d"));
        nuclide_->setFocus();
        emit edited();
    });
    connect(remove_, &QPushButton::clicked, this, &SampleForm::removeItem);
    connect(tree_, &QTreeWidget::currentItemChanged, this,
            &SampleForm::showItem);
    connect(tree_, &QTreeWidget::itemChanged, this,
            [this](QTreeWidgetItem* item) {
                if (item == root_ && !loading_) emit edited();
            });

    connect(nuclide_, &QLineEdit::textEdited, this, &SampleForm::changed);
    connect(nuclide_, &QLineEdit::returnPressed, this, &SampleForm::submitted);
    connect(completer, qOverload<const QString&>(&QCompleter::activated), this,
            [this](const QString& name) {
                nuclide_->setText(name);
                changed();
            });
    connect(rate_, &QLineEdit::textEdited, this, &SampleForm::changed);
    connect(rate_, &QLineEdit::returnPressed, this, &SampleForm::submitted);
    return box;
}

QWidget* SampleForm::createTimeBox() {

    time_ = createQuantity(TIME_UNITS, "h");
    usualTime_ = new QCheckBox(tr("Five half-lives"));
    usualTime_->setToolTip(tr("Of the isotope that lasts longest"));
    logTime_ = new QCheckBox(tr("Logarithmic"));
    logTime_->setToolTip(tr("Shows early and late changes in one graph. "
                            "Useful when half-lives are very different."));

    seed_ = new QSpinBox;
    seed_->setRange(0, 2147483647);
    seed_->setToolTip(tr("The same seed always gives the same random run."));
    auto* newRun = new QPushButton(tr("New"));
    newRun->setToolTip(tr("Repeat with different random numbers"));

    collect_ = new QCheckBox(tr("Collect"));
    collect_->setToolTip(tr("Take one element out of the sample again and "
                            "again, like the technetium from a hospital "
                            "generator"));
    collectElement_ = new QLineEdit(QStringLiteral("Tc"));
    collectElement_->setMaximumWidth(
        fontMetrics().horizontalAdvance(QStringLiteral("MMMM")));
    collectInterval_ = createQuantity(TIME_UNITS, "d");

    auto* box = new QGroupBox(tr("Simulation"));
    auto* form = new QFormLayout(box);
    form->addRow(tr("Time"), inRow({time_.number, time_.unit}));
    form->addRow(inRow({usualTime_, logTime_}));
    form->addRow(tr("Seed"), inRow({seed_, newRun}));
    form->addRow(inRow({collect_, collectElement_, new QLabel(tr("every")),
                        collectInterval_.number, collectInterval_.unit}));

    connect(usualTime_, &QCheckBox::clicked, this, [this] {
        changed();
        emit submitted();
    });
    connect(logTime_, &QCheckBox::clicked, this, [this] {
        changed();
        emit submitted();
    });
    connect(seed_, &QSpinBox::valueChanged, this, &SampleForm::changed);
    connect(newRun, &QPushButton::clicked, this, [this] {
        seed_->setValue(QRandomGenerator::global()->bounded(1000000));
        emit submitted();
    });
    connect(collect_, &QCheckBox::clicked, this, [this] {
        changed();
        emit submitted();
    });
    connect(collectElement_, &QLineEdit::textEdited, this,
            &SampleForm::changed);
    connect(collectElement_, &QLineEdit::returnPressed, this,
            &SampleForm::submitted);
    return box;
}

QWidget* SampleForm::createDoseBox() {

    distance_ = createQuantity(LENGTH_UNITS, "m");
    shield_ = new QComboBox;
    shield_->addItem(tr("none"), "");
    for (const char* name : {"water", "aluminium", "concrete", "iron",
                             "lead"}) {
        shield_->addItem(tr(name), name);
    }
    thickness_ = createQuantity(LENGTH_UNITS, "cm");

    auto* box = new QGroupBox(tr("Dose and detector"));
    auto* form = new QFormLayout(box);
    form->addRow(tr("Distance"), inRow({distance_.number, distance_.unit}));
    form->addRow(tr("Shield"), shield_);
    form->addRow(tr("Thickness"), inRow({thickness_.number, thickness_.unit}));

    connect(shield_, &QComboBox::activated, this, [this] {
        changed();
        emit submitted();
    });
    return box;
}

QString SampleForm::sampleName() const {
    return root_->text(0);
}

Scenario SampleForm::scenario() const {

    Scenario scenario;
    scenario.name = sampleName().trimmed().toStdString();

    for (int i = 0; i < root_->childCount(); i++) {
        const QTreeWidgetItem* item = root_->child(i);
        const std::string nuclide =
            item->data(0, NuclideName).toString().trimmed().toStdString();
        QString amount = item->data(0, Amount).toString();
        if (nuclide.empty()) {
            throw std::invalid_argument("an isotope has no name yet");
        }
        if (item->data(0, Produced).toBool()) {
            QString time = item->data(0, Time).toString();
            time.replace(',', '.');
            scenario.production.push_back(
                {nuclide, checkedNumber(amount).toDouble(),
                 time.toStdString()});
        } else {
            const qsizetype split = amount.lastIndexOf(' ');
            scenario.components.push_back(
                {nuclide, (checkedNumber(amount.left(split)) +
                           amount.mid(split)).toStdString()});
        }
    }

    if (!usualTime_->isChecked()) {
        scenario.time = checkedQuantity(time_.number, time_.unit);
    }
    scenario.logarithmic = logTime_->isChecked();
    scenario.seed = static_cast<std::uint64_t>(seed_->value());
    if (collect_->isChecked()) {
        scenario.collectElement =
            collectElement_->text().trimmed().toStdString();
        if (scenario.collectElement.empty()) {
            throw std::invalid_argument("which element should be collected?");
        }
        scenario.collectInterval =
            checkedQuantity(collectInterval_.number, collectInterval_.unit);
    }
    scenario.distance = checkedQuantity(distance_.number, distance_.unit);
    scenario.shield = shield_->currentData().toString().toStdString();
    scenario.thickness = checkedQuantity(thickness_.number, thickness_.unit);
    return scenario;
}

void SampleForm::setScenario(const Scenario& scenario) {

    loading_ = true;
    qDeleteAll(root_->takeChildren());
    root_->setText(0, scenario.name.empty()
                          ? tr("New sample")
                          : QString::fromStdString(scenario.name));

    for (const Component& part : scenario.components) {
        addItem(false, QString::fromStdString(part.nuclide),
                QString::fromStdString(part.amount), "");
    }
    for (const Production& made : scenario.production) {
        addItem(true, QString::fromStdString(made.nuclide),
                shortRate(made.rate),
                QString::fromStdString(made.time));
    }

    usualTime_->setChecked(scenario.time.empty());
    if (!scenario.time.empty()) {
        showQuantity(time_.number, time_.unit,
                     QString::fromStdString(scenario.time));
    }
    logTime_->setChecked(scenario.logarithmic);
    seed_->setValue(static_cast<int>(
        std::min<std::uint64_t>(scenario.seed, 2147483647)));

    collect_->setChecked(!scenario.collectElement.empty());
    if (collect_->isChecked()) {
        collectElement_->setText(
            QString::fromStdString(scenario.collectElement));
        showQuantity(collectInterval_.number, collectInterval_.unit,
                     QString::fromStdString(scenario.collectInterval));
    }

    showQuantity(distance_.number, distance_.unit,
                 QString::fromStdString(scenario.distance));
    shield_->setCurrentIndex(std::max(
        0, shield_->findData(QString::fromStdString(scenario.shield))));
    showQuantity(thickness_.number, thickness_.unit,
                 QString::fromStdString(scenario.thickness));
    loading_ = false;

    tree_->setCurrentItem(root_->childCount() > 0 ? root_->child(0) : root_);
    showItem();
    showUsualTime();
}

void SampleForm::addComponent(const Component& component) {
    tree_->setCurrentItem(
        addItem(false, QString::fromStdString(component.nuclide),
                QString::fromStdString(component.amount), ""));
    showUsualTime();
    emit edited();
}

QTreeWidgetItem* SampleForm::addItem(bool produced, const QString& nuclide,
                                     const QString& amount,
                                     const QString& time) {
    const QSignalBlocker blocker(tree_);
    auto* item = new QTreeWidgetItem(root_);
    item->setData(0, Produced, produced);
    item->setData(0, NuclideName, nuclide);
    // "1g" becomes "1 g", so that the rest only has to deal with one form.
    QLineEdit number;
    QComboBox unit;
    for (const QString& name : AMOUNT_UNITS) unit.addItem(name, name);
    if (!produced) {
        showQuantity(&number, &unit, amount);
        item->setData(0, Amount, quantityText(&number, &unit));
    } else {
        item->setData(0, Amount, amount);
    }
    item->setData(0, Time, time);
    root_->setExpanded(true);

    const QString shownAmount = item->data(0, Amount).toString();
    const QString shownName = nuclide.isEmpty() ? tr("(new)") : nuclide;
    item->setText(0, produced ? tr("%1, %2 per second for %3")
                                    .arg(shownName, shownAmount, time)
                              : shownName + ", " +
                                    toText(shownAmount.toStdString()));
    return item;
}

void SampleForm::removeItem() {
    QTreeWidgetItem* item = tree_->currentItem();
    if (item == nullptr || item == root_) return;
    delete item;
    showItem();
    showUsualTime();
    emit edited();
    emit submitted();
}

void SampleForm::showItem() {

    if (loading_) return;
    const QTreeWidgetItem* item = tree_->currentItem();
    const bool editable = item != nullptr && item != root_;
    nuclide_->setEnabled(editable);
    editor_->setEnabled(editable);
    remove_->setEnabled(editable);

    loading_ = true;
    if (!editable) {
        nuclide_->clear();
    } else {
        nuclide_->setText(item->data(0, NuclideName).toString());
        const bool produced = item->data(0, Produced).toBool();
        editor_->setCurrentIndex(produced ? 1 : 0);
        const QString amount = item->data(0, Amount).toString();
        if (produced) {
            rate_->setText(amount);
            showQuantity(rateTime_.number, rateTime_.unit,
                         item->data(0, Time).toString());
        } else {
            showQuantity(amount_.number, amount_.unit, amount);
        }
    }
    loading_ = false;
    showFacts();
}

void SampleForm::storeItem() {

    QTreeWidgetItem* item = tree_->currentItem();
    if (item == nullptr || item == root_) return;

    const QSignalBlocker blocker(tree_);
    const QString name = nuclide_->text().trimmed();
    const QString shown = name.isEmpty() ? tr("(new)") : name;
    item->setData(0, NuclideName, name);

    if (item->data(0, Produced).toBool()) {
        const QString time = quantityText(rateTime_.number, rateTime_.unit);
        item->setData(0, Amount, rate_->text().trimmed());
        item->setData(0, Time, time);
        item->setText(0, tr("%1, %2 per second for %3")
                             .arg(shown, rate_->text().trimmed(), time));
    } else {
        const QString amount = quantityText(amount_.number, amount_.unit);
        item->setData(0, Amount, amount);
        item->setText(0, shown + ", " + amount_.number->text().trimmed() +
                             " " + amount_.unit->currentText());
    }
}

// Runs on every key press, so an unfinished name is not an error yet.
void SampleForm::showFacts() {

    const Nuclide* nuclide = nullptr;
    try {
        nuclide = &table_.parse(nuclide_->text().trimmed().toStdString());
    } catch (const std::invalid_argument&) {
        facts_->clear();
        return;
    }

    QString text = tr("Half-life: %1").arg(toText(describeHalfLife(nuclide)));
    if (nuclide->atomicMass > 0.0) {
        text += tr("\nAtomic mass: %1 u").arg(nuclide->atomicMass, 0, 'f', 4);
    }
    if (nuclide->decaysMeasurably()) {
        text += tr("\nOne gram: %1")
                    .arg(toText(formatActivity(parseAmount("1g", *nuclide) *
                                               nuclide->decayConstant())));
    }
    facts_->setText(text);
}

void SampleForm::showUsualTime() {

    time_.number->setEnabled(!usualTime_->isChecked());
    time_.unit->setEnabled(!usualTime_->isChecked());
    if (!usualTime_->isChecked()) return;

    double longest = 0.0;
    for (int i = 0; i < root_->childCount(); i++) {
        try {
            longest = std::max(
                longest, table_.parse(root_->child(i)->data(0, NuclideName)
                                          .toString().toStdString()).halfLife);
        } catch (const std::invalid_argument&) {
            // Not finished typing.
        }
    }
    if (longest <= 0.0) return;
    const TimeUnit unit = suitableTimeUnit(5.0 * longest);
    time_.number->setText(QString::number(5.0 * longest / unit.seconds, 'g', 4));
    time_.unit->setCurrentIndex(
        time_.unit->findData(QString::fromStdString(unit.name)));
}

void SampleForm::changed() {
    if (loading_) return;
    storeItem();
    showFacts();
    showUsualTime();
    emit edited();
}
