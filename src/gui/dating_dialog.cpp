#include "dating_dialog.h"

#include <QComboBox>
#include <QDialogButtonBox>
#include <QFormLayout>
#include <QLabel>
#include <QLineEdit>
#include <QSignalBlocker>
#include <QVBoxLayout>

#include <cmath>
#include <stdexcept>

#include "dating.h"
#include "text.h"
#include "units.h"

namespace {

struct Method {
    const char* title;
    const char* parent;
    const char* daughter;   // nullptr to measure what is left of the parent
    double branch;
    const char* value;      // an example
    const char* uncertainty;
    const char* note;
};

const Method METHODS[] = {
    {"Radiocarbon (C-14)", "C-14", nullptr, 1.0, "50", "0.5",
     "Once-living things up to about 50 000 years old. This assumes that the "
     "air always had as much C-14 as now. Real dates are corrected with tree "
     "rings, which can change them by hundreds of years or more."},
    {"Uranium-lead (U-238 to Pb-206)", "U-238", "Pb-206", 1.0, "1.0", "0.01",
     "Minerals such as zircon. Count only the lead that came from uranium."},
    {"Uranium-lead (U-235 to Pb-207)", "U-235", "Pb-207", 1.0, "50", "0.5",
     "Use it together with U-238: both clocks should agree."},
    {"Potassium-argon (K-40 to Ar-40)", "K-40", "Ar-40", 0.1072, "0.1", "0.002",
     "Volcanic rock. Only 10.7% of the K-40 becomes argon; the rest becomes "
     "calcium, which is taken into account."},
    {"Rubidium-strontium (Rb-87 to Sr-87)", "Rb-87", "Sr-87", 1.0, "0.05",
     "0.001", "Old rock. Count only the strontium that came from rubidium."},
};

double number(const QLineEdit* field) {
    QString text = field->text().trimmed();
    text.replace(',', '.');
    bool valid = false;
    const double value = text.toDouble(&valid);
    if (!valid) throw std::invalid_argument("enter a number");
    return value;
}

}  // namespace

DatingDialog::DatingDialog(const NuclideTable& table, QWidget* parent)
    : QDialog(parent), table_(table) {

    setWindowTitle(tr("Dating"));

    method_ = new QComboBox;
    for (const Method& method : METHODS) method_->addItem(tr(method.title));
    valueName_ = new QLabel;
    value_ = new QLineEdit;
    uncertainty_ = new QLineEdit;
    answer_ = new QLabel;
    answer_->setMinimumHeight(3 * fontMetrics().lineSpacing());
    answer_->setTextInteractionFlags(Qt::TextSelectableByMouse);
    note_ = new QLabel;
    note_->setWordWrap(true);
    note_->setMinimumHeight(4 * fontMetrics().lineSpacing());
    note_->setAlignment(Qt::AlignTop);

    auto* form = new QFormLayout;
    form->addRow(tr("Method"), method_);
    form->addRow(valueName_, value_);
    form->addRow(tr("Uncertainty (1 sigma)"), uncertainty_);

    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Close);
    connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::reject);

    auto* column = new QVBoxLayout(this);
    column->addLayout(form);
    column->addWidget(answer_);
    column->addWidget(note_);
    column->addWidget(buttons);
    setMinimumWidth(460);

    connect(method_, &QComboBox::currentIndexChanged, this, [this](int index) {
        setMeasurement(index, METHODS[index].value, METHODS[index].uncertainty);
    });
    connect(value_, &QLineEdit::textEdited, this, &DatingDialog::update);
    connect(uncertainty_, &QLineEdit::textEdited, this, &DatingDialog::update);
    setMeasurement(0, METHODS[0].value, METHODS[0].uncertainty);
}

void DatingDialog::setMeasurement(int method, const QString& value,
                                  const QString& uncertainty) {
    {
        const QSignalBlocker blocker(method_);
        method_->setCurrentIndex(method);
    }
    value_->setText(value);
    uncertainty_->setText(uncertainty);
    update();
}

QString DatingDialog::answer() const {
    return answer_->text();
}

void DatingDialog::update() {

    const Method& method = METHODS[method_->currentIndex()];
    const Nuclide& parent = table_.parse(method.parent);
    note_->setText(tr(method.note));
    valueName_->setText(
        method.daughter == nullptr
            ? tr("%1 left, in %").arg(method.parent)
            : tr("%1 atoms per %2 atom").arg(method.daughter, method.parent));

    try {
        const Age age = method.daughter == nullptr
            ? ageFromRemaining(parent, number(value_) / 100.0,
                               number(uncertainty_) / 100.0)
            : ageFromDaughter(parent, method.branch, number(value_),
                              number(uncertainty_));
        const QString oldest = std::isfinite(age.oldest)
            ? toText(formatTime(age.oldest))
            : tr("no upper limit");
        answer_->setText(tr("Age: %1\nBetween %2 and %3\nHalf-life used: %4")
                             .arg(toText(formatTime(age.seconds)),
                                  toText(formatTime(age.youngest)), oldest,
                                  toText(describeHalfLife(&parent))));
    } catch (const std::invalid_argument& error) {
        answer_->setText(toText(error.what()));
    }
}
