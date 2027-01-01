#include "text.h"

#include <QApplication>
#include <QFont>
#include <QPalette>

#include <algorithm>
#include <cmath>

QString toText(const std::string& text) {
    QString result = QString::fromStdString(text);
    for (const char* unit : {"uW", "us"}) {
        const QString plain = QStringLiteral(" ") + unit;
        if (result.endsWith(plain)) {
            result[result.size() - 2] = QChar(0xB5);
        }
    }
    return result;
}

QString powerOfTen(int exponent) {

    static const QString digits = QStringLiteral("⁰¹²³⁴⁵⁶⁷⁸⁹");
    QString text = QStringLiteral("10");
    if (exponent < 0) text += QStringLiteral("⁻");
    for (const QChar c : QString::number(std::abs(exponent))) {
        text += digits[c.digitValue()];
    }
    return text;
}

QString formatCount(double count) {

    if (count == 0.0) return QStringLiteral("0");
    if (count < 1e-3 || count >= 1e7) {
        int exponent = static_cast<int>(std::floor(std::log10(count)));
        double digits = count / std::pow(10.0, exponent);
        if (digits >= 9.995) {
            digits /= 10.0;
            exponent++;
        }
        if (std::abs(digits - 1.0) < 1e-9) return powerOfTen(exponent);
        return QStringLiteral("%1 × %2")
            .arg(digits, 0, 'f', 2)
            .arg(powerOfTen(exponent));
    }
    if (count < 100.0 && count != std::floor(count)) {
        return QString::number(count, 'g', 3);
    }

    QString text = QString::number(count, 'f', 0);
    for (qsizetype i = text.size() - 3; i > 0; i -= 3) {
        text.insert(i, QChar(0x202F));  // narrow space
    }
    return text;
}

QColor alphaColor() { return QColor(0xd0, 0x00, 0x00); }
QColor betaColor() { return QColor(0x00, 0x00, 0xd0); }
QColor gammaColor() { return QColor(0x00, 0x80, 0x00); }

QColor decayColor(const ChainMember& member) {

    if (member.links.empty()) return QColor(0x00, 0x00, 0x00);

    const auto main = std::max_element(
        member.links.begin(), member.links.end(),
        [](const ChainLink& x, const ChainLink& y) {
            return x.fraction < y.fraction;
        });
    if (main->mode == "A") return alphaColor();
    if (main->mode == "IT") return gammaColor();
    if (main->mode.rfind("B", 0) == 0 || main->mode.rfind("EC", 0) == 0 ||
        main->mode.rfind("2B", 0) == 0 || main->mode.rfind("2EC", 0) == 0) {
        return betaColor();
    }
    return QColor(0x90, 0x00, 0x90);    // fission, protons and neutrons
}

QColor seriesColor(int index) {

    static const QColor colors[] = {
        QColor(0x00, 0x00, 0xd0), QColor(0xd0, 0x00, 0x00),
        QColor(0x00, 0x80, 0x00), QColor(0xe0, 0x80, 0x00),
        QColor(0x90, 0x00, 0x90), QColor(0x00, 0x90, 0x90),
        QColor(0x80, 0x50, 0x20), QColor(0x00, 0x00, 0x00),
        QColor(0xff, 0x40, 0xc0), QColor(0x80, 0x80, 0x00),
        QColor(0x40, 0x90, 0xff), QColor(0x80, 0x80, 0x80),
        QColor(0x00, 0xb0, 0x40), QColor(0xff, 0x70, 0x60),
        QColor(0x50, 0x20, 0xa0), QColor(0xb0, 0x90, 0x00),
    };
    return colors[index % 16];
}

void usePlainLook() {

    QApplication::setStyle("Windows");

    const QColor face(0xec, 0xe9, 0xe4);
    QPalette palette(face, face);
    palette.setColor(QPalette::Base, Qt::white);
    palette.setColor(QPalette::AlternateBase, QColor(0xf5, 0xf5, 0xf5));
    for (const auto role : {QPalette::WindowText, QPalette::Text,
                            QPalette::ButtonText, QPalette::ToolTipText}) {
        palette.setColor(role, Qt::black);
        palette.setColor(QPalette::Disabled, role, QColor(0x80, 0x80, 0x80));
    }
    palette.setColor(QPalette::ToolTipBase, QColor(0xff, 0xff, 0xe1));
    palette.setColor(QPalette::PlaceholderText, QColor(0x90, 0x90, 0x90));
    palette.setColor(QPalette::Highlight, QColor(0x00, 0x00, 0x80));
    palette.setColor(QPalette::HighlightedText, Qt::white);
    QApplication::setPalette(palette);

    QFont font("Arial");
    font.setStyleHint(QFont::SansSerif);
    font.setPointSize(9);
    QApplication::setFont(font);
}
