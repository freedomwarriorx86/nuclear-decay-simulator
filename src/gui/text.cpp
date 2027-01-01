#include "text.h"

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

QColor alphaColor() { return QColor(0xd6, 0x4b, 0x3f); }
QColor betaColor() { return QColor(0x3b, 0x82, 0xd0); }
QColor gammaColor() { return QColor(0x3a, 0x9d, 0x5d); }

QColor decayColor(const ChainMember& member) {

    if (member.links.empty()) return QColor(0x80, 0x86, 0x8b);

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
    return QColor(0xa0, 0x6c, 0xc4);    // fission, protons and neutrons
}

QColor seriesColor(int index) {

    static const QColor colors[] = {
        QColor(0x3b, 0x82, 0xd0), QColor(0xe0, 0x82, 0x2f),
        QColor(0x3a, 0x9d, 0x5d), QColor(0xd6, 0x4b, 0x3f),
        QColor(0x8f, 0x6b, 0xc9), QColor(0xa0, 0x6e, 0x5a),
        QColor(0xd8, 0x6f, 0xb5), QColor(0x7e, 0x8a, 0x94),
        QColor(0xb5, 0xa6, 0x2b), QColor(0x2a, 0xa9, 0xb8),
        QColor(0x1f, 0x4e, 0x8c), QColor(0xf0, 0xb3, 0x5a),
        QColor(0x7c, 0xc4, 0x8f), QColor(0xe8, 0x9a, 0x93),
        QColor(0x5b, 0x3b, 0x94), QColor(0x8f, 0xc1, 0xee),
    };
    return colors[index % 16];
}
