// Numbers and colors as shown in the window.
#pragma once

#include <QColor>
#include <QString>

#include <string>

#include "decay_chain.h"

// Text from the core, with a proper µ in units: "3.4 uW" to "3.4 µW".
QString toText(const std::string& text);

QString powerOfTen(int exponent);       // "10²¹"
QString formatCount(double count);      // "2.53 × 10²¹", "12 345"

// One color for each main type of decay, and black for stable.
QColor decayColor(const ChainMember& member);
QColor alphaColor();
QColor betaColor();
QColor gammaColor();

QColor seriesColor(int index);

// Plain gray controls and black on white drawings, whatever the theme of the
// desktop is. Call it once, after creating the QApplication.
void usePlainLook();
