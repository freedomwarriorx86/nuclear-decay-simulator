// Reading and writing quantities with units.
#pragma once

#include <string>

#include "nuclide.h"

// "5730y", "8 d", "3.2min", "1.5Gy". Returns seconds.
double parseTime(const std::string& text);

// "2 cm", "0.5m", "3mm". Returns meters.
double parseLength(const std::string& text);

// "1g", "20ug", "3.7MBq", "1Ci", or a number of nuclei ("1e6" or
// "1e6 nuclei").
double parseAmount(const std::string& text, const Nuclide& nuclide);

struct TimeUnit {
    std::string name;
    double seconds;
};

// The largest unit that keeps the value at 1 or more.
TimeUnit suitableTimeUnit(double seconds);

std::string formatTime(double seconds);         // "4.468 Gy"
// "5.7 ky", "> 2 h", "stable"... nullptr stands for untracked products.
std::string describeHalfLife(const Nuclide* nuclide);

std::string formatActivity(double becquerel);   // "12.44 kBq"
std::string formatPower(double watts);          // "567.6 mW"
std::string formatDoseRate(double grayPerSecond);   // "77.1 uGy/h"
