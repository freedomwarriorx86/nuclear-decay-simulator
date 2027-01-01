#include "units.h"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

constexpr double AVOGADRO = 6.02214076e23;
constexpr double YEAR = 365.2422 * 86400.0;     // same year as the IAEA data
constexpr double CURIE = 3.7e10;

const std::vector<TimeUnit> TIME_UNITS = {
    {"ns", 1e-9}, {"us", 1e-6}, {"ms", 1e-3}, {"s", 1.0},
    {"min", 60.0}, {"h", 3600.0}, {"d", 86400.0},
    {"y", YEAR}, {"ky", 1e3 * YEAR}, {"My", 1e6 * YEAR}, {"Gy", 1e9 * YEAR},
};

// Splits "3.7 MBq" into 3.7 and "MBq".
std::pair<double, std::string> splitQuantity(const std::string& text) {

    std::size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(text, &used);
    } catch (const std::exception&) {
        throw std::invalid_argument("\"" + text + "\" is not a quantity");
    }
    if (!std::isfinite(value) || value <= 0.0) {
        throw std::invalid_argument("\"" + text + "\" must be above zero");
    }
    const std::size_t unit = text.find_first_not_of(' ', used);
    return {value, unit == std::string::npos ? "" : text.substr(unit)};
}

// Size of an SI prefix, or 0 if it is not one.
double prefix(const std::string& text) {
    if (text.empty()) return 1.0;
    if (text == "n") return 1e-9;
    if (text == "u") return 1e-6;
    if (text == "m") return 1e-3;
    if (text == "k") return 1e3;
    if (text == "M") return 1e6;
    if (text == "G") return 1e9;
    if (text == "T") return 1e12;
    if (text == "P") return 1e15;
    return 0.0;
}

std::string shortNumber(double value) {
    std::ostringstream out;
    out << std::setprecision(4) << value;
    return out.str();
}

}  // namespace

double parseTime(const std::string& text) {

    const auto [value, unit] = splitQuantity(text);
    for (const TimeUnit& known : TIME_UNITS) {
        if (unit == known.name) return value * known.seconds;
    }
    throw std::invalid_argument(
        "\"" + text + "\" needs a time unit: "
        "ns, us, ms, s, min, h, d, y, ky, My or Gy");
}

double parseLength(const std::string& text) {

    const auto [value, unit] = splitQuantity(text);
    if (unit == "mm") return value * 1e-3;
    if (unit == "cm") return value * 1e-2;
    if (unit == "m") return value;
    throw std::invalid_argument("\"" + text +
                                "\" needs a length unit: mm, cm or m");
}

double parseAmount(const std::string& text, const Nuclide& nuclide) {

    const auto [value, unit] = splitQuantity(text);
    if (unit.empty() || unit == "nuclei") return value;

    const auto endsWith = [&unit = unit](const std::string& ending) {
        return unit.size() >= ending.size() &&
               unit.compare(unit.size() - ending.size(), ending.size(),
                            ending) == 0;
    };

    for (const auto& [name, becquerel] :
         {std::pair<std::string, double>{"Bq", 1.0}, {"Ci", CURIE}}) {
        if (!endsWith(name)) continue;
        const double scale =
            prefix(unit.substr(0, unit.size() - name.size()));
        if (scale == 0.0) break;
        if (nuclide.decayConstant() == 0.0) {
            throw std::invalid_argument(nuclide.name() +
                                        " has no measured activity");
        }
        return value * scale * becquerel / nuclide.decayConstant();
    }

    if (endsWith("g")) {
        const double scale = prefix(unit.substr(0, unit.size() - 1));
        if (scale > 0.0) {
            // The mass number is close enough if the mass is not measured.
            const double molarMass =
                nuclide.atomicMass > 0.0 ? nuclide.atomicMass : nuclide.a;
            return value * scale / molarMass * AVOGADRO;
        }
    }

    throw std::invalid_argument(
        "\"" + text + "\" is not an amount; use grams (1mg), "
        "activity (3.7MBq, 1uCi) or a number of nuclei (1e6)");
}

TimeUnit suitableTimeUnit(double seconds) {
    TimeUnit best = TIME_UNITS.front();
    for (const TimeUnit& unit : TIME_UNITS) {
        if (seconds >= unit.seconds) best = unit;
    }
    return best;
}

std::string formatTime(double seconds) {
    const TimeUnit unit = suitableTimeUnit(seconds);
    return shortNumber(seconds / unit.seconds) + " " + unit.name;
}

std::string describeHalfLife(const Nuclide* nuclide) {

    if (nuclide == nullptr) return "products not tracked";
    if (nuclide->stable) return "stable";
    if (!nuclide->decaysMeasurably()) return "half-life not measured";

    const std::string& limit = nuclide->limit;
    std::string sign;
    if (limit == "GT" || limit == "GE") sign = "> ";
    if (limit == "LT" || limit == "LE") sign = "< ";
    if (limit == "AP") sign = "~ ";
    return sign + formatTime(nuclide->halfLife);
}

std::string formatActivity(double becquerel) {
    const std::vector<std::pair<double, std::string>> units = {
        {1e18, "EBq"}, {1e15, "PBq"}, {1e12, "TBq"}, {1e9, "GBq"},
        {1e6, "MBq"}, {1e3, "kBq"}};
    for (const auto& [size, name] : units) {
        if (becquerel >= size) return shortNumber(becquerel / size) + " " + name;
    }
    return shortNumber(becquerel) + " Bq";
}

std::string formatPower(double watts) {
    const std::vector<std::pair<double, std::string>> units = {
        {1e6, "MW"}, {1e3, "kW"}, {1.0, "W"}, {1e-3, "mW"}, {1e-6, "uW"},
        {1e-9, "nW"}, {1e-12, "pW"}};
    for (const auto& [size, name] : units) {
        if (watts >= size) return shortNumber(watts / size) + " " + name;
    }
    return shortNumber(watts) + " W";
}

std::string formatDoseRate(double grayPerSecond) {
    const double perHour = grayPerSecond * 3600.0;
    const std::vector<std::pair<double, std::string>> units = {
        {1.0, "Gy/h"}, {1e-3, "mGy/h"}, {1e-6, "uGy/h"}, {1e-9, "nGy/h"}};
    for (const auto& [size, name] : units) {
        if (perHour >= size) return shortNumber(perHour / size) + " " + name;
    }
    return shortNumber(perHour / 1e-9) + " nGy/h";
}
