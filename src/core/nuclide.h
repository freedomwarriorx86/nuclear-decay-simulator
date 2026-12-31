// Measured nuclide data: half-lives, masses and decay modes.
#pragma once

#include <istream>
#include <map>
#include <string>
#include <utility>
#include <vector>

struct DecayMode {
    std::string name;       // "A", "B-", "EC+B+", "SF"...
    double fraction = 0.0;  // share of all decays, 0 to 1
    int z = 0;              // daughter; 0 if the products are not tracked
    int a = 0;

    bool hasDaughter() const { return a > 0; }
};

struct Nuclide {
    int z = 0;
    int a = 0;
    std::string symbol;
    bool stable = false;
    double halfLife = 0.0;      // seconds; 0 if stable or not measured
    std::string limit;          // "GT", "LT"... if halfLife is only a limit
    double atomicMass = 0.0;    // u
    std::vector<DecayMode> decays;

    std::string name() const { return symbol + "-" + std::to_string(a); }
    bool decaysMeasurably() const { return !stable && halfLife > 0.0; }
    double decayConstant() const;   // per second; 0 if it does not decay
};

class NuclideTable {
public:
    // Both throw std::runtime_error if the data cannot be read.
    static NuclideTable fromFile(const std::string& path);
    static NuclideTable fromStream(std::istream& input);

    // nullptr if the nuclide is not in the table.
    const Nuclide* find(int z, int a) const;

    // Accepts "U-238", "u238" and "238U". Throws std::invalid_argument
    // with a readable message if there is no such nuclide.
    const Nuclide& parse(const std::string& text) const;

    std::size_t size() const { return nuclides_.size(); }

private:
    std::map<std::pair<int, int>, Nuclide> nuclides_;
    std::map<std::string, int> elements_;   // lower case symbol to Z
};
