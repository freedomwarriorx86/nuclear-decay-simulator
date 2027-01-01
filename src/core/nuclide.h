// Measured nuclide data: half-lives, masses and decay modes.
#pragma once

#include <istream>
#include <map>
#include <string>
#include <tuple>
#include <vector>

struct DecayMode {
    std::string name;       // "A", "B-", "EC+B+", "SF"...
    double fraction = 0.0;  // share of all decays, 0 to 1
    int z = 0;              // daughter; 0 if the products are not tracked
    int a = 0;
    int state = 0;          // of the daughter, see Nuclide

    bool hasDaughter() const { return a > 0; }
};

// Average energy released per decay, in eV. Neutrinos are left out because
// they escape, and fission fragments because the data does not have them.
struct RadiationEnergy {
    bool known = false;
    double alpha = 0.0;     // alphas and other heavy particles
    double beta = 0.0;      // all electrons and positrons
    double gamma = 0.0;     // gamma and X-rays
};

struct Nuclide {
    int z = 0;
    int a = 0;
    int state = 0;              // 0 for the ground state, 1+ for metastable
    std::string symbol;
    bool stable = false;
    double halfLife = 0.0;      // seconds; 0 if stable or not measured
    std::string limit;          // "GT", "LT"... if halfLife is only a limit
    double atomicMass = 0.0;    // u
    RadiationEnergy energy;
    std::vector<DecayMode> decays;

    std::string name() const;   // "U-238", "Tc-99m", "Hf-178m2"
    bool decaysMeasurably() const { return !stable && halfLife > 0.0; }
    double decayConstant() const;   // per second; 0 if it does not decay
};

class NuclideTable {
public:
    // Both throw std::runtime_error if the data cannot be read.
    static NuclideTable fromFile(const std::string& path);
    static NuclideTable fromStream(std::istream& input);

    // nullptr if the nuclide is not in the table.
    const Nuclide* find(int z, int a, int state = 0) const;

    // Accepts "U-238", "u238", "238U", "Tc-99m" and "99mTc". Throws std::invalid_argument
    // with a readable message if there is no such nuclide.
    const Nuclide& parse(const std::string& text) const;

    // The proton number of "Tc". Throws std::invalid_argument if unknown.
    int parseElement(const std::string& symbol) const;

    using Key = std::tuple<int, int, int>;  // Z, A, state
    const std::map<Key, Nuclide>& nuclides() const { return nuclides_; }

private:
    std::map<Key, Nuclide> nuclides_;
    std::map<std::string, int> elements_;   // lower case symbol to Z
};
