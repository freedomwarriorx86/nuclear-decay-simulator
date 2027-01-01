// A complete description of a simulation, as typed in by the user and as
// stored in .opendecay files.
#pragma once

#include <cstdint>
#include <istream>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "decay_chain.h"
#include "nuclide.h"
#include "simulation.h"

struct Component {
    std::string nuclide;    // "U-238"
    std::string amount;     // "1 g"
};

struct Production {
    std::string nuclide;
    double rate = 0.0;      // nuclei per second
    std::string time;       // "7 d"
};

struct Scenario {
    std::string name;
    std::vector<Component> components;
    std::vector<Production> production;

    std::string collectElement;     // "Tc", or empty to collect nothing
    std::string collectInterval;    // "1 d"

    std::string time;               // empty for five half-lives
    bool logarithmic = false;
    std::uint64_t seed = 1;

    std::string distance = "1 m";   // from the sample to the detector
    std::string shield;             // material, or empty for none
    std::string thickness = "1 cm";
};

// Both throw std::runtime_error with the reason.
Scenario readScenario(std::istream& input);
Scenario openScenario(const std::string& path);

void writeScenario(std::ostream& output, const Scenario& scenario);
void saveScenario(const std::string& path, const Scenario& scenario);

struct Result {
    DecayChain chain;
    std::vector<Sample> samples;
    std::vector<Collected> collected;
};

// Five half-lives of the parent that lasts longest, in seconds.
double defaultTime(const NuclideTable& table, const Scenario& scenario);

// Throws std::invalid_argument if something in the scenario makes no sense.
// The table must outlive the result.
Result simulate(const NuclideTable& table, const Scenario& scenario,
                int steps);
