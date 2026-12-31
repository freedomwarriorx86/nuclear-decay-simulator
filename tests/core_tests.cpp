// Checks the simulation core against known values and exact formulas.

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "decay_chain.h"
#include "nuclide.h"
#include "simulation.h"
#include "units.h"

namespace {

int failures = 0;

void check(bool passed, const std::string& what) {
    if (!passed) failures++;
    std::cout << (passed ? "ok    " : "FAIL  ") << what << '\n';
}

void checkClose(double value, double expected, double tolerance,
                const std::string& what) {
    const bool passed =
        std::abs(value - expected) <= tolerance * std::abs(expected);
    check(passed, what);
    if (!passed) {
        std::cout << "      got " << value << ", expected " << expected << '\n';
    }
}

template <typename Function>
void checkThrows(Function function, const std::string& what) {
    try {
        function();
    } catch (const std::invalid_argument&) {
        check(true, what);
        return;
    }
    check(false, what);
}

std::size_t indexOf(const DecayChain& chain, const std::string& name) {
    for (std::size_t i = 0; i < chain.size(); i++) {
        if (chain.members()[i].name == name) return i;
    }
    throw std::runtime_error(name + " is not in the chain");
}

void testParsing(const NuclideTable& table) {

    check(table.parse("U-238").name() == "U-238", "reads U-238");
    check(table.parse("u238").name() == "U-238", "reads u238");
    check(table.parse("238U").name() == "U-238", "reads 238U");
    check(table.parse("258Md").name() == "Md-258", "reads 258Md");
    check(table.parse("Mo-99").name() == "Mo-99", "reads Mo-99");
    checkThrows([&] { table.parse("Tc-99m"); }, "rejects Tc-99m");
    checkThrows([&] { table.parse("99mTc"); }, "rejects 99mTc");
    checkThrows([&] { table.parse("Xx-10"); }, "rejects an unknown element");
    checkThrows([&] { table.parse("U"); }, "rejects a missing mass number");
    checkThrows([&] { table.parse("U-999"); }, "rejects an unknown isotope");

    checkClose(parseTime("2h"), 7200.0, 1e-12, "reads hours");
    checkClose(parseTime("1.5 ky"), 1500 * 365.2422 * 86400, 1e-12,
               "reads thousands of years");
    checkThrows([] { parseTime("5"); }, "rejects a time without a unit");
    checkThrows([] { parseTime("-5s"); }, "rejects a negative time");
    checkThrows([&] { parseAmount("5m", table.parse("U-238")); },
                "rejects an amount with an unknown unit");
}

void testKnownValues(const NuclideTable& table) {

    // The curie was defined as the activity of one gram of radium.
    const Nuclide& radium = table.parse("Ra-226");
    checkClose(parseAmount("1g", radium) * radium.decayConstant(), 3.66e10,
               0.005, "one gram of Ra-226 has 36.6 GBq");

    const Nuclide& potassium = table.parse("K-40");
    checkClose(parseAmount("1g", potassium) * potassium.decayConstant(),
               2.65e5, 0.01, "one gram of K-40 has 265 kBq");

    const DecayChain uranium(table, table.parse("U-238"));
    for (const char* name : {"Th-234", "Ra-226", "Rn-222", "Pb-210"}) {
        check(uranium.members()[indexOf(uranium, name)].decayConstant > 0.0,
              std::string("the U-238 chain contains ") + name);
    }
    check(uranium.members()[indexOf(uranium, "Pb-206")].nuclide->stable,
          "the U-238 chain ends at stable Pb-206");
}

void testData(const NuclideTable& table) {

    // Building the chain of every nuclide also proves there are no loops.
    int chains = 0;
    bool balanced = true;
    for (int z = 1; z <= 118; z++) {
        for (int a = 1; a <= 300; a++) {
            const Nuclide* nuclide = table.find(z, a);
            if (nuclide == nullptr) continue;
            const DecayChain chain(table, *nuclide);
            chains++;
            for (const ChainMember& member : chain.members()) {
                double total = 0.0;
                for (const ChainLink& link : member.links) {
                    total += link.fraction;
                }
                if (!member.links.empty() && std::abs(total - 1.0) > 1e-6) {
                    balanced = false;
                }
            }
        }
    }
    check(chains == static_cast<int>(table.size()), "every chain can be built");
    check(balanced, "branching fractions add up to 1");
}

void testTransition(const NuclideTable& table) {

    // Pb-210 to Bi-210, against the two-member Bateman equation.
    const DecayChain lead(table, table.parse("Pb-210"));
    const std::size_t bismuth = indexOf(lead, "Bi-210");
    const double la = lead.members()[0].decayConstant;
    const double lb = lead.members()[bismuth].decayConstant;
    const double t = 10 * 86400.0;
    double fraction = 0.0;
    for (const ChainLink& link : lead.members()[0].links) {
        if (link.target == bismuth) fraction = link.fraction;
    }
    checkClose(lead.transition(t)[0][bismuth],
               fraction * la * (std::exp(-la * t) - std::exp(-lb * t)) /
                   (lb - la),
               1e-11, "agrees with the Bateman equation");

    // After 100 million years every member decays as fast as U-238 does,
    // from half-lives of billions of years down to microseconds.
    const DecayChain uranium(table, table.parse("U-238"));
    const std::vector<double> odds = uranium.transition(parseTime("100My"))[0];
    const double parentActivity = odds[0] * uranium.members()[0].decayConstant;
    for (const char* name : {"U-234", "Ra-226", "Rn-222"}) {
        const std::size_t i = indexOf(uranium, name);
        checkClose(odds[i] * uranium.members()[i].decayConstant,
                   parentActivity, 1e-3,
                   std::string(name) + " reaches equilibrium with U-238");
    }

    double total = 0.0;
    for (double value : odds) total += value;
    checkClose(total, 1.0, 1e-11, "probabilities add up to 1");

    // Two short steps must equal one long step.
    const Matrix half = uranium.transition(5e12);
    const Matrix full = uranium.transition(1e13);
    double worst = 0.0;
    for (std::size_t j = 0; j < uranium.size(); j++) {
        double sum = 0.0;
        for (std::size_t k = 0; k < uranium.size(); k++) {
            sum += half[0][k] * half[k][j];
        }
        if (full[0][j] > 0.0) {
            worst = std::max(worst, std::abs(sum / full[0][j] - 1.0));
        }
    }
    check(worst < 1e-10, "two half steps equal one full step");
}

// Mean and variance of drawBinomial in each of its three ranges.
void testBinomial() {

    std::mt19937_64 rng(1);
    const int runs = 40000;

    struct Case { double count; double probability; const char* name; };
    for (const Case& c : {Case{1000, 0.3, "small sample"},
                          Case{1000, 0.8, "small sample, likely event"},
                          Case{1e21, 5e-20, "one gram, rare event"},
                          Case{1e12, 0.25, "large sample"}}) {
        const double mean = c.count * c.probability;
        const double variance = mean * (1.0 - c.probability);
        double sum = 0.0;
        double squares = 0.0;
        for (int i = 0; i < runs; i++) {
            const double d = drawBinomial(c.count, c.probability, rng) - mean;
            sum += d;
            squares += d * d;
        }
        const double z = sum / runs / std::sqrt(variance / runs);
        check(std::abs(z) < 4.0, std::string("binomial mean, ") + c.name);
        checkClose(squares / runs, variance, 0.04,
                   std::string("binomial variance, ") + c.name);
    }
}

void testSimulation(const NuclideTable& table) {

    // Bi-212 branches, and the simulation is run in uneven steps.
    const DecayChain chain(table, table.parse("Bi-212"));
    const double nuclei = 10000;
    const int runs = 2000;
    const std::vector<double> times = {0.0, 10.0, 500.0, 3633.0};

    std::mt19937_64 rng(2);
    std::vector<double> sums(chain.size(), 0.0);
    std::vector<double> squares(chain.size(), 0.0);
    std::vector<double> expected;
    bool conserved = true;

    for (int run = 0; run < runs; run++) {
        const Sample last = simulate(chain, nuclei, times, rng).back();
        expected = last.expected;
        double total = 0.0;
        for (std::size_t i = 0; i < chain.size(); i++) {
            const double d = last.nuclei[i] - expected[i];
            sums[i] += d;
            squares[i] += d * d;
            total += last.nuclei[i];
        }
        if (total != nuclei) conserved = false;
    }

    check(conserved, "no nuclei are lost");
    checkClose(expected[0], nuclei / 2, 1e-9, "half are left after a half-life");

    for (std::size_t i = 0; i < chain.size(); i++) {
        const std::string& name = chain.members()[i].name;
        const double variance = expected[i] * (1.0 - expected[i] / nuclei);
        if (variance < 1.0) continue;   // too rare to test
        check(std::abs(sums[i] / runs) < 4.0 * std::sqrt(variance / runs),
              "simulated mean of " + name);
        checkClose(squares[i] / runs, variance, 0.15,
                   "simulated variance of " + name);
    }

    std::mt19937_64 first(42);
    std::mt19937_64 second(42);
    check(simulate(chain, nuclei, times, first).back().nuclei ==
              simulate(chain, nuclei, times, second).back().nuclei,
          "the same seed gives the same run");
}

}  // namespace

int main() {

    try {
        const NuclideTable table = NuclideTable::fromFile(NUCLIDE_DATA_FILE);
        testParsing(table);
        testKnownValues(table);
        testData(table);
        testTransition(table);
        testBinomial();
        testSimulation(table);
    } catch (const std::exception& error) {
        std::cout << "FAIL  unexpected error: " << error.what() << '\n';
        failures++;
    }

    std::cout << '\n' << failures << " failed\n";
    return failures == 0 ? 0 : 1;
}
