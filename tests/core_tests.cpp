// Checks the simulation core against known values and exact formulas.

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "decay_chain.h"
#include "gamma.h"
#include "nuclide.h"
#include "radiation.h"
#include "scenario.h"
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
    check(table.parse("I-131").name() == "I-131", "reads I-131");
    check(table.parse("99Mo").name() == "Mo-99", "reads 99Mo");
    check(table.parse("Tc-99m").name() == "Tc-99m", "reads Tc-99m");
    check(table.parse("99mTc").name() == "Tc-99m", "reads 99mTc");
    check(table.parse("99mo").state == 0, "99mo is molybdenum, not oxygen");
    check(table.parse("hf178m2").name() == "Hf-178m2", "reads hf178m2");
    checkThrows([&] { table.parse("C-14m"); },
                "rejects an unknown excited state");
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
    std::size_t chains = 0;
    bool balanced = true;
    for (const auto& [key, nuclide] : table.nuclides()) {
        const DecayChain chain(table, nuclide);
        chains++;
        for (const ChainMember& member : chain.members()) {
            double total = 0.0;
            for (const ChainLink& link : member.links) total += link.fraction;
            if (!member.links.empty() && std::abs(total - 1.0) > 1e-6) {
                balanced = false;
            }
        }
    }
    check(chains == table.nuclides().size(), "every chain can be built");
    check(balanced, "branching fractions add up to 1");
}

// Activity of each member per becquerel of the parent at the start.
std::vector<double> activities(const DecayChain& chain, double seconds) {
    std::vector<double> result = chain.transition(seconds)[0];
    for (std::size_t i = 0; i < chain.size(); i++) {
        result[i] *= chain.members()[i].decayConstant /
                     chain.members()[0].decayConstant;
    }
    return result;
}

void testExcitedStates(const NuclideTable& table) {

    // The 662 keV gamma rays of a caesium source come from Ba-137m.
    const DecayChain caesium(table, table.parse("Cs-137"));
    const std::vector<double> afterHour = activities(caesium, 3600.0);
    checkClose(afterHour[indexOf(caesium, "Ba-137m")] / afterHour[0], 0.947,
               0.002, "Ba-137m has 94.7% of the activity of Cs-137");

    // Hospitals collect Tc-99m from Mo-99 about once a day, near its peak.
    const DecayChain molybdenum(table, table.parse("Mo-99"));
    const std::size_t technetium = indexOf(molybdenum, "Tc-99m");
    double peakHour = 0.0;
    double peak = 0.0;
    for (double hour = 0.1; hour < 48.0; hour += 0.1) {
        const double now = activities(molybdenum, hour * 3600.0)[technetium];
        if (now > peak) {
            peak = now;
            peakHour = hour;
        }
    }
    checkClose(peakHour, 22.8, 0.01, "Tc-99m peaks after 22.8 hours");

    const DecayChain uranium(table, table.parse("U-238"));
    const std::vector<double> old = activities(uranium, parseTime("10My"));
    checkClose(old[indexOf(uranium, "Pa-234m")] / old[0], 1.0, 1e-3,
               "Pa-234m reaches equilibrium with U-238");
    checkClose(old[indexOf(uranium, "Pa-234")] / old[0], 0.0016, 1e-2,
               "Pa-234 has 0.16% of the activity of U-238");

    check(table.parse("Ta-180m").stable, "Ta-180m is stable");
}

void testRadiation(const NuclideTable& table) {

    const auto wattsPerGram = [&table](const std::string& name) {
        const Nuclide& nuclide = table.parse(name);
        const DecayChain chain(table, nuclide);
        std::vector<double> nuclei(chain.size(), 0.0);
        nuclei[0] = parseAmount("1g", nuclide);
        return radiatedPower(chain, nuclei);
    };

    // Published heat output of isotopes used in space and industry.
    checkClose(wattsPerGram("Pu-238").total(), 0.567, 0.01,
               "one gram of Pu-238 gives 0.567 W");
    checkClose(wattsPerGram("Am-241").total(), 0.114, 0.01,
               "one gram of Am-241 gives 0.114 W");
    checkClose(wattsPerGram("H-3").total(), 0.324, 0.01,
               "one gram of tritium gives 0.324 W");

    const RadiatedPower cobalt = wattsPerGram("Co-60");
    check(cobalt.gamma > 20.0 * cobalt.beta && cobalt.alpha == 0.0,
          "Co-60 gives off mostly gamma rays");

    const DecayChain californium(table, table.parse("Cf-252"));
    std::vector<double> nuclei(californium.size(), 0.0);
    nuclei[0] = 1e6;
    check(missingPower(californium, nuclei).size() == 1,
          "warns about the fission energy of Cf-252");

    const DecayChain radon(table, table.parse("Rn-222"));
    nuclei.assign(radon.size(), 0.0);
    nuclei[0] = 1e6;
    check(missingPower(radon, nuclei).empty(), "no warning for Rn-222");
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

    check(uranium.reachProbability()[indexOf(uranium, "Pb-206")] > 0.99,
          "nearly all U-238 becomes Pb-206");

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

void testGammas(const NuclideTable& table) {

    const GammaTable gammas = GammaTable::fromFile(DATA_FOLDER "/gammas.csv");
    const MaterialTable materials =
        MaterialTable::fromFiles(DATA_FOLDER "/attenuation.csv",
                                 DATA_FOLDER "/buildup.csv");

    // Lead stops half of the 662 keV gamma rays in about 5.5 mm.
    checkClose(std::log(2.0) / materials.at("lead", 661.7).total, 5.5e-3, 0.03,
               "half-value layer of lead at 662 keV");
    checkClose(std::log(2.0) / materials.at("water", 661.7).total, 0.081, 0.03,
               "half-value layer of water at 662 keV");
    check(materials.at("lead", 88.1).total >
              3.0 * materials.at("lead", 87.9).total,
          "lead has an absorption edge at 88 keV");

    // Published air kerma rate constants, in uGy m2 / (MBq h).
    const auto constant = [&](const char* name) {
        return gammaDose(gammas.lines(&table.parse(name)), materials, {})
                   .direct * 1e6 * 3600.0 * 1e6;
    };
    checkClose(constant("Co-60"), 0.306, 0.02, "dose constant of Co-60");
    checkClose(0.94699 * constant("Ba-137m"), 0.0771, 0.06,
               "dose constant of Cs-137");
    checkClose(constant("F-18"), 0.135, 0.03, "dose constant of F-18");

    const std::vector<GammaLine>& cobalt = gammas.lines(&table.parse("Co-60"));
    const double open = gammaDose(cobalt, materials, {}).direct;
    checkClose(gammaDose(cobalt, materials, {2.0, "", 0.0}).direct, open / 4,
               1e-12, "twice as far gives a quarter of the dose");
    const GammaDose behind = gammaDose(cobalt, materials, {1.0, "lead", 0.05});
    check(behind.direct < 0.06 * open && behind.direct > 0.03 * open,
          "5 cm of lead stops about 95% of Co-60");
    check(behind.withScatter > behind.direct, "scattering adds dose");

    // From the result tables of ANS-6.4.3, which are not in the data.
    checkClose(materials.buildup("lead", 1000.0, 7.0), 2.89, 0.01,
               "buildup in lead at 1 MeV");
    checkClose(materials.buildup("lead", 500.0, 10.0), 2.10, 0.01,
               "buildup in lead at 0.5 MeV");
    checkClose(materials.buildup("lead", 100.0, 10.0), 294.0, 0.1,
               "buildup in lead at 0.1 MeV");
    checkClose(materials.buildup("water", 661.7, 1e-9), 1.0, 1e-6,
               "no buildup without a shield");
    check(gammaDose(gammas.lines(&table.parse("H-3")), materials, {}).direct ==
              0.0, "tritium gives no gamma dose");
    checkThrows([&] { gammaDose(cobalt, materials, {1.0, "cheese", 0.1}); },
                "rejects an unknown material");
}

void testMixtures(const NuclideTable& table) {

    // Two parents that share a daughter must give the sum of both chains.
    const Nuclide& radium = table.parse("Ra-226");
    const Nuclide& radon = table.parse("Rn-222");
    const DecayChain both(table, {&radon, &radium});
    const DecayChain one(table, radium);
    const DecayChain two(table, radon);
    const double t = 86400.0;
    const Matrix all = both.transition(t);
    const std::size_t lead = indexOf(both, "Pb-214");
    check(both.size() == one.size(), "shared members appear once");
    checkClose(all[both.parents()[1]][lead],
               one.transition(t)[0][indexOf(one, "Pb-214")], 1e-12,
               "a mixture treats its first parent right");
    checkClose(all[both.parents()[0]][lead],
               two.transition(t)[0][indexOf(two, "Pb-214")], 1e-12,
               "a mixture treats its second parent right");

    // Natural uranium: U-234 is in equilibrium with U-238.
    Scenario uranium;
    uranium.components = {{"U-238", "0.992742 g"},
                          {"U-235", "0.007204 g"},
                          {"U-234", "0.0000533 g"}};
    uranium.time = "1 y";
    const Result result = simulate(table, uranium, 10);
    double activity = 0.0;
    for (std::size_t i : result.chain.parents()) {
        activity += result.samples[0].expected[i] *
                    result.chain.members()[i].decayConstant;
    }
    checkClose(activity, 25280.0, 0.01,
               "one gram of natural uranium has 25.3 kBq");
}

void testProduction(const NuclideTable& table) {

    // Made at a constant rate, a nuclide saturates: the activity approaches
    // the rate. After one half-life it is half way.
    const DecayChain chain(table, table.parse("Mo-99"));
    const double halfLife = table.parse("Mo-99").halfLife;
    const std::size_t technetium = indexOf(chain, "Tc-99m");
    const double rate = 1e6;
    const double la = chain.members()[0].decayConstant;
    const double lb = chain.members()[technetium].decayConstant;

    std::mt19937_64 rng(3);
    const std::vector<double> nothing(chain.size(), 0.0);
    const Run run = simulate(chain, nothing,
                             timeSteps(2 * halfLife, 7, false),
                             {{0, rate, halfLife}}, {}, rng);
    const Sample* stopped = nullptr;
    for (const Sample& sample : run.samples) {
        if (sample.time == halfLife) stopped = &sample;
    }
    check(stopped != nullptr, "there is a sample where production stops");
    checkClose(stopped->expected[0] * la, rate / 2, 1e-10,
               "production reaches half of saturation");
    checkClose(run.samples.back().expected[0] * la, rate / 4, 1e-10,
               "and decays after it stops");

    // The daughter, against the exact solution.
    double fraction = 0.0;
    for (const ChainLink& link : chain.members()[0].links) {
        if (link.target == technetium) fraction = link.fraction;
    }
    const double ea = std::exp(-la * halfLife);
    const double eb = std::exp(-lb * halfLife);
    checkClose(stopped->expected[technetium],
               fraction * rate * ((1 - eb) / lb - (ea - eb) / (lb - la)),
               1e-10, "the daughter grows in correctly");

    // Everything ever made is still somewhere.
    double total = 0.0;
    double drawn = 0.0;
    for (std::size_t i = 0; i < chain.size(); i++) {
        total += run.samples.back().expected[i];
        drawn += run.samples.back().nuclei[i];
    }
    checkClose(total, rate * halfLife, 1e-11, "no produced nuclei are lost");
    check(std::abs(drawn - total) < 5 * std::sqrt(total),
          "the random run produces the right number");

    // Daily milking: the second collection is smaller by the decay of Mo-99.
    std::vector<double> start(chain.size(), 0.0);
    start[0] = 1e12;
    const Run milked = simulate(chain, start, timeSteps(3.5 * 86400, 50, false),
                                {}, {43, 86400.0}, rng);
    check(milked.collected.size() == 3, "collects three times in 3.5 days");
    checkClose(milked.collected[1].expected[technetium] /
                   milked.collected[0].expected[technetium],
               std::exp(-la * 86400.0), 1e-10,
               "the second collection follows the parent");
    bool emptied = false;
    for (const Sample& sample : milked.samples) {
        if (sample.time == 86400.0) emptied = sample.expected[technetium] == 0;
    }
    check(emptied, "nothing is left right after collecting");
}

void testFiles(const NuclideTable& table) {

    Scenario scenario;
    scenario.name = "Test: with a colon";
    scenario.components = {{"U-238", "1 g"}, {"Cs-137", "3.7 MBq"}};
    scenario.production = {{"Mo-99", 1.5e10, "7 d"}};
    scenario.collectElement = "Tc";
    scenario.collectInterval = "1 d";
    scenario.time = "10 d";
    scenario.logarithmic = true;
    scenario.seed = 42;
    scenario.distance = "30 cm";
    scenario.shield = "lead";
    scenario.thickness = "5 mm";

    std::stringstream file;
    writeScenario(file, scenario);
    const Scenario copy = readScenario(file);
    std::stringstream again;
    writeScenario(again, copy);
    check(file.str() == again.str() && copy.name == scenario.name &&
              copy.components.size() == 2 && copy.production[0].rate == 1.5e10,
          "a saved sample reads back the same");
    check(simulate(table, scenario, 50).samples.back().nuclei ==
              simulate(table, copy, 50).samples.back().nuclei,
          "and gives the same run");

    const auto rejects = [](const std::string& text, const std::string& what) {
        std::istringstream input(text);
        try {
            readScenario(input);
        } catch (const std::runtime_error& error) {
            check(true, what + " (" + error.what() + ")");
            return;
        }
        check(false, what);
    };
    rejects("", "rejects an empty file");
    rejects("hello", "rejects another kind of file");
    rejects("OpenDecay sample 2\n", "rejects a newer version");
    rejects("OpenDecay sample 1\ncolour: red\n", "rejects unknown settings");
    rejects("OpenDecay sample 1\ncomponent: U-238\n",
            "rejects a component without an amount");
    rejects("OpenDecay sample 1\nseed: many\n", "rejects a bad seed");

    checkThrows([&] { simulate(table, Scenario(), 10); },
                "an empty sample cannot be simulated");
    Scenario lead;
    lead.components = {{"Pb-206", "1 g"}};
    checkThrows([&] { simulate(table, lead, 10); },
                "a stable sample cannot be simulated");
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
        const NuclideTable table = NuclideTable::fromFile(DATA_FOLDER "/nuclides.csv");
        testParsing(table);
        testKnownValues(table);
        testData(table);
        testExcitedStates(table);
        testRadiation(table);
        testTransition(table);
        testGammas(table);
        testMixtures(table);
        testProduction(table);
        testFiles(table);
        testBinomial();
        testSimulation(table);
    } catch (const std::exception& error) {
        std::cout << "FAIL  unexpected error: " << error.what() << '\n';
        failures++;
    }

    std::cout << '\n' << failures << " failed\n";
    return failures == 0 ? 0 : 1;
}
