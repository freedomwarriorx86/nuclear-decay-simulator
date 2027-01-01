// Command line front end. All the physics is in src/core.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "decay_chain.h"
#include "export.h"
#include "gamma.h"
#include "nuclide.h"
#include "radiation.h"
#include "scenario.h"
#include "simulation.h"
#include "units.h"

namespace {

const char* const USAGE =
    "Usage: decay NUCLIDE [options]\n"
    "       decay --open FILE [options]\n"
    "\n"
    "  decay C-14\n"
    "  decay Tc-99m\n"
    "  decay Rn-222 --amount 1MBq --time 5h\n"
    "  decay U-238 --amount 1g --time 10Gy --log\n"
    "  decay Cs-137 --amount 1MBq --distance 30cm --shield lead 1cm\n"
    "\n"
    "Options:\n"
    "  --amount X   grams (1mg), activity (3.7MBq, 1uCi) or nuclei (1e6)\n"
    "               default: 1000000 nuclei\n"
    "  --add N X    add another isotope: --add U-235 7mg\n"
    "  --time X     how long to simulate (90min, 8d, 5ky)\n"
    "               default: five half-lives\n"
    "  --steps N    number of time steps, default 200\n"
    "  --log        space the time steps logarithmically\n"
    "  --seed N     repeat an earlier run\n"
    "  --distance X where to calculate the gamma dose rate, default 1m\n"
    "  --shield M X water, aluminium, concrete, iron or lead, and how thick\n"
    "  --open FILE  read a sample that was saved (.opendecay)\n"
    "  --save FILE  save this sample\n"
    "  --out FILE   where to write the data, default simulation.csv\n"
    "  --chain      only show the decay chain\n"
    "  --data DIR   folder with the nuclide data\n"
    "  --help       show this text\n";

struct Options {
    Scenario scenario;
    std::string open;
    std::string save;
    std::string output = "simulation.csv";
    std::string data;
    int steps = 200;
    bool chainOnly = false;
    bool help = false;
};

std::uint64_t parseWhole(const std::string& option, const std::string& text,
                         std::uint64_t largest) {

    const bool digits = !text.empty() &&
        text.find_first_not_of("0123456789") == std::string::npos;
    try {
        if (digits) {
            const std::uint64_t value = std::stoull(text);
            if (value <= largest) return value;
        }
    } catch (const std::out_of_range&) {
        // Reported below.
    }
    throw std::invalid_argument(option + " needs a whole number up to " +
                                std::to_string(largest));
}

Options parseOptions(int argc, char* argv[]) {

    // The file comes first, so that the other options can change what is in it.
    Options options;
    Scenario& scenario = options.scenario;
    scenario.seed = std::random_device{}();
    for (int i = 1; i + 1 < argc; i++) {
        if (std::string(argv[i]) == "--open") {
            options.open = argv[i + 1];
            scenario = openScenario(options.open);
        }
    }

    std::string nuclide;
    std::string amount;
    std::vector<Component> added;

    for (int i = 1; i < argc; i++) {

        const std::string argument = argv[i];
        const auto value = [&]() -> std::string {
            if (i + 1 >= argc) {
                throw std::invalid_argument(argument + " needs a value");
            }
            return argv[++i];
        };

        if (argument == "--amount") amount = value();
        else if (argument == "--add") {
            const std::string name = value();
            added.push_back({name, value()});
        }
        else if (argument == "--time") scenario.time = value();
        else if (argument == "--distance") scenario.distance = value();
        else if (argument == "--shield") {
            scenario.shield = value();
            scenario.thickness = value();
        }
        else if (argument == "--open") value();
        else if (argument == "--save") options.save = value();
        else if (argument == "--out") options.output = value();
        else if (argument == "--data") options.data = value();
        else if (argument == "--steps") {
            options.steps =
                static_cast<int>(parseWhole(argument, value(), 1000000));
            if (options.steps == 0) {
                throw std::invalid_argument("--steps must be at least 1");
            }
        }
        else if (argument == "--seed") {
            scenario.seed = parseWhole(argument, value(), UINT64_MAX);
        }
        else if (argument == "--log") scenario.logarithmic = true;
        else if (argument == "--chain") options.chainOnly = true;
        else if (argument == "--help" || argument == "-h") options.help = true;
        else if (argument[0] == '-') {
            throw std::invalid_argument("unknown option " + argument);
        }
        else if (nuclide.empty()) nuclide = argument;
        else {
            throw std::invalid_argument(
                "only one nuclide at a time; use --add for more");
        }
    }

    if (!nuclide.empty()) {
        if (!options.open.empty()) {
            throw std::invalid_argument(
                "use --add to add an isotope to a saved sample");
        }
        scenario.components = {{nuclide, amount.empty() ? "1000000" : amount}};
        scenario.name = nuclide;
    } else if (!amount.empty()) {
        throw std::invalid_argument("--amount needs a nuclide");
    }
    scenario.components.insert(scenario.components.end(), added.begin(),
                               added.end());
    return options;
}

// Next to the program if it was installed, or else in the source folder.
std::string dataFolder(const Options& options, const char* program) {

    if (!options.data.empty()) return options.data;
    const std::string path = program;
    const std::size_t slash = path.find_last_of("/\\");
    const std::string folder =
        slash == std::string::npos ? "." : path.substr(0, slash);
    for (const std::string& place :
         {folder + "/data", folder + "/../share/opendecay/data"}) {
        if (std::ifstream(place + "/nuclides.csv")) return place;
    }
    return DATA_FOLDER;
}

void printChain(const DecayChain& chain) {

    for (const ChainMember& member : chain.members()) {
        std::cout << "  " << std::left << std::setw(10) << member.name
                  << std::setw(24) << describeHalfLife(member.nuclide);
        for (std::size_t i = 0; i < member.links.size(); i++) {
            const ChainLink& link = member.links[i];
            std::cout << (i > 0 ? ", " : "") << link.mode << " to "
                      << chain.members()[link.target].name;
            if (member.links.size() > 1) {
                std::cout << " (" << std::setprecision(4)
                          << link.fraction * 100.0 << "%)";
            }
        }
        std::cout << '\n';
    }
}

void printResult(const DecayChain& chain, const Sample& sample) {

    std::cout << "\nAfter " << formatTime(sample.time) << ":\n\n  "
              << std::left << std::setw(10) << "" << std::right
              << std::setw(14) << "simulated" << std::setw(14) << "expected"
              << std::setw(14) << "activity" << '\n';

    for (std::size_t i = 0; i < chain.size(); i++) {
        const ChainMember& member = chain.members()[i];
        std::cout << "  " << std::left << std::setw(10) << member.name
                  << std::right << std::setprecision(6)
                  << std::setw(14) << sample.nuclei[i]
                  << std::setw(14) << sample.expected[i] << std::setw(14)
                  << (member.decayConstant > 0.0
                          ? formatActivity(member.decayConstant *
                                           sample.nuclei[i])
                          : "-")
                  << '\n';
    }
}

void printPower(const DecayChain& chain, const Sample& first,
                const Sample& last) {

    // The exact averages: a short-lived member can be missing from a single
    // moment of the simulation and still give off a lot of energy.
    const RadiatedPower start = radiatedPower(chain, first.expected);
    const RadiatedPower end = radiatedPower(chain, last.expected);

    std::cout << "\nAverage radiated power, without neutrinos:\n\n  "
              << std::left << std::setw(10) << "" << std::right
              << std::setw(14) << "at the start" << std::setw(14)
              << "at the end" << '\n';

    const auto row = [](const std::string& name, double before, double after) {
        std::cout << "  " << std::left << std::setw(10) << name << std::right
                  << std::setw(14) << formatPower(before)
                  << std::setw(14) << formatPower(after) << '\n';
    };
    row("alpha", start.alpha, end.alpha);
    row("beta", start.beta, end.beta);
    row("gamma", start.gamma, end.gamma);
    row("total", start.total(), end.total());

    std::vector<std::string> notes = missingPower(chain, first.expected);
    for (const std::string& note : missingPower(chain, last.expected)) {
        if (std::find(notes.begin(), notes.end(), note) == notes.end()) {
            notes.push_back(note);
        }
    }
    for (const std::string& note : notes) {
        std::cout << "  Too low: " << note << ".\n";
    }
}

void printDose(const DecayChain& chain, const std::string& folder,
               const Scenario& scenario, const Sample& first,
               const Sample& last) {

    const GammaTable gammas = GammaTable::fromFile(folder + "/gammas.csv");
    const MaterialTable materials =
        MaterialTable::fromFiles(folder + "/attenuation.csv",
                                 folder + "/buildup.csv");
    Geometry geometry;
    geometry.distance = parseLength(scenario.distance);
    if (!scenario.shield.empty()) {
        geometry.shield = scenario.shield;
        geometry.thickness = parseLength(scenario.thickness);
    }

    std::cout << "\nGamma dose rate in air at " << scenario.distance;
    if (!scenario.shield.empty()) {
        std::cout << " behind " << scenario.thickness << " of "
                  << scenario.shield;
    }
    std::cout << ", not for safety:\n\n";

    const auto row = [&](const char* name, const Sample& sample) {
        GammaDose total;
        for (std::size_t i = 0; i < chain.size(); i++) {
            const ChainMember& member = chain.members()[i];
            const GammaDose dose = gammaDose(gammas.lines(member.nuclide),
                                             materials, geometry);
            const double activity = member.decayConstant * sample.expected[i];
            total.direct += activity * dose.direct;
            total.withScatter += activity * dose.withScatter;
        }
        std::cout << "  " << std::left << std::setw(14) << name
                  << formatDoseRate(total.direct);
        if (total.withScatter > total.direct) {
            std::cout << ", about " << formatDoseRate(total.withScatter)
                      << " with scatter";
        }
        std::cout << '\n';
    };
    row("at the start", first);
    row("at the end", last);
}

void printCollected(const DecayChain& chain,
                    const std::vector<Collected>& collected) {

    std::cout << "\nCollected:\n\n";
    for (const Collected& taken : collected) {
        double activity = 0.0;
        for (std::size_t i = 0; i < chain.size(); i++) {
            activity += chain.members()[i].decayConstant * taken.nuclei[i];
        }
        std::cout << "  " << std::left << std::setw(14)
                  << formatTime(taken.time) << formatActivity(activity) << '\n';
    }
}

void run(const Options& options, const char* program) {

    const Scenario& scenario = options.scenario;
    const std::string folder = dataFolder(options, program);
    const NuclideTable table =
        NuclideTable::fromFile(folder + "/nuclides.csv");

    if (!options.save.empty()) {
        saveScenario(options.save, scenario);
        std::cout << "Sample saved to " << options.save << "\n\n";
    }

    std::vector<const Nuclide*> parents;
    bool decays = false;
    for (const Component& part : scenario.components) {
        parents.push_back(&table.parse(part.nuclide));
    }
    for (const Production& made : scenario.production) {
        parents.push_back(&table.parse(made.nuclide));
    }
    for (const Nuclide* parent : parents) {
        decays = decays || parent->decaysMeasurably();
    }

    std::cout << "Decay chain";
    for (std::size_t i = 0; i < parents.size(); i++) {
        std::cout << (i == 0 ? " of " : ", ") << parents[i]->name();
    }
    std::cout << ":\n\n";
    printChain(DecayChain(table, parents));
    if (options.chainOnly) return;

    if (!decays) {
        std::cout << "\nNothing here decays, so there is nothing to "
                     "simulate.\n";
        return;
    }

    const Result result = simulate(table, scenario, options.steps);
    const DecayChain& chain = result.chain;
    const Sample& first = result.samples.front();
    const Sample& last = result.samples.back();

    std::cout << "\nStart:\n\n";
    for (std::size_t i = 0; i < scenario.components.size(); i++) {
        const std::size_t member = chain.parents()[i];
        std::cout << "  " << std::setprecision(6) << first.nuclei[member]
                  << " nuclei of " << parents[i]->name() << ", "
                  << formatActivity(parents[i]->decayConstant() *
                                    first.nuclei[member]) << '\n';
    }
    for (const Production& made : scenario.production) {
        std::cout << "  " << made.rate << " nuclei of " << made.nuclide
                  << " made per second for " << made.time << '\n';
    }
    std::cout << "\nSeed: " << scenario.seed << '\n';

    printResult(chain, last);
    printPower(chain, first, last);
    printDose(chain, folder, scenario, first, last);
    if (!result.collected.empty()) printCollected(chain, result.collected);

    exportCSV(options.output, chain, result.samples);
    std::cout << "\nData written to " << options.output << '\n';
}

}  // namespace

int main(int argc, char* argv[]) {

    try {
        const Options options = parseOptions(argc, argv);
        if (options.help || (options.scenario.components.empty() &&
                             options.scenario.production.empty())) {
            (options.help ? std::cout : std::cerr) << USAGE;
            return options.help ? 0 : 1;
        }
        run(options, argv[0]);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }

    return 0;
}
