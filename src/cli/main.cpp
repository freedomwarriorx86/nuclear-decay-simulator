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
#include "nuclide.h"
#include "radiation.h"
#include "simulation.h"
#include "units.h"

namespace {

const char* const USAGE =
    "Usage: decay NUCLIDE [options]\n"
    "\n"
    "  decay C-14\n"
    "  decay Tc-99m\n"
    "  decay Rn-222 --amount 1MBq --time 5h\n"
    "  decay U-238 --amount 1g --time 10Gy --log\n"
    "\n"
    "Options:\n"
    "  --amount X   grams (1mg), activity (3.7MBq, 1uCi) or nuclei (1e6)\n"
    "               default: 1000000 nuclei\n"
    "  --time X     how long to simulate (90min, 8d, 5ky)\n"
    "               default: five half-lives\n"
    "  --steps N    number of time steps, default 200\n"
    "  --log        space the time steps logarithmically\n"
    "  --seed N     repeat an earlier run\n"
    "  --out FILE   where to write the data, default simulation.csv\n"
    "  --chain      only show the decay chain\n"
    "  --data FILE  use another nuclide table\n"
    "  --help       show this text\n";

struct Options {
    std::string nuclide;
    std::string amount = "1000000";
    std::string time;
    std::string output = "simulation.csv";
    std::string data = NUCLIDE_DATA_FILE;
    int steps = 200;
    bool logarithmic = false;
    bool chainOnly = false;
    bool help = false;
    std::uint64_t seed = 0;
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

    Options options;
    options.seed = std::random_device{}();

    for (int i = 1; i < argc; i++) {

        const std::string argument = argv[i];
        const auto value = [&]() -> std::string {
            if (i + 1 >= argc) {
                throw std::invalid_argument(argument + " needs a value");
            }
            return argv[++i];
        };

        if (argument == "--amount") options.amount = value();
        else if (argument == "--time") options.time = value();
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
            options.seed = parseWhole(argument, value(), UINT64_MAX);
        }
        else if (argument == "--log") options.logarithmic = true;
        else if (argument == "--chain") options.chainOnly = true;
        else if (argument == "--help" || argument == "-h") options.help = true;
        else if (argument[0] == '-') {
            throw std::invalid_argument("unknown option " + argument);
        }
        else if (options.nuclide.empty()) options.nuclide = argument;
        else throw std::invalid_argument("only one nuclide at a time");
    }

    return options;
}

std::vector<double> timeSteps(double duration, int steps, bool logarithmic) {

    std::vector<double> times{0.0};
    for (int i = 1; i <= steps; i++) {
        const double part = static_cast<double>(i) / steps;
        // The logarithmic scale covers nine powers of ten.
        times.push_back(logarithmic
                            ? duration * std::pow(10.0, 9.0 * (part - 1.0))
                            : duration * part);
    }
    return times;
}

std::string halfLifeText(const ChainMember& member) {

    if (member.nuclide == nullptr) return "products not tracked";
    if (member.nuclide->stable) return "stable";
    if (member.decayConstant == 0.0) return "half-life not measured";

    const std::string& limit = member.nuclide->limit;
    std::string sign;
    if (limit == "GT" || limit == "GE") sign = "> ";
    if (limit == "LT" || limit == "LE") sign = "< ";
    if (limit == "AP") sign = "~ ";
    return sign + formatTime(member.nuclide->halfLife);
}

void printChain(const DecayChain& chain) {

    for (const ChainMember& member : chain.members()) {
        std::cout << "  " << std::left << std::setw(10) << member.name
                  << std::setw(24) << halfLifeText(member);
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

void exportCSV(const std::string& path, const DecayChain& chain,
               const std::vector<Sample>& samples) {

    std::ofstream file(path);
    file << std::setprecision(10) << "Time_s";
    for (const ChainMember& member : chain.members()) {
        file << ',' << member.name << ',' << member.name << "_expected,"
             << member.name << "_Bq";
    }
    file << ",Alpha_W,Beta_W,Gamma_W,"
            "Alpha_W_expected,Beta_W_expected,Gamma_W_expected\n";

    for (const Sample& sample : samples) {
        file << sample.time;
        for (std::size_t i = 0; i < chain.size(); i++) {
            file << ',' << sample.nuclei[i] << ',' << sample.expected[i] << ','
                 << chain.members()[i].decayConstant * sample.nuclei[i];
        }
        for (const auto* nuclei : {&sample.nuclei, &sample.expected}) {
            const RadiatedPower power = radiatedPower(chain, *nuclei);
            file << ',' << power.alpha << ',' << power.beta << ','
                 << power.gamma;
        }
        file << '\n';
    }

    file.close();
    if (!file) throw std::runtime_error("could not write " + path);
}

void run(const Options& options) {

    const NuclideTable table = NuclideTable::fromFile(options.data);
    const Nuclide& parent = table.parse(options.nuclide);
    const DecayChain chain(table, parent);

    std::cout << "Decay chain of " << parent.name() << ":\n\n";
    printChain(chain);
    if (options.chainOnly) return;

    if (!parent.decaysMeasurably()) {
        std::cout << '\n' << parent.name()
                  << " does not decay, so there is nothing to simulate.\n";
        return;
    }

    const double nuclei = parseAmount(options.amount, parent);
    if (nuclei < 1.0) {
        throw std::invalid_argument("\"" + options.amount +
                                    "\" is less than one nucleus");
    }
    const double duration = options.time.empty() ? 5.0 * parent.halfLife
                                                 : parseTime(options.time);

    std::mt19937_64 rng(options.seed);
    const std::vector<Sample> samples = simulate(
        chain, nuclei,
        timeSteps(duration, options.steps, options.logarithmic), rng);

    std::cout << "\nStart: " << std::setprecision(6) << samples[0].nuclei[0]
              << " nuclei of " << parent.name() << ", "
              << formatActivity(parent.decayConstant() * samples[0].nuclei[0])
              << "\nSeed: " << options.seed << '\n';
    printResult(chain, samples.back());
    printPower(chain, samples.front(), samples.back());

    exportCSV(options.output, chain, samples);
    std::cout << "\nData written to " << options.output << '\n';
}

}  // namespace

int main(int argc, char* argv[]) {

    try {
        const Options options = parseOptions(argc, argv);
        if (options.help || options.nuclide.empty()) {
            (options.help ? std::cout : std::cerr) << USAGE;
            return options.help ? 0 : 1;
        }
        run(options);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }

    return 0;
}
