#include "scenario.h"

#include <algorithm>
#include <fstream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "units.h"

namespace {

const char* const HEADER = "OpenDecay sample ";
constexpr int VERSION = 1;

std::string trimmed(const std::string& text) {
    const std::size_t first = text.find_first_not_of(" \t\r");
    if (first == std::string::npos) return "";
    return text.substr(first, text.find_last_not_of(" \t\r") - first + 1);
}

std::vector<std::string> fields(const std::string& text, std::size_t count) {
    std::vector<std::string> parts;
    std::istringstream stream(text);
    for (std::string part; std::getline(stream, part, ',');) {
        parts.push_back(trimmed(part));
    }
    if (parts.size() != count) {
        throw std::invalid_argument("expected " + std::to_string(count) +
                                    " values separated by commas");
    }
    return parts;
}

double parseRate(const std::string& text) {
    std::istringstream stream(text);
    double rate = 0.0;
    std::string per;
    std::string second;
    if (!(stream >> rate >> per >> second) || per != "per" ||
        second != "second" || !(rate > 0.0)) {
        throw std::invalid_argument("a rate looks like \"1e9 per second\"");
    }
    return rate;
}

void readSetting(Scenario& scenario, const std::string& key,
                 const std::string& value) {

    if (key == "name") scenario.name = value;
    else if (key == "component") {
        const auto parts = fields(value, 2);
        scenario.components.push_back({parts[0], parts[1]});
    }
    else if (key == "produce") {
        const auto parts = fields(value, 3);
        scenario.production.push_back(
            {parts[0], parseRate(parts[1]), parts[2]});
    }
    else if (key == "collect") {
        const auto parts = fields(value, 2);
        scenario.collectElement = parts[0];
        scenario.collectInterval = parts[1];
    }
    else if (key == "time") scenario.time = value;
    else if (key == "scale") {
        if (value != "linear" && value != "logarithmic") {
            throw std::invalid_argument("scale is linear or logarithmic");
        }
        scenario.logarithmic = value == "logarithmic";
    }
    else if (key == "seed") {
        if (value.empty() || value.size() > 18 ||
            value.find_first_not_of("0123456789") != std::string::npos) {
            throw std::invalid_argument("a seed is a whole number");
        }
        scenario.seed = std::stoull(value);
    }
    else if (key == "distance") scenario.distance = value;
    else if (key == "shield") {
        const auto parts = fields(value, 2);
        scenario.shield = parts[0];
        scenario.thickness = parts[1];
    }
    else throw std::invalid_argument("unknown setting \"" + key + "\"");
}

}  // namespace

Scenario readScenario(std::istream& input) {

    std::string line;
    std::getline(input, line);
    line = trimmed(line);
    if (line.rfind(HEADER, 0) != 0) {
        throw std::runtime_error("this is not an OpenDecay file");
    }
    if (line != HEADER + std::to_string(VERSION)) {
        throw std::runtime_error(
            "this file was made by a newer version of OpenDecay");
    }

    Scenario scenario;
    for (int number = 2; std::getline(input, line); number++) {

        line = trimmed(line);
        if (line.empty() || line[0] == '#') continue;

        try {
            const std::size_t colon = line.find(':');
            if (colon == std::string::npos) {
                throw std::invalid_argument("expected \"setting: value\"");
            }
            readSetting(scenario, trimmed(line.substr(0, colon)),
                        trimmed(line.substr(colon + 1)));
        } catch (const std::logic_error& error) {
            throw std::runtime_error("line " + std::to_string(number) + ": " +
                                     error.what());
        }
    }
    return scenario;
}

Scenario openScenario(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open " + path);
    return readScenario(file);
}

void writeScenario(std::ostream& output, const Scenario& scenario) {

    output << HEADER << VERSION << '\n';
    if (!scenario.name.empty()) output << "name: " << scenario.name << '\n';
    for (const Component& part : scenario.components) {
        output << "component: " << part.nuclide << ", " << part.amount << '\n';
    }
    for (const Production& made : scenario.production) {
        std::ostringstream rate;
        rate.precision(12);
        rate << made.rate;
        output << "produce: " << made.nuclide << ", " << rate.str()
               << " per second, " << made.time << '\n';
    }
    if (!scenario.collectElement.empty()) {
        output << "collect: " << scenario.collectElement << ", "
               << scenario.collectInterval << '\n';
    }
    if (!scenario.time.empty()) output << "time: " << scenario.time << '\n';
    output << "scale: " << (scenario.logarithmic ? "logarithmic" : "linear")
           << "\nseed: " << scenario.seed
           << "\ndistance: " << scenario.distance << '\n';
    if (!scenario.shield.empty()) {
        output << "shield: " << scenario.shield << ", " << scenario.thickness
               << '\n';
    }
}

void saveScenario(const std::string& path, const Scenario& scenario) {
    std::ofstream file(path);
    writeScenario(file, scenario);
    file.close();
    if (!file) throw std::runtime_error("could not write " + path);
}

double defaultTime(const NuclideTable& table, const Scenario& scenario) {

    double longest = 0.0;
    for (const Component& part : scenario.components) {
        longest = std::max(longest, table.parse(part.nuclide).halfLife);
    }
    for (const Production& made : scenario.production) {
        longest = std::max(longest, table.parse(made.nuclide).halfLife);
    }
    if (longest == 0.0) {
        throw std::invalid_argument("nothing in this sample decays");
    }
    return 5.0 * longest;
}

Result simulate(const NuclideTable& table, const Scenario& scenario,
                int steps) {

    std::vector<const Nuclide*> parents;
    std::vector<double> amounts;

    for (const Component& part : scenario.components) {
        const Nuclide& nuclide = table.parse(part.nuclide);
        const double nuclei = parseAmount(part.amount, nuclide);
        if (nuclei < 1.0) {
            throw std::invalid_argument(part.amount + " of " + nuclide.name() +
                                        " is less than one nucleus");
        }
        parents.push_back(&nuclide);
        amounts.push_back(nuclei);
    }
    for (const Production& made : scenario.production) {
        if (!(made.rate > 0.0)) {
            throw std::invalid_argument("the production rate must be above 0");
        }
        parents.push_back(&table.parse(made.nuclide));
    }

    // Says so if the sample is empty or if nothing in it decays.
    DecayChain chain(table, parents);
    const double usual = defaultTime(table, scenario);
    const double duration =
        scenario.time.empty() ? usual : parseTime(scenario.time);

    std::vector<double> start(chain.size(), 0.0);
    for (std::size_t i = 0; i < amounts.size(); i++) {
        start[chain.parents()[i]] += amounts[i];
    }

    std::vector<Source> sources;
    for (std::size_t i = 0; i < scenario.production.size(); i++) {
        const Production& made = scenario.production[i];
        sources.push_back({chain.parents()[amounts.size() + i], made.rate,
                           parseTime(made.time)});
    }

    Harvest harvest;
    if (!scenario.collectElement.empty()) {
        harvest.element = table.parseElement(scenario.collectElement);
        harvest.interval = parseTime(scenario.collectInterval);
    }

    std::mt19937_64 rng(scenario.seed);
    Run run = simulate(chain, start,
                       timeSteps(duration, steps, scenario.logarithmic),
                       sources, harvest, rng);
    return {std::move(chain), std::move(run.samples),
            std::move(run.collected)};
}
