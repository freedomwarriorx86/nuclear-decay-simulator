#include "nuclide.h"

#include <cmath>
#include <fstream>
#include <regex>
#include <sstream>
#include <stdexcept>

namespace {

// Keeps empty fields, including one at the end.
std::vector<std::string> split(const std::string& text, char separator) {

    std::vector<std::string> parts;
    std::size_t start = 0;

    while (true) {
        const std::size_t end = text.find(separator, start);
        parts.push_back(text.substr(start, end - start));
        if (end == std::string::npos) return parts;
        start = end + 1;
    }
}

// Not std::tolower: in a Turkish locale that does not turn I into i, which
// would break iodine, indium and iridium.
std::string lowerCase(std::string text) {
    for (char& c : text) {
        if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
    }
    return text;
}

// "B->7:14=0.9", "B->43:99:1=0.9" for an excited daughter, or "SF>=0.03"
// without a tracked daughter.
DecayMode parseDecay(const std::string& text) {

    const std::size_t arrow = text.find('>');
    const std::size_t equals = text.find('=', arrow);
    if (arrow == std::string::npos || equals == std::string::npos) {
        throw std::invalid_argument("bad decay mode: " + text);
    }

    DecayMode mode;
    mode.name = text.substr(0, arrow);
    mode.fraction = std::stod(text.substr(equals + 1));

    const std::string target = text.substr(arrow + 1, equals - arrow - 1);
    if (!target.empty()) {
        const std::vector<std::string> numbers = split(target, ':');
        mode.z = std::stoi(numbers.at(0));
        mode.a = std::stoi(numbers.at(1));
        if (numbers.size() > 2) mode.state = std::stoi(numbers[2]);
    }

    return mode;
}

Nuclide parseLine(const std::string& line) {

    const std::vector<std::string> fields = split(line, ',');
    if (fields.size() != 11) {
        throw std::invalid_argument("expected 11 columns");
    }

    Nuclide nuclide;
    nuclide.z = std::stoi(fields[0]);
    nuclide.a = std::stoi(fields[1]);
    nuclide.state = std::stoi(fields[2]);
    nuclide.symbol = fields[3];
    nuclide.stable = fields[4] == "stable";
    if (!nuclide.stable && !fields[4].empty()) {
        nuclide.halfLife = std::stod(fields[4]);
    }
    nuclide.limit = fields[5];
    if (!fields[6].empty()) nuclide.atomicMass = std::stod(fields[6]);
    if (!fields[7].empty()) {
        nuclide.energy = {true, std::stod(fields[7]), std::stod(fields[8]),
                          std::stod(fields[9])};
    }
    if (!fields[10].empty()) {
        for (const std::string& decay : split(fields[10], ';')) {
            nuclide.decays.push_back(parseDecay(decay));
        }
    }

    return nuclide;
}

}  // namespace

std::string Nuclide::name() const {
    std::string text = symbol + "-" + std::to_string(a);
    if (state > 0) text += "m";
    if (state > 1) text += std::to_string(state);
    return text;
}

double Nuclide::decayConstant() const {
    return decaysMeasurably() ? std::log(2.0) / halfLife : 0.0;
}

NuclideTable NuclideTable::fromFile(const std::string& path) {

    std::ifstream file(path);
    if (!file) {
        throw std::runtime_error("cannot open nuclide data: " + path);
    }
    return fromStream(file);
}

NuclideTable NuclideTable::fromStream(std::istream& input) {

    NuclideTable table;
    std::string line;
    bool headerSeen = false;

    for (int number = 1; std::getline(input, line); number++) {

        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        if (!headerSeen) {
            headerSeen = true;
            continue;
        }

        try {
            Nuclide nuclide = parseLine(line);
            table.elements_[lowerCase(nuclide.symbol)] = nuclide.z;
            const Key key{nuclide.z, nuclide.a, nuclide.state};
            table.nuclides_[key] = std::move(nuclide);
        } catch (const std::logic_error& error) {
            throw std::runtime_error("nuclide data, line " +
                                     std::to_string(number) + ": " +
                                     error.what());
        }
    }

    if (table.nuclides_.empty()) {
        throw std::runtime_error("nuclide data is empty");
    }
    return table;
}

const Nuclide* NuclideTable::find(int z, int a, int state) const {
    const auto found = nuclides_.find({z, a, state});
    return found == nuclides_.end() ? nullptr : &found->second;
}

const Nuclide& NuclideTable::parse(const std::string& text) const {

    // Symbol first (Tc-99m) or number first (99mTc).
    static const std::regex symbolFirst("([a-z]+)-?([0-9]{1,3})(m[1-9]?)?");
    static const std::regex numberFirst("([0-9]{1,3})(m[1-9]?)?-?([a-z]+)");

    const std::string plain = lowerCase(text);
    std::smatch match;
    std::string symbol;
    std::string number;
    std::string excited;

    if (std::regex_match(plain, match, symbolFirst)) {
        symbol = match[1];
        number = match[2];
        excited = match[3];
    } else if (std::regex_match(plain, match, numberFirst)) {
        number = match[1];
        excited = match[2];
        symbol = match[3];
        // In "99Mo" the m belongs to the element, in "99mTc" it does not.
        if (excited == "m" && elements_.count("m" + symbol) > 0) {
            symbol = "m" + symbol;
            excited.clear();
        }
    } else {
        throw std::invalid_argument(
            "\"" + text + "\" is not a nuclide; write it like U-238 or Tc-99m");
    }

    const auto element = elements_.find(symbol);
    if (element == elements_.end()) {
        throw std::invalid_argument("unknown element in \"" + text + "\"");
    }

    int state = 0;
    if (!excited.empty()) state = excited.size() > 1 ? excited[1] - '0' : 1;

    const Nuclide* nuclide = find(element->second, std::stoi(number), state);
    if (nuclide == nullptr) {
        throw std::invalid_argument("no data for " + text);
    }
    return *nuclide;
}

int NuclideTable::parseElement(const std::string& symbol) const {
    const auto element = elements_.find(lowerCase(symbol));
    if (element == elements_.end()) {
        throw std::invalid_argument("\"" + symbol + "\" is not an element");
    }
    return element->second;
}
