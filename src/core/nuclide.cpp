#include "nuclide.h"

#include <cctype>
#include <cmath>
#include <fstream>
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

std::string lowerCase(std::string text) {
    for (char& c : text) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return text;
}

// "B->7:14=0.9" or, without a tracked daughter, "SF>=0.03"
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
    }

    return mode;
}

Nuclide parseLine(const std::string& line) {

    const std::vector<std::string> fields = split(line, ',');
    if (fields.size() != 7) {
        throw std::invalid_argument("expected 7 columns");
    }

    Nuclide nuclide;
    nuclide.z = std::stoi(fields[0]);
    nuclide.a = std::stoi(fields[1]);
    nuclide.symbol = fields[2];
    nuclide.stable = fields[3] == "stable";
    if (!nuclide.stable && !fields[3].empty()) {
        nuclide.halfLife = std::stod(fields[3]);
    }
    nuclide.limit = fields[4];
    if (!fields[5].empty()) nuclide.atomicMass = std::stod(fields[5]);
    if (!fields[6].empty()) {
        for (const std::string& decay : split(fields[6], ';')) {
            nuclide.decays.push_back(parseDecay(decay));
        }
    }

    return nuclide;
}

}  // namespace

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
            const std::pair<int, int> key{nuclide.z, nuclide.a};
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

const Nuclide* NuclideTable::find(int z, int a) const {
    const auto found = nuclides_.find({z, a});
    return found == nuclides_.end() ? nullptr : &found->second;
}

const Nuclide& NuclideTable::parse(const std::string& text) const {

    std::string letters;
    std::string digits;
    bool valid = true;

    // "99mTc" or "Tc-99m": the m marks an excited (metastable) state.
    std::string plain = lowerCase(text);
    bool metastable = false;
    const std::size_t lastDigit = plain.find_last_of("0123456789");
    if (lastDigit != std::string::npos && lastDigit + 1 < plain.size() &&
        plain[lastDigit + 1] == 'm') {
        const std::string rest = plain.substr(lastDigit + 2);
        const bool leading =
            std::isdigit(static_cast<unsigned char>(plain[0])) != 0;
        // "238md" is not metastable, but "99mtc" is.
        if (leading ? (elements_.count("m" + rest) == 0 &&
                       elements_.count(rest) > 0)
                    : rest.empty()) {
            metastable = true;
        }
    }
    if (metastable) {
        throw std::invalid_argument(
            text + ": metastable states are not supported yet, "
                   "only ground states");
    }

    for (char c : plain) {
        const unsigned char u = static_cast<unsigned char>(c);
        if (std::isdigit(u)) digits += c;
        else if (std::isalpha(u)) letters += c;
        else if (c != '-') valid = false;
    }

    if (!valid || letters.empty() || digits.empty() || digits.size() > 3) {
        throw std::invalid_argument("\"" + text +
                                    "\" is not a nuclide; write it like U-238");
    }

    const auto element = elements_.find(letters);
    if (element == elements_.end()) {
        throw std::invalid_argument("unknown element in \"" + text + "\"");
    }

    const Nuclide* nuclide = find(element->second, std::stoi(digits));
    if (nuclide == nullptr) {
        throw std::invalid_argument("no data for " + text);
    }
    return *nuclide;
}
