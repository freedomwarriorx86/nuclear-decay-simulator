#include "gamma.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <sstream>
#include <stdexcept>

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr double JOULES_PER_KEV = 1.602176634e-16;

std::ifstream open(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open data: " + path);
    return file;
}

// Calls `read` with the fields of every line after the header.
void readTable(std::istream& input, const std::string& what, std::size_t count,
               const std::function<void(const std::vector<std::string>&)>& read) {

    std::string line;
    bool headerSeen = false;

    for (int number = 1; std::getline(input, line); number++) {

        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        if (!headerSeen) {
            headerSeen = true;
            continue;
        }

        std::vector<std::string> fields;
        std::istringstream stream(line);
        for (std::string field; std::getline(stream, field, ',');) {
            fields.push_back(field);
        }
        try {
            if (fields.size() != count) {
                throw std::invalid_argument("wrong number of columns");
            }
            read(fields);
        } catch (const std::logic_error& error) {
            throw std::runtime_error(what + ", line " + std::to_string(number) +
                                     ": " + error.what());
        }
    }
    if (!headerSeen) throw std::runtime_error(what + " is empty");
}

}  // namespace

GammaTable GammaTable::fromFile(const std::string& path) {
    std::ifstream file = open(path);
    return fromStream(file);
}

GammaTable GammaTable::fromStream(std::istream& input) {

    GammaTable table;
    readTable(input, "gamma data", 4, [&](const auto& fields) {
        std::vector<GammaLine>& lines =
            table.lines_[{std::stoi(fields[0]), std::stoi(fields[1]),
                          std::stoi(fields[2])}];
        std::istringstream stream(fields[3]);
        for (std::string pair; std::getline(stream, pair, ';');) {
            const std::size_t colon = pair.find(':');
            if (colon == std::string::npos) {
                throw std::invalid_argument("bad line: " + pair);
            }
            lines.push_back({std::stod(pair.substr(0, colon)),
                             std::stod(pair.substr(colon + 1))});
        }
    });
    return table;
}

const std::vector<GammaLine>& GammaTable::lines(const Nuclide* nuclide) const {
    static const std::vector<GammaLine> none;
    if (nuclide == nullptr) return none;
    const auto found = lines_.find({nuclide->z, nuclide->a, nuclide->state});
    return found == lines_.end() ? none : found->second;
}

MaterialTable MaterialTable::fromFile(const std::string& path) {
    std::ifstream file = open(path);
    return fromStream(file);
}

MaterialTable MaterialTable::fromStream(std::istream& input) {

    MaterialTable table;
    readTable(input, "material data", 5, [&](const auto& fields) {
        Material& material = table.materials_[fields[0]];
        const double grams = std::stod(fields[1]);
        material.density = grams * 1000.0;
        // cm2/g times g/cm3 is per centimeter.
        const double perMeter = grams * 100.0;
        material.points.push_back({std::stod(fields[2]),
                                   {std::stod(fields[3]) * perMeter,
                                    std::stod(fields[4]) * perMeter}});
    });
    return table;
}

const MaterialTable::Material& MaterialTable::material(
    const std::string& name) const {
    const auto found = materials_.find(name);
    if (found == materials_.end()) {
        throw std::invalid_argument("unknown material \"" + name + "\"");
    }
    return found->second;
}

double MaterialTable::density(const std::string& name) const {
    return material(name).density;
}

Attenuation MaterialTable::at(const std::string& name, double energy) const {

    const std::vector<Point>& points = material(name).points;
    if (energy <= points.front().energy) return points.front().attenuation;
    if (energy >= points.back().energy) return points.back().attenuation;

    // The first point above the energy. Edges are in the table twice, and
    // this lands on the right side of them.
    const auto above = std::upper_bound(
        points.begin(), points.end(), energy,
        [](double value, const Point& point) { return value < point.energy; });
    const Point& high = *above;
    const Point& low = *(above - 1);
    const double share = std::log(energy / low.energy) /
                         std::log(high.energy / low.energy);
    const auto between = [share](double x, double y) {
        return std::exp(std::log(x) * (1.0 - share) + std::log(y) * share);
    };
    return {between(low.attenuation.total, high.attenuation.total),
            between(low.attenuation.absorbed, high.attenuation.absorbed)};
}

double transmission(const MaterialTable& materials, const Geometry& geometry,
                    double energy) {
    if (geometry.shield.empty()) return 1.0;
    return std::exp(-materials.at(geometry.shield, energy).total *
                    geometry.thickness);
}

GammaDose gammaDose(const std::vector<GammaLine>& lines,
                    const MaterialTable& materials, const Geometry& geometry) {

    if (!(geometry.distance > 0.0)) {
        throw std::invalid_argument("the distance must be above zero");
    }

    const double sphere = 4.0 * PI * geometry.distance * geometry.distance;
    const double airDensity = materials.density("air");
    GammaDose dose;

    for (const GammaLine& line : lines) {
        const double open = line.photons / sphere * line.energy *
                            JOULES_PER_KEV *
                            materials.at("air", line.energy).absorbed /
                            airDensity;
        const double passed = transmission(materials, geometry, line.energy);
        dose.direct += open * passed;
        // passed = exp(-paths), so this is the number of mean free paths.
        const double paths =
            geometry.shield.empty()
                ? 0.0
                : materials.at(geometry.shield, line.energy).total *
                      geometry.thickness;
        dose.withScatter += open * passed * (1.0 + paths);
    }

    return dose;
}
