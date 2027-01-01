#include "detector.h"

#include <algorithm>
#include <cmath>

namespace {

constexpr double PI = 3.14159265358979323846;
constexpr double ELECTRON_REST_ENERGY = 510.99895;      // keV
constexpr double ELECTRON_RADIUS = 2.8179403e-15;       // meters
constexpr double NUCLEONS_PER_KILOGRAM = 6.02214076e26;

// Klein-Nishina: how likely a photon is to scatter with this angle, per
// electron and per unit of solid angle. `left` is the share of its energy the
// photon keeps.
double scatterChance(double left, double cosine) {
    return 0.5 * ELECTRON_RADIUS * ELECTRON_RADIUS * left * left *
           (left + 1.0 / left - (1.0 - cosine * cosine));
}

// Spreads the counts out like a real detector does.
std::vector<double> blurred(const Detector& detector,
                            const std::vector<double>& sharp) {

    std::vector<double> result(sharp.size(), 0.0);
    for (std::size_t i = 0; i < sharp.size(); i++) {
        if (sharp[i] <= 0.0) continue;

        const double energy =
            (static_cast<double>(i) + 0.5) * detector.binWidth;
        const double scale =
            peakWidth(detector, energy) / 2.35482 * std::sqrt(2.0);
        const int reach =
            static_cast<int>(std::ceil(3.0 * scale / detector.binWidth));
        const auto below = [&](double bins) {
            return 0.5 * (1.0 + std::erf(bins * detector.binWidth / scale));
        };
        for (int d = -reach; d <= reach; d++) {
            const auto bin = static_cast<std::ptrdiff_t>(i) + d;
            if (bin < 0 || bin >= static_cast<std::ptrdiff_t>(sharp.size())) {
                continue;
            }
            result[static_cast<std::size_t>(bin)] +=
                sharp[i] * (below(d + 0.5) - below(d - 0.5));
        }
    }
    return result;
}

}  // namespace

const std::vector<Detector>& spectrumDetectors() {
    static const std::vector<Detector> detectors = {
        {"Sodium iodide, 5 x 5 cm", "sodium iodide", 0.0254, 0.0508, 0.4269,
         3.0, 1024},
        {"Germanium, 6 x 6 cm", "germanium", 0.03, 0.06, 0.4407, 0.5, 6144},
    };
    return detectors;
}

double peakWidth(const Detector& detector, double energy) {
    if (detector.binWidth < 1.0) {      // germanium: 1.8 keV at 1332 keV
        return std::sqrt(0.8 + 2.44 * energy / 1332.5);
    }
    return 0.07 * std::sqrt(energy * 661.7);    // 7% at 662 keV
}

double solidAngleShare(double distance, double radius) {
    return 0.5 * (1.0 - distance / std::hypot(distance, radius));
}

std::vector<double> detectorResponse(const Detector& detector,
                                     const std::vector<GammaLine>& lines,
                                     const MaterialTable& materials,
                                     const Geometry& geometry) {

    constexpr int ANGLES = 120;

    std::vector<double> counts(detector.bins, 0.0);
    const double electrons = materials.density(detector.material) *
                             NUCLEONS_PER_KILOGRAM *
                             detector.electronsPerNucleon;
    // Most photons scatter near the front, so the way out is short. This length
    // gives about the measured share of counts in the peak.
    const double path = 0.6 * detector.radius;
    const double inFront = solidAngleShare(geometry.distance, detector.radius);

    const auto add = [&](double energy, double amount) {
        const double bin = energy / detector.binWidth;
        if (bin < static_cast<double>(detector.bins)) {
            counts[static_cast<std::size_t>(bin)] += amount;
        }
    };

    for (const GammaLine& line : lines) {

        const double perMeter =
            materials.at(detector.material, line.energy).total;
        const double stopped =
            line.photons * inFront *
            transmission(materials, geometry, line.energy) *
            (1.0 - std::exp(-perMeter * detector.length));

        // Some photons scatter, and then leave the crystal or not. All other
        // interactions take the full energy.
        double scattered = 0.0;
        for (int i = 0; i < ANGLES; i++) {
            const double cosine = -1.0 + 2.0 * (i + 0.5) / ANGLES;
            const double left =
                1.0 / (1.0 + line.energy / ELECTRON_REST_ENERGY *
                                 (1.0 - cosine));
            const double share =
                std::min(1.0 - scattered,
                         scatterChance(left, cosine) * 2.0 * PI * 2.0 /
                             ANGLES * electrons / perMeter);
            scattered += share;

            const double second = line.energy * left;
            const double caught =
                1.0 - std::exp(-materials.at(detector.material, second)
                                    .absorbed * path);
            add(line.energy - second, stopped * share * (1.0 - caught));
            add(line.energy, stopped * share * caught);
        }
        add(line.energy, stopped * (1.0 - scattered));
    }

    return blurred(detector, counts);
}

double geigerCountsPerDecay(const std::vector<GammaLine>& lines,
                            const MaterialTable& materials,
                            const Geometry& geometry) {
    double photons = 0.0;
    for (const GammaLine& line : lines) {
        photons +=
            line.photons * transmission(materials, geometry, line.energy);
    }
    return photons * solidAngleShare(geometry.distance, GEIGER_RADIUS) *
           GEIGER_EFFICIENCY;
}

double withDeadTime(double events) {
    return events / (1.0 + events * GEIGER_DEAD_TIME);
}
