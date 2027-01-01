// Gamma rays: what a sample sends out, what a shield stops, and the dose rate
// at a distance.
#pragma once

#include <istream>
#include <map>
#include <string>
#include <vector>

#include "decay_chain.h"
#include "nuclide.h"

struct GammaLine {
    double energy;      // keV
    double photons;     // per decay
};

class GammaTable {
public:
    // Both throw std::runtime_error if the data cannot be read.
    static GammaTable fromFile(const std::string& path);
    static GammaTable fromStream(std::istream& input);

    // Empty for nuclides without gamma rays, and for nullptr.
    const std::vector<GammaLine>& lines(const Nuclide* nuclide) const;

private:
    std::map<NuclideTable::Key, std::vector<GammaLine>> lines_;
};

// How strongly a material weakens gamma rays, per meter.
struct Attenuation {
    double total;       // loses photons from the beam
    double absorbed;    // turns their energy into heat
};

class MaterialTable {
public:
    static MaterialTable fromFiles(const std::string& attenuation,
                                   const std::string& buildup);
    static MaterialTable fromStreams(std::istream& attenuation,
                                     std::istream& buildup);

    // Throws std::invalid_argument for an unknown material. Energies outside
    // of the table get the nearest value.
    Attenuation at(const std::string& material, double energy) const;
    double density(const std::string& material) const;     // kg per cubic meter

    // How many times higher the dose is behind a shield because of photons
    // that scatter in it. `paths` is the thickness in mean free paths.
    double buildup(const std::string& material, double energy,
                   double paths) const;

private:
    struct Point {
        double energy;
        Attenuation attenuation;
    };
    // The "geometric progression" fit of the standard ANS-6.4.3.
    struct Buildup {
        double energy;
        double b, c, a, xk, d;
    };
    struct Material {
        double density;
        std::vector<Point> points;
        std::vector<Buildup> buildup;
    };
    const Material& material(const std::string& name) const;

    std::map<std::string, Material> materials_;
};

// A small sample, a flat shield, and the place where the dose is wanted.
struct Geometry {
    double distance = 1.0;      // meters
    std::string shield;         // empty for none
    double thickness = 0.0;     // meters
};

// Share of the photons that pass the shield without being touched.
double transmission(const MaterialTable& materials, const Geometry& geometry,
                    double energy);

// Dose in air (kerma) in gray, for one decay.
struct GammaDose {
    double direct = 0.0;    // photons that were not touched by the shield

    // With photons that the shield scattered towards the same place.
    double withScatter = 0.0;
};

GammaDose gammaDose(const std::vector<GammaLine>& lines,
                    const MaterialTable& materials, const Geometry& geometry);
