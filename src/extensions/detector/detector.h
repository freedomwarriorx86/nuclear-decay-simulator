// What a radiation detector would measure. No user interface code.
//
// This is a simple model. It knows the exact chance of Compton scattering at
// every angle, and follows each photon until its second interaction. It leaves
// out radiation that scatters in the surroundings, photons that arrive at the
// same moment, and the escape peaks of pair production.
#pragma once

#include <cstddef>
#include <random>
#include <vector>

#include "gamma.h"

struct Detector {
    const char* name;
    const char* material;       // of the crystal, as in MaterialTable
    double radius;              // of a round crystal, in meters
    double length;
    double electronsPerNucleon; // Z/A
    double binWidth;            // keV
    std::size_t bins;
};

const std::vector<Detector>& spectrumDetectors();

// Full width at half maximum of a peak, in keV.
double peakWidth(const Detector& detector, double energy);

// The share of all photons from the sample that fly into the front of a round
// detector.
double solidAngleShare(double distance, double radius);

// Average counts per decay in every energy bin. Needs the lines of the
// nuclide that decays.
std::vector<double> detectorResponse(const Detector& detector,
                                     const std::vector<GammaLine>& lines,
                                     const MaterialTable& materials,
                                     const Geometry& geometry);

// A Geiger counter of pocket size, which only notices gamma rays.
constexpr double GEIGER_RADIUS = 0.01;          // meters
constexpr double GEIGER_EFFICIENCY = 0.01;      // of the photons that hit it
constexpr double GEIGER_DEAD_TIME = 1e-4;       // seconds after each count
constexpr double GEIGER_BACKGROUND = 0.4;       // counts per second

double geigerCountsPerDecay(const std::vector<GammaLine>& lines,
                            const MaterialTable& materials,
                            const Geometry& geometry);

// The rate that is counted if `events` per second happen in the tube.
double withDeadTime(double events);
