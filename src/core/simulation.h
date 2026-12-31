// Monte Carlo simulation of a decay chain.
#pragma once

#include <cstdint>
#include <random>
#include <vector>

#include "decay_chain.h"

struct Sample {
    double time;                    // seconds
    std::vector<double> nuclei;     // simulated, one entry per chain member
    std::vector<double> expected;   // exact average
};

// How many of `count` independent nuclei have an event with this probability.
// Works for samples of any size, up to grams and beyond.
double drawBinomial(double count, double probability, std::mt19937_64& rng);

// Starts with `nuclei` nuclei of the parent. `times` must not decrease.
// The time steps have no effect on accuracy.
std::vector<Sample> simulate(const DecayChain& chain, double nuclei,
                             const std::vector<double>& times,
                             std::mt19937_64& rng);
