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

// A random number of events when `mean` are expected.
double drawPoisson(double mean, std::mt19937_64& rng);

// How many of `count` independent nuclei have an event with this probability.
// Works for samples of any size, up to grams and beyond.
double drawBinomial(double count, double probability, std::mt19937_64& rng);

// Zero, then `steps` more times up to `duration`. Logarithmic steps start at
// a billionth of the duration.
std::vector<double> timeSteps(double duration, int steps, bool logarithmic);

// New nuclei of one member, made at a steady rate from time zero on.
struct Source {
    std::size_t member;
    double rate;        // average number per second
    double until;       // seconds
};

// Takes one element out of the sample again and again, like a hospital does
// with the technetium from its generator.
struct Harvest {
    int element = 0;            // proton number; 0 for no harvest
    double interval = 0.0;      // seconds
};

// What one harvest took out.
struct Collected {
    double time;
    std::vector<double> nuclei;
    std::vector<double> expected;
};

struct Run {
    std::vector<Sample> samples;
    std::vector<Collected> collected;
};

// `start` has the number of nuclei of every chain member. `times` must not
// decrease. The time steps have no effect on accuracy. Extra samples are added
// where a source stops, and two at each harvest: just before and just after.
Run simulate(const DecayChain& chain, const std::vector<double>& start,
             const std::vector<double>& times,
             const std::vector<Source>& sources, const Harvest& harvest,
             std::mt19937_64& rng);

// A single parent and nothing else.
std::vector<Sample> simulate(const DecayChain& chain, double nuclei,
                             const std::vector<double>& times,
                             std::mt19937_64& rng);
