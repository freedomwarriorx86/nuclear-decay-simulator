// Energy carried away by the radiation of a sample.
#pragma once

#include <string>
#include <vector>

#include "decay_chain.h"

// Watts, by type of radiation.
struct RadiatedPower {
    double alpha = 0.0;
    double beta = 0.0;
    double gamma = 0.0;

    double total() const { return alpha + beta + gamma; }
};

// `nuclei` has one entry per chain member.
RadiatedPower radiatedPower(const DecayChain& chain,
                            const std::vector<double>& nuclei);

// Reasons why the real power is higher, in plain words. Empty if none matter.
std::vector<std::string> missingPower(const DecayChain& chain,
                                      const std::vector<double>& nuclei);
