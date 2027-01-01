// The age of a sample from what is left of an isotope, or from what it has
// turned into.
#pragma once

#include "nuclide.h"

struct Age {
    double seconds = 0.0;
    double youngest = 0.0;      // one standard deviation down
    double oldest = 0.0;        // and up; infinite if there is no limit
};

// `left` is the share of the parent that is still there, from 0 to 1.
// Throws std::invalid_argument if the numbers make no sense.
Age ageFromRemaining(const Nuclide& parent, double left, double uncertainty);

// `ratio` is the number of daughter nuclei for each parent nucleus that is
// left, and `branch` the share of the decays that end at that daughter.
Age ageFromDaughter(const Nuclide& parent, double branch, double ratio,
                    double uncertainty);
