// Writing a finished simulation to a file.
#pragma once

#include <string>
#include <vector>

#include "decay_chain.h"
#include "simulation.h"

// Throws std::runtime_error if the file cannot be written.
void exportCSV(const std::string& path, const DecayChain& chain,
               const std::vector<Sample>& samples);
