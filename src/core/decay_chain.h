// Everything one nuclide can turn into, and the exact odds of each outcome.
#pragma once

#include <string>
#include <vector>

#include "nuclide.h"

using Matrix = std::vector<std::vector<double>>;

struct ChainLink {
    std::size_t target;     // index of the daughter in the chain
    std::string mode;
    double fraction;
};

struct ChainMember {
    std::string name;
    double decayConstant;       // per second; 0 at the end of the chain
    const Nuclide* nuclide;     // nullptr for untracked products
    std::vector<ChainLink> links;
};

class DecayChain {
public:
    // The table must outlive the chain.
    DecayChain(const NuclideTable& table, const Nuclide& parent);

    // Parent first. Every daughter comes after all of its parents.
    const std::vector<ChainMember>& members() const { return members_; }
    std::size_t size() const { return members_.size(); }

    // The probability that a nucleus of the parent ever becomes each member.
    std::vector<double> reachProbability() const;

    // Entry [i][j] is the probability that a nucleus which is member i now
    // will be member j after the given time. Valid for any length of time.
    Matrix transition(double seconds) const;

private:
    std::vector<ChainMember> members_;
};
