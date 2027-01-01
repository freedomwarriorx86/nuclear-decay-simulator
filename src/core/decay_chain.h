// Everything a sample can turn into, and the exact odds of each outcome.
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

// What happens to the nuclei during one step of time.
struct Evolution {
    // Entry [i][j] is the probability that a nucleus which is member i now
    // will be member j at the end of the step.
    Matrix odds;

    // Entry [i][j] is the average number of nuclei of member j at the end, if
    // one nucleus of member i is added per second. Empty unless asked for.
    Matrix growth;
};

class DecayChain {
public:
    // The table must outlive the chain.
    DecayChain(const NuclideTable& table, const Nuclide& parent);

    // All chains of a mixture together. Shared members appear only once.
    DecayChain(const NuclideTable& table,
               const std::vector<const Nuclide*>& parents);

    // Every daughter comes after all of its parents. With a single parent,
    // that is the first member.
    const std::vector<ChainMember>& members() const { return members_; }
    std::size_t size() const { return members_.size(); }

    // The member of each parent, in the order given.
    const std::vector<std::size_t>& parents() const { return parents_; }

    // The probability that a nucleus ever becomes each member, for the parent
    // that is most likely to.
    std::vector<double> reachProbability() const;

    // Both are valid for any length of time.
    Evolution evolve(double seconds, bool withGrowth) const;
    Matrix transition(double seconds) const;

private:
    std::vector<ChainMember> members_;
    std::vector<std::size_t> parents_;
};
