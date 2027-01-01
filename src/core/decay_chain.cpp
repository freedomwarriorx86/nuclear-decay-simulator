#include "decay_chain.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace {

// The daughter of a decay, or nullptr if it is not tracked.
const Nuclide* daughterOf(const NuclideTable& table, const DecayMode& mode) {
    return mode.hasDaughter() ? table.find(mode.z, mode.a, mode.state)
                              : nullptr;
}

enum class Visit { none, started, finished };

// Depth first search. Adds a nuclide after everything it decays to, so the
// reversed list has parents before daughters. nullptr stands for all
// untracked products.
void visit(const NuclideTable& table, const Nuclide* nuclide,
           std::map<const Nuclide*, Visit>& progress,
           std::vector<const Nuclide*>& finished) {

    Visit& mine = progress[nuclide];
    if (mine == Visit::finished) return;
    if (mine == Visit::started) {
        throw std::runtime_error("the decay data contains a loop");
    }
    mine = Visit::started;

    if (nuclide != nullptr && nuclide->decaysMeasurably()) {
        if (nuclide->decays.empty()) visit(table, nullptr, progress, finished);
        for (const DecayMode& mode : nuclide->decays) {
            visit(table, daughterOf(table, mode), progress, finished);
        }
    }

    mine = Visit::finished;
    finished.push_back(nuclide);
}

}  // namespace

DecayChain::DecayChain(const NuclideTable& table, const Nuclide& parent) {

    std::map<const Nuclide*, Visit> progress;
    std::vector<const Nuclide*> order;
    visit(table, &parent, progress, order);
    std::reverse(order.begin(), order.end());

    std::map<const Nuclide*, std::size_t> index;
    for (std::size_t i = 0; i < order.size(); i++) index[order[i]] = i;

    for (const Nuclide* nuclide : order) {

        if (nuclide == nullptr) {
            members_.push_back({"other", 0.0, nullptr, {}});
            continue;
        }

        ChainMember member{nuclide->name(), nuclide->decayConstant(),
                           nuclide, {}};

        if (nuclide->decaysMeasurably()) {
            for (const DecayMode& mode : nuclide->decays) {
                member.links.push_back({index.at(daughterOf(table, mode)),
                                        mode.name, mode.fraction});
            }
            if (member.links.empty()) {
                member.links.push_back({index.at(nullptr), "?", 1.0});
            }
        }

        members_.push_back(member);
    }
}

std::vector<double> DecayChain::reachProbability() const {

    std::vector<double> reach(members_.size(), 0.0);
    reach[0] = 1.0;
    for (std::size_t i = 0; i < members_.size(); i++) {
        for (const ChainLink& link : members_[i].links) {
            reach[link.target] += reach[i] * link.fraction;
        }
    }
    return reach;
}

// This is the matrix exponential of the decay equations. Half-lives in one
// chain can differ by a factor of 1e21 (U-238 and Po-214), which breaks the
// textbook Bateman formula: it subtracts nearly equal numbers. Here every
// term is positive, so no precision is lost.
Matrix DecayChain::transition(double seconds) const {

    const std::size_t n = members_.size();
    Matrix result(n, std::vector<double>(n, 0.0));

    double fastest = 0.0;
    for (const ChainMember& member : members_) {
        fastest = std::max(fastest, member.decayConstant);
    }

    if (seconds <= 0.0 || fastest == 0.0) {
        for (std::size_t i = 0; i < n; i++) result[i][i] = 1.0;
        return result;
    }

    // Halve the time until even the fastest nuclide rarely decays in it.
    double step = seconds;
    int doublings = 0;
    while (step * fastest > 0.5) {
        step *= 0.5;
        doublings++;
    }

    // Uniformization: pretend that every nuclide has events at the fastest
    // rate, and that most events of a slow nuclide change nothing. The
    // number of events is then Poisson distributed.
    Matrix jump(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; i++) {
        const double share = members_[i].decayConstant / fastest;
        jump[i][i] = 1.0 - share;
        for (const ChainLink& link : members_[i].links) {
            jump[i][link.target] += share * link.fraction;
        }
    }

    // Members are sorted, so only entries with j >= i are ever non-zero.
    const auto multiply = [n](const Matrix& x, const Matrix& y) {
        Matrix product(n, std::vector<double>(n, 0.0));
        for (std::size_t i = 0; i < n; i++) {
            for (std::size_t k = i; k < n; k++) {
                if (x[i][k] == 0.0) continue;
                for (std::size_t j = k; j < n; j++) {
                    product[i][j] += x[i][k] * y[k][j];
                }
            }
        }
        return product;
    };

    // The last member of a chain needs up to n events to be reached.
    const std::size_t terms = n + 20;
    Matrix power(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; i++) power[i][i] = 1.0;
    double weight = std::exp(-fastest * step);

    for (std::size_t k = 0; k <= terms; k++) {
        for (std::size_t i = 0; i < n; i++) {
            for (std::size_t j = i; j < n; j++) {
                result[i][j] += weight * power[i][j];
            }
        }
        power = multiply(power, jump);
        weight *= fastest * step / static_cast<double>(k + 1);
    }

    // Double back up to the full time. The chance of not decaying is known
    // exactly, so it is set directly instead of collecting rounding errors.
    for (int d = 0; ; d++) {
        for (std::size_t i = 0; i < n; i++) {
            result[i][i] = std::exp(-members_[i].decayConstant * step);
        }
        if (d == doublings) return result;
        result = multiply(result, result);
        step *= 2.0;
    }
}
