#include "decay_chain.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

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

DecayChain::DecayChain(const NuclideTable& table, const Nuclide& parent)
    : DecayChain(table, std::vector<const Nuclide*>{&parent}) {}

DecayChain::DecayChain(const NuclideTable& table,
                       const std::vector<const Nuclide*>& parents) {

    if (parents.empty()) throw std::invalid_argument("the sample is empty");

    // Backwards, because the order is reversed below.
    std::map<const Nuclide*, Visit> progress;
    std::vector<const Nuclide*> order;
    for (auto parent = parents.rbegin(); parent != parents.rend(); ++parent) {
        visit(table, *parent, progress, order);
    }
    std::reverse(order.begin(), order.end());

    std::map<const Nuclide*, std::size_t> index;
    for (std::size_t i = 0; i < order.size(); i++) index[order[i]] = i;
    for (const Nuclide* parent : parents) parents_.push_back(index.at(parent));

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

    std::vector<double> highest(members_.size(), 0.0);

    for (std::size_t parent : parents_) {
        std::vector<double> reach(members_.size(), 0.0);
        reach[parent] = 1.0;
        for (std::size_t i = parent; i < members_.size(); i++) {
            for (const ChainLink& link : members_[i].links) {
                reach[link.target] += reach[i] * link.fraction;
            }
            highest[i] = std::max(highest[i], reach[i]);
        }
    }
    return highest;
}

Matrix DecayChain::transition(double seconds) const {
    return evolve(seconds, false).odds;
}

// The odds are the matrix exponential of the decay equations, the growth is
// its integral. Half-lives in one chain can differ by a factor of 1e21 (U-238
// and Po-214), which breaks the textbook Bateman formula: it subtracts nearly
// equal numbers. Here every term is positive, so no precision is lost.
Evolution DecayChain::evolve(double seconds, bool withGrowth) const {

    const std::size_t n = members_.size();
    const Matrix zero(n, std::vector<double>(n, 0.0));
    Evolution result{zero, withGrowth ? zero : Matrix()};
    Matrix& odds = result.odds;
    Matrix& growth = result.growth;

    double fastest = 0.0;
    for (const ChainMember& member : members_) {
        fastest = std::max(fastest, member.decayConstant);
    }

    if (seconds <= 0.0 || fastest == 0.0) {
        for (std::size_t i = 0; i < n; i++) {
            odds[i][i] = 1.0;
            if (withGrowth) growth[i][i] = std::max(0.0, seconds);
        }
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
    Matrix jump = zero;
    for (std::size_t i = 0; i < n; i++) {
        const double share = members_[i].decayConstant / fastest;
        jump[i][i] = 1.0 - share;
        for (const ChainLink& link : members_[i].links) {
            jump[i][link.target] += share * link.fraction;
        }
    }

    // Members are sorted, so only entries with j >= i are ever non-zero.
    const auto addProduct = [n](const Matrix& x, const Matrix& y, Matrix& sum) {
        for (std::size_t i = 0; i < n; i++) {
            for (std::size_t k = i; k < n; k++) {
                const double factor = x[i][k];
                if (factor == 0.0) continue;
                for (std::size_t j = k; j < n; j++) {
                    sum[i][j] += factor * y[k][j];
                }
            }
        }
    };

    // The last member of a chain needs up to n events to be reached.
    const std::size_t terms = n + 20;
    std::vector<double> weight(terms + 21);
    weight[0] = std::exp(-fastest * step);
    for (std::size_t k = 1; k < weight.size(); k++) {
        weight[k] = weight[k - 1] * fastest * step / static_cast<double>(k);
    }
    // Chance of more than k events, which is what the growth needs.
    std::vector<double> more(weight.size(), 0.0);
    for (std::size_t k = weight.size() - 1; k-- > 0;) {
        more[k] = more[k + 1] + weight[k + 1];
    }

    Matrix power = zero;
    for (std::size_t i = 0; i < n; i++) power[i][i] = 1.0;

    for (std::size_t k = 0; k <= terms; k++) {
        for (std::size_t i = 0; i < n; i++) {
            for (std::size_t j = i; j < n; j++) {
                odds[i][j] += weight[k] * power[i][j];
                if (withGrowth) {
                    growth[i][j] += more[k] / fastest * power[i][j];
                }
            }
        }
        Matrix next = zero;
        addProduct(power, jump, next);
        power = std::move(next);
    }

    // Double back up to the full time. What happens to a nucleus that never
    // decays is known exactly, so that is set directly instead of collecting
    // rounding errors.
    for (int d = 0; ; d++) {
        for (std::size_t i = 0; i < n; i++) {
            const double rate = members_[i].decayConstant;
            odds[i][i] = std::exp(-rate * step);
            if (withGrowth) {
                growth[i][i] =
                    rate > 0.0 ? -std::expm1(-rate * step) / rate : step;
            }
        }
        if (d == doublings) return result;
        if (withGrowth) {
            Matrix longer = growth;
            addProduct(odds, growth, longer);
            growth = std::move(longer);
        }
        Matrix longer = zero;
        addProduct(odds, odds, longer);
        odds = std::move(longer);
        step *= 2.0;
    }
}
