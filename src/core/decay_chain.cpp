#include "decay_chain.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

namespace {

using Key = std::pair<int, int>;

const Key UNTRACKED{0, 0};

// Depth first search. Adds a nuclide after everything it decays to, so the
// reversed list has parents before daughters.
void visit(const NuclideTable& table, Key key, std::map<Key, int>& state,
           std::vector<Key>& finished) {

    int& mine = state[key];
    if (mine == 2) return;
    if (mine == 1) throw std::runtime_error("the decay data contains a loop");
    mine = 1;

    const Nuclide* nuclide =
        key == UNTRACKED ? nullptr : table.find(key.first, key.second);

    if (nuclide != nullptr && nuclide->decaysMeasurably()) {
        if (nuclide->decays.empty()) visit(table, UNTRACKED, state, finished);
        for (const DecayMode& mode : nuclide->decays) {
            const bool known =
                mode.hasDaughter() && table.find(mode.z, mode.a) != nullptr;
            visit(table, known ? Key{mode.z, mode.a} : UNTRACKED,
                  state, finished);
        }
    }

    state[key] = 2;
    finished.push_back(key);
}

}  // namespace

DecayChain::DecayChain(const NuclideTable& table, const Nuclide& parent) {

    std::map<Key, int> state;
    std::vector<Key> order;
    visit(table, {parent.z, parent.a}, state, order);
    std::reverse(order.begin(), order.end());

    std::map<Key, std::size_t> index;
    for (std::size_t i = 0; i < order.size(); i++) index[order[i]] = i;

    for (const Key& key : order) {

        if (key == UNTRACKED) {
            members_.push_back({"other", 0.0, nullptr, {}});
            continue;
        }

        const Nuclide* nuclide = table.find(key.first, key.second);
        ChainMember member{nuclide->name(), nuclide->decayConstant(),
                           nuclide, {}};

        if (nuclide->decaysMeasurably()) {
            for (const DecayMode& mode : nuclide->decays) {
                const auto found = index.find({mode.z, mode.a});
                const bool known = mode.hasDaughter() && found != index.end();
                member.links.push_back({known ? found->second
                                              : index.at(UNTRACKED),
                                        mode.name, mode.fraction});
            }
            if (member.links.empty()) {
                member.links.push_back({index.at(UNTRACKED), "?", 1.0});
            }
        }

        members_.push_back(member);
    }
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
