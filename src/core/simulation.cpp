#include "simulation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

double drawBinomial(double count, double probability, std::mt19937_64& rng) {

    if (count <= 0.0 || probability <= 0.0) return 0.0;
    if (probability >= 1.0) return count;

    if (probability > 0.5) {
        return count - drawBinomial(count, 1.0 - probability, rng);
    }

    if (count <= 1e8) {
        return static_cast<double>(std::binomial_distribution<std::int64_t>(
            static_cast<std::int64_t>(count), probability)(rng));
    }

    // One gram is about 1e21 nuclei, too many for std::binomial_distribution.
    // With this many nuclei the simpler distributions below are practically
    // identical: Poisson when events are rare, normal when there are plenty.
    const double mean = count * probability;
    double drawn = 0.0;
    if (mean < 1e4) {
        drawn = static_cast<double>(
            std::poisson_distribution<std::int64_t>(mean)(rng));
    } else {
        const double sd = std::sqrt(mean * (1.0 - probability));
        drawn = std::round(std::normal_distribution<double>(mean, sd)(rng));
    }
    return std::clamp(drawn, 0.0, count);
}

std::vector<Sample> simulate(const DecayChain& chain, double nuclei,
                             const std::vector<double>& times,
                             std::mt19937_64& rng) {

    const std::size_t n = chain.size();
    std::vector<double> now(n, 0.0);
    now[0] = std::round(nuclei);
    const double start = now[0];

    std::vector<Sample> samples;
    samples.reserve(times.size());

    double previous = 0.0;
    double matrixStep = -1.0;
    Matrix odds;

    for (double time : times) {

        const double step = time - previous;
        if (step < 0.0) throw std::invalid_argument("times must not decrease");

        if (step > 0.0) {

            // Equal steps have equal odds, apart from rounding in the times.
            if (std::abs(step - matrixStep) > 1e-9 * step) {
                odds = chain.transition(step);
                matrixStep = step;
            }

            std::vector<double> next(n, 0.0);

            for (std::size_t i = 0; i < n; i++) {

                if (now[i] <= 0.0) continue;

                // Share the nuclei out over the outcomes, rarest first. The
                // most likely outcome gets the rest, so none are lost.
                std::vector<std::pair<double, std::size_t>> outcomes;
                for (std::size_t j = i; j < n; j++) {
                    if (odds[i][j] > 0.0) outcomes.push_back({odds[i][j], j});
                }
                std::sort(outcomes.begin(), outcomes.end());

                // remaining[k] is the total probability of outcomes k and up.
                std::vector<double> remaining(outcomes.size());
                double total = 0.0;
                for (std::size_t k = outcomes.size(); k-- > 0;) {
                    total += outcomes[k].first;
                    remaining[k] = total;
                }

                double left = now[i];
                for (std::size_t k = 0; k + 1 < outcomes.size(); k++) {
                    const double moved = drawBinomial(
                        left, outcomes[k].first / remaining[k], rng);
                    next[outcomes[k].second] += moved;
                    left -= moved;
                }
                next[outcomes.back().second] += left;
            }

            now = std::move(next);
        }

        previous = time;

        Sample sample{time, now, chain.transition(time)[0]};
        for (double& value : sample.expected) value *= start;
        samples.push_back(std::move(sample));
    }

    return samples;
}
