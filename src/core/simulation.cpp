#include "simulation.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

double drawPoisson(double mean, std::mt19937_64& rng) {

    if (mean <= 0.0) return 0.0;
    if (mean < 1e4) {
        return static_cast<double>(
            std::poisson_distribution<std::int64_t>(mean)(rng));
    }
    // Practically the same for large numbers, and safe for huge ones.
    return std::max(0.0, std::round(std::normal_distribution<double>(
                             mean, std::sqrt(mean))(rng)));
}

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
        drawn = drawPoisson(mean, rng);
    } else {
        const double sd = std::sqrt(mean * (1.0 - probability));
        drawn = std::round(std::normal_distribution<double>(mean, sd)(rng));
    }
    return std::clamp(drawn, 0.0, count);
}

std::vector<double> timeSteps(double duration, int steps, bool logarithmic) {

    std::vector<double> times{0.0};
    for (int i = 1; i <= steps; i++) {
        const double part = static_cast<double>(i) / steps;
        // The logarithmic scale covers nine powers of ten.
        times.push_back(logarithmic
                            ? duration * std::pow(10.0, 9.0 * (part - 1.0))
                            : duration * part);
    }
    return times;
}

namespace {

// Moves every nucleus to where it is after one step, at random.
std::vector<double> moveNuclei(const std::vector<double>& now,
                               const Matrix& odds, std::mt19937_64& rng) {

    const std::size_t n = now.size();
    std::vector<double> next(n, 0.0);

    for (std::size_t i = 0; i < n; i++) {

        if (now[i] <= 0.0) continue;

        // Share the nuclei out over the outcomes, rarest first. The most
        // likely outcome gets the rest, so none are lost.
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
            const double moved =
                drawBinomial(left, outcomes[k].first / remaining[k], rng);
            next[outcomes[k].second] += moved;
            left -= moved;
        }
        next[outcomes.back().second] += left;
    }

    return next;
}

enum class Stop { sample, sourceEnds, harvest };

}  // namespace

Run simulate(const DecayChain& chain, const std::vector<double>& start,
             const std::vector<double>& times,
             const std::vector<Source>& sources, const Harvest& harvest,
             std::mt19937_64& rng) {

    constexpr double MOST_HARVESTS = 1000.0;

    const std::size_t n = chain.size();
    if (start.size() != n) {
        throw std::invalid_argument("one starting number per member is needed");
    }
    if (!std::is_sorted(times.begin(), times.end())) {
        throw std::invalid_argument("times must not decrease");
    }
    const double last = times.empty() ? 0.0 : times.back();

    // Every moment at which something has to happen, in order.
    std::vector<std::pair<double, Stop>> stops;
    for (double time : times) stops.push_back({time, Stop::sample});
    for (const Source& source : sources) {
        if (source.until < last) {
            stops.push_back({source.until, Stop::sourceEnds});
        }
    }
    if (harvest.element > 0) {
        if (harvest.interval <= 0.0 ||
            last / harvest.interval > MOST_HARVESTS) {
            throw std::invalid_argument(
                "collecting more than 1000 times is not supported");
        }
        for (int i = 1; i * harvest.interval <= last * (1.0 + 1e-9); i++) {
            stops.push_back({std::min(last, i * harvest.interval),
                             Stop::harvest});
        }
    }
    std::stable_sort(stops.begin(), stops.end());

    std::vector<double> now = start;
    for (double& count : now) count = std::round(count);
    std::vector<double> expected = now;

    Run run;
    run.samples.reserve(stops.size());
    double previous = 0.0;
    double knownStep = -1.0;
    Evolution evolution;

    for (const auto& [time, stop] : stops) {

        // Steps that only exist because of rounding are left out.
        const double step = time - previous;
        if (step > 1e-12 * last) {

            // Equal steps have equal odds, apart from rounding in the times.
            if (std::abs(step - knownStep) > 1e-9 * step) {
                evolution = chain.evolve(step, !sources.empty());
                knownStep = step;
            }

            now = moveNuclei(now, evolution.odds, rng);

            // The exact averages follow from the same odds.
            std::vector<double> average(n, 0.0);
            for (std::size_t i = 0; i < n; i++) {
                for (std::size_t j = i; j < n; j++) {
                    average[j] += expected[i] * evolution.odds[i][j];
                }
            }
            expected = std::move(average);

            for (const Source& source : sources) {
                // A source only stops at a stop, never halfway a step.
                if (source.until < time - 1e-9 * step) continue;
                for (std::size_t j = source.member; j < n; j++) {
                    const double made =
                        source.rate * evolution.growth[source.member][j];
                    expected[j] += made;
                    now[j] += drawPoisson(made, rng);
                }
            }
            previous = time;
        }

        run.samples.push_back({time, now, expected});

        if (stop == Stop::harvest) {
            Collected taken{time, std::vector<double>(n, 0.0),
                            std::vector<double>(n, 0.0)};
            for (std::size_t i = 0; i < n; i++) {
                const Nuclide* nuclide = chain.members()[i].nuclide;
                if (nuclide == nullptr || nuclide->z != harvest.element) {
                    continue;
                }
                std::swap(taken.nuclei[i], now[i]);
                std::swap(taken.expected[i], expected[i]);
            }
            run.collected.push_back(std::move(taken));
            run.samples.push_back({time, now, expected});
        }
    }

    return run;
}

std::vector<Sample> simulate(const DecayChain& chain, double nuclei,
                             const std::vector<double>& times,
                             std::mt19937_64& rng) {
    std::vector<double> start(chain.size(), 0.0);
    start[chain.parents().front()] = nuclei;
    return simulate(chain, start, times, {}, {}, rng).samples;
}
