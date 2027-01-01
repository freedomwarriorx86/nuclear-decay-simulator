#include "dating.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

double rateOf(const Nuclide& parent) {
    if (!parent.decaysMeasurably()) {
        throw std::invalid_argument(parent.name() + " does not decay");
    }
    return parent.decayConstant();
}

}  // namespace

Age ageFromRemaining(const Nuclide& parent, double left, double uncertainty) {

    if (!(left > 0.0) || left > 1.0) {
        throw std::invalid_argument(
            "the part that is left must be above 0 and at most 100%");
    }
    if (!(uncertainty >= 0.0)) {
        throw std::invalid_argument("the uncertainty cannot be negative");
    }
    const double rate = rateOf(parent);
    const auto age = [rate](double share) {
        return share > 0.0 ? std::max(0.0, -std::log(share) / rate)
                           : std::numeric_limits<double>::infinity();
    };
    return {age(left), age(left + uncertainty), age(left - uncertainty)};
}

Age ageFromDaughter(const Nuclide& parent, double branch, double ratio,
                    double uncertainty) {

    if (!(ratio >= 0.0) || !(uncertainty >= 0.0)) {
        throw std::invalid_argument("ratio and uncertainty cannot be negative");
    }
    if (!(branch > 0.0) || branch > 1.0) {
        throw std::invalid_argument("the branch must be between 0 and 1");
    }
    const double rate = rateOf(parent);
    const auto age = [rate, branch](double value) {
        return std::log1p(std::max(0.0, value) / branch) / rate;
    };
    return {age(ratio), age(ratio - uncertainty), age(ratio + uncertainty)};
}
