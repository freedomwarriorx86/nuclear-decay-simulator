#include "radiation.h"

namespace {

constexpr double JOULES_PER_EV = 1.602176634e-19;

}  // namespace

RadiatedPower radiatedPower(const DecayChain& chain,
                            const std::vector<double>& nuclei) {

    RadiatedPower power;

    for (std::size_t i = 0; i < chain.size(); i++) {
        const ChainMember& member = chain.members()[i];
        if (member.nuclide == nullptr) continue;
        const double scale = member.decayConstant * nuclei[i] * JOULES_PER_EV;
        power.alpha += scale * member.nuclide->energy.alpha;
        power.beta += scale * member.nuclide->energy.beta;
        power.gamma += scale * member.nuclide->energy.gamma;
    }

    return power;
}

std::vector<std::string> missingPower(const DecayChain& chain,
                                      const std::vector<double>& nuclei) {

    double activity = 0.0;
    for (std::size_t i = 0; i < chain.size(); i++) {
        activity += chain.members()[i].decayConstant * nuclei[i];
    }

    std::vector<std::string> reasons;

    for (std::size_t i = 0; i < chain.size(); i++) {

        const ChainMember& member = chain.members()[i];
        const double share =
            activity > 0.0 ? member.decayConstant * nuclei[i] / activity : 0.0;

        if (share > 1e-3 && !member.nuclide->energy.known) {
            reasons.push_back("the decay energy of " + member.name +
                              " is not known");
        }

        // One fission releases about 40 times the energy of an alpha decay,
        // so even one in ten thousand decays is worth a mention.
        double fission = 0.0;
        for (const ChainLink& link : member.links) {
            if (link.mode.find("SF") != std::string::npos) {
                fission += link.fraction;
            }
        }
        if (share * fission > 1e-4) {
            reasons.push_back("the fission energy of " + member.name +
                              " is not included");
        }
    }

    return reasons;
}
