#include "export.h"

#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "radiation.h"

void exportCSV(const std::string& path, const DecayChain& chain,
               const std::vector<Sample>& samples) {

    std::ofstream file(path);
    file << std::setprecision(10) << "Time_s";
    for (const ChainMember& member : chain.members()) {
        file << ',' << member.name << ',' << member.name << "_expected,"
             << member.name << "_Bq";
    }
    file << ",Alpha_W,Beta_W,Gamma_W,"
            "Alpha_W_expected,Beta_W_expected,Gamma_W_expected\n";

    for (const Sample& sample : samples) {
        file << sample.time;
        for (std::size_t i = 0; i < chain.size(); i++) {
            file << ',' << sample.nuclei[i] << ',' << sample.expected[i] << ','
                 << chain.members()[i].decayConstant * sample.nuclei[i];
        }
        for (const auto* nuclei : {&sample.nuclei, &sample.expected}) {
            const RadiatedPower power = radiatedPower(chain, *nuclei);
            file << ',' << power.alpha << ',' << power.beta << ','
                 << power.gamma;
        }
        file << '\n';
    }

    file.close();
    if (!file) throw std::runtime_error("could not write " + path);
}
