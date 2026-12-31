// Decay chain: A -> B -> C, where C is stable.

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

struct ChainConfig {
    double halfLifeA = 1000.0;
    double halfLifeB = 10.0;
    int initialNuclei = 1000000;   // everything starts as A
    double timeStep = 0.5;
    int steps = 200;
    int runs = 1000;

    double lambdaA() const { return std::log(2.0) / halfLifeA; }
    double lambdaB() const { return std::log(2.0) / halfLifeB; }
};

struct Population {
    int a;
    int b;
    int c;
};

// Where a nucleus that is A now will be after time t.
// These are the Bateman equations for a single nucleus.
struct Probabilities {
    double a;
    double b;
    double c;
};

Probabilities probabilitiesAfter(const ChainConfig& config, double t) {

    const double la = config.lambdaA();
    const double lb = config.lambdaB();
    const double difference = lb - la;

    const double a = std::exp(-la * t);

    // The usual formula divides by (lb - la), so equal half-lives
    // need their own limit.
    const double b = difference == 0.0
        ? la * t * a
        : la * a * -std::expm1(-difference * t) / difference;

    return {a, b, 1.0 - a - b};
}

int drawBinomial(int count, double probability, std::mt19937& rng) {
    return std::binomial_distribution<int>(count, probability)(rng);
}

std::vector<Population> simulateChain(const ChainConfig& config,
                                      std::mt19937& rng) {

    const Probabilities fromA = probabilitiesAfter(config, config.timeStep);
    const double leaveA = 1.0 - fromA.a;
    const double leaveB = -std::expm1(-config.lambdaB() * config.timeStep);

    // Of the A nuclei that decay, some also pass through B and reach C
    // within the same step. Ignoring them would bias the result.
    const double reachC = fromA.c / leaveA;

    Population now{config.initialNuclei, 0, 0};

    std::vector<Population> history;
    history.reserve(config.steps + 1);
    history.push_back(now);

    for (int step = 0; step < config.steps; step++) {

        const int decayedA = drawBinomial(now.a, leaveA, rng);
        const int straightToC = drawBinomial(decayedA, reachC, rng);
        const int decayedB = drawBinomial(now.b, leaveB, rng);

        now.a -= decayedA;
        now.b += decayedA - straightToC - decayedB;
        now.c += straightToC + decayedB;

        history.push_back(now);
    }

    return history;
}

bool exportCSV(const ChainConfig& config,
               const std::vector<Population>& history) {

    std::ofstream file("chain.csv");

    if (!file) {
        std::cerr << "Error opening chain.csv\n";
        return false;
    }

    // Theory and activities are exported too, so the plot script
    // needs no copy of the constants.
    file << "Time,A,B,C,TheoryA,TheoryB,TheoryC,ActivityA,ActivityB\n";

    for (std::size_t i = 0; i < history.size(); i++) {

        const double t = i * config.timeStep;
        const Probabilities p = probabilitiesAfter(config, t);
        const double n = config.initialNuclei;

        file << t << ',' << history[i].a << ',' << history[i].b << ','
             << history[i].c << ',' << n * p.a << ',' << n * p.b << ','
             << n * p.c << ',' << config.lambdaA() * history[i].a << ','
             << config.lambdaB() * history[i].b << '\n';
    }

    return true;
}

// Each nucleus is independent, so every population is binomial.
void printComparison(const std::string& name, const std::vector<int>& samples,
                     double probability, int nuclei) {

    double sum = 0.0;
    for (int value : samples) sum += value;
    const double mean = sum / samples.size();

    double squares = 0.0;
    for (int value : samples) squares += (value - mean) * (value - mean);
    const double sd = std::sqrt(squares / (samples.size() - 1));

    const double expectedMean = nuclei * probability;
    const double expectedSD = std::sqrt(expectedMean * (1.0 - probability));
    const double standardError = expectedSD / std::sqrt(samples.size());

    std::cout << std::setw(4) << name
              << std::setw(13) << mean << std::setw(13) << expectedMean
              << std::setw(11) << sd << std::setw(11) << expectedSD
              << std::setw(9) << (mean - expectedMean) / standardError << '\n';
}

int main(int argc, char* argv[]) {

    const ChainConfig config;

    // Pass a seed to replay a run: ./chain 42
    const unsigned int seed = argc > 1
        ? static_cast<unsigned int>(std::strtoul(argv[1], nullptr, 10))
        : std::random_device{}();
    std::mt19937 rng(seed);

    if (!exportCSV(config, simulateChain(config, rng))) {
        return 1;
    }

    const std::vector<int> checkpoints = {
        config.steps / 10, config.steps / 2, config.steps
    };
    std::vector<std::vector<int>> a(checkpoints.size());
    std::vector<std::vector<int>> b(checkpoints.size());
    std::vector<std::vector<int>> c(checkpoints.size());

    for (int run = 0; run < config.runs; run++) {
        const std::vector<Population> history = simulateChain(config, rng);
        for (std::size_t i = 0; i < checkpoints.size(); i++) {
            a[i].push_back(history[checkpoints[i]].a);
            b[i].push_back(history[checkpoints[i]].b);
            c[i].push_back(history[checkpoints[i]].c);
        }
    }

    std::cout << std::fixed << std::setprecision(2)
              << "=== DECAY CHAIN A -> B -> C ===\n\n"
              << "Seed: " << seed << '\n'
              << "Half-lives: A = " << config.halfLifeA
              << " s, B = " << config.halfLifeB << " s\n"
              << "Runs: " << config.runs << '\n';

    for (std::size_t i = 0; i < checkpoints.size(); i++) {

        const double t = checkpoints[i] * config.timeStep;
        const Probabilities p = probabilitiesAfter(config, t);

        std::cout << "\nt = " << t << " s\n"
                  << "             mean       theory         SD     theory"
                     "        z\n";
        printComparison("A", a[i], p.a, config.initialNuclei);
        printComparison("B", b[i], p.b, config.initialNuclei);
        printComparison("C", c[i], p.c, config.initialNuclei);
        std::cout << "Theoretical activity ratio B/A: "
                  << config.lambdaB() * p.b / (config.lambdaA() * p.a) << '\n';
    }

    std::cout << "\nz = error in standard errors; |z| above 3 is suspicious.\n"
              << "Graph data exported to chain.csv\n";

    return 0;
}
