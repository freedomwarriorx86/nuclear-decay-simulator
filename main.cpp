#include <iostream>
#include <random>
#include <cmath>
#include <vector>
#include <fstream>
#include <cstddef>

constexpr double HALF_LIFE = 10.0;
constexpr int INITIAL_NUCLEI = 10000;
constexpr double TIME_STEP = 0.1;
constexpr double SIMULATION_DURATION = 100.0;
constexpr int SIMULATION_RUNS = 1000;

const double DECAY_CONSTANT = std::log(2.0) / HALF_LIFE;
const double DECAY_PROBABILITY =
    1.0 - std::exp(-DECAY_CONSTANT * TIME_STEP);

constexpr int TOTAL_STEPS =
    static_cast<int>(SIMULATION_DURATION / TIME_STEP);


std::vector<int> simulateDecay(std::mt19937& rng) {

    int remaining = INITIAL_NUCLEI;

    std::vector<int> populationHistory;
    populationHistory.reserve(TOTAL_STEPS + 1);
    populationHistory.push_back(remaining);

    for (int step = 0; step < TOTAL_STEPS && remaining > 0; step++) {

        std::binomial_distribution<int> decayEvent(
            remaining,
            DECAY_PROBABILITY
        );

        int decayed = decayEvent(rng);

        remaining -= decayed;

        populationHistory.push_back(remaining);
    }

    return populationHistory;
}


bool exportCSV(const std::vector<int>& populationHistory) {

    std::ofstream outputFile("decay.csv");

    if (!outputFile) {
        std::cerr << "Error opening decay.csv\n";
        return false;
    }

    outputFile << "Time,RemainingNuclei\n";

    for (std::size_t i = 0; i < populationHistory.size(); i++) {

        outputFile << i * TIME_STEP << ","
                   << populationHistory[i] << "\n";
    }

    return true;
}


int main() {

    std::mt19937 rng(std::random_device{}());

    std::vector<int> populationHistory = simulateDecay(rng);

    if (!exportCSV(populationHistory)) {
        return 1;
    }

    std::vector<int> survivorResults;
    survivorResults.reserve(SIMULATION_RUNS);

    int totalSurvivors = 0;

    for (int i = 0; i < SIMULATION_RUNS; i++) {

        std::vector<int> history = simulateDecay(rng);

        int survivors = history.back();

        survivorResults.push_back(survivors);
        totalSurvivors += survivors;
    }

    double meanSurvivors =
        static_cast<double>(totalSurvivors) / SIMULATION_RUNS;

    double squaredDifferences = 0.0;

    for (int survivors : survivorResults) {

        squaredDifferences +=
            std::pow(survivors - meanSurvivors, 2);
    }

    double variance = squaredDifferences / SIMULATION_RUNS;
    double measuredSD = std::sqrt(variance);

    double expectedSurvivors =
        INITIAL_NUCLEI *
        std::exp(-DECAY_CONSTANT * SIMULATION_DURATION);

    double expectedSD =
        std::sqrt(
            expectedSurvivors *
            (1.0 - expectedSurvivors / INITIAL_NUCLEI)
        );

    double absoluteError =
        std::abs(meanSurvivors - expectedSurvivors);

    double relativeError =
        absoluteError / expectedSurvivors * 100.0;


    std::cout << "\n=== RADIOACTIVE DECAY MONTE CARLO ===\n\n";

    std::cout << "Initial nuclei: "
              << INITIAL_NUCLEI << '\n';
    std::cout << "Half-life: "
              << HALF_LIFE << " seconds\n";
    std::cout << "Simulation duration: "
              << SIMULATION_DURATION << " seconds\n";
    std::cout << "Time step: "
              << TIME_STEP << " seconds\n";
    std::cout << "Decay probability per step: "
              << DECAY_PROBABILITY << '\n';
    std::cout << "\n=== TEK SIMULASYON  ===\n\n";
    std::cout << "Recorded time steps: "
              << populationHistory.size() << '\n';
    std::cout << "Final survivors: "
              << populationHistory.back() << '\n';
    std::cout << "\nISTATISTIKSEL VALIDASYON\n\n";
    std::cout << "Independent simulations: "
              << SIMULATION_RUNS << '\n';
    std::cout << "Measured mean: "
              << meanSurvivors << '\n';
    std::cout << "Theoretical mean: "
              << expectedSurvivors << '\n';
    std::cout << "Measured standard deviation: "
              << measuredSD << '\n';
    std::cout << "Theoretical standard deviation: "
              << expectedSD << '\n';
    std::cout << "Absolute error: "
              << absoluteError << '\n';
    std::cout << "Relative error: "
              << relativeError << "%\n";
    std::cout << "\nGraph data exported to decay.csv\n";

    return 0;
}
