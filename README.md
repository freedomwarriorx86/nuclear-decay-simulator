# Nuclear Decay Simulator

![Status: in progress](https://img.shields.io/badge/status-in_progress-2ea44f)
![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![CMake 3.20+](https://img.shields.io/badge/CMake-3.20%2B-064F8C?logo=cmake&logoColor=white)
![Python 3](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)
![Plots: Matplotlib](https://img.shields.io/badge/plots-Matplotlib-11557C)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

A Monte Carlo simulation of radioactive decay in C++. It decays nuclei at random, step by step, and checks the results against the exact equations.

This is an early version and still being developed.

## What it does

**`nuclear`** simulates one isotope: 10,000 nuclei with a half-life of 10 seconds. It repeats the simulation 1,000 times and compares the mean and standard deviation with theory.

![Simulated decay curve next to the theoretical one](decay.png)

**`chain`** simulates a decay chain, A → B → C, where C is stable. It compares all three populations with the Bateman equations at three points in time. A decays much more slowly than B, so the chain reaches secular equilibrium: B ends up decaying about as fast as A produces it.

![Nuclei of B levelling off, and the activities of A and B meeting](chain.png)

## Build and run

You need a C++17 compiler and CMake 3.20 or newer.

```bash
cmake -B build
cmake --build build

./build/nuclear     # writes decay.csv
./build/chain       # writes chain.csv
./build/chain 42    # same, with a fixed seed so the run can be repeated
```

To draw the graphs, install Matplotlib and run the scripts from the same folder as the CSV files:

```bash
python3 plot.py
python3 plot_chain.py
```

## How it works

Every nucleus has the same chance of decaying during a time step: `1 - exp(-λ·Δt)`, where `λ = ln(2) / half-life`. Instead of rolling the dice for each nucleus, the program draws the number of decays from a binomial distribution. The result is statistically the same and much faster.

In the chain, a nucleus can go from A through B to C within a single step. The simulation accounts for this, so the size of the time step doesn't bias the result.

## Ideas for next

- Real isotopes and their half-lives
- Chains with more than three members
- Settings from the command line instead of constants in the code

## License

[MIT](LICENSE)
