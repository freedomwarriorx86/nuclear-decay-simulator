# OpenDecay

![Status: in progress](https://img.shields.io/badge/status-in_progress-2ea44f)
[![Tests](https://github.com/freedomwarriorx86/opendecay/actions/workflows/tests.yml/badge.svg)](https://github.com/freedomwarriorx86/opendecay/actions/workflows/tests.yml)
![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![CMake 3.20+](https://img.shields.io/badge/CMake-3.20%2B-064F8C?logo=cmake&logoColor=white)
![Qt 6](https://img.shields.io/badge/Qt-6-41CD52?logo=qt&logoColor=white)
![Python 3](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)
![Plots: Matplotlib](https://img.shields.io/badge/plots-Matplotlib-11557C)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)

A Monte Carlo simulation of radioactive decay in C++. Put real isotopes in a sample and it simulates their whole decay chains, using measured half-lives and branching ratios, next to the exact averages. It also works out the gamma dose behind a shield and what a detector would see.

![The program window with the decay chain of radon-222 and a graph of the activities](window.png)

![Activities in the decay chain of radon-222 over five hours](radon.png)

*1 MBq of pure radon-222. Its short-lived daughters build up until they all decay at the same rate, and the radiated power rises with them. Solid lines are exact averages, faint lines are one simulated run.*

![Activities of molybdenum-99 and technetium-99m over four days](technetium.png)

*Molybdenum-99 making technetium-99m, the most used isotope in medical imaging. Its activity peaks after about 23 hours.*

![A gamma spectrum with labelled peaks and a Geiger counter](detector.png)

*The detector extension next to an old radium watch dial: a Geiger counter, and the gamma spectrum of a germanium crystal.*

## Download

Ready-made versions for Linux (AppImage) and Windows (installer or zip) will be on the [releases page](https://github.com/freedomwarriorx86/opendecay/releases). The AppImage needs no installation: make it executable and start it.

## Build

You need a C++17 compiler and CMake 3.20 or newer. The graphical program also needs the Qt 6 development files (`qt6-base-devel` on openSUSE, `qt6-qtbase-devel` on Fedora, `qt6-base-dev` on Ubuntu); without them only the command line programs are built. With Qt Multimedia (`qt6-multimedia-devel`, `qt6-qtmultimedia-devel` or `qt6-multimedia-dev`) the Geiger counter also makes sound.

```bash
cmake -B build
cmake --build build
ctest --test-dir build    # optional: run the tests
```

## Use the window

```bash
./build/opendecay
```

Start from the **Examples** menu, or build your own sample: add isotopes to the list, choose their amounts and a time, and press Simulate. Click a nuclide in the chain to follow it in the graphs, rest the mouse on it for details, and drag in a graph or press play to move through time. The bars in the chain compare the activities at that moment, and the rulers show the mass number (A) and the proton number (Z). Dashed arrows are rare branches. **File > Save** keeps the sample in a small text file (`.opendecay`), and **File > Export data** saves the results as CSV.

- **Mixtures.** A sample can hold any number of isotopes. Chains that meet share their members.
- **Production.** *Add production* makes an isotope at a steady rate and then stops, as in a reactor or cyclotron.
- **Collecting.** *Collect* takes one element out again and again, like a hospital takes technetium from its generator.
- **Dose.** Set the distance and a shield of water, aluminium, concrete, iron or lead. The Dose tab shows which isotope the gamma dose comes from.
- **Detector.** Switch it on in the **Extensions** menu. The Geiger counter clicks at random at the rate of the sample; the spectrum names its peaks.
- **Dating.** **Tools > Dating** turns a measurement into an age with its uncertainty, for radiocarbon, uranium-lead, potassium-argon and rubidium-strontium.
- **Nuclide chart.** **Tools > Nuclide chart** is a map of every known nuclide. Zoom in, click one, and add it to the sample.

![The chart of nuclides](chart.png)

## Use the command line

```bash
./build/decay C-14                                       # a million nuclei, five half-lives
./build/decay Rn-222 --amount 1MBq --time 5h
./build/decay U-238 --amount 1g --time 10Gy --log
./build/decay Tc-99m --amount 500MBq --time 1d          # m: an excited (metastable) state
./build/decay Pu-238 --amount 1kg --time 50y              # a space probe's power source
./build/decay Th-232 --chain                             # only show the chain
./build/decay U-238 --amount 1g --add U-235 7.2mg        # a mixture
./build/decay Cs-137 --amount 1MBq --distance 30cm --shield lead 1cm
./build/decay --open examples/02-technetium-generator.opendecay
./build/decay --help
```

Amounts can be a mass (`1mg`), an activity (`3.7MBq`, `1uCi`) or a number of nuclei (`1e6`). Every run prints its seed; pass it back with `--seed` to repeat the run.

The results go to `simulation.csv`. To plot them, install Matplotlib and run:

```bash
python3 plot_decay.py
```

## How it works

- **Data.** Half-lives, masses and decay modes of 3,448 nuclides and 738 excited states are in `data/nuclides.csv`. Ground states come from the [IAEA LiveChart of Nuclides](https://nds.iaea.org/livechart/), which is based on ENSDF. Excited states, and how often each decay ends in one, come from the [ENDF/B-VIII.1](https://www.nndc.bnl.gov/endf/) decay library, which also fills gaps in the IAEA table. `tools/update_nuclides.py` rebuilds the file.
- **Chain.** Starting from the chosen nuclide, the program follows every decay mode to its daughters until it reaches stable nuclides.
- **Odds.** For each time step it calculates the exact probability that a nucleus of one kind ends up as each other kind. Half-lives in one chain can range from billions of years to microseconds, and the size of the time step doesn't affect the accuracy.
- **Radiation.** ENDF/B also gives the average alpha, beta and gamma energy of each decay. Multiplied by the activity, that is the power the sample radiates: 567 watts for a kilogram of plutonium-238, the fuel of the Voyager probes.
- **Gamma rays.** The energies and intensities of the gamma and X-rays are also from ENDF/B (`data/gammas.csv`). How materials weaken them comes from the [NIST tables](https://www.nist.gov/pml/x-ray-mass-attenuation-coefficients), and the extra dose from photons that scatter in the shield from the standard [ANS-6.4.3](https://www.osti.gov/biblio/5441669). Without a shield, the results match published dose constants within about 2%.
- **Chance.** The nuclei are then shared out at random with those probabilities, a whole population at a time, so a gram (about 10²¹ nuclei) is as quick as a thousand nuclei.

The simulation is a library without any interface code (`src/core`). The window (`src/gui`) and the command line program (`src/cli`) are layers on top.

Optional parts are extensions: each one is a tab that derives from the class in `src/gui/extension.h` and is listed in `src/extensions/extensions.cpp`. The detector is the first; `-DOPENDECAY_DETECTOR=OFF` builds the program without it.

## Limitations

- Only excited states that ENDF/B lists as metastable are simulated. Shorter-lived ones are treated as decaying at once.
- Fission products are counted as "other" and not followed, and the energy of fission is not included. The program says so when it matters, as for Cf-252.
- Very rare cluster decays are left out.
- The dose is for gamma and X-rays above 15 keV from a small sample, without the sample's own shielding, beta rays or bremsstrahlung. It is the dose in air. Don't use it for safety decisions.
- The detector is simplified: it leaves out scattering in the room, photons that arrive together, and the escape peaks of pair production.

## The first version

The project began with two smaller programs that use made-up isotopes. They are still here and are built along with the rest.

**`nuclear`** ([main.cpp](main.cpp)) simulates one isotope 1,000 times and compares the mean and standard deviation with theory. Plot it with `plot.py`.

![Simulated decay curve next to the theoretical one](decay.png)

**`chain`** ([chain.cpp](chain.cpp)) simulates a chain A → B → C and compares it with the Bateman equations. Plot it with `plot_chain.py`.

![Nuclei of B levelling off, and the activities of A and B meeting](chain.png)

## License

[MIT](LICENSE)
