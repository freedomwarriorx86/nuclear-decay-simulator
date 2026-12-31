import csv
import matplotlib.pyplot as plt
import math

times = []
populations = []

with open("decay.csv", "r") as file:
    reader = csv.DictReader(file)
    for row in reader:
        times.append(float(row["Time"]))
        populations.append(int(row["RemainingNuclei"]))

initial_nuclei = 10000
half_life = 10.0
decay_constant = math.log(2) / half_life

theoretical = [
    initial_nuclei * math.exp(-decay_constant * t)
    for t in times
]

plt.plot(times, populations, label="Monte Carlo simulation")
plt.plot(times, theoretical, label="Theoretical decay", linestyle="--")

plt.xlabel("Time (seconds)")
plt.ylabel("Remaining nuclei")
plt.title("Radioactive Decay Simulation")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.savefig("decay.png", dpi=150)
plt.show()