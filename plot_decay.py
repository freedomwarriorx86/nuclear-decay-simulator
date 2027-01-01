"""Plot the activities and radiated power written by the decay program.

    python3 plot_decay.py                   reads simulation.csv
    python3 plot_decay.py run.csv run.png   other files
"""
import csv
import sys

import matplotlib.pyplot as plt

UNITS = [("Gy", 365.2422e9 * 86400), ("My", 365.2422e6 * 86400),
         ("ky", 365.2422e3 * 86400), ("y", 365.2422 * 86400),
         ("d", 86400), ("h", 3600), ("min", 60), ("s", 1),
         ("ms", 1e-3), ("us", 1e-6), ("ns", 1e-9)]

source = sys.argv[1] if len(sys.argv) > 1 else "simulation.csv"
image = sys.argv[2] if len(sys.argv) > 2 else "simulation.png"

with open(source) as file:
    rows = list(csv.DictReader(file))

times = [float(row["Time_s"]) for row in rows]
unit, seconds = next((u for u in UNITS if times[-1] >= u[1]), UNITS[-1])
times = [t / seconds for t in times]

simulated = {}
expected = {}
for column in rows[0]:
    if not column.endswith("_Bq"):
        continue
    name = column[:-3]
    activity = [float(row[column]) for row in rows]
    peak = activity.index(max(activity))
    if activity[peak] == 0:
        continue
    decay_constant = activity[peak] / float(rows[peak][name])
    simulated[name] = activity
    expected[name] = [decay_constant * float(row[name + "_expected"])
                      for row in rows]

if not expected:
    sys.exit("Nothing in this file is radioactive.")
highest = max(max(values) for values in expected.values())
# Skip members too rare to see.
names = [n for n in expected if max(expected[n]) > 0.01 * highest]

# Solid lines are the exact averages. The random run is drawn faintly behind
# them; it only stands out where few nuclei exist at the same time.
fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 8), sharex=True)


def draw(axis, label, color, run, average):
    axis.plot(times, run, color=color, alpha=0.25, linewidth=1)
    axis.plot(times, average, color=color, label=label)


for i, name in enumerate(names):
    color = plt.cm.tab20(i % 20) if len(names) > 10 else f"C{i}"
    draw(top, name, color, simulated[name], expected[name])
top.set_ylim(0, 1.2 * highest)
top.set_ylabel("Activity (Bq)")
top.set_title(f"Decay chain of {names[0]}")

strongest = 0
for kind, color in (("Alpha", "C3"), ("Beta", "C0"), ("Gamma", "C2")):
    run = [float(row[f"{kind}_W"]) for row in rows]
    average = [float(row[f"{kind}_W_expected"]) for row in rows]
    if max(average) > 0:
        draw(bottom, kind, color, run, average)
        strongest = max(strongest, max(average))
if strongest > 0:
    bottom.set_ylim(0, 1.2 * strongest)
    bottom.legend(fontsize="small")
bottom.set_ylabel("Radiated power (W)")
bottom.set_xlabel(f"Time ({unit})")

# Evenly spaced times get an ordinary axis, others a logarithmic one.
if len(times) > 2 and times[1] < 0.5 * times[-1] / (len(times) - 1):
    bottom.set_xscale("log")
    bottom.set_xlim(times[1], times[-1])

top.grid(True)
bottom.grid(True)
top.legend(fontsize="small")
fig.tight_layout()
fig.savefig(image, dpi=150)
plt.show()
