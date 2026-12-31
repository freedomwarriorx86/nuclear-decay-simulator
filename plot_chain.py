import csv
import matplotlib.pyplot as plt

with open("chain.csv") as file:
    rows = list(csv.DictReader(file))

data = {name: [float(row[name]) for row in rows] for name in rows[0]}
time = data["Time"]

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5))

left.plot(time, data["B"], label="B, simulated")
left.plot(time, data["TheoryB"], "--", label="B, Bateman equation")
left.set_title("B builds up, then levels off")
left.set_ylabel("Nuclei of B")

right.plot(time, data["ActivityA"], label="Activity of A")
right.plot(time, data["ActivityB"], label="Activity of B")
right.set_title("Secular equilibrium: the activities meet")
right.set_ylabel("Decays per second")

for axis in (left, right):
    axis.set_xlabel("Time (seconds)")
    axis.set_ylim(bottom=0)
    axis.grid(True)
    axis.legend()

fig.tight_layout()
fig.savefig("chain.png", dpi=150)
plt.show()
