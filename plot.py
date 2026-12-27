"""Draw the voltage at every bus of the 16-bus network, before and after adding the capacitor."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from gridloom import capacitor_for, read, solve

BACK, GREEN, RED, TEXT = "#E6E1C6", "#0F4A3C", "#F2351F", "#14231E"
BASE, WEAK = 100, 16
plt.rcParams.update({"text.color": TEXT, "axes.labelcolor": TEXT, "axes.edgecolor": TEXT, "xtick.color": TEXT, "ytick.color": TEXT})

buses, branches = read("networks/16-bus")
bus = [int(b["bus"]) for b in buses]
before = np.abs(solve(buses, branches, BASE)[0])
size = capacitor_for(buses, branches, BASE, WEAK)
fixed = [dict(b, capacitor_pu=size / BASE) if b["bus"] == WEAK else b for b in buses]
after = np.abs(solve(fixed, branches, BASE)[0])

fig, ax = plt.subplots(figsize=(9, 4.6), facecolor=BACK)
ax.set_facecolor(BACK)
ax.axhspan(0.95, 1.05, color=GREEN, alpha=0.12, lw=0, label="Healthy range")
ax.plot(bus, after, "o", mfc="none", mec=GREEN, ms=11, label=f"With a {size:.0f} MVAr capacitor at bus {WEAK}")
ax.plot(bus, before, "o", color=GREEN, ms=6, label="As built")
low = before < 0.95
ax.plot(np.array(bus)[low], before[low], "o", color=RED, ms=8)
for b, v in zip(np.array(bus)[low], before[low]):
    ax.annotate(f"Bus {b}: {v:.3f}", (b, v), textcoords="offset points", xytext=(-10, -4), ha="right")
ax.set(xticks=bus, xlabel="Bus", ylabel="Voltage (1 = normal)", ylim=(0.82, 1.07))
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.14), ncols=3)
fig.savefig("voltages.png", dpi=150, bbox_inches="tight")
