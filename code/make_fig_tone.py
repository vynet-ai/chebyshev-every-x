"""Figure for the paper: the first zero of L(s, chi_-4), heard in the primes (an illustration).

Kite, Mon 11/30/2026. Run: python3 make_fig_tone.py  (numpy, matplotlib).
Reads ../numbers/chebyshev_1853.csv (from chebyshev_1853.py: primes up to 45 million,
prime sums in numpy float64, formula lines from mpmath at 20 digits); writes ../paper/fig_tone.pdf. Not a proof step.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "..", "numbers", "chebyshev_1853.csv"))))
x = np.array([float(r["x"]) for r in rows])
R = np.array([float(r["R_zero_part"]) for r in rows])
P = np.array([float(r["R_predicted_X"]) for r in rows])
ghost_key = [k for k in rows[0].keys() if k.startswith("R_ghost")][0]
Gh = np.array([float(r[ghost_key]) for r in rows])
sel = x >= 100
lx = np.log(x[sel])
s = np.sqrt(x[sel])

fig, ax = plt.subplots(figsize=(6.4, 3.0), dpi=200)
ax.plot(lx, Gh[sel] / s * 1e4, color="#C0392B", lw=0.9, ls=":", label="zeros at Re s = 0.55 (a world without the hypothesis)")
ax.plot(lx, P[sel] / s * 1e4, color="#5B45C9", lw=1.1, label="zeros on Re s = 1/2 (first zero 1/2 + 6.0209i)")
ax.plot(lx, R[sel] / s * 1e4, ".", color="#24232B", ms=1.6, label="primes up to $4.5\\times10^7$")
ax.set_xlabel(r"$\log x$")
ax.set_ylabel(r"zero part $/\sqrt{x}$ ($\times 10^{-4}$)")
ax.legend(loc="lower left", fontsize=6.5, frameon=False)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
out = os.path.join(HERE, "..", "paper", "fig_tone.pdf")
fig.savefig(out)
print(out)
