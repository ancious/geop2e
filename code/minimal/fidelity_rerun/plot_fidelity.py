#!/usr/bin/env python3
"""Figure 8 (R5-C): micro-scale fidelity ECDFs, common-success subset (= all 180 trials).
Times New Roman + STIX to match the manuscript figure family (fig13 fix)."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "Times New Roman", "mathtext.fontset": "stix", "pdf.fonttype": 42})

HERE = Path(__file__).resolve().parent
rows = [json.loads(l) for l in open(HERE / "results/pilot_trials.jsonl")]

METHODS = [("geop2e", "GeoP2E (Ours)", "#c0392b", "-", "o"),
           ("icpp2l", "Point-to-Plane ICP", "#8e44ad", "--", "D"),
           ("icpp2p", "Standard ICP", "#2980b9", "-.", "x")]

def ecdf(v):
    v = np.sort(np.asarray(v, float))
    return v, np.arange(1, len(v) + 1) / len(v)

fig, (a, b) = plt.subplots(1, 2, figsize=(9.8, 3.9))
thr = np.logspace(-6, -1, 240)
for key, label, c, ls, mk in METHODS:
    r = [t[f"{key}_rre"] for t in rows]
    v, p = ecdf(r)
    a.step(np.clip(v, 1e-6, None), p, where="post", color=c, ls=ls, lw=1.6,
           label=label)
    a.plot(np.median(r), 0.5, mk, color=c, ms=6, mfc="none" if mk != "o" else c, mew=1.6)
    te = [t[f"{key}_rte"] * 1e3 for t in rows]           # report in 1e-3 x diag
    v2, p2 = ecdf(te)
    b.step(v2, p2, where="post", color=c, ls=ls, lw=1.6)
    b.plot(np.median(te), 0.5, mk, color=c, ms=6, mfc="none" if mk != "o" else c, mew=1.6)

a.set_xscale("log")
a.set_xlim(1e-6, 1e-1); a.set_ylim(0, 1.02)
a.set_xlabel("Rotation error (deg)"); a.set_ylabel("Fraction of trials below threshold")
a.set_title("(a) Micro-scale rotation accuracy", fontsize=10.5)
a.grid(True, which="both", alpha=0.25, lw=0.5)
b.set_xlim(0, 1.0); b.set_ylim(0, 1.02)
b.set_xlabel(r"Translation error ($\times 10^{-3}$ bbox diag)")
b.set_title("(b) Micro-scale translation accuracy", fontsize=10.5)
b.grid(True, alpha=0.25, lw=0.5)
fig.legend(*a.get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(HERE / "fig8_fidelity.pdf", bbox_inches="tight")
fig.savefig(HERE / "fig8_fidelity.png", dpi=220, bbox_inches="tight")
med = {k: (np.median([t[f"{k}_rre"] for t in rows]), np.median([t[f"{k}_rte"] for t in rows]) * 1e3) for k, *_ in METHODS}
print("medians (rot deg, trans 1e-3 diag):", {k: (f"{v[0]:.2e}", f"{v[1]:.2e}") for k, v in med.items()})
print("saved fig8_fidelity.pdf/png")
