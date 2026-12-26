"""Check sheets: per signal the folded light, the depth in each quarter and where the light goes missing."""
import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import sys, json, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from keplib import load_inputs, transit_shape, HERE
sig, stars, gaia = load_inputs()
R = {}
for l in open(os.path.join(HERE, "measurements.jsonl")):
    d = json.loads(l); R[d["id"]] = d
want = [i for i in (sys.argv[2:] or sorted(R)) if i in R and "error" not in R[i]]
out = sys.argv[1]
os.makedirs(os.path.join(HERE, "plots"), exist_ok=True)
apply_figure_style()
n = len(want)
fig, ax = plt.subplots(n, 3, figsize=(7.2, 1.45 * n + 0.4), squeeze=False, gridspec_kw=dict(width_ratios=(1.5, 1.2, 0.8)), layout="constrained")
for a, i in zip(ax, want):
    r = R[i]
    h, y, e = (np.array(r["fold"][k], float) for k in ("h", "ppm", "err"))
    a[0].errorbar(h, y, e, fmt="o", ms=2.2, lw=0.6, color="0.35")
    x = np.linspace(h.min(), h.max(), 400)
    ker = np.array([transit_shape((x + s * 0.4904) / 24, r["dur1_h"] / 24) for s in np.linspace(-0.5, 0.5, 15)]).mean(0)
    a[0].plot(x, -r["depth_ppm"] * ker, color="#C44E00", lw=1.2)
    a[0].set_title(f"{i}  P {r['P1']:.4f} d  {r['sigma']:.1f} sigma, own {r['sigma_own']:.1f}", loc="left")
    a[0].set_ylabel("ppm")
    q = r["quarter_depths"]; qx = np.array([int(k) for k in q]); qd = np.array([v[0] for v in q.values()]); qe = np.array([v[1] for v in q.values()])
    a[1].errorbar(qx, qd, qe, fmt="o", ms=2.5, lw=0.7, color="0.35"); a[1].axhline(0, color="0.7", lw=0.6); a[1].axhline(r["depth_ppm"], color="#C44E00", lw=0.8)
    a[1].set_xlim(-0.7, 17.7)
    p = r["pix"]
    g0 = gaia[r["kic"]][0]
    for s in gaia[r["kic"]]:
        a[2].plot(s["e"] - g0["e"], s["n"] - g0["n"], "o", ms=max(1.2, 1.3 * (21.5 - s["g"]) ** 0.75), mfc="none", mec="#1F5FA8", mew=0.8)
    t = np.linspace(0, 2 * np.pi, 80)
    a[2].plot(p["e"] + p["err"] * np.cos(t), p["n"] + p["err"] * np.sin(t), color="#C44E00", lw=0.8)
    a[2].plot(p["e"] + 3 * p["err"] * np.cos(t), p["n"] + 3 * p["err"] * np.sin(t), color="#C44E00", lw=0.6, ls=":")
    a[2].plot(p["e"], p["n"], "x", ms=4, color="#C44E00"); a[2].plot(0, 0, "+", ms=6, color="k")
    a[2].set_xlim(12, -12); a[2].set_ylim(-12, 12); a[2].set_aspect("equal")
    a[2].set_title(f"offset {p['sig']:.1f} sigma", loc="left")
ax[-1, 0].set_xlabel("Hours from mid-dip"); ax[-1, 1].set_xlabel("Quarter (depth, ppm)"); ax[-1, 2].set_xlabel("East (arcsec)")
f = os.path.join(HERE, "plots", out)
fig.savefig(f, dpi=130)
plt.close(fig)
print(f, n)
