"""common: find moments at which many of the stars dip or brighten together (spacecraft, not stars).
For every star a 3.2-hour and a 1.6-hour dip is measured at every mid-time in units of its noise (dips of the
signal left out); the clipped mean over the stars shows the common events. Writes common_times.json.
Usage: python common.py part n_parts   (writes parts)      python common.py merge
"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *

G0, G1 = 120.0, 1600.0
LIM = 5.0 if common_times() else 6.0
N = int((G1 - G0) / DT)


def part(i, n):
    sig, stars, gaia = load_inputs()
    for s in sig[i::n]:
        qs = load_star(s["kic"]); mean_images(qs); fit_images(qs, gaia[s["kic"]])
        half = 0.75 * s["dur"] + 0.03
        for Q in qs:
            w = (Q.good & ~in_dip(Q.t, s["P"], s["t0"], half)).astype(np.uint8)
            pick_aperture(Q, w, s["dur"], 9.0, 2); light_curve(Q)
        S = Star(qs)
        res = []
        for h in (3.2, 1.6):
            D, W, _, _ = S.series(h / 24, max(9.0, 3 * h), 2, [(s["P"], s["t0"], half)])
            z = np.where(W > 0, D * np.sqrt(W), np.nan)
            k = np.rint((G0 + np.arange(N) * DT - S.grid.t0) / DU).astype(int)
            ok = (k >= 0) & (k < S.grid.n)
            o = np.full(N, np.nan); o[ok] = z[k[ok]]
            res.append(o)
        np.save(os.path.join(CACHE, f"z_{s['id']}.npy"), np.array(res, np.float32))
        print(s["id"], flush=True)


def merge():
    sig, _, _ = load_inputs()
    Z = np.array([np.load(os.path.join(CACHE, f"z_{s['id']}.npy")) for s in sig if s["id"] != "K38"])
    t = G0 + np.arange(N) * DT
    out = []
    for a, h in enumerate((3.2, 1.6)):
        z = np.clip(Z[:, a], -6, 6)
        n = np.isfinite(z).sum(0)
        m = np.where(n >= 15, np.nanmean(z, axis=0), 0.0) * np.sqrt(np.maximum(n, 1))      # strength of the mean
        x = m[n >= 15]
        sd = mad(x)
        print(f"{h} h: spread of the mean strength {sd:.3f}, most dip-like {x.max():.1f}, most bright {x.min():.1f}, over 6: {(np.abs(x) > 6 * sd).sum()}")
        for k in np.flatnonzero(np.abs(m) > LIM * sd):
            out.append((t[k] - 0.6 * h / 24, t[k] + 0.6 * h / 24, m[k] / sd))
    out += [tuple(q) for q in common_times()]            # a second round adds to the first
    out.sort()
    iv = []
    for a, b, s in out:
        if iv and a <= iv[-1][1] + 0.02: iv[-1][1] = max(iv[-1][1], b); iv[-1][2] = max(iv[-1][2], abs(s));
        else: iv.append([a, b, abs(s)])
    json.dump([[round(float(v), 3) for v in q] for q in iv], open(os.path.join(HERE, "common_times.json"), "w"))
    tot = sum(b - a for a, b, _ in iv)
    print("intervals", len(iv), "total days", round(tot, 2))
    for q in iv: print([round(float(v), 2) for v in q])


if __name__ == "__main__":
    merge() if sys.argv[1] == "merge" else part(int(sys.argv[1]), int(sys.argv[2]))
