"""hidden: light lost at the best position, in parts of the target's light, and the faintest star that could lose it."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from keplib import *
sig, stars, gaia = load_inputs(); R = {}
for l in open(os.path.join(HERE, "measurements.jsonl")):
    d = json.loads(l); R[d["id"]] = d
out = {}
for i in sys.argv[1:]:
    r = R[i]; st = gaia[r["kic"]]; qs = load_star(r["kic"]); mean_images(qs); fit_images(qs, st)
    im = np.load(os.path.join(CACHE, f"img_{i}.npz")); a = b = 0.0
    for Q in qs:
        if f"q{Q.q}" not in im: continue
        x, y, D, sd, B, T = im[f"q{Q.q}"]; o = Q.Mi @ np.array([r["pix"]["raw_e"], r["pix"]["raw_n"]])
        g = np.zeros(x.size); prf_img(x.copy(), y.copy(), Q.xt + o[0], Q.yt + o[1], Q.shape, g); g = g * Q.flux[0]
        a += (g * D / sd ** 2).sum(); b += (g * g / sd ** 2).sum()
    f = a / b
    out[i] = dict(lost_ppm_of_target=f * 1e6, err=1e6 / math.sqrt(b), g_target=st[0]["g"], faintest_g=st[0]["g"] - 2.5 * math.log10(f))
    print(i, {k: round(v, 2) for k, v in out[i].items()}, "distance", round(math.hypot(r["pix"]["e"], r["pix"]["n"]), 2))
json.dump(out, open(os.path.join(HERE, "hidden.json"), "w"))
