"""assemble: verdict and results.csv from the measured numbers (measurements.jsonl, final_noise.jsonl).

Rule, the same for every signal
  FAILS     the light goes missing at another place (offset over 5 sigma, better fit there), or the mean strength
            against the star's own noise in the three kinds of photometry is below 4.7 (the strongest of 15,900
            random clocks that got the same small search)
  DOUBTFUL  there, but: under 6 sigma against own noise in at least one of the three kinds of photometry,
            or a dip half way between the dips at 3 sigma or more in all three, or data of one quarter only
  STANDS    everything else, after halves, seasons, odd/even, single dips, length, sine and neighbours were looked at
"""
import json, os, csv, math
HERE = os.path.dirname(os.path.abspath(__file__))
rd = lambda f: {d["id"]: d for d in map(json.loads, open(os.path.join(HERE, f)))}
R, N = rd("measurements.jsonl"), rd("final_noise.jsonl")
hidden = json.load(open(os.path.join(HERE, "hidden.json")))


def thirds(ev):
    """Depth and error of every third dip, from the list of single dips."""
    out = []
    for k in range(3):
        e = [x for x in ev if x[0] % 3 == k and x[4]]; w = [(x[4] / x[3]) ** 2 for x in e]
        out.append((sum(a * x[3] for a, x in zip(w, e)) / sum(w), 1 / math.sqrt(sum(w)), len(e)))
    return out


remark = {   # what is worth knowing beyond the rule; numbers are filled in from the measurements
    "K08": "the weakest that stands, with uneven seasons ({s0} to {smax} ppm)",
    "K28": "{h1:.0f} ppm deep in the first half and {h2:.0f} in the second",
    "K53": "centre of the lost light {off:.1f} arcsec off, not significant",
}
rows, extra, table, old = [], [], [], []
for i in sorted(R):
    r, n = R[i], N[i]; p = r["pix"]; ph = n["phot"]; m = ph["mine"]
    spread = m["spread"]; sig, err, dep = r["sigma"], r["err_ppm"], r["depth_ppm"]
    own = [sig / spread, ph["photometer"]["sigma_own"], ph["weighted"]["sigma_own"]]
    mean = sum(own) / 3; lo, hi = min(own), max(own)
    cal = math.sqrt(-2 * math.log(p["gain_p"])) if p["gain_p"] >= 0.005 else max(3.26, p["sig_gain"])
    off = min(p["sig_pos"], cal); dist = math.hypot(p["e"], p["n"])
    nb = sorted(p["nb"], key=lambda q: q["dchi2"])
    better = nb[0] if nb and nb[0]["dchi2"] < 0 else None
    hw = [ph[k]["half"] / ph[k]["half_err"] for k in ("mine", "photometer", "weighted")]
    f1 = r["first"][0] / r["first"][1]; f2 = r["second"][0] / r["second"][1]
    oe = (r["odd"][0] - r["even"][0]) / math.hypot(r["odd"][1], r["even"][1])
    oth = [o for o in r["others"] if o["n"] > 4]
    same = [o for o in oth if abs(o["P"] / r["P1"] - 1) < 2e-3]
    bo = r["phase_best_other"]
    rng = f"{lo:.1f} to {hi:.1f} sigma"
    if off > 5:
        v = "FAILS"
        if better:
            why = (f"The light is lost {dist:.1f} arcsec from the target, on Gaia {better['sid']} (G {better['g']:.1f}, {abs(better['e']):.1f} arcsec "
                   f"{'east' if better['e'] > 0 else 'west'}, {abs(better['n']):.1f} {'north' if better['n'] > 0 else 'south'}), which fits with {better['s']:.0f} sigma against {p['s_t']:.0f} for the target.")
            short = f"on Gaia star G {better['g']:.1f}, {math.hypot(better['e'], better['n']):.1f}\" away ({better['s']:.0f} vs {p['s_t']:.0f} sigma)"
        else:
            h = hidden[i]
            why = (f"The light is lost {dist:.1f} arcsec from the target ({abs(p['e']):.1f} west, {abs(p['n']):.1f} north) in all four seasons, with {p['s_best']:.0f} sigma there against {p['s_t']:.0f} on the target, and "
                   f"no listed Gaia star is there (one as faint as G {h['faintest_g']:.1f} would do).")
            short = f"light lost {dist:.1f}\" away in all four seasons, no Gaia star listed there"
    elif mean < 4.7:
        v = "FAILS"
        why = f"Only {rng} in three ways of summing the light, while random clocks given the same small search reach 4.7."
        short = f"only {rng}"
        if same:
            o = same[0]; why = f"Only {rng} at the stated time, while the star's real dips have this period but come {abs(o['dt_from_signal']):.2f} days {'later' if o['dt_from_signal'] > 0 else 'earlier'} ({o['depth_ppm']:.0f} ppm, {o['mes']:.0f} sigma)."
            short = f"wrong time: real dips {o['dt_from_signal']:+.2f} d ({o['mes']:.0f} sigma)"
        elif bo["sigma"] > 6:
            why = f"Only {rng} at the stated time, while a dip with this period comes {bo['days']:.2f} days later ({bo['depth_ppm']:.0f} ppm, {bo['sigma']:.1f} sigma)."
            short = f"wrong time: dip {bo['days']:+.2f} d ({bo['sigma']:.1f} sigma)"
    elif r["n_quarters"] == 1:
        v = "DOUBTFUL"
        th = thirds(r["events"])
        why = (f"At {rng} and on the target, but pixels exist for one quarter only ({r['n_dips']} dips), so repeating through the mission cannot be tested, "
               f"and every third dip looks deeper ({th[0][0]:.0f} +- {th[0][1]:.0f} ppm against {th[1][0]:.0f} +- {th[1][1]:.0f} and {th[2][0]:.0f} +- {th[2][1]:.0f}).")
        short = f"only one quarter of pixels exists ({r['n_dips']} dips); every third dip looks deeper"
    elif lo < 6:
        v = "DOUBTFUL"
        why = f"Not safely over 6 sigma ({rng} depending on how the light is summed)"
        short = f"strength {rng}"
        if r["length_range_h"][1] < 0.35 * r["tmax_h"]:
            why += f", and short ({r['length_best_h']:.1f} h where a central transit takes up to {r['tmax_h']:.1f} h)"
            short += f"; short, {r['length_best_h']:.1f} of {r['tmax_h']:.1f} h"
        if i == "K04":
            why += f", and the light is lost {dist:.1f} +- {p['err']:.1f} arcsec off, towards a G 17.0 neighbour that alone does not fit"
            short += f"; light lost {dist:.1f}\" towards a G 17 neighbour (which alone does not fit)"
        why += "."
    elif min(hw) >= 3:
        v = "DOUBTFUL"
        why = f"At {rng} and on the target, but a weak dip lies half way between the dips ({m['half']:.0f} +- {m['half_err']:.0f} ppm, {min(hw):.1f} to {max(hw):.1f} sigma, same length), so a blended eclipsing pair is not excluded."
        short = f"weak dip half way ({m['half']:.0f}+-{m['half_err']:.0f} ppm, {min(hw):.1f}-{max(hw):.1f} sigma)"
    else:
        v = "STANDS"
        why = f"At {rng} against its own noise in three ways of summing the light, seen in both halves ({f1:.1f} and {f2:.1f} sigma) and lost at the target within {off:.1f} sigma"
        short = f"{lo:.1f}-{hi:.1f} sigma three ways"
        q = [x for x in r["season_corr"].values()]; add = []
        if i in remark:
            add.append(remark[i].format(h1=r["first"][0], h2=r["second"][0], off=dist, s0=f"{min(q)[0]:.0f}+-{min(q)[1]:.0f}", smax=f"{max(q)[0]:.0f}+-{max(q)[1]:.0f}"))
        if r["length_range_h"][0] > 1.08 * r["tmax_h"]:
            add.append(f"a little longer ({r['length_best_h']:.1f} h) than a central transit on a circular orbit ({r['tmax_h']:.1f} h)")
        if oth:
            add.append("the star also dips every " + ("0.66" if i == "K07" else " and ".join(sorted({f"{o['P']:.2f}" for o in oth}, key=float))) + " d (masked)")
        if add: why += "; " + "; ".join(add); short += "; " + "; ".join(add)
        why += "."
    sea = ";".join("nan" if x[0] is None else f"{x[0]:.0f}" for x in r["season"].values())
    rows.append(dict(id=i, kic=r["kic"], period_used=r["P1"], t0_used=r["t1"], depth_ppm=round(dep, 1), depth_err_ppm=round(err, 1), sigma=round(sig, 2),
                     own_noise_spread=round(spread * err, 1), sigma_own_noise=round(own[0], 2), strongest_false_clock=round(m["strongest"], 2),
                     odd_ppm=round(r["odd"][0], 1), odd_err=round(r["odd"][1], 1), even_ppm=round(r["even"][0], 1), even_err=round(r["even"][1], 1),
                     first_half_sigma=round(f1, 2), second_half_sigma=round(f2, 2), season_depths=sea, n_dips=r["n_dips"],
                     offset_east_arcsec=round(p["e"], 2), offset_north_arcsec=round(p["n"], 2), offset_err_arcsec=round(p["err"], 2), offset_sigma=round(off, 1),
                     best_neighbor=better["sid"] if better else "none", verdict=v, reason=why))
    extra.append(dict(id=i, sigma_at_given_ephemeris=round(r["given_sigma"], 2), given_length_h=round(r["dur0_h"], 2), length_used_h=round(r["dur1_h"], 2), length_best_h=round(r["length_best_h"], 2),
                      length_low_h=round(r["length_range_h"][0], 2), length_high_h=round(r["length_range_h"][1], 2), longest_circular_h=round(r["tmax_h"], 2),
                      own_sigma_my_aperture=round(own[0], 2), own_sigma_photometer_aperture=round(own[1], 2), own_sigma_weighted_pixels=round(own[2], 2),
                      odd_minus_even_sigma=round(oe, 2), season_chi2=round(r["season_chi2"], 1), season_dof=r["season_dof"], share_of_two_strongest_dips=round(r["top2_share"], 3), sigma_without_them=round(r["sigma_wo_top2"], 2),
                      half_way_ppm=round(m["half"], 1), half_way_err=round(m["half_err"], 1), half_way_sigma_three_ways=";".join(f"{x:.1f}" for x in hw),
                      strongest_other_phase_sigma=round(bo["sigma"], 1), strongest_other_phase_days=round(bo["days"], 2), upside_down_peak_sigma=round(n["upside_down"][0], 2), upside_down_peak_days=round(n["upside_down"][1], 2),
                      sine_ppm=round(r["variation"]["amp_ppm"], 1), sine_nearby_max_ppm=round(r["variation"]["near_max_ppm"], 1), target_strength_pixels=round(p["s_t"], 1), best_place_strength_pixels=round(p["s_best"], 1),
                      window_h=r["window_h"], polynomial=r["order"], planted_dip_recovered=round(r["recovered"], 3), lone_dips_masked=len(r["single_dips"]),
                      other_dips="; ".join(f"P {o['P']:.5f} d, {o['depth_ppm']:.0f} ppm, {o['mes']:.0f} sigma" for o in r["others"])))
    od = r["odd"][0] - r["even"][0]; oerr = math.hypot(r["odd"][1], r["even"][1])
    table.append(f"| {i} | {v} | {dep:.0f} ± {err:.0f} | {sig:.1f} / {own[0]:.1f} | {p['e']:+.1f}, {p['n']:+.1f} ± {p['err']:.1f} ({off:.1f}) | {od:+.0f} ± {oerr:.0f} ({abs(oe):.1f}) | {short} |")
    old.append(f"{i} | {v} | {dep:.0f}±{err:.0f} | {sig:.1f} | {own[0]:.1f} | {p['e']:+.1f} E {p['n']:+.1f} N ±{p['err']:.1f} ({off:.1f}) | {oe:+.1f} | {short}")
for name, q in (("results.csv", rows), ("more_numbers.csv", extra)):
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(q[0])); w.writeheader(); w.writerows(q)
from math import exp, sqrt
print("every 2nd, 3rd, 4th dip against the common depth: smallest chances")
pv = []
for i in sorted(R):
    r = R[i]
    if r["sigma"] < 4.7: continue
    for k in ("2", "3", "4"):
        z = r["multiples"][k]; n0 = len(z); x = sum((v - r["sigma"] / sqrt(n0)) ** 2 for v in z)
        pr = {1: math.erfc(sqrt(x / 2)), 2: exp(-x / 2), 3: math.erfc(sqrt(x / 2)) + sqrt(2 * x / math.pi) * exp(-x / 2)}[n0 - 1]
        pv.append((pr, i, int(k), z))
pv.sort(); print(len(pv), "tests"); [print("  ", round(a, 4), b, "every", c_, d_) for a, b, c_, d_ in pv[:4]]
c = {}
for q in rows: c[q["verdict"]] = c.get(q["verdict"], 0) + 1
print(c, len(rows)); print("\n".join(table))
