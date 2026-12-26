"""Prints the measured numbers of all signals from measurements.jsonl in compact tables."""
import json, os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
f = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "measurements.jsonl")
R = {}
for l in open(f):
    d = json.loads(l); R[d["id"]] = d
ids = sorted(R)
bad = [i for i in ids if "error" in R[i]]
for i in bad: print(i, R[i]["error"], R[i]["trace"][-300:])
ids = [i for i in ids if i not in bad]
F = lambda v, n=1: "  -  " if v is None else f"{v:.{n}f}"
print("id    kic        P        n  depth  err  sigma given refin  own strF refFmax refFmed ceil+ ceil-  othAp  wgt/own | odd/err  even/err  dS | 1st  2nd | wo2  ev.chi2 q.chi2 sea.chi2")
for i in ids:
    r = R[i]; o, e = r["odd"], r["even"]
    ds = abs((o[0] or 0) - (e[0] or 0)) / math.hypot(o[1] or 1e9, e[1] or 1e9)
    f1 = r["first"][0] / r["first"][1] if r["first"][1] else float("nan"); f2 = r["second"][0] / r["second"][1] if r["second"][1] else float("nan")
    print(f"{i} {r['kic']:9d} {r['P1']:9.4f} {r['n_dips']:4d} {r['depth_ppm']:6.0f} {r['err_ppm']:4.0f} {r['sigma']:6.1f} {r['given_sigma']:5.1f} {r['sigma']-r['given_sigma']:5.1f} {r['sigma_own']:5.1f} {r['strongest_false']:4.1f} {r['ref_false_max']:5.1f} {r['ref_false_median']:5.1f}   {r['search_ceiling']['dips'][0]:5.1f} {r['search_ceiling']['upside_down'][0]:5.1f} {r['other_aperture']['sigma']:6.1f} {r.get('weighted',{}).get('sigma',0):5.1f}/{r.get('weighted',{}).get('sigma_own',0):4.1f} | {o[0]:5.0f}/{o[1]:3.0f} {e[0]:5.0f}/{e[1]:3.0f} {ds:4.1f} | {f1:4.1f} {f2:4.1f} | {r['sigma_wo_top2']:4.1f} {r['event_chi2']/max(r['event_dof'],1):5.2f} {r['quarter_chi2']/max(r['quarter_dof'],1):5.2f} {r['season_chi2']:5.1f}/{r['season_dof']}")
print()
print("id   offE   offN  err  sig   p   edge | s_t  s_best chi2/noise p | bestNb: e n g s own_depth dchi2 p_t p_n | seasons off(sig) | length best range tmax | half-phase other-phase(ph) wide(dt) | recovered prf_rms pm")
for i in ids:
    r = R[i]; p = r["pix"]
    nb = sorted(p["nb"], key=lambda q: -q["s"])[:1]
    nb = f"{nb[0]['e']:.1f} {nb[0]['n']:.1f} G{nb[0]['g']:.1f} s{nb[0]['s']:.1f} d{nb[0]['own_depth']:.3f} dc{nb[0]['dchi2']:.0f} {nb[0]['p_target']:.2f} {nb[0]['p_neigh']:.2f} both{nb[0].get('both')}" if nb else "none"
    se = " ".join(f"{k}:{v['sig']:.1f}" for k, v in p["season"].items())
    h = r.get("half_phase", {}); q = r.get("phase_best_other", {})
    print(f"{i} {p.get('sig_pos',0):4.1f}/{p.get('sig_gain',0):4.1f} {p['e']:6.2f} {p['n']:6.2f} {p['err']:4.2f} {p['sig']:5.1f} {p['gain_p']:5.3f} {int(p['edge'])} | {p['s_t']:5.1f} {p['s_best']:5.1f} {p['chi2']/p['chi2_noise']:5.2f} {p['chi2_p']:4.2f} | {nb} | {se} | {r['length_best_h']:4.1f} [{r['length_range_h'][0]:.1f},{r['length_range_h'][1]:.1f}] {r['tmax_h']:4.1f} | {h.get('sigma',0):4.1f} {q.get('sigma',0):4.1f}({q.get('phase',0):.2f}) {r['wide']['sigma']:5.1f}({r['wide']['dt']:.2f},{r['wide']['dP_over_P']*1e5:.0f}) | {r['recovered']:.2f} {r['prf_rms']:.3f} {math.hypot(*r['pm_arcsec_yr']):.2f}")
print()
print("other dips and sine")
for i in ids:
    r = R[i]; v = r["variation"]
    o = "; ".join(f"P{q['P']:.4f} {q['mes']:.0f}s {q['depth_ppm']:.0f}ppm {q['dur_h']}h n{q['n']} r{q['ratio']} dt{q['dt_from_signal']:.2f} hit{q['signal_dips_hit']:.2f}{' WING' if q['own_wing'] else ''}" for q in r["others"])
    print(f"{i} P{r['P1']:.4f} rp {r['rp_earth']:.2f} | sine {v['amp_ppm']:.0f} near {v['near_med_ppm']:.0f}/{v['near_max_ppm']:.0f} half {v['amp2_ppm']:.0f} near {v['near2_med_ppm']:.0f}/{v['near2_max_ppm']:.0f} star {v['peak_period']:.2f}d {v['peak_ppm']:.0f} | singles {len(r['single_dips'])} | {o}")
