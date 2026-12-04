"""SA73 T133: PROTOCOL_T133.txt. Usage: python3 fade133.py <out.json>   (run from dmfit/, own code and data only)"""
import sys, os, json, numpy as np
from scipy.optimize import least_squares, minimize_scalar
import harness as H
gs = H.disks(); RD = H.PKG / 'data/SPARC/Rotmod_LTG'
for g in gs:
    g['x'] = g['r'] / (g['Re'] / 1.678)
    g['bulge'] = bool(np.loadtxt(os.path.join(RD, g['name'] + '_rotmod.dat'), comments='#', ndmin=2)[:, 5].max() > 0)
LO, HI = [9, -.5, -2.5], [14.5, 2, 1.5]
STARTS = [[11.7481, .8178, -.7119], [11.7481, .8178, 0.], [11.7481, .8178, -1.5]]
TABLE = ([1, 2.2, 4, 6, 10, 15], [-0.988, -0.880, -0.691, -0.506, -0.250, -0.077])
def rows(sel, lo, hi):
    out = []
    for g in sel:
        k = (g['x'] >= lo) & (g['x'] < hi)
        out += [dict(name=g['name'], kind='disk', r=r, gb=gb, go=go, ms=g['Ms'], mp=g['Mp'], re=g['Re'], z=0.) for r, gb, go in zip(g['r'][k], g['gbar'][k], g['gobs'][k])]
    return out
def pack(sel, lo, hi, counts=None):
    """Arrays for a zone; counts[i] repeats galaxy i (bootstrap) by scaling its weight."""
    a = H.arr(rows(sel, lo, hi))
    if counts is not None:
        mult = {g['name']: c for g, c in zip(sel, counts)}; m = np.array([mult[n] for n in a['name']], float)
        un, inv, ct = np.unique(a['name'], return_inverse=True, return_counts=True); tot = sum(mult[n] for n in un)
        a['hw'] = np.sqrt(m / (tot * ct[inv]))
    return a
def fit(a, cfix=None):
    def fun(th):
        t = th if cfix is None else [th[0], th[1], cfix]
        return a['hw'] * np.log10(a['go'] / H.gpred('ORIG', t, a))
    best = None
    for st in STARTS:
        if cfix is None: o = least_squares(fun, st, bounds=(LO, HI), max_nfev=400, ftol=1e-10, xtol=1e-10, gtol=1e-10)
        else: o = least_squares(fun, st[:2], bounds=(LO[:2], HI[:2]), max_nfev=400, ftol=1e-10, xtol=1e-10, gtol=1e-10)
        if best is None or o.fun @ o.fun < best[1]: best = (o.x, float(o.fun @ o.fun))
    return best
def zones3(sel, edges, counts=None):
    e1, e2 = edges; out = []
    for lo, hi in ((0, e1), (e1, e2), (e2, 1e9)):
        a = pack(sel, lo, hi, counts); th, loss = fit(a); out.append((th, loss, a))
    return out
def med_of_meds(sel, lo, hi): return float(np.median([np.median(g['x'][(g['x'] >= lo) & (g['x'] < hi)]) for g in sel if ((g['x'] >= lo) & (g['x'] < hi)).any()]))
def forecast(x): return float(np.interp(x, *TABLE))
def has(g, lo, hi): return bool(((g['x'] >= lo) & (g['x'] < hi)).any())
def study(sel, edges, nboot, seed=20261203, common=True):
    e1, e2 = edges; Z = ((0, e1), (e1, e2), (e2, 1e9))
    z = zones3(sel, edges) if common else [(lambda a: fit(a) + (a,))(pack([g for g in sel if has(g, lo, hi)], lo, hi)) for lo, hi in Z]
    med = [med_of_meds(sel, lo, hi) for lo, hi in Z]; fc = [forecast(m) for m in med]
    out = dict(n_gal=[int(len(np.unique(t[2]['name']))) for t in z], n_pts=[int(len(t[2]['r'])) for t in z], zone_median_x=[round(m, 2) for m in med],
               forecast_C=[round(v, 3) for v in fc], A=[round(float(t[0][0]), 3) for t in z], B=[round(float(t[0][1]), 3) for t in z], C=[round(float(t[0][2]), 3) for t in z],
               rms_dex=[round(float(np.sqrt(t[1])), 4) for t in z])
    out['outer_minus_inner'] = round(out['C'][2] - out['C'][0], 3); out['middle_minus_inner'] = round(out['C'][1] - out['C'][0], 3)
    out['forecast_outer_minus_inner'] = round(fc[2] - fc[0], 3); out['forecast_middle_minus_inner'] = round(fc[1] - fc[0], 3)
    if nboot and common:
        rng = np.random.default_rng(seed); bs = []
        for b in range(nboot):
            cnt = np.bincount(rng.integers(0, len(sel), len(sel)), minlength=len(sel)); keep = [g for g, c in zip(sel, cnt) if c > 0]; cc = [c for c in cnt if c > 0]
            try: bs.append([t[0] for t in zones3(keep, edges, cc)])
            except Exception as ex: print('boot fail', b, ex, flush=True)
        bs = np.array(bs); d = bs[:, 2, 2] - bs[:, 0, 2]; dm = bs[:, 1, 2] - bs[:, 0, 2]
        out.update(n_boot=int(len(bs)), C_err=[round(float(bs[:, i, 2].std(ddof=1)), 3) for i in range(3)], A_err=[round(float(bs[:, i, 0].std(ddof=1)), 3) for i in range(3)],
                   B_err=[round(float(bs[:, i, 1].std(ddof=1)), 3) for i in range(3)], outer_minus_inner_sd=round(float(d.std(ddof=1)), 3),
                   outer_minus_inner_95=[round(float(v), 3) for v in np.quantile(d, [.025, .975])], middle_minus_inner_sd=round(float(dm.std(ddof=1)), 3),
                   middle_minus_inner_95=[round(float(v), 3) for v in np.quantile(dm, [.025, .975])], frac_boot_fade_positive=round(float((d > 0).mean()), 4),
                   frac_boot_ordered=round(float(((bs[:, 0, 2] < bs[:, 1, 2]) & (bs[:, 1, 2] < bs[:, 2, 2])).mean()), 4))
    return out, z
res = {'protocol_sha256': open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'PROTOCOL_T133.sha256')).read().split()[0]}
allfit = fit(pack(gs, 0, 1e9)); res['all_149_all_points'] = dict(A=round(float(allfit[0][0]), 4), B=round(float(allfit[0][1]), 4), C=round(float(allfit[0][2]), 4), rms=round(float(np.sqrt(allfit[1])), 4))
print('ALL 149', res['all_149_all_points'], flush=True); assert abs(allfit[0][2] + .7119) < 2e-3 and abs(allfit[0][0] - 11.7481) < 2e-3
com = [g for g in gs if has(g, 0, 3) and has(g, 3, 6) and has(g, 6, 1e9)]; assert len(com) == 84
cf = fit(pack(com, 0, 1e9)); res['common_84_all_points'] = dict(A=round(float(cf[0][0]), 3), B=round(float(cf[0][1]), 3), C=round(float(cf[0][2]), 3), rms=round(float(np.sqrt(cf[1])), 4))
print('COMMON all points', res['common_84_all_points'], flush=True)
prim, z = study(com, (3, 6), 400); res['primary_common_84'] = prim; print('PRIMARY', json.dumps(prim), flush=True)
d, sd = prim['outer_minus_inner'], prim['outer_minus_inner_sd']
res['marks'] = {'1_fade_positive': bool(d > 0), '2_95pct_excludes_zero': bool(prim['outer_minus_inner_95'][0] > 0),
                '3_within_2sd_of_forecast_0.56': bool(abs(d - prim['forecast_outer_minus_inner']) <= 2 * sd), '4_ordered': bool(prim['C'][0] < prim['C'][1] < prim['C'][2])}
print('MARKS', res['marks'], flush=True)
res['loss_C_fixed_vs_free'] = [dict(zone=n, rms_C_free=round(float(np.sqrt(t[1])), 4), rms_C_at_all_points_value=round(float(np.sqrt(fit(t[2], cfix=cf[0][2])[1])), 4)) for n, t in zip(('inner', 'middle', 'outer'), z)]
print('LOSS', res['loss_C_fixed_vs_free'], flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
V = {}
V['every_galaxy_in_zone'] = study(gs, (3, 6), 0, common=False)[0]
for e in ((2.5, 5), (4, 8)):
    c2 = [g for g in gs if has(g, 0, e[0]) and has(g, e[0], e[1]) and has(g, e[1], 1e9)]; V[f'edges_{e[0]}_{e[1]}'] = study(c2, e, 200)[0]
nb = [g for g in com if not g['bulge']]; V['common_no_bulge'] = study(nb, (3, 6), 200)[0]
for k, v in V.items(): print('VARIANT', k, json.dumps(v), flush=True)
res['variants'] = V; json.dump(res, open(sys.argv[1], 'w'), indent=1)
# second method: galaxy by galaxy, paired
def meq(g, lo, hi):
    a = H.arr(rows([g], lo, hi))
    def f(lm):
        m = 10 ** lm; c = 10 ** (.905 - .101 * np.log10(m * H.h / 1e12)); rv = (H.G * m / (100 * H.hz(0.) ** 2)) ** (1 / 3)
        gp = a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC; return float(np.mean(np.log10(a['go'] / gp) ** 2))
    o = minimize_scalar(f, bounds=(8, 15), method='bounded', options=dict(xatol=1e-6)); return o.x
pair = []
for g in com:
    mi, mm, mo = meq(g, 0, 3), meq(g, 3, 6), meq(g, 6, 1e9); pair.append((np.log10(g['Ms']), np.log10(g['Re']), mi, mm, mo, g['bulge']))
P = np.array(pair, float); edge = lambda v: (v < 8.01) | (v > 14.99); ok = ~(edge(P[:, 2]) | edge(P[:, 4])); okm = ok & ~edge(P[:, 3])
def lin(y, k):
    X = np.column_stack([np.ones(k.sum()), P[k, 0] - 10, P[k, 1] - np.log10(3)]); co, *_ = np.linalg.lstsq(X, y[k], rcond=None)
    r = y[k] - X @ co; cov = np.linalg.inv(X.T @ X) * (r @ r) / (k.sum() - 3); return [round(float(v), 3) for v in co], [round(float(v), 3) for v in np.sqrt(np.diag(cov))], round(float(r.std()), 3)
rng = np.random.default_rng(20261203)
def boot(y, k, n=2000):
    idx = np.flatnonzero(k); s = []
    for _ in range(n):
        j = rng.choice(idx, len(idx)); X = np.column_stack([np.ones(len(j)), P[j, 0] - 10, P[j, 1] - np.log10(3)]); s.append(np.linalg.lstsq(X, y[j], rcond=None)[0][2])
    return round(float(np.std(s, ddof=1)), 3), [round(float(v), 3) for v in np.quantile(s, [.025, .975])]
m2 = dict(n_common=int(len(P)), n_at_bound_inner_or_outer=int((~ok).sum()), n_used=int(ok.sum()))
for name, y, k in (('inner_plane', P[:, 2], ok), ('middle_plane', P[:, 3], okm), ('outer_plane', P[:, 4], ok), ('outer_minus_inner_paired', P[:, 4] - P[:, 2], ok), ('middle_minus_inner_paired', P[:, 3] - P[:, 2], okm)):
    co, er, sc = lin(y, k); bsd, b95 = boot(y, k); m2[name] = dict(const_at_1e10_3kpc=co[0], mass_slope=co[1], size_slope=co[2], size_slope_err_ols=er[2], size_slope_err_boot=bsd, size_slope_95_boot=b95, scatter=sc)
res['second_method_galaxy_by_galaxy'] = m2; print('SECOND METHOD', json.dumps(m2), flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1); print('DONE')
