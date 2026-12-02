"""SA73 T98, 1 December 2026: all early types scored in the paper taken together: the 16 of the benchmark (two points
each; files written by t88_early_types/pred88.py) and the 17 outside it at five half-light radii (t97_sluggs). Each galaxy
weighs equally (its mean squared error in log acceleration). The formula on all data with the frozen coefficients.
A summary computed after the results, under no protocol.
    python3 t98_early_pooled/pooled33.py        (run from one_formula/, after the two scripts above)"""
import json, numpy as np
A = np.load('t88_early_types/etg_A19.npz'); M = np.load('t88_early_types/etg_MOSTER.npz'); gmond = np.load('t88_early_types/etg_gmond.npy')
go, name = A['go'], A['name']; names = np.unique(name)
pg = lambda pred: np.array([np.mean(np.log10(go[name == g] / pred[name == g]) ** 2) for g in names])
b = {'formula': pg(A['gpred']), 'standard_halos': pg(M['gpred']), 'MOND': pg(gmond)}
s = json.load(open('t97_sluggs/res97_sluggs.json'))['log_error_by_galaxy']
e = {k: np.array(s[k]) ** 2 for k in b}
allg = {k: np.concatenate([b[k], e[k]]) for k in b}; n = len(allg['formula'])
rms = lambda v: float(np.sqrt(v.mean())); rng = np.random.default_rng(98); ix = rng.integers(0, n, (20000, n))
out = dict(galaxies=int(n), benchmark=int(len(names)), outside=int(len(e['formula'])),
           rms_all={k: round(rms(v), 4) for k, v in allg.items()}, rms_benchmark={k: round(rms(v), 4) for k, v in b.items()}, rms_outside={k: round(rms(v), 4) for k, v in e.items()})
for k in ('standard_halos', 'MOND'):
    d = np.sqrt(allg['formula'][ix].mean(1)) - np.sqrt(allg[k][ix].mean(1))
    out['formula_minus_' + k] = dict(difference=round(rms(allg['formula']) - rms(allg[k]), 4), ci95=[round(float(x), 4) for x in np.percentile(d, [2.5, 97.5])],
                                     galaxies_formula_lower=int((allg['formula'] < allg[k]).sum()), share_of_draws_formula_lower=round(float((d < 0).mean()), 3))
print(json.dumps(out, indent=1)); json.dump(out, open('t98_early_pooled/res98_pooled33.json', 'w'), indent=1)
