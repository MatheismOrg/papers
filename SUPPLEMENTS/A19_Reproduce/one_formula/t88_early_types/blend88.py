"""SA73 T88, 1 December 2026: where the formula's 0.003 dex on the early types sits, and whether the order of the three
accounts is stable. Reads the files written by pred88.py. A look after the results, under no protocol; nothing is adopted.
    python3 t88_early_types/blend88.py      -> t88_early_types/res88_blend.json
1. Error at each galaxy's inner point (stellar dynamics) and outer point (H I), for the formula, standard halos and MOND.
2. An equal mix of the formula's halo and the standard halo, g = g_bar + (g_dark,formula + g_dark,standard) / 2:
   its error; the same with the weight chosen on the other 15 galaxies for each galaxy in turn; a paired bootstrap."""
import numpy as np, json
A = np.load('t88_early_types/etg_A19.npz'); M = np.load('t88_early_types/etg_MOSTER.npz'); gmond = np.load('t88_early_types/etg_gmond.npy')
for k in ('go', 'gb', 'r', 'ms', 'mp', 're'): assert np.allclose(A[k], M[k], rtol=1e-10), k
assert (A['name'] == M['name']).all()
go, gb, name, r, re_ = A['go'], A['gb'], A['name'], A['r'], A['re']
gA, gM = A['gpred'], M['gpred']; dA, dM = gA - gb, gM - gb
names = np.unique(name); n = len(names)
def per_gal(pred): return np.array([np.mean(np.log10(go[name == g] / pred[name == g]) ** 2) for g in names])
def rmse(pred): return float(np.sqrt(per_gal(pred).mean()))          # the benchmark's error: each galaxy weighs equally
mix = lambda w: gb + (1 - w) * dA + w * dM
out = {'galaxies': n, 'points': len(go), 'formula_all_data': rmse(gA), 'standard_halos': rmse(gM), 'MOND': rmse(gmond)}
inner = np.array([np.argmin(np.where(name == g, r, np.inf)) for g in names]); outer = np.array([np.argmax(np.where(name == g, r, -np.inf)) for g in names])
eA, eM, eO = np.log10(go / gA), np.log10(go / gM), np.log10(go / gmond)    # negative: the model predicts too much
for lab, ix in (('inner', inner), ('outer', outer)):
    out[lab] = {'median_r_over_re': float(np.median(r[ix] / re_[ix])),
                'formula_rms': float(np.sqrt(np.mean(eA[ix] ** 2))), 'standard_halos_rms': float(np.sqrt(np.mean(eM[ix] ** 2))), 'MOND_rms': float(np.sqrt(np.mean(eO[ix] ** 2))),
                'formula_mean': float(eA[ix].mean()), 'standard_halos_mean': float(eM[ix].mean()), 'MOND_mean': float(eO[ix].mean()),
                'corr_formula_standard': float(np.corrcoef(eA[ix], eM[ix])[0, 1])}
out['mix_equal'] = rmse(mix(0.5))
ws = np.linspace(0, 1, 101); curve = np.array([rmse(mix(w)) for w in ws]); out['mix_best_weight_in_sample'] = float(ws[curve.argmin()]); out['mix_best_in_sample'] = float(curve.min())
pg = np.array([per_gal(mix(w)) for w in ws]); loo = []
for i in range(n):
    keep = np.arange(n) != i; loo.append(pg[np.sqrt(pg[:, keep].mean(1)).argmin(), i])
out['mix_weight_chosen_without_the_galaxy'] = float(np.sqrt(np.mean(loo)))
rng = np.random.default_rng(88); pa, pm, pb = per_gal(gA), per_gal(gM), per_gal(mix(0.5)); ix = rng.integers(0, n, (20000, n))
bs = lambda x, y: [float(v) for v in np.percentile(np.sqrt(x[ix].mean(1)) - np.sqrt(y[ix].mean(1)), [2.5, 50, 97.5])]
out['boot_mix_minus_standard'] = bs(pb, pm); out['boot_mix_minus_formula'] = bs(pb, pa); out['boot_formula_minus_standard'] = bs(pa, pm)
out['galaxies_formula_below_standard'] = int((pa < pm).sum()); out['galaxies_mix_below_both'] = int(((pb < pa) & (pb < pm)).sum())
print(json.dumps(out, indent=1)); json.dump(out, open('t88_early_types/res88_blend.json', 'w'), indent=1)
