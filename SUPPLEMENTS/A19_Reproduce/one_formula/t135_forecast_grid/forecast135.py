"""SA73 T135 Part 1: PROTOCOL_T135.txt. Usage: python3 forecast135.py <two_signs132.py> <mmw130.py> <out.json>"""
import sys, json, numpy as np
from scipy.stats import norm
src = open(sys.argv[1]).read().split("\nres = {'protocol_sha256'")[0]
argv = sys.argv; sys.argv = [argv[1], argv[2]]
G = {'__name__': 't132'}; exec(compile(src, 't132', 'exec'), G); sys.argv = argv
draws, prep, eta_bin, r200, cdm, moster, fc, fR, HG, HM = (G[k] for k in ('draws', 'prep', 'eta_bin', 'r200', 'cdm', 'moster', 'fc', 'fR', 'HG', 'HM'))
R0 = np.logspace(np.log10(40), np.log10(200), 10); GRID = [round(9 + .25 * i, 2) for i in range(9)]; K80 = 1.96 + norm.ppf(.8)
def draws_s(n, seed, lo, hi, sig_lam):
    rng = np.random.default_rng(seed); lmh = rng.uniform(lo, hi, n); mh = 10 ** lmh
    ms = moster(mh) * 10 ** (0.15 * rng.standard_normal(n))
    c = cdm(mh) * 10 ** (0.11 * rng.standard_normal(n)); lam = 0.035 * np.exp(sig_lam * rng.standard_normal(n))
    mp = ms * 10 ** (-0.2027 * np.log10(ms) + 2.2607); md = np.minimum(mp / mh, 0.15)
    Rd = lam * r200(mh) * fc(c) ** -0.5 * fR(lam, c, md) / np.sqrt(2)
    return dict(lmh=lmh, lms=np.log10(ms), c=c, lre=np.log10(1.678 * Rd), w=np.interp(lmh, HG, HM), part=rng.integers(0, 10, n))
D = prep(draws(2000000, 20261203, 10.0, 14.5)); Ds = prep(draws_s(2000000, 20261203, 10.0, 14.5, 0.5))
assert np.allclose(D['lre'], Ds['lre']) and np.allclose(D['w'], Ds['w'])
out = dict(model='T132 frozen (nu = 0.20), statistic: fixed-concentration NFW stack fit 40-200 kpc, three size classes', grid=[])
for cen in GRID:
    e = eta_bin(D, cen, R0)
    out['grid'].append(dict(log_Mstar=cen, eta_model=e['eta'], size_scatter_dex=e['size_scatter'], logM200_lens_all=e['logM_all'],
        se_80pct_vs_zero=round(abs(e['eta']) / K80, 4), se_80pct_vs_minus0p6=round((e['eta'] + .6) / K80, 4), eta_minus0p6=-0.6, eta_zero=0.0))
    print(out['grid'][-1], flush=True)
scat = {}
for s in (0.5, 0.4, 0.3, 0.2):
    Dv = prep(draws_s(2000000, 20261203, 10.0, 14.5, s)); scat[s] = (eta_bin(Dv, 10.0, R0)['size_scatter'], Dv)
    print('sigma_ln_lambda', s, 'size scatter at 10.0:', scat[s][0], flush=True)
best = min(scat, key=lambda s: abs(scat[s][0] - 0.21)); Dv = scat[best][1]
out['variant_matched_size_scatter'] = dict(sigma_ln_lambda=best, size_scatter_at_10=scat[best][0], scatter_by_sigma={str(k): v[0] for k, v in scat.items()},
    grid=[dict(log_Mstar=cen, eta=eta_bin(Dv, cen, R0)['eta']) for cen in GRID])
print('VARIANT', out['variant_matched_size_scatter'], flush=True)
json.dump(out, open(argv[3], 'w'), indent=1)
