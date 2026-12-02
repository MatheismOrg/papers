"""SA73 T131: PROTOCOL_T131.txt. Usage: python3 -I part131.py <out.json>"""
import sys, json, importlib.util, numpy as np
from scipy.optimize import brentq
sp = importlib.util.spec_from_file_location('m', sys.argv[2]); src = open(sys.argv[2]).read().split('res = {}')[0]
M = {}; exec(compile(src.replace('import sys, json, numpy as np', 'import numpy as np'), 'mmw', 'exec'), M)
mnfw, mdisk, mref_from_dm, cdm, r200, moster, fc, fR = (M[k] for k in ('mnfw', 'mdisk', 'mref_from_dm', 'cdm', 'r200', 'moster', 'fc', 'fR'))
def draws(n=8000, seed=20261202):
    rng = np.random.default_rng(seed); mh = 10 ** rng.uniform(10.3, 12.8, n)
    ms = moster(mh) * 10 ** (0.15 * rng.standard_normal(n)); keep = (np.log10(ms) >= 8.5) & (np.log10(ms) <= 11); mh, ms = mh[keep], ms[keep]; m = len(mh)
    c = cdm(mh) * 10 ** (0.11 * rng.standard_normal(m)); lam = 0.035 * np.exp(0.5 * rng.standard_normal(m))
    mp = ms * 10 ** (-0.2027 * np.log10(ms) + 2.2607); md = np.minimum(mp / mh, 0.15)
    Rd = lam * r200(mh) * fc(c) ** -0.5 * fR(lam, c, md) / np.sqrt(2)
    return mh, ms, c, md, Rd
D = draws()
def gamma_full(ri, mh, c, Md, Rd, md):
    mi = mnfw(ri, mh, c); g = lambda rf: rf * (mdisk(rf, Md, Rd) + (1 - md) * mi) - ri * mi
    return brentq(g, ri * 1e-4, ri * 5) / ri
def dm_inside(r, mh, c, Md, Rd, md, nu):
    if nu == 0: return (1 - md) * mnfw(r, mh, c)
    f = lambda ri: ri * gamma_full(ri, mh, c, Md, Rd, md) ** nu - r
    ri = brentq(f, r * 0.5, r * 60); return (1 - md) * mnfw(ri, mh, c)
def plane(nu, nfit):
    mh, ms, c, md, Rd = D; out = []
    for i in range(len(mh)):
        r = nfit * Rd[i]
        try: out.append(mref_from_dm(dm_inside(r, mh[i], c[i], md[i] * mh[i], Rd[i], md[i], nu), r))
        except ValueError: out.append(np.nan)
    mref = np.array(out); ok = np.isfinite(mref); Re = 1.678 * Rd
    X = np.column_stack([np.ones(ok.sum()), np.log10(ms[ok] / 1e10), np.log10(Re[ok] / 3)]); y = np.log10(mref[ok])
    co, *_ = np.linalg.lstsq(X, y, rcond=None)
    return dict(nu=round(nu, 3), n=int(ok.sum()), dropped=int((~ok).sum()), A=round(float(co[0]), 3), B=round(float(co[1]), 3), C=round(float(co[2]), 3), rms=round(float((y - X @ co).std()), 3))
res = {'fitted': dict(A=11.748, B=0.818, C=-0.712)}
for nfit in (4, 2.2, 6):
    lo, hi = 0., 1.; trail = []
    while hi - lo > 0.01:
        mid = (lo + hi) / 2; p = plane(mid, nfit); trail.append(p); print(nfit, p, flush=True)
        if p['C'] > -0.712: lo = mid
        else: hi = mid
    best = min(trail, key=lambda p: abs(p['C'] + .712))
    best['marks'] = {'1_B_within_0.20': abs(best['B'] - .818) <= .2, '2_A_within_0.3': abs(best['A'] - 11.748) <= .3, '3_rms_le_0.45': best['rms'] <= .45}
    res[f'rfit_{nfit}Rd'] = dict(best=best, trail=trail); json.dump(res, open(sys.argv[1], 'w'), indent=1)
print('DONE', {k: v['best'] for k, v in res.items() if k != 'fitted'})
