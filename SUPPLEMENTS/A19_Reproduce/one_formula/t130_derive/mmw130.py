"""SA73 T130: PROTOCOL_T130.txt. Usage: python3 -I mmw130.py <out.json>"""
import sys, json, numpy as np
from scipy.optimize import brentq
h = 0.671; RHOC = 2.775e11 * h ** 2 / 1e9            # Msun / kpc^3
FB = 0.0490 / 0.3175
def r200(m): return (3 * m / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
def cdm(m): return 10 ** (0.905 - 0.101 * np.log10(m * h / 1e12))
def ff(x): return np.log1p(x) - x / (1 + x)
def mnfw(r, m, c): rv = r200(m); return m * ff(c * r / rv) / ff(c)
def moster(mh):
    N, M1, b, g = 0.0351, 10 ** 11.590, 1.376, 0.608
    return mh * 2 * N / ((mh / M1) ** -b + (mh / M1) ** g)
def fc(c): return 2 / 3 + (c / 21.5) ** 0.7
def fR(lam, c, md): return (lam / 0.1) ** (-0.06 + 2.71 * md + 0.0047 / lam) * (1 - 3 * md + 5.2 * md ** 2) * (1 - 0.019 * c + 0.00025 * c ** 2 + 0.52 / c)
def mdisk(r, Md, Rd): x = r / Rd; return Md * (1 - (1 + x) * np.exp(-x))
def dm_contracted(rf, mh, c, Md, Rd):
    md = Md / mh
    g = lambda ri: ri * mnfw(ri, mh, c) - rf * (mdisk(rf, Md, Rd) + (1 - md) * mnfw(ri, mh, c))
    ri = brentq(g, rf * 1e-3, rf * 50); return (1 - md) * mnfw(ri, mh, c)
def mref_from_dm(dm, r):
    f = lambda lm: np.log10((1 - FB) * mnfw(r, 10 ** lm, cdm(10 ** lm))) - np.log10(dm)
    lo, hi = 5., 19.
    if f(lo) * f(hi) > 0: return np.nan
    return 10 ** brentq(f, lo, hi)
def run(nfit, contract, n=40000, seed=20261202):
    rng = np.random.default_rng(seed); lmh = rng.uniform(10.3, 12.8, n); mh = 10 ** lmh
    ms = moster(mh) * 10 ** (0.15 * rng.standard_normal(n)); keep = (np.log10(ms) >= 8.5) & (np.log10(ms) <= 11)
    mh, ms = mh[keep], ms[keep]; m = len(mh)
    c = cdm(mh) * 10 ** (0.11 * rng.standard_normal(m)); lam = 0.035 * np.exp(0.5 * rng.standard_normal(m))
    mp = ms * 10 ** (-0.2027 * np.log10(ms) + 2.2607); md = np.minimum(mp / mh, 0.15)
    Rd = lam * r200(mh) * fc(c) ** -0.5 * fR(lam, c, md) / np.sqrt(2); Re = 1.678 * Rd
    out = []
    for i in range(m):
        r = nfit * Rd[i]
        dm = dm_contracted(r, mh[i], c[i], md[i] * mh[i], Rd[i]) if contract else (1 - md[i]) * mnfw(r, mh[i], c[i])
        out.append(mref_from_dm(dm, r))
    mref = np.array(out); ok = np.isfinite(mref); nbad = int((~ok).sum()); mref, ms, Re, m = mref[ok], ms[ok], Re[ok], int(ok.sum()); X = np.column_stack([np.ones(m), np.log10(ms / 1e10), np.log10(Re / 3)])
    coef, *_ = np.linalg.lstsq(X, np.log10(mref), rcond=None); resid = np.log10(mref) - X @ coef
    return dict(n=int(m), no_solution=nbad, A=round(float(coef[0]), 3), B=round(float(coef[1]), 3), C=round(float(coef[2]), 3), rms=round(float(resid.std()), 3),
                median_Re_kpc=round(float(np.median(Re)), 2), size_slope=round(float(np.polyfit(np.log10(ms), np.log10(Re), 1)[0]), 3))
res = {}
for name, nf, ct in (('primary_4Rd_contracted', 4, True), ('2.2Rd_contracted', 2.2, True), ('6Rd_contracted', 6, True), ('4Rd_no_contraction', 4, False)):
    r = run(nf, ct); r['marks'] = {'1_C_negative': r['C'] < 0, '2_C_within_0.25': abs(r['C'] + .712) <= .25, '3_B_within_0.20': abs(r['B'] - .818) <= .2, '4_A_within_0.3': abs(r['A'] - 11.748) <= .3}
    res[name] = r; print(name, r, flush=True)
res['fitted'] = dict(A=11.748, B=0.818, C=-0.712)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
