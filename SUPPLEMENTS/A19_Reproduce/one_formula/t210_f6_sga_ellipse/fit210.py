"""SA73 T210 (PROTOCOL_T210.txt): one single-Sersic profile per galaxy fitted to its SGA-2020 r-band ellipse photometry
(isophotal semi-major axes at 22-26 mag/arcsec^2 and the magnitudes inside them). Usage: python3 -I fit210.py ellipse.csv out.csv"""
import sys, csv
import numpy as np
from scipy.special import gammainc, gammaincinv, gammaln
from scipy.optimize import least_squares
LV = ['22', '22.5', '23', '23.5', '24', '24.5', '25', '25.5', '26']; LN10 = np.log(10.)
def bn(n): return gammaincinv(2 * n, 0.5)
def model(p, q, mu, a):
    lre, mue, n = p; re = 10 ** lre; b = bn(n)
    base = 1 + (mu - mue) * LN10 / (2.5 * b); am = np.where(base > 0, re * np.abs(base) ** n, 0.)
    mtot = mue - 5 * lre - 2.5 * (np.log10(2 * np.pi * q * n) + (b + gammaln(2 * n) - 2 * n * np.log(b)) / LN10)
    P = gammainc(2 * n, b * (a / re) ** (1 / n)); mm = mtot - 2.5 * np.log10(np.clip(P, 1e-300, 1)); return am, mm, mtot
rows = list(csv.DictReader(open(sys.argv[1]))); out = []
for r in rows:
    q = float(r['BA']); mu = np.array([float(l) for l in LV]); a = np.array([float(r['SMA_SB' + l]) for l in LV]); ea = np.array([float(r['SMA_SB%s_ERR' % l]) for l in LV])
    m = np.array([float(r['R_MAG_SB' + l]) for l in LV]); em = np.array([float(r['R_MAG_SB%s_ERR' % l]) for l in LV])
    ok = np.isfinite(a) & (a > 0) & np.isfinite(m) & (m > 0); rec = dict(plateifu=r['plateifu'], sga_id=r['sga_id'], n_points=int(ok.sum()), BA=q, ELLIPSEBIT=r['ELLIPSEBIT'])
    if ok.sum() < 5 or not (q > 0):
        rec['status'] = 'too few points'; out.append(rec); continue
    mu, a, m = mu[ok], a[ok], m[ok]; sa = np.maximum(np.where(np.isfinite(ea[ok]) & (ea[ok] > 0), ea[ok], 0), 0.02 * a); sm = np.maximum(np.where(np.isfinite(em[ok]) & (em[ok] > 0), em[ok], 0), 0.02)
    def res(p):
        am, mm, _ = model(p, q, mu, a); return np.concatenate([(am - a) / sa, (mm - m) / sm])
    r50 = float(r['R_SMA50']) if float(r['R_SMA50']) > 0 else float(np.median(a)); best = None
    for n0 in (1., 2., 4., 6., 8., 10.):
        mue0 = float(np.interp(np.log10(r50), np.log10(a), mu)) if len(a) > 1 else 22.
        try: f = least_squares(res, [np.log10(r50), mue0, n0], bounds=([-1, 15, 0.5], [3, 32, 12]))
        except Exception: continue
        if best is None or f.cost < best.cost: best = f
    lre, mue, n = best.x; _, _, mtot = model(best.x, q, mu, a)
    rec.update(status='fit', n=round(float(n), 3), re_arcsec=round(float(10 ** lre), 3), mu_e=round(float(mue), 3), mtot=round(float(mtot), 3), chi2=round(float(2 * best.cost), 2),
               dof=int(2 * len(a) - 3), at_n_bound=bool(n > 11.9 or n < 0.51), R_SMA50=float(r['R_SMA50']), cog_mtot=float(r['R_COG_PARAMS_MTOT']), mw_r=float(r['mw_r']))
    out.append(rec)
keys = sorted({k for r in out for k in r}); w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=keys); w.writeheader(); [w.writerow(r) for r in out]
fit = [r for r in out if r.get('status') == 'fit']
print('fitted', len(fit), 'of', len(out), '| at n bound', sum(r['at_n_bound'] for r in fit), '| median chi2/dof', round(float(np.median([r['chi2'] / max(r['dof'], 1) for r in fit])), 2),
      '| median n', round(float(np.median([r['n'] for r in fit])), 2), '| median mtot - cog', round(float(np.median([r['mtot'] - r['cog_mtot'] for r in fit if r['cog_mtot'] > 0])), 3),
      '| median log(re/R_SMA50)', round(float(np.median([np.log10(r['re_arcsec'] / r['R_SMA50']) for r in fit if r['R_SMA50'] > 0])), 3))
for r in out:
    if r.get('status') != 'fit': print('  not fitted:', r)
