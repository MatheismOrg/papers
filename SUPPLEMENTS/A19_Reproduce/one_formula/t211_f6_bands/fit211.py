"""SA73 T211 (PROTOCOL_T211.txt): T210's single-Sersic fit (fit210.py) in a chosen band and mode.
mode full = isophotal points and magnitudes inside them (r only); cog = magnitudes only; iso = isophotal points only (r).
Usage: python3 -I fit211.py ellipse211.csv BAND MODE out.csv"""
import sys, csv
import numpy as np
from scipy.special import gammainc, gammaincinv, gammaln
from scipy.optimize import least_squares
LV = ['22', '22.5', '23', '23.5', '24', '24.5', '25', '25.5', '26']; LN10 = np.log(10.)
band, mode = sys.argv[2], sys.argv[3]; assert band in 'GRZ' and mode in ('full', 'cog', 'iso') and (band == 'R' or mode == 'cog')
def bn(n): return gammaincinv(2 * n, 0.5)
def model(p, q, mu, a):
    lre, mue, n = p; re = 10 ** lre; b = bn(n)
    base = 1 + (mu - mue) * LN10 / (2.5 * b); am = np.where(base > 0, re * np.abs(base) ** n, 0.)
    mtot = mue - 5 * lre - 2.5 * (np.log10(2 * np.pi * q * n) + (b + gammaln(2 * n) - 2 * n * np.log(b)) / LN10)
    P = gammainc(2 * n, b * (a / re) ** (1 / n)); mm = mtot - 2.5 * np.log10(np.clip(P, 1e-300, 1)); return am, mm, mtot
out = []
for r in csv.DictReader(open(sys.argv[1])):
    q = float(r['BA']); mu = np.array([float(l) for l in LV]); a = np.array([float(r['SMA_SB' + l]) for l in LV]); ea = np.array([float(r['SMA_SB%s_ERR' % l]) for l in LV])
    m = np.array([float(r['%s_MAG_SB%s' % (band, l)]) for l in LV]); em = np.array([float(r['%s_MAG_SB%s_ERR' % (band, l)]) for l in LV])
    ok = np.isfinite(a) & (a > 0) & np.isfinite(m) & (m > 0)
    rec = dict(plateifu=r['plateifu'], band=band, mode=mode, n_points=int(ok.sum()), mw=float(r['MW_TRANSMISSION_' + band]), R_SMA50=float(r['R_SMA50']))
    if ok.sum() < 5 or not (q > 0): rec['status'] = 'too few points'; out.append(rec); continue
    mu, a, m = mu[ok], a[ok], m[ok]; sa = np.maximum(np.where(np.isfinite(ea[ok]) & (ea[ok] > 0), ea[ok], 0), 0.02 * a); sm = np.maximum(np.where(np.isfinite(em[ok]) & (em[ok] > 0), em[ok], 0), 0.02)
    def res(p):
        am, mm, _ = model(p, q, mu, a); parts = []
        if mode in ('full', 'iso'): parts.append((am - a) / sa)
        if mode in ('full', 'cog'): parts.append((mm - m) / sm)
        return np.concatenate(parts)
    r50 = float(r['R_SMA50']) if float(r['R_SMA50']) > 0 else float(np.median(a)); best = None
    for n0 in (1., 2., 4., 6., 8., 10.):
        mue0 = float(np.interp(np.log10(r50), np.log10(a), mu))
        try: f = least_squares(res, [np.log10(r50), mue0, n0], bounds=([-1, 15, 0.5], [3, 32, 12]))
        except Exception: continue
        if best is None or f.cost < best.cost: best = f
    _, _, mtot = model(best.x, q, mu, a); npar = len(res(best.x))
    rec.update(status='fit', n=round(float(best.x[2]), 3), re_arcsec=round(float(10 ** best.x[0]), 3), mtot=round(float(mtot), 3), chi2=round(float(2 * best.cost), 2), dof=int(npar - 3),
               at_n_bound=bool(best.x[2] > 11.9 or best.x[2] < 0.51))
    out.append(rec)
keys = sorted({k for x in out for k in x}); w = csv.DictWriter(open(sys.argv[4], 'w', newline=''), fieldnames=keys); w.writeheader(); [w.writerow(x) for x in out]
fit = [x for x in out if x.get('status') == 'fit']
print(band, mode, 'fitted', len(fit), 'of', len(out), '| at n bound', sum(x['at_n_bound'] for x in fit), '| median n', round(float(np.median([x['n'] for x in fit])), 2),
      '| median log(re/R_SMA50)', round(float(np.median([np.log10(x['re_arcsec'] / x['R_SMA50']) for x in fit if x['R_SMA50'] > 0])), 3))
