"""SA73 T235 (PROTOCOL_T235.txt): the frozen STASH-2, STASH (with its gas term) and Moster against the DESI DR1 dwarf
halo masses of Shao, Zu et al. (2026, arXiv:2609.04351, Table 3, log<M_h> of centrals, M200m). Loads T207's and T212's
definitions only (no file of theirs is rewritten). Usage (from dmfit/): PYTHONPATH=. python3 t235_shao_shmr/shao235.py"""
import json, re, types, io, contextlib
import numpy as np
from scipy.optimize import brentq
src7 = open('t207_desi_dwarf_lensing/desi207.py').read(); src7 = src7[:src7.index("out = {'n_SPARC_for_relations'")]
D = types.ModuleType('d207')
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src7, 't207_desi_dwarf_lensing/desi207.py', 'exec'), D.__dict__)
src12 = open('t212_stash2_desi/stash2_212.py').read(); src12 = src12[src12.index('M = D.M'):src12.index("out = {'DM'")]
N = dict(D=D, np=np); exec(compile(src12, 't212_stash2_desi/stash2_212.py', 'exec'), N)
M, H, TH, halos, FC = N['M'], N['H'], N['TH'], N['halos'], N['FC']
K, S = H.K, M.S
H_LITTLE, OM0 = 0.7, 0.3
def om_z(z): return OM0 * (1 + z) ** 3 / (OM0 * (1 + z) ** 3 + 1 - OM0)
def f_nfw(x): return np.log(1 + x) - x / (1 + x)
def m200c_to_m200m(logm, c, z):
    target = om_z(z) * f_nfw(c) / c ** 3; x = brentq(lambda x: f_nfw(x) / x ** 3 - target, 1e-3 * c, 100 * c)
    return float(logm + np.log10(f_nfw(x) / f_nfw(c)))
def pr(s):
    m = re.match(r'\s*(-?\d+\.?\d*)_\{(-?\d+\.?\d*)\}\^\{\+?(-?\d+\.?\d*)\}', s); return float(m.group(1)), abs(float(m.group(2))), float(m.group(3))
T = json.load(open('t235_shao_shmr/shao_tables.json'))
t1 = {r[0]: r for r in T['table1']['rows'] if len(r) > 2 and r[0][:1].isdigit()}; t3 = {r[0]: r for r in T['table3']['rows'] if len(r) > 2 and r[0][:1].isdigit()}
def bins(group):
    out = []
    for lab, r in t3.items():
        lo, hi = (float(x) for x in lab.replace('\u2013', '-').split('-'))
        if (group == 'dwarf' and hi > 9.61) or (group == 'mw' and not (9.59 < lo < 10.59)): continue
        lmh, dn, up = pr(r[9]); z = 0.5 * (float(t1[lab][1]) + float(t1[lab][2]))
        out.append(dict(bin=lab, z=round(z, 4), logMstar=round(0.5 * (lo + hi) - 2 * np.log10(H_LITTLE), 3), logMh_obs=round(lmh - np.log10(H_LITTLE), 3), err=0.5 * (up + dn)))
    return out
def predict(b, shift):
    lm = b['logMstar'] + shift; z = b['z']
    l1, l2, g, w = halos(lm, z)
    ms = 10 ** lm; re_ = 10 ** np.polyval(D.coeff[0], lm); mhi = 10 ** np.polyval(D.coeff[1], lm)
    a1 = H.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=ms + 1.33 * mhi, re=re_, z=z)])
    c = float(np.atleast_1d(M.halo(TH, a1)[1])[0])
    lmo = D.moster(b['logMstar'], z); cm = float(np.atleast_1d(K.c_dm14(10 ** lmo, z))[0])
    return dict(gate=round(g, 4), w=round(w, 3), c=round(c, 2), logM_stash=round(m200c_to_m200m(l1, c, z), 3), logM_stash2=round(m200c_to_m200m(l2, c * FC ** g, z), 3),
                logM_moster=round(m200c_to_m200m(lmo, cm, z), 3), m200m_over_m200c_stash=round(m200c_to_m200m(l1, c, z) - l1, 3))
def score(res, extra=0.0):
    sc = {}
    for rec in ('stash', 'stash2', 'moster'):
        d = np.array([x['d_' + rec] for x in res]) + extra; e = np.array([x['err'] for x in res])
        mean, chi2 = float(d.mean()), float(np.mean((d / e) ** 2))
        sc[rec] = dict(mean_d=round(mean, 3), chi2_per_bin=round(chi2, 2), mark='AGREES' if (abs(mean) <= 0.20 and chi2 <= 2) else ('DISAGREES' if abs(mean) > 0.30 else 'MIXED'))
    return sc
out = {}
for key, group, shift, extra in (('PRIMARY: dwarf bins, +0.14 to SPARC scale', 'dwarf', 0.14, 0.0), ('check 1: dwarf bins, no shift', 'dwarf', 0.0, 0.0),
                                 ('check 2: dwarf bins, +0.14, medians for 0.2 dex scatter (d - 0.046)', 'dwarf', 0.14, -0.046),
                                 ('check 3 (information only): Milky-Way-like bins, +0.14', 'mw', 0.14, 0.0)):
    res = []
    for b in bins(group):
        p = predict(b, shift); res.append(dict(b, **p, d_stash=round(b['logMh_obs'] - p['logM_stash'], 3), d_stash2=round(b['logMh_obs'] - p['logM_stash2'], 3), d_moster=round(b['logMh_obs'] - p['logM_moster'], 3)))
    out[key] = dict(scores=score(res, extra), bins=res); print(key, json.dumps(out[key]['scores']))
    for x in res: print('   %-9s z %.3f logM* %.2f obs %.2f +- %.2f | gate %.2f c %.1f | STASH d %+.2f | STASH-2 d %+.2f | Moster d %+.2f' % (x['bin'], x['z'], x['logMstar'], x['logMh_obs'], x['err'], x['gate'], x['c'], x['d_stash'], x['d_stash2'], x['d_moster']))
json.dump(out, open('t235_shao_shmr/res235.json', 'w'), indent=1)
