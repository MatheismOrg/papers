"""SA73 T238 (PROTOCOL_T238.txt): SAGA-recipe minus NSA stellar masses at log M* 8.2 to 9.8 (mean of the two), and T212
rerun at the implied steps. Usage (from dmfit/): PYTHONPATH=. python3 t238_saga_scale/off238.py ../dl238/nsa_absmag.csv"""
import sys, csv, json, types, io, contextlib
import numpy as np
R = list(csv.DictReader(open(sys.argv[1])))
def col(k): return np.array([float(r[k]) for r in R])
z = col('z'); rng = np.random.default_rng(20261205); out = dict(n_rows=len(R))
def saga(g, r): return 1.254 + 1.098 * (g - r) - 0.4 * (r - 0.775)
def med(d):
    b = [np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(2000)]; lo, hi = np.percentile(b, [2.5, 97.5])
    return dict(n=int(len(d)), median=round(float(np.median(d)), 3), ci95=[round(float(lo), 3), round(float(hi), 3)], spread_16_84=[round(float(np.percentile(d, 16)), 3), round(float(np.percentile(d, 84)), 3)])
for lab, mk, gk, rk in (('elpetro', 'elpetro_mass', 'elpetro_absmag_g', 'elpetro_absmag_r'), ('sersic', 'sersic_mass', 'sersic_absmag_g', 'sersic_absmag_r')):
    g, r = col(gk), col(rk); m = col(mk); ok = (m > 0) & np.isfinite(g) & np.isfinite(r) & (g > -30) & (g < -5) & (r > -30) & (r < -5)
    nsa = np.log10(np.where(ok, m, 1.)) + 0.310; sg = saga(g, r); mean = 0.5 * (nsa + sg); sel = ok & (mean > 8.2) & (mean < 9.8)
    d = (sg - nsa)[sel]; out['y_' + lab] = med(d)
    out['y_' + lab + '_by_bin'] = {f'{a:.1f}-{a + 0.4:.1f}': med((sg - nsa)[sel & (mean >= a) & (mean < a + 0.4)]) for a in (8.2, 8.6, 9.0, 9.4)}
out['step_T212_elpetro_route'] = round(0.177 - out['y_elpetro']['median'], 3); out['step_T212_sersic_route'] = round(0.100 - out['y_sersic']['median'], 3)
src7 = open('t207_desi_dwarf_lensing/desi207.py').read(); src7 = src7[:src7.index("out = {'n_SPARC_for_relations'")]
D = types.ModuleType('d207')
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src7, 't207_desi_dwarf_lensing/desi207.py', 'exec'), D.__dict__)
src12 = open('t212_stash2_desi/stash2_212.py').read(); src12 = src12[src12.index('M = D.M'):src12.index("out = {'DM'")]
N = dict(D=D, np=np); exec(compile(src12, 't212_stash2_desi/stash2_212.py', 'exec'), N); halos = N['halos']
for lab, shift in (('T212 reproduced (+0.14)', 0.14), ('T212 at the elpetro-route step', out['step_T212_elpetro_route']), ('T212 at the sersic-route step', out['step_T212_sersic_route'])):
    res = []
    for b in D.bins:
        l1, l2, gg, w = halos(b['logMstar'] + shift); lmo = D.moster(b['logMstar'])
        res.append(dict(d_stash=b['logMhalo'] - l1, d_stash2=b['logMhalo'] - l2, d_moster=b['logMhalo'] - lmo, err=b['err']))
    sc = {}
    for rec in ('stash', 'stash2', 'moster'):
        d = np.array([x['d_' + rec] for x in res]); e = np.array([x['err'] for x in res]); mean, chi2 = float(d.mean()), float(np.mean((d / e) ** 2))
        sc[rec] = dict(mean_d=round(mean, 3), chi2_per_bin=round(chi2, 2), mark='AGREES' if (abs(mean) <= 0.20 and chi2 <= 2) else ('DISAGREES' if abs(mean) > 0.30 else 'MIXED'))
    out[lab] = dict(step=shift, scores=sc)
print(json.dumps(out, indent=1)); json.dump(out, open('t238_saga_scale/res238.json', 'w'), indent=1)
