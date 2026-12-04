"""T170 step C: KiDS total masses as Brouwer et al. (2021), colors from GAMA, offsets against the VAGC scale (and GAMA).
Usage: python3 -I match170c.py <dl170> <dl169> <out.json>"""
import sys, os, csv, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 't169_gama')); import fitsread as F
from scipy.spatial import cKDTree
M = json.load(open(os.path.join(sys.argv[1], 'match170a.json')))
GP = {r['ID']: r for r in csv.DictReader(open(os.path.join(sys.argv[1], 'gaap170.csv')))}
sm = F.read_table(os.path.join(sys.argv[2], 'StellarMassesv19.fits'), ['CATAID', 'Z', 'nQ', 'logmstar', 'fluxscale', 'uminusr'])
tc = F.read_table(os.path.join(sys.argv[2], 'TilingCatv46.fits'), ['CATAID', 'RA', 'DEC']); pos = dict(zip(tc['CATAID'].tolist(), zip(tc['RA'].tolist(), tc['DEC'].tolist())))
ok = (sm['nQ'] > 2) & (sm['Z'] > .02) & (sm['Z'] < .5) & (sm['logmstar'] > 0) & (sm['fluxscale'] > 0)
G = [(float(pos[int(c)][0]), float(pos[int(c)][1]), float(m + np.log10(f)), float(u)) for c, m, f, u, k in zip(sm['CATAID'], sm['logmstar'], sm['fluxscale'], sm['uminusr'], ok) if k and int(c) in pos]
def unit(r, d):
    r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
tree = cKDTree(unit(np.array([g[0] for g in G]), np.array([g[1] for g in G])))
RED = (np.array([10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75]), np.array([.11, .12, .11, .10, .09, .08, .07]))
BLUE = (np.array([10.29, 10.63, 10.94, 11.18, 11.35, 11.54, 11.69]), np.array([.05, .07, .09, .08, .07, .07, .01]))
rows = []
dist, j = tree.query(unit(np.array([m['ra'] for m in M]), np.array([m['dec'] for m in M])), k=1); sep = 2 * np.degrees(np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
for k, m in enumerate(M):
    gp = GP.get(m['id'])
    if gp is None or sep[k] > 1.0: continue
    gr = float(gp['MAG_GAAP_r'])
    if not (0 < gr < 90) or not (0 < m['mag_auto_calib'] < 90): continue
    lk = m['mass_best'] + (gr - m['mag_auto_calib']) / 2.5 + 0.056
    g = G[j[k]]; col = 'red' if g[3] >= 2.2 else 'blue'; X, O = RED if col == 'red' else BLUE
    lv = m['log_mpa'] - float(np.interp(m['log_mpa'], X, O))
    rows.append(dict(color=col, z=m['z_sdss'], z_ann=m['z_ann'], log_kids=round(lk, 4), log_vagc=round(lv, 4), log_gama=round(g[2], 4), log_mpa=m['log_mpa']))
print('KiDS with SDSS, GAaP and GAMA color:', len(rows), {c: sum(r['color'] == c for r in rows) for c in ('red', 'blue')})
EDG = [9.5, 10.0, 10.5, 11.0, 11.3, 11.6, 12.5]; rng = np.random.default_rng(20261204)
def table(sel, ref):
    out = []
    for lo, hi in zip(EDG[:-1], EDG[1:]):
        g = [r for r in sel if lo <= (r['log_kids'] + r[ref]) / 2 < hi]
        if not g: out.append(dict(bin=[lo, hi], n=0)); continue
        d = np.array([r['log_kids'] - r[ref] for r in g]); mm = np.array([(r['log_kids'] + r[ref]) / 2 for r in g])
        bs = [np.median(rng.choice(d, len(d))) for _ in range(1000)]
        out.append(dict(bin=[lo, hi], n=len(g), median_delta=round(float(np.median(d)), 3), ci68=np.percentile(bs, [16, 84]).round(3).tolist(),
                        spread=round(float(np.percentile(d, 84) - np.percentile(d, 16)) / 2, 3), median_mean_mass=round(float(np.median(mm)), 3)))
    return out
res = dict(n=len(rows))
for col in ('red', 'blue'):
    sel = [r for r in rows if r['color'] == col]
    res[col] = dict(n=len(sel), vs_vagc=table(sel, 'log_vagc'), vs_gama=table(sel, 'log_gama'), median_abs_zann_minus_z=round(float(np.median([abs(r['z_ann'] - r['z']) for r in sel])), 3))
json.dump(dict(summary=res, matches=rows), open(sys.argv[3], 'w'))
for col in ('red', 'blue'):
    print(col, 'n', res[col]['n'], '|zann - z|', res[col]['median_abs_zann_minus_z'])
    for key in ('vs_vagc', 'vs_gama'):
        print('  ', key, ['%.2f n %d d %+.3f' % (b['median_mean_mass'], b['n'], b['median_delta']) for b in res[col][key] if b['n']])
