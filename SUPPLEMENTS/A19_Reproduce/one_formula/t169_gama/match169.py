"""T169 step 2: match GAMA (Taylor et al. masses) to SDSS spectra (MPA-JHU), offsets by color and mass.
Usage: python3 -I match169.py <dl169 dir> <out.json>"""
import sys, os, csv, io, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitsread as F
from scipy.spatial import cKDTree
DL = sys.argv[1]
sm = F.read_table(os.path.join(DL, 'StellarMassesv19.fits'), ['CATAID', 'Z', 'nQ', 'logmstar', 'fluxscale', 'uminusr'])
tc = F.read_table(os.path.join(DL, 'TilingCatv46.fits'), ['CATAID', 'RA', 'DEC'])
pos = dict(zip(tc['CATAID'].tolist(), zip(tc['RA'].tolist(), tc['DEC'].tolist())))
ok = (sm['nQ'] > 2) & (sm['Z'] > .02) & (sm['Z'] < .5) & np.isfinite(sm['logmstar']) & (sm['logmstar'] > 0) & (sm['fluxscale'] > 0)
G = [dict(id=int(c), z=float(z), lm=float(m + np.log10(fs)), ur=float(u)) for c, z, m, fs, u, k in zip(sm['CATAID'], sm['Z'], sm['logmstar'], sm['fluxscale'], sm['uminusr'], ok) if k and int(c) in pos]
gra = np.array([pos[g['id']][0] for g in G]); gde = np.array([pos[g['id']][1] for g in G])
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
tree = cKDTree(unit(gra, gde))
def rd(path):
    txt = [l for l in open(path, encoding='utf-8', errors='replace').read().splitlines() if l and not l.startswith('#')]
    return list(csv.DictReader(io.StringIO('\n'.join(txt))))
RED = (np.array([10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75]), np.array([.11, .12, .11, .10, .09, .08, .07]))
BLUE = (np.array([10.29, 10.63, 10.94, 11.18, 11.35, 11.54, 11.69]), np.array([.05, .07, .09, .08, .07, .07, .01]))
rows = []
for f in ('G09', 'G12', 'G15'):
    sd = rd(os.path.join(DL, 'sdss_%s.csv' % f)); sra = np.array([float(r['ra']) for r in sd]); sde = np.array([float(r['dec']) for r in sd])
    dist, idx = tree.query(unit(sra, sde), k=1); sep = 2 * np.degrees(np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
    for k, r in enumerate(sd):
        g = G[idx[k]]
        if sep[k] > 1.0 or abs(g['z'] - float(r['z'])) >= .01: continue
        col = 'red' if g['ur'] >= 2.2 else 'blue'; lmpa = float(r['lgm_tot_p50']); X, O = RED if col == 'red' else BLUE
        lv = lmpa - float(np.interp(lmpa, X, O))
        rows.append(dict(field=f, z=float(r['z']), color=col, log_mpa=lmpa, log_vagc=round(lv, 4), log_gama=round(g['lm'], 4), ur=round(g['ur'], 3)))
print('GAMA galaxies usable:', len(G), 'matched:', len(rows), {c: sum(r['color'] == c for r in rows) for c in ('red', 'blue')})
EDG = [9.5, 10.0, 10.5, 11.0, 11.3, 11.6, 12.5]; rng = np.random.default_rng(20261204)
def table(sel):
    out = []
    for lo, hi in zip(EDG[:-1], EDG[1:]):
        g = [r for r in sel if lo <= (r['log_gama'] + r['log_vagc']) / 2 < hi]
        if not g: out.append(dict(bin=[lo, hi], n=0)); continue
        d = np.array([r['log_gama'] - r['log_vagc'] for r in g]); mm = np.array([(r['log_gama'] + r['log_vagc']) / 2 for r in g])
        bs = [np.median(rng.choice(d, len(d))) for _ in range(1000)]
        out.append(dict(bin=[lo, hi], n=len(g), median_delta=round(float(np.median(d)), 3), ci68=np.percentile(bs, [16, 84]).round(3).tolist(),
                        spread=round(float(np.percentile(d, 84) - np.percentile(d, 16)) / 2, 3), median_mean_mass=round(float(np.median(mm)), 3)))
    return out
res = dict(n_matched=len(rows), n_by_field={f: sum(r['field'] == f for r in rows) for f in ('G09', 'G12', 'G15')})
for col in ('red', 'blue'):
    sel = [r for r in rows if r['color'] == col]
    res[col] = dict(n=len(sel), all_z=table(sel), z_0p1_0p4=table([r for r in sel if 0.1 <= r['z'] <= 0.4]), median_z=round(float(np.median([r['z'] for r in sel])), 3))
json.dump(dict(summary=res, matches=rows), open(sys.argv[2], 'w'))
for col in ('red', 'blue'):
    print(col, 'n', res[col]['n'], 'median z', res[col]['median_z'])
    for key in ('all_z', 'z_0p1_0p4'):
        print('  ', key, ['%s n %d d %+.3f ci %s m %.2f' % (b['bin'], b['n'], b['median_delta'], b['ci68'], b['median_mean_mass']) if b['n'] else '%s n 0' % b['bin'] for b in res[col][key]])
