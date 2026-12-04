"""T168 step 2: match SDSS spectra (MPA-JHU masses) to CFHTLenS galaxies within 1 arcsec; offsets by color and mass.
Usage: python3 -I match168.py <dl168 dir> <out.json>"""
import sys, os, csv, io, json, numpy as np
from scipy.spatial import cKDTree
DL = sys.argv[1]
def rd(path):
    txt = open(path, encoding='utf-8', errors='replace').read().splitlines(); txt = [l for l in txt if l and not l.startswith('#')]
    return list(csv.DictReader(io.StringIO('\n'.join(txt))))
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de); return np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]
RED = (np.array([10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75]), np.array([.11, .12, .11, .10, .09, .08, .07]))
BLUE = (np.array([10.29, 10.63, 10.94, 11.18, 11.35, 11.54, 11.69]), np.array([.05, .07, .09, .08, .07, .07, .01]))
rows = []
for w in ('W1', 'W2', 'W3', 'W4'):
    sd = rd(os.path.join(DL, 'sdss_%s.csv' % w)); cl = rd(os.path.join(DL, 'clens_%s.csv' % w))
    if not sd or not cl: continue
    cra = np.array([float(r['ALPHA_J2000']) for r in cl]); cde = np.array([float(r['DELTA_J2000']) for r in cl]); tree = cKDTree(unit(cra, cde))
    sra = np.array([float(r['ra']) for r in sd]); sde = np.array([float(r['dec']) for r in sd])
    dist, idx = tree.query(unit(sra, sde), k=1); sep = 2 * np.degrees(np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
    for k, r in enumerate(sd):
        if sep[k] > 1.0: continue
        c = cl[idx[k]]; tb = float(c['T_B'])
        col = 'red' if tb < 1.5 else ('blue' if 2.0 < tb < 4.0 else None)
        if col is None: continue
        lmpa = float(r['lgm_tot_p50']); X, O = RED if col == 'red' else BLUE; lv = lmpa - float(np.interp(lmpa, X, O)); lc = float(c['LP_log10_SM_MED'])
        rows.append(dict(field=w, z=float(r['z']), zb=float(c['Z_B']), color=col, log_mpa=lmpa, log_vagc=round(lv, 4), log_cfht=lc, mag_i=float(c['MAG_i']), sep=round(float(sep[k]), 3)))
print('matched (red or blue):', len(rows), {c: sum(r['color'] == c for r in rows) for c in ('red', 'blue')})
EDG = [9.5, 10.0, 10.5, 11.0, 11.3, 11.6, 12.5]; rng = np.random.default_rng(20261204)
def table(sel):
    out = []
    for lo, hi in zip(EDG[:-1], EDG[1:]):
        g = [r for r in sel if lo <= (r['log_cfht'] + r['log_vagc']) / 2 < hi]
        if not g: out.append(dict(bin=[lo, hi], n=0)); continue
        d = np.array([r['log_cfht'] - r['log_vagc'] for r in g]); mm = np.array([(r['log_cfht'] + r['log_vagc']) / 2 for r in g])
        bs = [np.median(rng.choice(d, len(d))) for _ in range(1000)]
        out.append(dict(bin=[lo, hi], n=len(g), median_delta=round(float(np.median(d)), 3), ci68=np.percentile(bs, [16, 84]).round(3).tolist(),
                        spread=round(float(np.percentile(d, 84) - np.percentile(d, 16)) / 2, 3), median_mean_mass=round(float(np.median(mm)), 3)))
    return out
res = dict(n_matched=len(rows), n_by_field={w: sum(r['field'] == w for r in rows) for w in ('W1', 'W2', 'W3', 'W4')})
for col in ('red', 'blue'):
    sel = [r for r in rows if r['color'] == col]
    res[col] = dict(n=len(sel), all_z=table(sel), z_0p2_0p4=table([r for r in sel if 0.2 <= r['z'] <= 0.4]),
                    median_abs_zb_minus_z=round(float(np.median([abs(r['zb'] - r['z']) for r in sel])), 3) if sel else None,
                    median_z=round(float(np.median([r['z'] for r in sel])), 3) if sel else None)
json.dump(dict(summary=res, matches=rows), open(sys.argv[2], 'w'), indent=1)
print(json.dumps(res, indent=1))
