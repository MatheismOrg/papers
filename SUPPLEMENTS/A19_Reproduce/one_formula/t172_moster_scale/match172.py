"""T172 step 2: KiDS-bright total masses (as Brouwer et al. 2021) against Moster-scale masses built from SDSS
(log M_VAGC + 0.4 (petroMag_r - modelMag_r)); GAMA colors. Usage: python3 -I match172.py <dl170> <dl169> <dl172> <out.json>"""
import sys, os, csv, io, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 't169_gama')); import fitsread as F
from scipy.spatial import cKDTree
D170, D169, D172 = sys.argv[1:4]
A = F.read_table(os.path.join(D170, 'KiDS_DR4_brightsample.fits'), ['ID', 'RAJ2000', 'DECJ2000', 'MAG_AUTO_CALIB', 'MASK'])
B = F.read_table(os.path.join(D170, 'KiDS_DR4_brightsample_LePhare.fits'), ['ID', 'MASS_BEST']); assert np.all(A['ID'] == B['ID'])
ra, de = A['RAJ2000'], A['DECJ2000']
box = (((ra > 129) & (ra < 141)) | ((ra > 174) & (ra < 186)) | ((ra > 211.5) & (ra < 223.5))) & (de > -3) & (de < 3)
idx = np.flatnonzero(box & (A['MASK'] == 0) & (B['MASS_BEST'] > 0))
def unit(r, d):
    r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
kt = cKDTree(unit(ra[idx], de[idx]))
GP = {r['ID']: float(r['MAG_GAAP_r']) for r in csv.DictReader(open(os.path.join(D170, 'gaap170.csv')))}
sm = F.read_table(os.path.join(D169, 'StellarMassesv19.fits'), ['CATAID', 'Z', 'nQ', 'logmstar', 'fluxscale', 'uminusr'])
tc = F.read_table(os.path.join(D169, 'TilingCatv46.fits'), ['CATAID', 'RA', 'DEC']); pos = dict(zip(tc['CATAID'].tolist(), zip(tc['RA'].tolist(), tc['DEC'].tolist())))
ok = (sm['nQ'] > 2) & (sm['Z'] > .02) & (sm['Z'] < .5) & (sm['logmstar'] > 0) & (sm['fluxscale'] > 0)
G = [(pos[int(c)][0], pos[int(c)][1], float(u)) for c, u, k in zip(sm['CATAID'], sm['uminusr'], ok) if k and int(c) in pos]
gt = cKDTree(unit(np.array([g[0] for g in G]), np.array([g[1] for g in G])))
RED = (np.array([10.39, 10.70, 10.97, 11.20, 11.38, 11.56, 11.75]), np.array([.11, .12, .11, .10, .09, .08, .07]))
BLUE = (np.array([10.29, 10.63, 10.94, 11.18, 11.35, 11.54, 11.69]), np.array([.05, .07, .09, .08, .07, .07, .01]))
def rd(path):
    txt = [l for l in open(path, encoding='utf-8', errors='replace').read().splitlines() if l and not l.startswith('#')]
    return list(csv.DictReader(io.StringIO('\n'.join(txt))))
rows = []
for f in ('G09', 'G12', 'G15'):
    sd = rd(os.path.join(D172, 'sdss_%s.csv' % f)); P = unit(np.array([float(r['ra']) for r in sd]), np.array([float(r['dec']) for r in sd]))
    dk, jk = kt.query(P, k=1); dg, jg = gt.query(P, k=1)
    sk = 2 * np.degrees(np.arcsin(np.clip(dk / 2, 0, 1))) * 3600; sg = 2 * np.degrees(np.arcsin(np.clip(dg / 2, 0, 1))) * 3600
    for k, r in enumerate(sd):
        if sk[k] > 1 or sg[k] > 1: continue
        i = idx[jk[k]]; kid = A['ID'][i].decode().strip(); gr = GP.get(kid)
        pm, mm = float(r['petroMag_r']), float(r['modelMag_r'])
        if gr is None or not (0 < gr < 90) or not (0 < A['MAG_AUTO_CALIB'][i] < 90) or not (5 < pm < 30) or not (5 < mm < 30): continue
        lk = float(B['MASS_BEST'][i] + (gr - A['MAG_AUTO_CALIB'][i]) / 2.5 + 0.056)
        col = 'red' if G[jg[k]][2] >= 2.2 else 'blue'; X, O = RED if col == 'red' else BLUE; lmpa = float(r['lgm_tot_p50'])
        lv = lmpa - float(np.interp(lmpa, X, O)); dmp = 0.4 * (pm - mm)
        rows.append(dict(color=col, z=float(r['z']), log_kids=round(lk, 4), log_vagc=round(lv, 4), dmp=round(dmp, 4), log_moster=round(lv + dmp, 4), log_mpa=lmpa))
print('matched:', len(rows), {c: sum(r['color'] == c for r in rows) for c in ('red', 'blue')})
EDG = [9.5, 10.0, 10.5, 11.0, 11.3, 11.6, 12.5]; rng = np.random.default_rng(20261204)
def table(sel, a, b, key):
    out = []
    for lo, hi in zip(EDG[:-1], EDG[1:]):
        g = [r for r in sel if lo <= (r[a] + r[b]) / 2 < hi]
        if not g: out.append(dict(bin=[lo, hi], n=0)); continue
        d = np.array([r[key] if key else r[a] - r[b] for r in g]); mm = np.array([(r[a] + r[b]) / 2 for r in g])
        bs = [np.median(rng.choice(d, len(d))) for _ in range(500)]
        out.append(dict(bin=[lo, hi], n=len(g), median_delta=round(float(np.median(d)), 3), ci68=np.percentile(bs, [16, 84]).round(3).tolist(), median_mean_mass=round(float(np.median(mm)), 3)))
    return out
res = dict(n=len(rows))
for col in ('red', 'blue'):
    sel = [r for r in rows if r['color'] == col]
    res[col] = dict(n=len(sel), kids_minus_moster=table(sel, 'log_kids', 'log_moster', None), petro_minus_model_04=table(sel, 'log_kids', 'log_moster', 'dmp'),
                    kids_minus_vagc=table(sel, 'log_kids', 'log_vagc', None))
red_hi = [r['dmp'] for r in rows if r['color'] == 'red' and r['log_moster'] > 11]
res['median_dmp_red_above_1e11'] = round(float(np.median(red_hi)), 4); res['n_red_above_1e11'] = len(red_hi)
json.dump(dict(summary=res, matches=rows), open(sys.argv[4], 'w'))
print('median 0.4(petro - model), red above 1e11:', res['median_dmp_red_above_1e11'], 'n', len(red_hi))
for col in ('red', 'blue'):
    for key in ('kids_minus_moster', 'petro_minus_model_04', 'kids_minus_vagc'):
        print(col, key, ['%.2f n%d %+.3f' % (b['median_mean_mass'], b['n'], b['median_delta']) for b in res[col][key] if b['n']])
