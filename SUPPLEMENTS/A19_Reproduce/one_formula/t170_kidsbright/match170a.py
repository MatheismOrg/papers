"""T170 step A: KiDS-bright (with LePhare masses) in the three GAMA fields, matched to SDSS MPA-JHU within 1 arcsec.
Usage: python3 -I match170a.py <dl170> <dl169> <out.json>"""
import sys, os, csv, io, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 't169_gama')); import fitsread as F
from scipy.spatial import cKDTree
A = F.read_table(os.path.join(sys.argv[1], 'KiDS_DR4_brightsample.fits'), ['ID', 'RAJ2000', 'DECJ2000', 'MAG_AUTO_CALIB', 'zphot_ANNz2', 'MASK'])
B = F.read_table(os.path.join(sys.argv[1], 'KiDS_DR4_brightsample_LePhare.fits'), ['ID', 'MASS_BEST'])
assert np.all(A['ID'] == B['ID'])
ra, de = A['RAJ2000'], A['DECJ2000']
box = (((ra > 129) & (ra < 141)) | ((ra > 174) & (ra < 186)) | ((ra > 211.5) & (ra < 223.5))) & (de > -3) & (de < 3)
ok = box & (A['MASK'] == 0) & (B['MASS_BEST'] > 0)
idx = np.flatnonzero(ok); print('KiDS-bright in GAMA fields, MASK = 0, valid mass:', len(idx))
def unit(r, d):
    r, d = np.radians(r), np.radians(d); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
tree = cKDTree(unit(ra[idx], de[idx]))
def rd(path):
    txt = [l for l in open(path, encoding='utf-8', errors='replace').read().splitlines() if l and not l.startswith('#')]
    return list(csv.DictReader(io.StringIO('\n'.join(txt))))
out = []
for f in ('G09', 'G12', 'G15'):
    sd = rd(os.path.join(sys.argv[2], 'sdss_%s.csv' % f)); sra = np.array([float(r['ra']) for r in sd]); sde = np.array([float(r['dec']) for r in sd])
    dist, j = tree.query(unit(sra, sde), k=1); sep = 2 * np.degrees(np.arcsin(np.clip(dist / 2, 0, 1))) * 3600
    for k, r in enumerate(sd):
        if sep[k] > 1.0: continue
        i = idx[j[k]]
        out.append(dict(id=A['ID'][i].decode().strip(), ra=float(ra[i]), dec=float(de[i]), z_sdss=float(r['z']), z_ann=float(A['zphot_ANNz2'][i]),
                        mass_best=float(B['MASS_BEST'][i]), mag_auto_calib=float(A['MAG_AUTO_CALIB'][i]), log_mpa=float(r['lgm_tot_p50'])))
print('matched to SDSS:', len(out)); json.dump(out, open(sys.argv[3], 'w'))
