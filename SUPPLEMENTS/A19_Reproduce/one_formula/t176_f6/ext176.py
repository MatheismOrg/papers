"""T176 step 1: SGA-2020 Tractor fits and NSA Sersic values for the 50 MaNGA central galaxies.
Usage: python3 -I ext176.py <dl176 dir> <nsa_manga_bcg.csv> <out.csv>"""
import sys, os, csv, io, json, math, urllib.parse, urllib.request, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitsext as F
DL = sys.argv[1]
T = F.read_ext(os.path.join(DL, 'SGA-2020.fits'), 'TRACTOR', ['SGA_ID', 'TYPE', 'RA', 'DEC', 'SERSIC', 'SERSIC_IVAR', 'SHAPE_R', 'SHAPE_R_IVAR', 'SHAPE_E1', 'SHAPE_E2', 'FLUX_R', 'MW_TRANSMISSION_R'])
pos = [l for l in open(os.path.join(DL, 'manga_pos.csv')).read().splitlines() if l and not l.startswith('#')]
P = list(csv.DictReader(io.StringIO('\n'.join(pos))))
ids = [r['plateifu'] for r in csv.DictReader(open(sys.argv[2]))]
q = ("SELECT d.plateifu, n.nsaid, n.sersic_n, n.sersic_th50, n.sersic_nmgy_r, n.sersic_mass, n.extinction_r FROM mangaDrpAll d JOIN nsatlas n ON n.nsaid = d.nsa_nsaid "
     "WHERE d.plateifu IN (%s)" % ','.join("'%s'" % i for i in ids))
t = urllib.request.urlopen('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=120).read().decode()
open(os.path.join(DL, 'nsa_for_manga.csv'), 'w').write(t)
N = {r['plateifu']: r for r in csv.DictReader(io.StringIO('\n'.join(l for l in t.splitlines() if l and not l.startswith('#'))))}
ra, de = T['RA'].astype(float), T['DEC'].astype(float); out = []
for p in P:
    r0, d0 = float(p['objra']), float(p['objdec'])
    sep = np.hypot((ra - r0) * math.cos(math.radians(d0)), de - d0) * 3600; k = int(np.argmin(sep))
    n = N.get(p['plateifu'], {}); row = dict(plateifu=p['plateifu'], sep=round(float(sep[k]), 2))
    if sep[k] <= 5:
        row.update(sga_id=int(T['SGA_ID'][k]), type=T['TYPE'][k].decode().strip(), sersic=float(T['SERSIC'][k]), sersic_ivar=float(T['SERSIC_IVAR'][k]),
                   shape_r=float(T['SHAPE_R'][k]), shape_r_ivar=float(T['SHAPE_R_IVAR'][k]), e1=float(T['SHAPE_E1'][k]), e2=float(T['SHAPE_E2'][k]),
                   flux_r=float(T['FLUX_R'][k]), mw_r=float(T['MW_TRANSMISSION_R'][k]))
    row.update({('nsa_' + c): n.get(c) for c in ('nsaid', 'sersic_n', 'sersic_th50', 'sersic_nmgy_r', 'sersic_mass', 'extinction_r')})
    out.append(row)
keys = sorted({k for r in out for k in r})
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), fieldnames=keys); w.writeheader(); [w.writerow(r) for r in out]
found = [r for r in out if 'type' in r]; free = [r for r in found if r['type'] == 'SER' and r['shape_r_ivar'] > 0 and r['sersic_ivar'] > 0]
from collections import Counter
print('MaNGA 50 -> SGA within 5 arcsec:', len(found), 'types', Counter(r['type'] for r in found), 'free SER fits (ivar > 0):', len(free))
print('frozen or zero ivar among SER:', [(r['plateifu'], r['sersic_ivar'], r['shape_r_ivar']) for r in found if r['type'] == 'SER' and not (r['shape_r_ivar'] > 0 and r['sersic_ivar'] > 0)][:10])
