"""SA73 T211 step 1: SGA-2020 ELLIPSE g, r, z magnitudes inside the isophotal ellipses, the isophotes, and the Tractor
Galactic transmissions, for the 44 galaxies of T210; NSA g, r, z Sersic fluxes from SDSS DR17 (SkyServer).
Usage: python3 -I ext211.py <SGA-2020.fits> <t176 sga_manga.csv> <out_ellipse.csv> <out_nsa.csv>"""
import sys, os, csv, io, urllib.parse, urllib.request
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 't176_f6')); import fitsext as F
LV = ['22', '22.5', '23', '23.5', '24', '24.5', '25', '25.5', '26']
cols = ['SGA_ID', 'BA', 'R_SMA50'] + ['SMA_SB' + l for l in LV] + ['SMA_SB%s_ERR' % l for l in LV]
for b in 'GRZ': cols += ['%s_MAG_SB%s' % (b, l) for l in LV] + ['%s_MAG_SB%s_ERR' % (b, l) for l in LV]
E = F.read_ext(sys.argv[1], 'ELLIPSE', cols); T = F.read_ext(sys.argv[1], 'TRACTOR', ['SGA_ID', 'MW_TRANSMISSION_G', 'MW_TRANSMISSION_R', 'MW_TRANSMISSION_Z'])
S = [r for r in csv.DictReader(open(sys.argv[2])) if r.get('sga_id')]
ie = {int(v): k for k, v in enumerate(E['SGA_ID'])}; it = {int(v): k for k, v in enumerate(T['SGA_ID'])}; out = []
for r in S:
    sid = int(r['sga_id']); k = ie[sid]; j = it[sid]; row = dict(plateifu=r['plateifu'], sga_id=sid)
    for c in cols[1:]: row[c] = float(np.asarray(E[c][k]).ravel()[0])
    for c in ('MW_TRANSMISSION_G', 'MW_TRANSMISSION_R', 'MW_TRANSMISSION_Z'): row[c] = float(T[c][j])
    out.append(row)
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), fieldnames=list(out[0])); w.writeheader(); [w.writerow(x) for x in out]
ids = [r['plateifu'] for r in csv.DictReader(open(sys.argv[2]))]
q = ("SELECT d.plateifu, n.nsaid, n.sersic_nmgy_g, n.sersic_nmgy_r, n.sersic_nmgy_z FROM mangaDrpAll d JOIN nsatlas n ON n.nsaid = d.nsa_nsaid "
     "WHERE d.plateifu IN (%s)" % ','.join("'%s'" % i for i in ids))
t = urllib.request.urlopen('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=120).read().decode()
open(sys.argv[4], 'w').write(t); print('ellipse rows', len(out), '| NSA lines', len([l for l in t.splitlines() if l and not l.startswith('#')]) - 1)
