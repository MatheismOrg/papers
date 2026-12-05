"""SA73 T210 step 1: the SGA-2020 ELLIPSE rows (r band) of the 44 MaNGA central galaxies matched in T176.
Usage: python3 -I ext210.py <SGA-2020.fits> <t176 sga_manga.csv> <out.csv>"""
import sys, os, csv
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 't176_f6')); import fitsext as F
LV = ['22', '22.5', '23', '23.5', '24', '24.5', '25', '25.5', '26']
cols = ['SGA_ID', 'BA', 'R_SMA50', 'R_COG_PARAMS_MTOT', 'R_COG_PARAMS_CHI2', 'ELLIPSEBIT'] + ['SMA_SB' + l for l in LV] + ['SMA_SB%s_ERR' % l for l in LV] + ['R_MAG_SB' + l for l in LV] + ['R_MAG_SB%s_ERR' % l for l in LV]
E = F.read_ext(sys.argv[1], 'ELLIPSE', cols)
S = [r for r in csv.DictReader(open(sys.argv[2])) if r.get('sga_id')]
idx = {int(v): k for k, v in enumerate(E['SGA_ID'])}; out = []
for r in S:
    k = idx[int(r['sga_id'])]; row = dict(plateifu=r['plateifu'], sga_id=int(r['sga_id']), mw_r=r['mw_r'])
    for c in cols[1:]: row[c] = float(np.asarray(E[c][k]).ravel()[0])
    out.append(row)
w = csv.DictWriter(open(sys.argv[3], 'w', newline=''), fieldnames=list(out[0])); w.writeheader(); [w.writerow(r) for r in out]
print('rows', len(out))
