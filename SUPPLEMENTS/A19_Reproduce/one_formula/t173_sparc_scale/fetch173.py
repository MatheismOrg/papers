"""T173 step 1: SPARC table 1 (VizieR J/AJ/152/157) and NSA objects within 30 arcsec of each SPARC position (SkyServer DR17).
Usage: python3 -I fetch173.py <outdir>"""
import sys, os, math, urllib.parse, urllib.request
OUT = sys.argv[1]
t = urllib.request.urlopen('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + urllib.parse.urlencode({'-source': 'J/AJ/152/157/table1', '-out.all': '', '-out.max': '500'}), timeout=120).read()
open(os.path.join(OUT, 'sparc_table1.tsv'), 'wb').write(t)
L = [l for l in t.decode().splitlines() if l and not l.startswith('#')]; h = L[0].split('\t'); rows = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in L[3:]]
print('SPARC rows:', len(rows))
URL = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'; out = []
for k in range(0, len(rows), 25):
    cl = []
    for r in rows[k:k + 25]:
        ra, de = float(r['_RA']), float(r['_DE']); w = 30 / 3600
        cl.append('(ra BETWEEN %.5f AND %.5f AND dec BETWEEN %.5f AND %.5f)' % (ra - w / max(math.cos(math.radians(de)), .05), ra + w / max(math.cos(math.radians(de)), .05), de - w, de + w))
    q = 'SELECT nsaid, ra, dec, z, zdist, elpetro_mass, sersic_mass FROM nsatlas WHERE ' + ' OR '.join(cl)
    txt = urllib.request.urlopen(URL + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=170).read().decode()
    out += [l for l in txt.splitlines() if l and not l.startswith('#')][1:] if out else [l for l in txt.splitlines() if l and not l.startswith('#')]
open(os.path.join(OUT, 'nsa_near_sparc.csv'), 'w').write('\n'.join(out) + '\n'); print('NSA lines (with header):', len(out))
