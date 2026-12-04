"""T165 step 1: SDSS DR17 MPA-JHU stellar masses (galSpecExtra) for the SLACS lenses of Auger et al. (2009).
Usage: python3 -I fetch165.py <auger.tsv> <outdir>. Reads the second VizieR table (lens data with positions)."""
import sys, csv, io, json, math, urllib.parse, urllib.request
L = [l.rstrip('\n') for l in open(sys.argv[1], encoding='utf-8')]
t = [k for k, l in enumerate(L) if l.startswith('#Table')]
body = [l for l in L[t[1]:] if l and not l.startswith('#')]
h = body[0].split('\t'); rows = [dict(zip(h, [x.strip() for x in r.split('\t')])) for r in body[3:]]
def deg(ra, de):
    a = [float(x) for x in ra.split()]; d = de.split(); s = -1 if d[0].startswith('-') else 1; dd = [abs(float(x)) for x in d]
    return 15 * (a[0] + a[1] / 60 + a[2] / 3600), s * (dd[0] + dd[1] / 60 + dd[2] / 3600)
pos = []
for r in rows:
    ra, de = deg(r['RAJ2000'], r['DEJ2000']); pos.append(dict(name=r['SDSS'], ra=ra, dec=de, zFG=float(r['zlens'])))
print('lenses with positions:', len(pos))
URL = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
got = []
for k in range(0, len(pos), 20):
    cl = ' OR '.join('(s.ra BETWEEN %.5f AND %.5f AND s.dec BETWEEN %.5f AND %.5f)' % (p['ra'] - .0008 / math.cos(math.radians(p['dec'])), p['ra'] + .0008 / math.cos(math.radians(p['dec'])), p['dec'] - .0008, p['dec'] + .0008) for p in pos[k:k + 20])
    q = ('SELECT s.specObjID, s.ra, s.dec, s.z, s.plate, s.mjd, s.fiberID, g.lgm_tot_p16, g.lgm_tot_p50, g.lgm_tot_p84 '
         'FROM SpecObj s JOIN galSpecExtra g ON g.specObjID = s.specObjID WHERE ' + cl)
    txt = urllib.request.urlopen(URL + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=60).read().decode()
    open(sys.argv[2] + '/sdss_batch_%02d.csv' % (k // 20), 'w').write(txt)
    lines = [l for l in txt.splitlines() if l and not l.startswith('#')]
    got += list(csv.DictReader(io.StringIO('\n'.join(lines))))
out = []
for p in pos:
    best = None
    for g in got:
        dra = (float(g['ra']) - p['ra']) * math.cos(math.radians(p['dec'])) * 3600; dde = (float(g['dec']) - p['dec']) * 3600; sep = math.hypot(dra, dde)
        if sep < 2 and abs(float(g['z']) - p['zFG']) < .01 and (best is None or sep < best[0]): best = (sep, g)
    rec = dict(p)
    if best: rec.update(sep_arcsec=round(best[0], 2), z_sdss=float(best[1]['z']), plate=best[1]['plate'], mjd=best[1]['mjd'], fiber=best[1]['fiberID'],
                        lgm_p16=float(best[1]['lgm_tot_p16']), lgm_p50=float(best[1]['lgm_tot_p50']), lgm_p84=float(best[1]['lgm_tot_p84']))
    out.append(rec)
json.dump(out, open(sys.argv[2] + '/mpa_masses.json', 'w'), indent=1)
ok = [o for o in out if 'lgm_p50' in o and o['lgm_p50'] > 0]
print('matched with valid mass:', len(ok), 'of', len(out)); print('unmatched:', [o['name'] for o in out if o not in ok])
