"""SA73 T183: SDSS DR17 photometry of the nearest PhotoObj galaxy (type 3) within 3 arcsec of each Kourkchi et al.
(2012b) Table 1 position: model magnitudes g, i and Galactic extinction. Usage: python3 -I fetch183.py <coma2_tables.json> <out.json>"""
import sys, json, re, time, urllib.request, urllib.parse
URL = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
def deg(ra, dec):
    h, m, s = (float(x) for x in ra.split(':')); sg = -1 if dec.strip().startswith('-') else 1
    d, dm, ds = (abs(float(x)) for x in dec.split(':')); return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)
rows = [r for r in json.load(open(sys.argv[1]))['table1']['rows'] if re.fullmatch(r'\d+', r[0])]
out = {}
for r in rows:
    ra, dec = deg(r[1], r[2])
    q = ('SELECT TOP 1 n.distance, p.objID, p.ra, p.dec, p.modelMag_g, p.modelMag_i, p.extinction_g, p.extinction_i, p.type '
         f'FROM dbo.fGetNearbyObjEq({ra:.6f},{dec:.6f},0.05) n JOIN PhotoPrimary p ON p.objID = n.objID WHERE p.type = 3 ORDER BY n.distance')
    for attempt in range(3):
        try:
            t = urllib.request.urlopen(URL + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=120).read().decode()
            break
        except Exception as e:
            t = 'ERROR ' + str(e)[:80]; time.sleep(3)
    lines = [l for l in t.strip().splitlines() if l and not l.startswith('#')]
    out[r[0]] = dict(ra=ra, dec=dec, csv=lines)
    time.sleep(0.3)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
print('queried', len(out), 'matched', sum(1 for v in out.values() if len(v['csv']) > 1))
