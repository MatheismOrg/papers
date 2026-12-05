"""SA73 T220: the NSA galaxy (SDSS DR17 nsatlas) nearest each X-COP brightest galaxy of T198 (within 10 arcsec, box query).
Usage: python3 -I fetch220.py <xsc198.json> <out.json>"""
import sys, json, math, csv, io, time, urllib.parse, urllib.request
def get(url):
    for k in range(4):
        try: return urllib.request.urlopen(url, timeout=60).read().decode()
        except Exception as e:
            if k == 3: raise
            time.sleep(3 * (k + 1))
X = json.load(open(sys.argv[1])); out = {}
for name, d in X.items():
    s = d['sources'][0]; ra, de = float(s['RAJ2000']), float(s['DEJ2000']); dr = 15 / 3600 / max(math.cos(math.radians(de)), 0.1); dd = 15 / 3600
    q = ("SELECT nsaid, ra, dec, z, sersic_mass, elpetro_mass, sersic_n, sersic_th50 FROM nsatlas WHERE ra BETWEEN %.6f AND %.6f AND dec BETWEEN %.6f AND %.6f"
         % (ra - dr, ra + dr, de - dd, de + dd))
    t = get('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')))
    rows = list(csv.DictReader(io.StringIO('\n'.join(l for l in t.splitlines() if l and not l.startswith('#')))))
    best = None
    for r in rows:
        sep = math.hypot((float(r['ra']) - ra) * math.cos(math.radians(de)), float(r['dec']) - de) * 3600
        if sep <= 10 and (best is None or sep < best[0]): best = (sep, r)
    out[name] = dict(ra=ra, dec=de, K_ext=float(s['K.ext']), n_box=len(rows), match=(dict(sep_arcsec=round(best[0], 2), **best[1]) if best else None))
    print(name, 'box', len(rows), 'match', None if best is None else round(best[0], 2))
json.dump(out, open(sys.argv[2], 'w'), indent=1)
