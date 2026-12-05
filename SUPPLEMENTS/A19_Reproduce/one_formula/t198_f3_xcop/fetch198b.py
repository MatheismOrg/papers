"""SA73 T198 (ADDENDUM): 2MASS Extended Source Catalog (VizieR VII/233/xsc) sources within 100 kpc of each X-COP centre:
K.ext (k_m_ext), Kr.eff (k_r_eff), Kb/a. Usage: python3 -I fetch198b.py <sdss198.json (centres, radii)> <out.json>"""
import sys, json, time, urllib.request, urllib.parse
S = json.load(open(sys.argv[1])); out = {}
for name, v in S.items():
    q = {'-source': 'VII/233/xsc', '-c': '%.6f %+.6f' % (v['ra'], v['dec']), '-c.rm': '%.3f' % v['radius_arcmin'],
         '-out': '_r,2MASX,RAJ2000,DEJ2000,K.ext,e_K.ext,Kr.eff,Kb/a,r.ext', '-out.max': '100'}
    t = urllib.request.urlopen('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?' + urllib.parse.urlencode(q), timeout=90).read().decode('utf-8', 'replace')
    lines = [l for l in t.splitlines() if l and not l.startswith('#')]
    hdr = lines[0].split('\t'); rows = [dict(zip(hdr, l.split('\t'))) for l in lines[3:]]
    rows = [r for r in rows if r.get('K.ext', '').strip()]; rows.sort(key=lambda r: float(r['K.ext']))
    out[name] = dict(z=v['z'], kpc_per_arcmin=v['kpc_per_arcmin'], radius_arcmin=v['radius_arcmin'], sources=rows)
    b = rows[0] if rows else None
    print(name, len(rows), (b['2MASX'], b['K.ext'], b['Kr.eff'], b['Kb/a'], b['_r']) if b else None); time.sleep(0.4)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
