"""T170 step B: MAG_GAAP_r (and MAG_AUTO, EXTINCTION_r) from the KiDS DR4.0 catalog at the ESO catalog service, by ID.
Usage: python3 -I fetch170.py <match170a.json> <out.csv>"""
import sys, json, time, urllib.parse, urllib.request
ids = sorted({r['id'] for r in json.load(open(sys.argv[1]))}); rows = []
for k in range(0, len(ids), 300):
    q = ("SELECT ID, MAG_GAAP_r, MAG_AUTO, EXTINCTION_r FROM safcat.KiDS_DR4_0_ugriZYJHKs_cat_fits_V3 WHERE ID IN (%s)" % ','.join("'%s'" % i for i in ids[k:k + 300]))
    for attempt in range(3):
        try:
            t = urllib.request.urlopen(urllib.request.Request('https://archive.eso.org/tap_cat/sync', data=urllib.parse.urlencode(dict(LANG='ADQL', FORMAT='csv', QUERY=q)).encode()), timeout=170).read().decode(); break
        except Exception as e:
            print('retry', k, e, flush=True); time.sleep(5)
    lines = t.strip().splitlines(); rows += lines[1:] if not rows else lines[1:]
    if k == 0: header = lines[0]
open(sys.argv[2], 'w').write(header + '\n' + '\n'.join(rows) + '\n'); print('ids', len(ids), 'rows', len(rows))
