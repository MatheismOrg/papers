"""SA73 T219: SDSS DR17 PhotoPrimary photometry (nearest object within 3 arcsec) for the MaNGA positions of T176.
Usage: python3 -I fetch219.py <manga_pos.csv> <out.csv>"""
import sys, csv, io, urllib.parse, urllib.request
pos = [l for l in open(sys.argv[1]).read().splitlines() if l and not l.startswith('#')]
P = list(csv.DictReader(io.StringIO('\n'.join(pos)))); rows = []
for p in P:
    q = ("SELECT TOP 1 '%s' AS plateifu, p.objid, n.distance, p.type, p.cModelMag_g, p.cModelMag_r, p.cModelMag_z, p.petroMag_g, p.petroMag_r, p.petroMag_z, "
         "p.extinction_g, p.extinction_r, p.extinction_z FROM dbo.fGetNearbyObjEq(%s, %s, 0.05) n JOIN PhotoPrimary p ON p.objid = n.objid ORDER BY n.distance"
         % (p['plateifu'], p['objra'], p['objdec']))
    t = urllib.request.urlopen('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=60).read().decode()
    L = [l for l in t.splitlines() if l and not l.startswith('#')]
    if len(L) >= 2: rows.append(dict(zip(L[0].split(','), L[1].split(','))))
w = csv.DictWriter(open(sys.argv[2], 'w', newline=''), fieldnames=list(rows[0])); w.writeheader(); [w.writerow(r) for r in rows]
print('found', len(rows), 'of', len(P))
