"""SA73 T198: SDSS DR17 candidates for each X-COP cluster's brightest galaxy: spectroscopic galaxies within 100 kpc of
the X-COP centre (Ghirardini et al. 2019 Table 1) and within 0.01 (1+z) of the cluster's redshift, brightest first.
Usage: python3 -I fetch198.py <ghirardini_tables.json> <out.json>"""
import sys, json, re, time, urllib.request, urllib.parse
import numpy as np
URL = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
def da_kpc_per_arcmin(z, H0=70., Om=0.3):
    zz = np.linspace(0, z, 2001); Ez = np.sqrt(Om * (1 + zz) ** 3 + 1 - Om); dc = 299792.458 / H0 * np.trapezoid(1 / Ez, zz) * 1e3   # kpc
    return dc / (1 + z) * np.pi / 180 / 60
rows = [r for r in json.load(open(sys.argv[1]))['table1']['rows'][2:]]
out = {}
for r in rows:
    name, z, ra, dec = r[0], float(r[1]), float(r[8]), float(r[9]); rad = 100. / da_kpc_per_arcmin(z)
    q = ('SELECT TOP 10 s.z AS zspec, p.objID, p.ra, p.dec, p.modelMag_r, p.petroMag_r, p.deVRad_r, p.deVAB_r, p.extinction_r, '
         'g.lgm_tot_p50, n.distance AS dist_arcmin FROM dbo.fGetNearbyObjEq(%.6f,%.6f,%.4f) n JOIN PhotoPrimary p ON p.objID = n.objID '
         'JOIN SpecObj s ON s.bestObjID = p.objID LEFT JOIN galSpecExtra g ON g.specObjID = s.specObjID '
         'WHERE p.type = 3 AND ABS(s.z - %.5f) < %.5f ORDER BY p.modelMag_r') % (ra, dec, rad, z, 0.01 * (1 + z))
    for attempt in range(3):
        try:
            t = urllib.request.urlopen(URL + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=120).read().decode(); break
        except Exception as e:
            t = 'ERROR ' + str(e)[:100]; time.sleep(3)
    lines = [l for l in t.strip().splitlines() if l and not l.startswith('#')]
    out[name] = dict(z=z, ra=ra, dec=dec, radius_arcmin=round(rad, 3), kpc_per_arcmin=round(da_kpc_per_arcmin(z), 2), csv=lines)
    print(name, 'radius', round(rad, 2), "'", 'rows', len(lines) - 1 if lines and not lines[0].startswith('ERROR') else lines[:1]); time.sleep(0.3)
json.dump(out, open(sys.argv[2], 'w'), indent=1)
