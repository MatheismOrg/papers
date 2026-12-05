"""SA73 T237: NSA (nsatlas) and MPA/JHU (galSpecExtra) stellar masses of the same SDSS galaxies, 0.005 < z < 0.05,
MPA/JHU log mass 8 to 10 (h 0.7). Usage: python3 -I fetch237.py <out.csv>"""
import sys, urllib.parse, urllib.request
q = ("SELECT n.nsaid, n.z, n.elpetro_mass, n.sersic_mass, g.lgm_tot_p50, g.lgm_tot_p16, g.lgm_tot_p84 "
     "FROM nsatlas n JOIN SpecObjAll s ON s.plate = n.plate AND s.mjd = n.mjd AND s.fiberID = n.fiberid "
     "JOIN galSpecExtra g ON g.specObjID = s.specObjID "
     "WHERE n.z > 0.005 AND n.z < 0.05 AND g.lgm_tot_p50 BETWEEN 8 AND 10 AND n.elpetro_mass > 0 AND n.sersic_mass > 0")
t = urllib.request.urlopen('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=180).read().decode()
L = [l for l in t.splitlines() if l and not l.startswith('#')]
open(sys.argv[1], 'w').write('\n'.join(L) + '\n'); print('rows', len(L) - 1); print(L[0])
