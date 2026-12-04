"""T172 step 1: SDSS DR17 spectra with MPA-JHU masses plus Petrosian and model r magnitudes, three GAMA fields.
Usage: python3 -I fetch172.py <outdir>"""
import sys, os, urllib.parse, urllib.request
URL = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
for f, (a, b) in {'G09': (129, 141), 'G12': (174, 186), 'G15': (211.5, 223.5)}.items():
    q = ("SELECT s.specObjID, s.ra, s.dec, s.z, g.lgm_tot_p50, p.petroMag_r, p.modelMag_r FROM SpecObj s "
         "JOIN galSpecExtra g ON g.specObjID = s.specObjID JOIN PhotoObj p ON p.objID = s.bestObjID "
         "WHERE s.class = 'GALAXY' AND s.zWarning = 0 AND s.z BETWEEN 0.02 AND 0.5 AND g.lgm_tot_p50 > 0 "
         "AND s.ra BETWEEN %g AND %g AND s.dec BETWEEN -3 AND 3" % (a, b))
    t = urllib.request.urlopen(URL + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=170).read()
    open(os.path.join(sys.argv[1], 'sdss_%s.csv' % f), 'wb').write(t); print(f, 'lines', t.count(b'\n'), flush=True)
