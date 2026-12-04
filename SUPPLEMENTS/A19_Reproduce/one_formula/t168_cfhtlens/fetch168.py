"""T168 step 1: SDSS DR17 spectra with MPA-JHU masses and CFHTLenS catalog galaxies in the four Wide-field boxes.
Usage: python3 -I fetch168.py <outdir>"""
import sys, os, urllib.parse, urllib.request
OUT = sys.argv[1]
BOX = {'W1': (30, 39.5, -11.5, -3.5), 'W2': (131.5, 137.5, -6, -0.5), 'W3': (208, 221.5, 51, 58), 'W4': (329.5, 336, -1.5, 5)}
SDSS = 'https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch'
CADC = 'https://ws-uv.canfar.net/youcat/sync'
for w, (a, b, c, d) in BOX.items():
    q = ("SELECT s.specObjID, s.ra, s.dec, s.z, g.lgm_tot_p50 FROM SpecObj s JOIN galSpecExtra g ON g.specObjID = s.specObjID "
         "WHERE s.class = 'GALAXY' AND s.zWarning = 0 AND s.z BETWEEN 0.02 AND 0.5 AND g.lgm_tot_p50 > 0 "
         "AND s.ra BETWEEN %g AND %g AND s.dec BETWEEN %g AND %g" % (a, b, c, d))
    t = urllib.request.urlopen(SDSS + '?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=170).read()
    open(os.path.join(OUT, 'sdss_%s.csv' % w), 'wb').write(t)
    q2 = ("SELECT ALPHA_J2000, DELTA_J2000, MAG_i, Z_B, T_B, LP_log10_SM_MED, field FROM cfht.clens WHERE ALPHA_J2000 BETWEEN %g AND %g "
          "AND DELTA_J2000 BETWEEN %g AND %g AND MAG_i BETWEEN 12 AND 19.5 AND star_flag = 0 AND LP_log10_SM_MED > 0" % (a, b, c, d))
    t2 = urllib.request.urlopen(CADC + '?' + urllib.parse.urlencode(dict(LANG='ADQL', FORMAT='csv', QUERY=q2)), timeout=170).read()
    open(os.path.join(OUT, 'clens_%s.csv' % w), 'wb').write(t2)
    print(w, 'sdss lines', t.count(b'\n'), 'cfhtlens lines', t2.count(b'\n'), flush=True)
