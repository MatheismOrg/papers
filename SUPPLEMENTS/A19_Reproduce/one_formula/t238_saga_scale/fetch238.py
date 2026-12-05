"""SA73 T238: NSA masses and k-corrected g, r absolute magnitudes (elliptical Petrosian and Sersic) at 0.005 < z < 0.05,
NSA elliptical Petrosian mass 10^7 to 10^10.4 h^-2 M_sun. Usage: python3 -I fetch238.py <out.csv>"""
import sys, urllib.parse, urllib.request
q = ("SELECT nsaid, z, elpetro_mass, sersic_mass, elpetro_absmag_g, elpetro_absmag_r, sersic_absmag_g, sersic_absmag_r "
     "FROM nsatlas WHERE z > 0.005 AND z < 0.05 AND elpetro_mass > 1e7 AND elpetro_mass < 2.512e10 AND sersic_mass > 0")
t = urllib.request.urlopen('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?' + urllib.parse.urlencode(dict(cmd=q, format='csv')), timeout=300).read().decode()
L = [l for l in t.splitlines() if l and not l.startswith('#')]
open(sys.argv[1], 'w').write('\n'.join(L) + '\n'); print('rows', len(L) - 1); print(L[0])
