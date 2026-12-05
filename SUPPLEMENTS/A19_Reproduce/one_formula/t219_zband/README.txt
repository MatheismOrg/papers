T219 (session SA73, 4 December 2026, written at 20:39 PST): a diagnosis for T211's z-band failure (forecast 6), not a new
test.

Plan: PROTOCOL_T219.txt, sha256 863a35ee5035b547fa1a9691661648d8529564cb08f1a2f955f4699b11dc4c22, before any SDSS
photometry of these galaxies was read.

Data: SDSS DR17 PhotoPrimary, nearest object within 3 arcsec of each MaNGA position (fetch219.py -> sdss219.csv; 50 of
50 found): cModel and Petrosian g, r, z with extinction; NSA Sersic g, r, z (T211); the atlas's g, r, z magnitudes inside
the r-band 26 mag/arcsec^2 isophote with the Tractor transmissions (T211). diag219.py -> res219.json; 43 of the 44 have
every value.

Results (medians, 16th to 84th percentile):
  r - z color      NSA Sersic 0.715 (0.67-0.81)   SDSS cModel 0.689 (0.61-0.73)   Petrosian 0.701   atlas 0.495 (0.31-0.69)
  g - r color      NSA 1.017                      cModel 1.014                    Petrosian 1.013   atlas 0.983
  atlas minus SDSS cModel (mag):  g -0.14, r -0.12 (brighter), z +0.08 (fainter)
  NSA minus SDSS cModel (mag):    g -0.45, r -0.45, z -0.49 (NSA's Sersic totals brighter in every band alike)
NSA's r - z minus cModel's: +0.03; the atlas's r - z minus cModel's: -0.19.

Reading by the plan's rule: NOT explained by NSA's z fluxes (NSA's r - z agrees with SDSS's within 0.03 mag). The
deficit lies in the atlas's own z band: inside the same isophote its r - z is 0.19 mag bluer than SDSS's, with a wide
spread, while its g - r agrees within 0.03. Filter differences cannot make 0.19 mag; a likely cause is the z-band sky
subtraction around large galaxies in the DR9 images. So T211's z-band failure most likely reflects the deep images' z
photometry of these galaxies, not the forecast; T211's verdict (fragile by its rule) is kept as recorded, with this
cause stated. Also seen: NSA's Sersic totals are 0.45 mag brighter than SDSS cModel in every band, and the atlas's g and r
light lies between the two.

Revision wording (with T211), 6/10: the error meets the forecast in g and r; in z the atlas's photometry of these
galaxies is 0.19 mag bluer in r - z than SDSS's, which points to the deep images' z band rather than the forecast.
