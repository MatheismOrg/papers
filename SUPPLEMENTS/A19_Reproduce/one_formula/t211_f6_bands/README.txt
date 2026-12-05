T211 (session SA73, 4 December 2026, written at 18:55 PST): robustness looks for T210 (forecast 6 holds on r-band
single-Sersic fits to the Siena Galaxy Atlas 2020 ellipse photometry).

Plan: PROTOCOL_T211.txt, sha256 32d99ea35756c65fe26f7c054a838cbc86a4113f42680ca64418c41a9a12f072, before any g- or z-band
value was read and before any score, with the reading rule: robust if at least three of the four variants hold, fragile
if two or more fail, otherwise mixed.

Data: ext211.py: SGA-2020 ELLIPSE g, r, z magnitudes inside the r-band isophotal ellipses (22 to 26 mag/arcsec^2), the
isophotes, R_SMA50, BA and the Tractor Galactic transmissions (ellipse211.csv); NSA g, r, z Sersic fluxes from SDSS DR17
(nsa_grz.csv). fit211.py: T210's fit in a band and mode (its "R full" reproduces T210's fits exactly). run/f6_band.py:
T210's rebuild with the band's flux ratio (its "R full" reproduces res210.json's numbers).

Results (44 galaxies; formula error with bootstrap 95 percent range, mean offset, correlation with log R_e and range):
  variant          formula error         mean     corr (range)          std halos   MOND    flux/NSA  log Re/NSA  n-NSA  forecast mark
  R full (T210)    0.0887 (0.069-0.107)  +0.051   0.128 (-0.20, 0.46)   0.0892      0.178   0.844     -0.175      -2.4   holds
  R cog            0.0876 (0.069-0.106)  +0.050   0.128 (-0.19, 0.46)   0.0881      0.177   0.872     -0.133      -2.2   holds
  G cog            0.0846 (0.068-0.100)  +0.044   0.147 (-0.18, 0.45)   0.0851      0.173   0.894     -0.106      -2.2   holds
  Z cog            0.1162 (0.090-0.143)  +0.076   0.125 (-0.17, 0.39)   0.1169      0.207   0.650     -0.324      -3.4   fails (error)
  R iso            0.1739 (0.097-0.262)  +0.049   0.646 (-0.30, 0.88)   0.1742      0.246   0.762     -0.157      -2.9   fails (both)
(R iso: 2 fits at the n limits; the isophotes alone carry no light inside 22 mag/arcsec^2.)

Verdict by the plan's rule: FRAGILE (two of the four variants fail). T210's pass holds in r and g with the cumulative
profiles, fails in z on the error mark by 0.0002 dex (driven by the mean offset: the z fits carry 0.65 of NSA's z light
and the stellar masses drop with it), and fails when the fit uses the outer isophotes only.

What stays in every cumulative-profile variant (r, g, z): the correlation with size falls to 0.13 to 0.15 (from 0.51 as
published and 0.28 in T53's rebuild on SDSS images), so the size pattern in the MaNGA residuals goes away whichever band
is used; what moves with the band is the error level, through the stellar mass scale. The formula and standard halos stay
tied; MOND stays about twice as far off.

Revision wording (replaces T210's "holds"; only when the referee reports arrive), 8/10: forecast 6 tested after
publication with the Siena Galaxy Atlas photometry of DESI Legacy Surveys images (44 of 50): the size trend disappears in
every band (correlation 0.13 to 0.15); the error meets the forecast in r and g (0.085 to 0.089 dex) but not in z (0.116),
where the deep photometry carries only 0.65 of NSA's light, so the pass is band-dependent.
