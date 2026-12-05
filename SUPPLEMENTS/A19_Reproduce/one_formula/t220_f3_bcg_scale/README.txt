T220 (session SA73, 4 December 2026, written at 21:01 PST): the mass scale behind T198 (forecast 3 on X-COP), checked on the
NASA-Sloan Atlas, the source of the paper's MaNGA central-galaxy inputs. Not a new test.

Plan: PROTOCOL_T220.txt, sha256 a2d7fe253225a0e909e706784aa3d9c4c8390ce1ba833eedb504dcc6048cb129, before any NSA value of
these galaxies was read.

Data: fetch220.py (box queries of SDSS DR17 nsatlas around T198's 2MASS brightest galaxies; a retry was added after one
connection reset) -> nsa220.json: 7 of 12 matched within 10 arcsec (A1795, A2029, A2142, A2255, A644, A85, ZW1215; the
other five lie outside SDSS). scale220.py (T198's definitions run without rewriting res198.json) -> res220.json.

Results (log M_NSA minus log M_2MASS at M/L_K 0.8; NSA masses divided by 0.7^2):
  Sersic: A1795 -0.10, A2029 -1.43, A2142 -0.09, A2255 -0.10, A644 -0.02, A85 -0.20, ZW1215 +0.11; median -0.100
  elpetro: median -0.242
  The A2029 entry is not the cluster galaxy as NSA measured it (NSA redshift 0.0215 against the cluster's 0.0773, mass
  1.4 dex low); without it the Sersic median is -0.095, the same conclusion.
  Implied M/L_K: 0.635 (Sersic, primary), 0.458 (elpetro, check).
T198 rerun at the implied M/L_K (formula offset, error; standard halos; MOND):
  M/L_K 0.635 (NSA Sersic scale)   -0.026, 0.1303   standard -0.024, 0.1301   MOND +0.455, 0.476   NOT DECIDED (by 0.0003)
  M/L_K 0.458 (NSA elpetro scale)  -0.010, 0.1293   standard -0.009, 0.1293   MOND +0.465, 0.488   holds
  T198 as recorded (M/L_K 0.8)     -0.039, 0.133                                                    NOT DECIDED

Reading: on the NSA Sersic scale, the one behind the paper's MaNGA inputs, the brightest galaxies are 0.10 dex lighter
than T198's 2MASS masses, and forecast 3's error comes to 0.1303 against its mark of 0.13: still not decided, now by
three ten-thousandths of a dex; on NSA's Petrosian scale it holds. The forecast sits on its line whichever scale is used;
the offset meets its mark on every scale. T198's recorded verdict stands.

Revision note (with T198), 5/10: forecast 3 on X-COP: error 0.130 to 0.133 dex across the stellar-mass scales (holds
on NSA Petrosian masses, misses by 0.0003 on NSA Sersic masses), offset -0.01 to -0.04.
