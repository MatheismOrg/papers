T239 (session SA73, 5 December 2026): census for queue item 54, no score. The stellar masses behind T163 (Velander et
al. 2014) and T217 (Hudson et al. 2015) are CFHTLenS LePhare fits of u*g'r'i'z' photometry with Bruzual & Charlot
(2003) models, exponential star-formation histories and dust (Hudson et al., Section 2.3; the IMF is given in Velander
et al.); Hudson et al. note 0.1 to 0.2 dex systematic differences against fits that add WIRDS infrared photometry, and
give no cross-calibration to SDSS, MPA/JHU or NSA masses. These lenses lie at z 0.2 to 0.8, beyond the NSA, so T237's
and T238's direct ladder cannot be built from the NSA; it would need CFHTLenS catalog masses matched to SDSS
spectroscopic galaxies with MPA/JHU masses in the CFHTLS Wide fields. Not run (3/10). T217's check with +0.14 dex
(STASH-2 3 of 3) stays the only ladder probe for these data; with a step like T237's (+0.26 to +0.31) its result is
not known.

Sensitivity look added in the same step (PROTOCOL_T239.txt, sha256 9d620464f1a6f8b1353f283dcdac2dcb4e9bbe5ce5482bce212132c9ee2321c7,
written at 02:37 PST before the run; sens239.py -> sens239.json; res217.json unchanged, checked by md5): T217 rerun at
larger steps (primary inputs, SPARC gas; deviation = log predicted minus log measured; 95th percentile for 13 bins 22.36):
  step     STASH chi2, mean     STASH-2 chi2, mean     STASH-2 marks
  +0.140   79.7, +0.199         13.4, +0.049           3 of 3 (T217's check, reproduced)
  +0.175   98.1, +0.222         18.2, +0.073           3 of 3
  +0.258   150.8, +0.278        38.1, +0.129           2 of 3 (chi^2 above the 95th percentile)
  +0.263   154.4, +0.281        39.7, +0.132           2 of 3
  +0.307   187.9, +0.311        55.7, +0.162           2 of 3
Reading by the look's rule: SENSITIVE. STASH-2's 3 of 3 on Hudson et al.'s blue lenses holds for steps up to about
+0.18 and drops to 2 of 3 at steps like the measured MPA/JHU ladder (its halos then 0.13 to 0.16 dex heavy); STASH is
far worse at every step. Written at 02:37 PST.
