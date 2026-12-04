Follow-up after publication (SA73, 3 December 2026, 20:55 to 21:00 PST). Not in the paper.
PROTOCOL_T132.txt (SHA-256 6c37c94b302339fa..., before any model value). A first draft (hash 8597c05a9c81a230...) had the
clock time wrong and two slips of hand arithmetic (30.5 and 3.3 for 31.1 and 3.1); both corrected before any run.
two_signs132.py (reuses t130_derive/mmw130.py and t131_partial/part131.py) -> res132.json; run132.log is the first run
(whole-halo side only), run132_full.log the full run (same whole-halo numbers, plus the rotation-curve side).

Question: the formula's size term gives a compact disk a heavier reference halo (C = -0.712, from rotation curves),
while lensing finds whole halos growing with size at fixed stellar mass and color (Charlton et al. 2017, Table 2, read
at the source: blue bins 0.13 +/- 0.30, 0.32 +/- 0.35, 0.53 +/- 0.40, 0.22 +/- 0.42; blue mean 0.28 +/- 0.18). Does the
disk-formation model of T130/T131, with its one halo-response number frozen at nu = 0.20, give both signs?

Whole-halo side (fixed-concentration NFW fitted to stacks at 40 to 200 kpc, three size classes per bin, as Charlton):
  log M* = 9.308, 9.730, 10.230, 10.634:  model eta = +0.025, +0.035, +0.128, +0.328  (model error 0.001 to 0.002)
  chi-square of the four measured blue values about the model: 1.86 (limit 7.78).  Model mean, weighted as the data:
  0.10, against the measured 0.28 +/- 0.18.
  Marks: (1) positive in all four bins: MET.  (2) chi-square at most 7.78: MET.  (3) mean within 0.18 of 0.28: MET
  (by 0.007; it would fail with a slightly smaller model trend).
  From the published numbers alone: chi-square 24.6 about eta = -0.6 (the formula's size term read as a whole-halo
  trend), 31.1 about -0.712, 3.1 about zero. So the data rule out the whole-halo reading and cannot tell the model's
  weak positive trend from none.
  Variants (model mean; chi-square): true M_200 ensemble mean 0.13; 1.71 | median 0.11; 1.82 | galaxy by galaxy 0.09;
  1.88 | fit range 30 to 100 kpc 0.09; 1.99 | 80 to 300 kpc 0.12; 1.74 | T130's unweighted sample 0.11; 1.55 |
  scatter 0.18 dex 0.14; 1.59.  Red bins (reference only; the model is for disks): model 0.17, 0.40, 0.51, 0.51
  against 0.65, -0.02, 0.59, 1.29; chi-square 10.6 for four.
Rotation-curve side, same model, same nu = 0.20: size exponent of the equivalent standard halo
  r = 1, 2.2, 4, 6, 10, 15 R_d:  C = -0.988, -0.880, -0.691, -0.506, -0.250, -0.077
  (A = 12.51, 12.34, 12.17, 12.05, 11.92, 11.85;  B = 1.08, 1.05, 0.99, 0.93, 0.85, 0.80).
Reading: one standard picture gives both signs with no number added. Near the disk a compact galaxy holds more dark
matter, because the disk pulls the halo in; the pull fades by 10 to 15 disk scale lengths; and the whole halo is, if
anything, slightly heavier around a larger galaxy, because at fixed stellar mass a larger disk more often sits in a
larger halo. So the formula's size term describes how the dark matter is packed near the disk, not the halo's total.
Limits: the model's spread of sizes at fixed stellar mass is 0.31 to 0.35 dex, against 0.21 dex in SPARC and 0.15 dex
in Charlton et al., so its whole-halo trend may be too weak; it is for central disks at z = 0, and the measured samples
keep satellites at z = 0.2 to 0.8; the level problem of T131 (A 0.4 dex high at 4 R_d) remains. Consistency, not proof.
The table of C against radius is the forecast tested in t133_fade.
