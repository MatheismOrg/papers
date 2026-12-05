T231 (session SA73, 5 December 2026, written at 00:14 PST): a LOOK after T229. In the nine VIRUS-dE dwarf ellipticals
(Lipka et al., arXiv:2409.10518 = VW-I and 2409.11458 = VW-II), is the formula's excess dark matter inside one effective
radius a matter of the total mass or of its split into stars and dark matter?

Plan: PROTOCOL_T231.txt, sha256 aec0f56a4b43e7744136c8d3297674b30a3047750210d84ec90339499a77f783 (written before VW-I
Table 2 was parsed; only the first row, VCC 200, had been seen).
Data: VW-II Table 1 (average DM density within 1 r_e; f_DM = M_DM / (M_DM + M_*) within 1 r_e, spherically averaged, as
VW-I Section IV defines it); VW-I Table 1 (distance, log M*, r_e); VW-I Table 2 (alpha_IMF = Upsilon_dyn / Upsilon_Kroupa),
parsed by tables231.py (a copy of tables229.py) -> vde1_t2.json. split231.py -> res231.json.
Measured inside r_e: M_DM = rho_DM x (4/3) pi r_e^3; M_tot = M_DM / f_DM; M_* = M_tot - M_DM.
Formula inside r_e: T229's halos (NFW dark matter inside r_e) plus the dwarf construction's Plummer stars, M*/2^1.5.

Results (d = log10(measured / formula), dex; nine galaxies):
                       mean     rms      median
  total inside r_e     -0.055   0.152    +0.009
  stars inside r_e     +0.076   0.134    +0.058
  dark matter          -0.294   0.430    -0.306
  Reading by the plan's rule: SPLIT (totals within 0.1 dex on average, dark matter off by more than 0.2 dex).
  Dark-matter fraction inside r_e: measured 0.34 on average, formula 0.51.
  per galaxy (total / dark matter): VCC 200 -0.18/-0.45, 308 -0.31/-0.62, 543 -0.21/-0.64, 856 +0.11/+0.04,
    1261 +0.09/+0.10, 1528 +0.05/+0.03, 1861 +0.05/-0.05, 1910 +0.01/-0.31, 2048 -0.10/-0.75.

Checks added after the plan, before running:
  - With Kroupa population masses (M*/alpha_IMF) as the formula's input: total -0.068 (median -0.016), dark matter -0.302.
  - Without VCC 1910 (population values flagged as possibly compromised): total -0.063, dark matter -0.292.
  - Without VCC 856 (possibly a face-on spiral): total -0.075, dark matter -0.335.
  - The dark-matter gap correlates with log alpha_IMF at -0.54 (the models that make the stars heaviest find the least
    dark matter: VCC 2048, alpha 2.8, -0.75; VCC 543, alpha 1.32, -0.64); the total gap barely does (-0.15).
Checks added after the run:
  - With the measured stars inside r_e in place of the Plummer stand-in (the measured stars hold 0.435 of M* inside r_e
    on average; the Plummer stand-in 0.354), the formula's total would be high by 0.09 dex (median 0.10, rms 0.14): still
    within the 0.1 dex of the rule, at its edge.
  - VW-I Table 1's stellar masses are evidently the dynamical stellar masses (Section IV presents the 3D stellar mass from
    the dynamical models; against SMAKCED's photometric masses, 1.53 L_r, they differ by an amount that tracks
    log alpha_IMF for six of the seven shared galaxies, correlation 0.86, but not with VCC 1910). So T229 fed the formula
    dynamical stellar masses; the average alpha_IMF is 0.93 (log -0.03), so the choice changes little (first check above).
    The protocol's phrase "photometric M* of VW-I Table 1" is therefore a mislabel; the computation is the one planned.

Reading: the formula's total mass inside one effective radius agrees with these orbit models within about 0.06 to 0.09
dex; what differs is the share of that mass the models give to stars. Inside r_e the stars hold about two thirds of the
mass, so the dark matter is a small difference of two large numbers: a 12 percent lower total and stars about a fifth
heavier together roughly halve it. T229's "twice too much dark matter" in Virgo dEs is therefore mostly a matter of the star/dark-
matter split (which hinges on the stellar mass-to-light ratio and its IMF), not of the formula's total pull, in line with
forecast 9 (total accelerations, T224 to T230). This does NOT explain Andromeda's dwarf spheroidals (T185, -0.47 at
150 pc): there the stars weigh little and the dark matter is nearly the whole total.

Revision candidate, 7/10: forecast 10 as written (dark-matter density inside 0.3 R_e) depends on how observers split
stars from dark matter where stars dominate; state it on the total mass inside r_e, or with stars weighed at one fixed
IMF, and keep the dark-matter density version for dark-matter-dominated dwarfs.
