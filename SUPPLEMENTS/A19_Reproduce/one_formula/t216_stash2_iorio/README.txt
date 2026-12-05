T216 (session SA73, 4 December 2026, written at 19:36 PST): the frozen STASH-2 candidate on the rotation curves of the
eight gas-rich dwarf irregulars of Iorio et al. (2017) outside SPARC (T61's outside check (d)), data not used for it.

Plan: PROTOCOL_T216.txt, sha256 0d60587f682930e637a54d98620736bde993945b0bd634db03f84a18483be09d, before any STASH-2 number
for these galaxies (published STASH was checked on them in November: T61, 0.3079 dex).

Method (iorio216.py -> res216.json): outside61.py's rows (inputs as FORECAST_T59: Iorio's drift-corrected curves, LVL
3.6 micron stellar masses, HI surface densities, every point, inclination at least 30 degrees), galaxy-weighted rms of
log g_obs/g_pred, paired bootstrap over galaxies (10000). STASH-2 as in T212 and T215 (every galaxy holds gas: g = 1.0).
STASH reproduces T61's 0.3079 exactly.

Results:
  set                                      STASH     STASH-2   MOND     STASH-2 minus STASH (95 percent)    mark
  (d) 8 outside SPARC, every point         0.3079    0.3220    0.414    +0.014 (+0.001 to +0.023); 6 of 8   STASH-2 worse
  look: same, benchmark's 10 percent cut   0.1959    0.1842    0.169    -0.012 (-0.022 to +0.004); 3 galaxies tied
  look: 7 shared with SPARC, every point   0.2574    0.2667    0.316    +0.009 (+0.006 to +0.013); 7 of 7   worse
Mean log g_obs/g_pred on (d): STASH -0.139, STASH-2 -0.160 (both predict too much; STASH-2 more).

Reading: on gas-rich dwarf rotation curves STASH-2 does slightly worse than STASH (by 0.014 dex, 5 percent, the range
just excluding zero; 6 of 8 galaxies). Its halo is lighter (0.15 dex) but 15 percent more concentrated, and in these
dwarfs the extra concentration raises the inner pull more than the lighter mass lowers it. So STASH-2's change helps
where whole halos are weighed (the dwarf lensing of T212) and costs a little where inner curves are measured. Both
models stay well ahead of MOND's relation here (0.41).

Revision note (only if STASH-2 is offered), 6/10: on Iorio et al.'s outside dwarfs STASH-2 is 0.014 dex worse than STASH
(0.322 against 0.308), through its concentration factor; its mass change alone would be tested separately.
