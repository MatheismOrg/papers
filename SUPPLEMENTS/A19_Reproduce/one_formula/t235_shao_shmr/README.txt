T235 (session SA73, 5 December 2026, written at 01:34 PST), queue item 51: the frozen STASH-2 on dwarf halo masses it
has not seen, from Shao, Zu et al. (2026, arXiv:2609.04351): DESI DR1 BGS lenses with the SDSS DR7 shear catalog (sources
independent of Treiber et al.'s DES and KiDS, used in T207, T208 and T212), satellites removed through a satellite HOD.
The third test of STASH-2 on unused data (after T163 and T212).

Plan: PROTOCOL_T235.txt, sha256 2cf2dae95454c66853481efe88913a6dd8dd2794464feafed66a9ba9556e4fc8, written after the text
and table headers were read and before any table value. Partly expected: the authors say their dwarf masses agree with
Treiber et al.'s.
Data (tables235.py -> shao_tables.json): Table 1 (bins, redshift ranges), Table 3 (log<M_h> of centrals, M200m,
h^-1 M_sun; stellar masses in h^-2 M_sun, so +0.155 and +0.310 dex to M_sun with h 0.7). shao235.py -> res235.json
(T207's and T212's definitions loaded without rewriting their results; checked by md5).
Predictions as T212 at each bin's midpoint stellar mass, size and gas from the SPARC relations, the bin's redshift;
M200c turned into M200m with each halo's NFW concentration (a factor of 1.26, +0.10 dex, for these dwarfs).

Results (d = measured minus predicted, dex; four dwarf bins, log M* 8.1 to 9.9 in M_sun; marks as T207 and T212):
  set                                         STASH (gas term)        STASH-2 (frozen)         standard halos (Moster)
  PRIMARY: +0.14 dex to SPARC's scale         -0.378, chi2 2.04       -0.222, chi2 0.84        -0.162, chi2 0.38
                                              DISAGREES               MIXED                    AGREES
  check 1: survey masses as they are          -0.292, 1.30 MIXED      -0.137, 0.40 AGREES      -0.162, 0.38 AGREES
  check 2: medians for 0.2 dex scatter        -0.423, 2.50 DISAGREES  -0.268, 1.13 MIXED       -0.208, 0.58 MIXED
  check 3 (information only; colors mixed,
    and the paper's lensing calibration used
    SDSS at these masses): four Milky-Way-like
    bins, +0.14                               -0.274, 5.96 MIXED      -0.118, 1.68 AGREES      -0.148, 2.45 MIXED
  Per dwarf bin (primary), STASH-2: -0.10 (error 0.70), -0.20 (0.30), -0.36 (0.26), -0.23 (0.24); STASH 0.15 to 0.16 heavier
  in each; Moster -0.14, -0.16, -0.26, -0.08. (Check 2's per-bin rows in res235.json are printed without its -0.046;
  the scores include it.)
  A bug found while checking: check 3 first took five bins (the first massive bin too); the filter was fixed and only
  check 3 was rerun (the primary and checks 1 and 2 are unchanged by it).

Reading: on independent shear data the direction repeats: published STASH's halos for star-forming dwarfs are too
heavy (0.29 to 0.38 dex here, 0.20 to 0.29 in T208), and the frozen STASH-2 removes 0.15 to 0.16 dex of that in every bin. But
here STASH-2 lands at 0.22 dex heavy on SPARC's mass scale, just outside the AGREES line (0.20): MIXED by the preset
marks, and AGREES (0.14) on the survey's own mass scale. Even standard halos run 0.16 heavy for these measurements, so
part of the gap is these data's low halo masses (within their errors of Treiber et al.'s). The record for STASH-2 on
unused data: Velander blue 2 of 3 (T163), DESI/DES AGREES (T212), DESI/SDSS MIXED at the line (T235).

Revision candidate, 6/10 (with T212, beside forecast 4): on DESI DR1 dwarf lensing with SDSS shear (Shao et al. 2026),
STASH-2 is 0.14 to 0.22 dex heavier than measured (agrees on the survey masses, mixed on SPARC's scale), published
STASH 0.29 to 0.38, standard halos 0.16.

CORRECTION (04:01 PST, 5 December 2026, during T244): this is not the third test of STASH-2 on unused data. Before it came
T163 (Velander), T212 (Treiber), T215 (Milky Way), T216 (Iorio outside dwarfs) and T217 (Hudson CFHTLenS), so T235 is
the sixth; the record line above (and the T235 message) left out T215, T216 and T217 (CFHTLenS 3 of 3).
