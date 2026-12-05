# A19 (STASH): night summary, 4 to 5 December 2026 (session SA73)

Draft written at 04:01 PST on 5 December 2026; to be completed at about 06:30 PST. The submitted paper (Physical Review
D, DZ13775) is unchanged. Every result below has its own folder here (named by its T number) with a plan hashed before
scoring; the full lists are FORECAST_STATUS_Dec4_2026.md, REVISION_CANDIDATES_Dec4_2026.md (append-only, with its
corrections) and REVISION_DRAFT_TEXT_Dec4_2026.md.

## Bottom line

- Forecast 9 (cusps beat self-interaction cores in compact gas-poor dwarfs) passed overnight and survived every
  robustness check: 128 dwarfs, -0.020 dex (95 percent range -0.035 to -0.007); without the one low-resolution
  source, -0.026 (93 dwarfs); with the six teams resampled, -0.020 (-0.046 to -0.003).
- Forecast 4 (the formula's own predicted failure for star-forming galaxies of 3 to 10 x 10^10 suns) is confirmed at
  0.28 to 0.29 dex, inside its predicted 0.1 to 0.3 band, once the stellar-mass scale is measured directly (T241).
- The revised formula (frozen STASH-2) agrees with one of two new dwarf lensing studies and is 0.25 dex heavy on the
  other; it removes about 0.15 dex of the published formula's star-forming-halo excess everywhere.
- Forecast 10 cannot be decided with star-dominated dwarfs: in nine Virgo dwarf ellipticals the formula's total mass
  inside one effective radius is right, and only the observers' split into stars and dark matter differs.

## The ten forecasts now

| Forecast | Status | Steps |
|---|---|---|
| 1. Spectroscopic isolated lenses with KiDS | Needs the KiDS x GAMA build (17.7 GB streamed through the Mac); Gary decides | T145, T192, T221 |
| 2. Clean dwarf dispersions, far pericenters | Not testable (same five qualifying dwarfs) | T174, T191 |
| 3. Threshold-selected clusters | On its line: error 0.130 to 0.133 against 0.13; no public threshold-selected hydrostatic sample yet | T197, T198, T220, T221, T234, T243 |
| 4. Star-forming centrals, predicted failure | Confirmed, 0.28 to 0.29 dex, as forecast (0.37 in T173 used a biased mass scale) | T173, T241 |
| 4 (wider) | Star-forming dwarfs 10^8 to 10^10 suns: published formula 0.29 (Treiber) and 0.41 (Shao) dex heavy; STASH-2 0.14 (agrees) and 0.25 (mixed); standard halos 0.10 and 0.16 | T207, T208, T212, T235, T240 |
| 5. Deeper MaNGA sizes and masses | Failed as worded (in the paper) | paper |
| 6. MaNGA from deeper single-Sersic fits | Holds in r and g, misses in z by 0.0002 dex (fragile by its rule); the z miss traces to the atlas's z photometry | T210, T211, T219 |
| 7 and 8. New gas-rich dwarf disks | Not testable (BIG-SPARC still not public on 5 December) | T192, T234 |
| 9. Cusps against cores, compact dwarfs | HOLDS, confirmed, robust to resolution and to teams | T224, T225, T230, T233, T234 |
| 10. Central densities of long-forming gas-free dwarfs | Not testable; failure mode in Andromeda's dwarf spheroidals stands; Virgo dEs show it only in the star/dark split | T185, T229, T231, T232 |

## Found overnight (since 21:30 PST on 4 December)

- T224, T225: forecast 9 holds (115 dwarfs) and is confirmed (128).
- T226 to T228: the 128 dwarfs disfavor self-interaction above about 0.3 cm^2/g, fuzzy dark matter at m22 0.5 and
  warm dark matter at 1 keV; heavier warm and fuzzy particles are indistinguishable from cold.
- T229, T231: VIRUS-dE Virgo dEs hold the formula's total mass inside r_e (within 0.06 dex) but put 0.29 dex less of
  it in dark matter; the gap follows the observers' IMF factor. Forecast 10 should be stated on dark-matter-dominated
  dwarfs or on total mass.
- T230: forecast 9's lead is broad across environments (clusters alone -0.019).
- T232, T233, T234: low-resolution dispersions (Rys et al., SAURON) run high, but forecast 9's lead does not come from
  them (the one low-resolution sample is where cusps and cores tie) and does not rest on any one team.
- T235 to T240: STASH-2 on a new, unused dwarf lensing study (Shao et al. 2026), and the stellar-mass ladder measured
  directly (SPARC against the SAGA recipe on deep photometry: +0.14 dex; +0.11 below 10^9.5 suns).

## The revised formula (frozen STASH-2) on data it never saw

Velander et al. blue lenses 2 of 3 marks (T163); DESI and DES dwarfs agrees (T212, confirmed on the direct ladder in
T240); Milky Way tie (T215); Iorio et al.'s outside dwarfs slightly worse (T216); CFHTLenS blue lenses 3 of 3 (T217;
holds for stellar-mass steps up to about +0.18, T239); DESI with SDSS shear mixed, 0.25 dex heavy (T235, T240). In
every lensing set it is about 0.15 dex lighter than the published formula, which is the direction the data ask for.
- T241, T242: T173 redone on the direct ladder: forecast 4 as forecast; KiDS scores between the old versions.

## Corrected overnight (all kept on record, corrections appended)

- T237 and T238 (ladder through the NASA-Sloan Atlas, +0.26 to +0.31) were withdrawn by T240: the atlas misses light in
  large nearby disks. T212's STASH-2 agreement stands; T238's "borderline" is withdrawn.
- T173's 0.37 dex for forecast 4 is replaced by 0.28 to 0.29 (T241).
- T229's "twice too much dark matter" in Virgo dEs is a star/dark split, not a wrong total (T231).
- Smaller: header times in three plans were ahead of the clock and were fixed before any data were read (hashes
  recomputed); one filter bug in an information-only check (T235) was fixed and only that check rerun.

## Waiting for Gary

- Forecast 1 build: stream the 17.7 GB KiDS-1000 shear catalogue once through the Mac (6.2 GB free), keeping only the
  GAMA fields (about 0.5 to 1 GB), then stack in the cloud. Not started.
