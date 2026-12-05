T212 (session SA73, 4 December 2026, written at 18:57 PST): the frozen STASH-2 candidate on the DESI and DES dwarf
lensing masses (Treiber et al. 2025, Table 1), data not used for it.

Plan: PROTOCOL_T212.txt, sha256 1ed526c90bc0088cfc97fbce26f07d9cc899804ef3d1ab9da9d023239977cfbc, before any STASH-2 number
for these data. STASH-2 was frozen at 13:58 PST (t162_freeze/FREEZE_STASH2.txt, sha256 7ecb1d88...); these data were
first read at 17:51 PST for STASH (T207, corrected in T208), after the freeze, and are not among the data the freeze
lists as used or seen. STASH-2 = published STASH with, for galaxies holding cold gas, the reference halo mass times
10^(-0.1495 g) (and concentration times 1.15^g); every bin here holds gas (g = 1.000 in all 13).

Results (stash2_212.py -> res212.json; d = log M_halo measured minus predicted; chi^2 per bin; marks as T207):
  recipe                        SPARC scale (+0.14, primary)      DESI masses (check)
  STASH (T208, with gas term)   -0.29, chi2 4.7, MIXED            -0.20, chi2 2.25, MIXED
  STASH-2 (frozen candidate)    -0.14, chi2 1.4, AGREES           -0.06, chi2 1.1, AGREES
  standard halos (Moster)       -0.10, chi2 1.4, AGREES           (same)
By sample (primary): STASH-2 DESI -0.18 (chi2 1.3), DES -0.11 (1.4).

Reading: the gas-rich correction that STASH-2 took from disk lensing at higher masses (SDSS and KiDS-1000 late types)
carries over, unchanged, to dwarfs of 10^8 to 10^10 suns: with it the formula agrees with the new dwarf lensing as well
as standard halos do, where published STASH does not. This is the first test of STASH-2 on data not used for it; one
dataset, and the stellar-mass scale still moves the level by 0.09 dex. STASH-2 keeps the size term, so for T209's size
split it predicts the same as STASH (both halves hold gas); recorded, not scored.

Revision candidate (only when the referee reports arrive), 8/10: if STASH-2 is offered as the revised formula, the
DESI and DES dwarf lensing is its first independent support (AGREES on both stellar-mass scales; STASH MIXED).

CORRECTION (18:58 PST, same day): this is not the first test of STASH-2 on unused data. T163 (right after the freeze)
tested it on Velander et al. 2014's blue bins: chi^2 8.85 against STASH 9.91 and standard halos 6.94 (with xGASS gas
9.06 against 8.88), 2 of 3 marks. T212 is the second unused-data test and the clearer support; "first independent
support" above should read "second, and clearer".
