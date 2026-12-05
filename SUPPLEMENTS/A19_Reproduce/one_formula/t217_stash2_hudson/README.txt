T217 (session SA73, 4 December 2026, written at 19:57 PST): the frozen STASH-2 candidate on the blue galaxies of
CFHTLenS (Hudson et al. 2015, MNRAS 447, 298, Table 2), a test its freeze named in advance.

Plan: PROTOCOL_T217.txt, sha256 466a7d5a9979fc0ff6a1eaff0013c0db62e04afb14e72ad3ead5bb3335e49662, before any row of Table 2
was read or any prediction computed.

Data: Hudson et al. (2015, arXiv:1310.6784) Table 2, "Halo model fits for blue galaxies": 13 bins in three redshift
slices (<z> 0.27-0.32, 0.48-0.50, 0.65-0.70), <M*> 0.06 to 4.57 x 1e10 suns, M_h = M_200 (critical density) with errors;
h = 0.7, LePhare stellar masses (tables217.py -> hudson_tables.json).
Method: exactly T163 (blue163.py; the same team's halo model): h70 converted with 0.7/0.671; blue lenses as gas-rich
disks (SPARC size-mass line, M_p from the SPARC HI line; xGASS line as a look); STASH, frozen STASH-2 and standard halos
(Moster expectation) at each bin's <z> (blue217.py -> res217.json).

Results (deviation = log predicted minus log measured; chi^2 with the errors; 95th percentile for 13 bins: 22.36):
  variant                                   STASH              STASH-2            standard halos     STASH-2 marks
  primary: SPARC gas, masses as published   28.4, mean +0.106  12.4, mean -0.044  32.6, mean +0.106  3 of 3
  look: xGASS gas                           22.2, +0.088       14.6, -0.060       32.6, +0.106       3 of 3
  check: masses +0.14 dex to SPARC's scale  79.7, +0.199       13.4, +0.049       32.6, +0.106       3 of 3
By redshift slice (primary, mean deviation): STASH +0.113, +0.097, +0.107; STASH-2 -0.037, -0.053, -0.043.
Per bin (primary): STASH-2 within 0.2 dex in all 13 (largest +0.19 at the lowest mass, 6e8 suns), STASH up to +0.34.

Reading: on CFHTLenS blue lenses at redshifts 0.2 to 0.8, the frozen STASH-2 meets all three of its marks on every
variant: chi-square 12 to 15 for 13 bins against STASH's 22 to 80 and standard halos' 33. Its 0.15 dex lighter halos for
gas-holding galaxies, set at z near 0 on SDSS and KiDS lensing, hold out to z = 0.7 with no change. Caveat: the lowest
redshift slice shares the survey and lenses with Velander et al. (2014), T163's data, where STASH-2 met 2 of 3.

STASH-2's record on data not used for it: CFHTLenS blue, Hudson (T217) 3 of 3; DESI and DES dwarfs (T212) agrees;
Milky Way curve (T215) tied; Velander blue (T163) 2 of 3; Iorio's outside dwarfs' rotation curves (T216) slightly worse.

Revision candidate (if STASH-2 is offered), 8/10: STASH-2 on Hudson et al.'s blue lenses, z 0.2 to 0.8: chi-square 12.4
for 13 bins (STASH 28.4, standard halos 32.6).
