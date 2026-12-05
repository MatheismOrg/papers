T232 (session SA73, 5 December 2026, written at 00:34 PST): a LOOK (queue item 47), after T231: the total pull and the
star/dark-matter split for the dwarf ellipticals of Rys, Falcon-Barroso and van de Ven (2014, MNRAS 439, 284;
arXiv:1312.4546; SAURON integral-field data, JAM models).

Plan: PROTOCOL_T232.txt, sha256 36576c70ec5941548fded805df32ee69cd6d6c11009106865a07122568d927cd (written before any
table value was read; its clock header was corrected from 00:36 to 00:30 PST before any data were read, and the hash
recomputed).
Data (tables232.py, a copy of tables231.py -> rys14_tables.json; rys15_tables.json read for headers only): Table 1
distance, circularized r-band R_e, sigma_e, (M/L)_dyn (JAM, mass follows light, within 1 R_e), log(L), (M/L)_pop
(Virgo objects; Bell et al. 2003 colors). rys232.py -> res232.json.
Reading of log(L), fixed after the table was read and before any score: the caption calls it the total r-band
luminosity, but for eight of the nine Virgo objects it equals the total from m_r and the distance (M_sun,r 4.65) minus
0.27 to 0.30 dex, i.e. half the light, the light inside R_e (VCC 2048 differs by 0.17 dex, as if its luminosity used 16.5
Mpc instead of the tabulated 14.45). So the mass inside the 3D half-light radius (4/3 R_e) under mass-follows-light is
(M/L)_dyn x 10^log(L), and the stellar mass is (M/L)_pop x 2 x 10^log(L). Check: luminosity from m_r and distance.
NGC 3073 has no (M/L)_dyn or luminosity in the table and is left out of every set.

Results (e = log10(g_obs / g_pred) at 4/3 R_e, dex; primary: the nine Virgo dEs):
                                   formula          self-interaction 1    standard halos
  (a) JAM masses: mean / median    +0.110 / +0.159  +0.158 / +0.204       +0.149 / +0.202
      rms                          0.167            0.202                 0.195
  (b) dispersion 3 sigma^2 / r     +0.097 (rms 0.170)  +0.145 (0.201)     +0.136 (0.194)
  JAM and dispersion pulls agree within 0.013 dex on average.
  Formula rms minus self-interaction rms (a): -0.035 (bootstrap -0.045 to -0.019; information only, nine galaxies).
  Dark-matter fraction inside 4/3 R_e: mass-follows-light with population stars 0.64; formula 0.54; difference +0.11.
  Checks: Kroupa population masses (-0.15 dex): formula +0.194 (rms 0.236), fractions 0.75 vs 0.60; all eleven objects
  (field ones at the median (M/L)_pop): +0.112 (rms 0.203); luminosity from m_r: +0.098 (rms 0.156). Every
  self-interaction solution converged.
  Reading by the plan's rules: totals FORMULA LOW (+0.110 against the +0.1 line; +0.098 with the m_r luminosity, which
  reads AGREE); split DIFFER (+0.11, measured dark-matter share higher than the formula's); the formula leads
  self-interaction here (rms 0.167 against 0.202).
  Overlap: seven of the nine (VCC 308, 523, 1036, 1087, 1261, 1431, 1861) are among forecast 9's 128 dwarfs; four
  (VCC 308, 1261, 1861, 2048) are VIRUS-dE galaxies.

Look added after the run (look232_sigma.py -> look232_sigma.json): for the seven shared with forecast 9, the Rys
sigma_e squared is 0.154 dex higher on average (median 0.122) than the dispersions forecast 9 used (VCC 308: 36 against
24 km/s; VCC 1036: 63 against 39 km/s), and the same galaxies read -0.034 in forecast 9 against +0.083 here.
Context (VIRUS-dE paper I, App. B and Section I): the Rys et al. data were taken with SAURON in its low resolution mode
(R about 1300), their dispersions are higher than VIRUS-W's (R 7900 to 9000), especially for the lowest-dispersion dEs,
and lower-resolution studies of dEs tend to give dispersions biased high by up to 20 to 50 percent; Toloba et al.
(SMAKCED, R 1900 to 3300) agree with VIRUS-W for some low-dispersion dEs (VCC 308, 543, 1861) but not all.

Reading: the three dynamical studies of the same kind of galaxy bracket the formula's total pull: SMAKCED -0.05 (T181),
VIRUS-dE -0.06 inside r_e (T231), Rys +0.11 (here); team-to-team differences for the same galaxies reach 0.15 dex, mostly
from the measured dispersions. The split swings far more than the totals: VCC 2048 has a 7 percent dark-matter share
inside r_e in VIRUS-dE (stars weighed by the dynamics) and 64 percent here (stars weighed by colors). This sample cannot
sharpen T231's split question, but it raises a systematic for forecast 9: dispersions measured at low spectral
resolution run high, and a high pull favors cusps over cores. Whether forecast 9's lead for the cusps survives on
high-resolution dispersions alone is the next check.

Revision candidate, 4/10 (methods sentence for Section 6.5): dE masses from dispersions depend on the spectral
resolution (VIRUS-dE App. B); forecast 9's comparison should use dispersions from spectra whose instrumental dispersion
lies well below the galaxies'.
