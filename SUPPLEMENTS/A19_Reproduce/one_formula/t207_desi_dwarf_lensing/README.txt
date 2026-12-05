T207 (session SA73, 4 December 2026, written at 17:52 PST): halo masses of dwarf galaxies from DESI and DES weak lensing
(log M* 8 to 10.1) against the stellar rule, below the masses the paper's lensing reached.

Plan: PROTOCOL_T207.txt, sha256 61e5b41a7441131823373b0c9368be68e6c20b8e28873290124eca7074fa1c53, before any number of
the data table or any prediction.

Data: Treiber et al. (2025, arXiv:2509.20434v2) Table 1: 6 DESI-fiducial and 7 DES stellar-mass bins, M200c from NFW
fits to the one-halo scales (tables207.py -> treiber_tables.json). Predictions at each bin's median M*: the frozen
formula's halo for a star-forming galaxy with size and gas from the paper's SPARC population relations (175 disks),
z = 0.1; and the Moster relation (standard halos). desi207.py -> res207.json.

Results (d = log M_halo measured minus predicted; chi^2 per bin with the measured errors):
  recipe and stellar-mass scale                 all 13 bins          DESI (6)            DES (7)         mark
  formula, DESI masses +0.14 dex (primary)      -0.24, chi2 4.0      -0.28, 3.5          -0.20, 4.5      MIXED
  formula, DESI masses as they are (check)      -0.15, chi2 1.8      -0.19, 1.9          -0.11, 1.8      (agrees)
  standard halos (Moster), DESI masses          -0.10, chi2 1.4      -0.13, 0.4          -0.08, 2.3      AGREES
  By bin (primary): the formula's excess grows from about 0 at log M* 8.0-8.3 to 0.2-0.4 dex at 10.1.

Reading. The lensing halos of dwarfs of 10^8 to 10^10 suns, measured for the first time with this precision, are lighter
than the formula's by 0.15 to 0.24 dex, depending on the stellar-mass scale, and the excess grows with mass toward the
range where the paper already reports star-forming halos too heavy (forecast 4: 0.1 to 0.3 dex; T173: 0.37 on SPARC's
scale). Standard halos follow these dwarfs within 0.10 dex. So the stellar rule's halos for star-forming galaxies run
heavy over two decades of stellar mass, not only near the Milky Way's. Caveats: the samples include satellites (the
authors find the one-halo scales insensitive to that), and the dwarfs' sizes and gas come from the SPARC relations, not
from each galaxy.

Revision candidate (only when the referee reports arrive), 8/10: beside forecast 4, the DESI and DES dwarf lensing masses:
the formula's halos are 0.15 to 0.24 dex heavier than measured at 10^8 to 10^10 suns; standard halos fit within 0.10.

CORRECTION (T208, 4 December 2026, 18:15 PST): this run took the formula's halo from harness_T64.halo, which leaves out
the frozen formula's gas term 10^(t w) for diffuse gas-rich galaxies. With it (t208_desi_gas_term): -0.29 (chi2 4.7,
MIXED) on SPARC's scale and -0.20 (2.25, MIXED) on the DESI masses; the excess is 0.1 to 0.2 dex already at log M*
8.0-8.3 (inside those bins' errors). The numbers above are kept as run; T208's replace them.
