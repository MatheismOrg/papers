T193 (session SA73, 4 December 2026, written at 16:40 PST): fairness of T182-T183's MOND look.

Plan: PROTOCOL_T193.txt, sha256 978c84d1d5a5dcb7d93c84f57b807cc3e6734adff84228240e3300fe9e18a779, before any score.

The MOND of the T182-T183 look is exactly the paper's "MOND's relation" for dwarfs (RAR, a0 = 1.20e-10, at 4/3 R_e).
The paper's second MOND answer for dwarfs outside the Milky Way and Andromeda systems, the isolated deep-MOND estimate
(sigma_iso = (4/81 G M* a0)^(1/4)), is added here (mond193.py -> res193.json).

Results (rms, dex; formula minus each MOND answer with 95 percent paired bootstrap range):
  set                 formula  MOND's relation  isolated MOND   formula - relation        formula - isolated
  103 compact dwarfs  0.312    0.305            0.342           +0.007 (-0.002, +0.018)   -0.030 (-0.058, -0.003)
  15 UDGs             0.491    0.425            0.412           +0.065 (-0.002, +0.116)   +0.078 (-0.012, +0.147)
  all 118             0.340    0.322            0.351           +0.017 (+0.003, +0.032)   -0.012 (-0.040, +0.016)
Reading: the side finding holds for MOND's relation and only through the UDGs; with the paper's other MOND answer, the
formula is better on the compact dwarfs and tied overall. The revision note should say both.
