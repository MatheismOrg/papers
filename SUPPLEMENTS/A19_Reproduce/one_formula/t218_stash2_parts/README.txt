T218 (session SA73, 4 December 2026, written at 20:18 PST): a LOOK (post hoc, nothing refitted): STASH-2's two changes
taken apart, after T216 found the frozen STASH-2 slightly worse than STASH on Iorio et al.'s outside dwarfs.

Plan: PROTOCOL_T218.txt, sha256 4035b29969e10c217937a72bbae8d41056f675837993c6a5885bea51ea7b43d9.
Code: parts218.py (T216's definitions, executed without scoring or writing) -> res218.json; mwparts218.py (T215's
definitions) -> res218_mw.json. T216's and T215's outputs are unchanged. (A first version of parts218.py truncated
res216.json while loading T216's module; it was restored at once from the copy taken just before, identical to the
pushed file, and the loader was changed to run T216's definitions only.)

Iorio et al.'s eight outside SPARC, every point (galaxy-weighted rms, dex; difference from STASH with 95 percent range):
  STASH                       0.3079  mean -0.139
  STASH-2 (both changes)      0.3220  mean -0.160  +0.014 (+0.001 to +0.023)  worse
  mass factor only            0.2962  mean -0.106  -0.012 (-0.023 to +0.005)  tied (6 of 8 lower)
  concentration factor only   0.3394  mean -0.195  +0.032 (+0.004 to +0.049)  worse
  MOND's relation             0.414
Milky Way (rms of log g over all points; v_model/v_obs inside and beyond 15 kpc):
                              Eilers 2019               Ou 2023
  STASH                       0.0554  0.935 / 0.989     0.0630  0.921 / 0.977
  STASH-2                     0.0528  0.939 / 0.979     0.0613  0.925 / 0.966
  mass factor only            0.0726  0.915 / 0.947     0.0830  0.901 / 0.935
  concentration factor only   0.0455  0.962 / 1.027     0.0486  0.949 / 1.014
Lensing masses (T212, T217) compare M_200 only, which the concentration factor does not change.

Reading: the two changes pull opposite ways on the two kinds of galaxy. In the small gas-rich dwarfs the lighter mass
helps a little and the tighter packing hurts; in the Milky Way the lighter mass hurts and the tighter packing helps.
STASH-2 as frozen (both) ties the Milky Way and loses slightly on the dwarfs, while the lensing tests (T212, T217) need
only the lighter mass. No single change of the two serves every case; a revision offering STASH-2 should keep it as
frozen and report the dwarf rotation-curve cost, or treat any change of the concentration factor as new model work to
be tested afresh.
