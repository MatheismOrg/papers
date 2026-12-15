T278: KiDS-1000 lensing with the same two nuisance parameters for STASH, MOND and standard halos
Session SA73, 15 December 2026 (plan hashed before any score; results and this note at 14:58 PST). Not in the paper.
Plan: PROTOCOL_T278.txt, SHA-256 b3eb02faf55e54cd22a4de55cc93c3c30af0145490ff486c37289771c935d870.
Script score278.py -> res278.json (runs in seconds; reuses T164's models and host profiles exactly).

Why: SO73 (SC78 T116) reports KiDS chi-square STASH 27.59, MOND 64.18, standard halos 90.58 after giving all three
"the same two additional lensing parameters". Its files and the identity of the two parameters were not available here.
This test tries three physically motivated two-parameter families, fixed in advance, on the same 29 points.

Checks: with no nuisance the script returns T164's values exactly (63.04, 88.99, 103.55).

Results, 29 points (best chi-square on the grid / marginal -2 ln L; in brackets marginal minus STASH):
                                     STASH           MOND                    standard halos
  no nuisance                        63.0            89.0                    103.6
  F1 satellites (share, host mass)   50.9 / 54.4     48.2 / 52.8  (-1.6)     101.8 / 105.0 (+50.7)
  F2 mass scale + satellite share    39.2 / 44.8     54.3 / 59.8  (+15.0)    36.5 / 43.2   (-1.6)
  F3 surrounding matter envelope     52.5 / 58.6     41.0 / 48.0  (-10.5)    103.6 / 104.9 (+46.4)
Best points: F1 STASH f 0.05 at host 10^14, MOND f 0.175 at 10^12.5; F2 STASH and standard halos at the grid edge
(stellar masses 0.15 to 0.2 dex lighter, f 0.15 to 0.2), MOND d 0, f 0.075; F3 envelopes of 16 (STASH) and 32 (MOND)
times the baryonic mass with a scale of 0.2 Mpc.
Stack 1 left out (20 points), marginal minus STASH: F1 MOND -7.1, standard +44.5; F2 MOND +4.0, standard +0.3;
F3 MOND -8.8, standard +39.5. Without nuisance: STASH 34.4, MOND 59.6, standard 69.3.

Marks: (1) STASH lowest by at least 4 against both rivals in a family: in none (F1 ties MOND, F2 ties standard halos,
F3 loses to MOND). (2) SO73's comfortable STASH win supported here: NOT met. (3) STASH's best chi-square below 40 in some
family: met narrowly (F2, 39.2), but no family comes near 27.59.

Reading: without nuisance parameters STASH fits the KiDS stacks best, as the paper says. With any one of three common
allowances, given to all three accounts alike, the lead is gone: missed satellites let MOND tie, a lighter stellar-mass
scale lets standard halos tie, and matter around the lenses lets MOND win. So the KiDS ranking depends on which
nuisance is allowed. SO73's 27.59 needs two parameters not covered here; they must be named and checked before the
result can go into the supplement. The paper's lensing sentence should say that its lensing lead assumes clean lenses.
