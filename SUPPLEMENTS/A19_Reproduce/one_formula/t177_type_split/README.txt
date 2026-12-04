T177: KiDS-1000 lensing of isolated early- and late-type galaxies, four candidates, published masses and own scales
Follow-up after publication (SA73, 4 December 2026; plan 15:37 PST, results 15:38 PST; written 15:38 PST). Not in the paper.
Plan: PROTOCOL_T177.txt, SHA-256 25f0640a822fb38b304460548bae70d8736700beebd2d7103d82fdbe0e5568da. Script split177.py
(T164's models; kids_split.py's stacks), res177.json. Brouwer et al. (2021) Fig. 8 stacks, 7 inner bins each.

Chi2 (blue, red, disc, bulge; late = blue + disc, early = red + bulge; the color and Sersic views share galaxies):
                     published masses                         each on its own scale (T170, T172, T173)
                     blue   disc   late    red   bulge early    blue   disc   late    red   bulge early
  STASH              31.0   16.7   47.7    5.9   11.6  17.5     56.4   40.0   96.4   13.9   18.3  32.2
  STASH-2            24.4   11.5   35.8    5.9   11.6  17.5     35.1   19.9   55.0   13.9   18.3  32.2
  MOND               16.8    6.8   23.6   46.2   45.9  92.1     (published masses: true baryons)
  standard halos     71.5   54.5  126.0    4.3   11.0  15.3     91.3   73.5  164.8    7.6   12.9  20.5
Early-to-late split S (data: 0.21 by color, 0.16 by Sersic index): published STASH 0.05, STASH-2 0.13, MOND -0.04,
standard -0.01; own scale STASH -0.06, STASH-2 0.01, standard -0.09.
Marks: (1) published, STASH late below MOND: NOT met (47.7 against 23.6). (2) own scale, the same: NOT met (96.4).
(3) own scale, STASH early below standard halos: NOT met (32.2 against 20.5).

Reading: by type, MOND fits the disk-type lenses best and standard halos the early types; STASH is second on both and
leads only on the pooled stellar-mass stacks, where MOND's early-type miss and standard halos' disk miss dominate. The
paper states STASH's disk miss here (0.12 to 0.14 dex) but not the other models' per-type scores. On each recipe's own
scale STASH's disk fit worsens (T173's heavier disk halos); STASH-2 recovers about half of it. No model reproduces the
measured early-to-late split; STASH-2 comes closest on published masses.
