T179: KiDS early- and late-type lensing with T164's shared satellite-contamination allowance, four candidates
Follow-up after publication (SA73, 4 December 2026; plan 15:40 PST, results 15:40 PST; written 15:41 PST). Not in the paper.
Plan: PROTOCOL_T179.txt, SHA-256 3c9ec921662c1c6d62a90f8c65dc06466deb960d8dcd5e546e2c3dcfd99f20f8. Script contam179.py
(T177's stacks, T164's grid and hosts), res179.json. Published masses; 7 inner bins per profile.

                 f = 0 (no allowance)               best on the grid                   marginal -2 ln L
                 blue  disc  late  red  bulge early  blue  disc  late  red  bulge early  blue  disc  late  red  bulge early
  STASH          31.0  16.7  47.7  5.9  11.6  17.5   31.0  16.7  47.7  1.3   6.8   8.1   33.8  19.8  53.6  3.5   9.1  12.6
  STASH-2        24.4  11.5  35.8  5.9  11.6  17.5   20.3   9.2  29.5  1.3   6.8   8.1   23.2  11.3  34.5  3.5   9.1  12.6
  MOND           16.8   6.8  23.6 46.2  45.9  92.1   16.8   6.8  23.6  0.9   5.3   6.2   20.2  10.2  30.4  5.4   9.7  15.1
  standard       71.5  54.5 126.0  4.3  11.0  15.3   71.5  54.5 126.0  4.2  10.8  15.0   75.6  58.6 134.2  6.3  12.9  19.2
(late = blue + disc and early = red + bulge are summaries: the color and Sersic views share galaxies.)
Marks: (1) better of STASH and STASH-2 within 4 of MOND on the late marginal: NOT met (34.5 against 30.4, 4.1 apart).
(2) STASH within 4 of standard halos on the early marginal: met (12.6 against 19.2). (3) MOND's early marginal at least
20 above STASH's: NOT met (15.1 against 12.6).

Reading: the allowance changes the by-type picture. MOND's large early-type miss mostly goes (92 to a marginal of 15),
because hosts with their phantom mass add the missing far-out signal; STASH stays best on early types (12.6, then MOND
15.1, standard 19.2). On disks MOND stays best (30.4), STASH-2 close (34.5), STASH 53.6, standard 134. Summed: MOND 45.5,
STASH-2 47.2, STASH 66.3, standard 153.3. With stray lenses allowed, STASH-2, MOND and STASH all lead standard halos and
no clear winner remains among them; STASH's lensing lead over MOND in the paper rests on allowing none.
