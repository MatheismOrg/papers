T234 (session SA73, 5 December 2026, written at 01:13 PST): a LOOK at forecast 9's robustness to differences between
the teams that measured the dwarfs. T232 found team-to-team gaps up to 0.15 dex on the same galaxies; T233 showed the
cusps' lead survives without the one low-resolution source. Here the teams themselves are resampled.

Plan: PROTOCOL_T234.txt, sha256 cd59ac1814a756be75216551e1b534e2cae8b21c47e274f0e3824e6d51f68780 (its clock header was
corrected from 01:17 to 01:12 PST before anything was run, and the hash recomputed). Not blind: the per-source results
were known from T233, as the plan states.
src234.py -> pool234.json (the 128 dwarfs with their errors, saved per galaxy) and res234.json.

Results (formula rms minus self-interaction rms, dex; negative favors the formula's cusps):
  galaxy-level paired bootstrap (reproduces T225)      -0.0204   95 percent range -0.0346 to -0.0073   holds
  PRIMARY: two-level bootstrap, six teams              -0.0204   95 percent range -0.0458 to -0.0029   HOLDS
           (draws with the difference above zero: 1.1 percent)
  check 1: five teams (Geha and Perseus together)      -0.0204   -0.0457 to -0.0036                    holds
  check 2: leave one team out (paired bootstrap): without SMAKCED -0.0255, Fornax -0.0187, Coma -0.0255, Penny 2015
           -0.0147, Geha -0.0189, Perseus -0.0211; all six hold
  check 3: teams weighted equally: mean -0.0222; four of six favor the cusps (Penny 2015 -0.064, Geha -0.051, Fornax
           -0.026, Coma -0.014), two lean to cores (Perseus +0.019 with three dwarfs, SMAKCED +0.002)

Reading by the plan: the lead is ROBUST to the teams: resampling which teams' data enter, as well as which galaxies,
keeps the whole 95 percent range below zero, and no single team carries the result.

Census in the same round (no score): BIG-SPARC's data are still not public (the only new compilation found, Flynn's
unified corpus on Zenodo, was already judged unusable in T192), so forecasts 7 and 8 stay untestable; CHEX-MATE's
per-cluster hydrostatic mass profiles are still not public (its DR1 of 30 clusters is an internal, technical sample;
the pressure-profile paper of Munoz-Echeverria et al. 2025 shows fitted masses only in figures), so forecast 3 stays
on its line (T198, T220). Queue item 49 (forecast 6's z band) was closed without a run: T219 already compared the
atlas's z with SDSS's and located the deficit in the atlas's z band; rescaling the z light to SDSS colors would make
the z fit copy the r fit, a circular check.

Revision candidate, 6/10 (with T233, one sentence beside forecast 9): the cusps' lead survives resampling the six
teams as well as the galaxies (-0.020, 95 percent range -0.046 to -0.003), and leaving out any one team.
