T215 (session SA73, 4 December 2026, written at 19:16 PST): the frozen STASH-2 candidate on the Milky Way's rotation curve
(T200's inputs), data not used for it.

Plan: PROTOCOL_T215.txt, sha256 6d644763abb0e2dc69fb498421a1e20567591bc8b1942f897e08b17e0d517704, before any STASH-2 number
for the Milky Way. STASH-2 frozen at 13:58 PST (t162_freeze); the curves were read at 17:09 PST for STASH (T200).

Method (mw215.py -> res215.json): T200 exactly (McMillan 2017 baryons; M* 5.43e10, M_p with McMillan's gas, R_e 5.75 kpc;
Eilers et al. 2019 and Ou, Eilers and Frebel 2023), with STASH-2's changes for a galaxy holding cold gas (here g = 0.99995):
reference halo mass times 10^(-0.1495 g), concentration times 1.15^g; core and gas term as published. res200.json is
reproduced unchanged.

Results (v_model/v_obs averaged; rms of log g_obs/g_model in dex):
  curve         recipe    halo       inside 15 kpc     beyond 15 kpc     all                mark
  Eilers 2019   STASH     1.84e12    0.935 (0.059)     0.989 (0.051)     0.960 (0.0554)
                STASH-2   1.30e12    0.939 (0.055)     0.979 (0.051)     0.958 (0.0528)     tied (-0.0026)
  Ou 2023       STASH     1.84e12    0.921 (0.071)     0.977 (0.054)     0.950 (0.0630)
                STASH-2   1.30e12    0.925 (0.068)     0.966 (0.055)     0.946 (0.0613)     tied (-0.0017)

Reading: STASH-2's halo for the Milky Way is 30 percent lighter (1.3e12 suns) but 15 percent more concentrated, and it
fits both curves as well as STASH does (slightly better inside 15 kpc, slightly lower beyond). The Milky Way's curve does
not tell the two apart; it does not object to STASH-2's lighter halos for gas-holding spirals.

Revision note (only if STASH-2 is offered), 4/10: the Milky Way is fitted equally (rms 0.053 against 0.055 dex on Eilers).
