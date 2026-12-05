T205 (session SA73, 4 December 2026, written at 17:29 PST): does a refitted size term for gas-poor dwarfs remove the size
pattern of T195? No.

Plan: PROTOCOL_T205.txt, sha256 1791098a33477381354997d062f7adc2bbdc5c25ed8bb483024da21c026bd0b9, before any score.

Fit on the paper's 75 dwarfs (the stellar rule's size exponent C only; A, B and the rest frozen): C_d = -0.43 (the disks'
value is -0.71); rms on the 75: 0.3639 with -0.71, 0.3586 with -0.43.
Held out on the 118 new gas-poor dwarfs of T181-T183:
  set          rms with C = -0.71   rms with C_d = -0.43   difference (95 percent)     size slope b (with C_d)
  118 new      0.3397               0.3392                 -0.0004 (-0.0036, +0.0030)  -0.44 -> -0.47 (-0.77, -0.18)
  103 compact  0.3116               0.3126                 +0.0010 (-0.0027, +0.0050)  -0.45 -> -0.45
Mark: NO.

Reading. The paper's dwarfs ask for a shallower size term, not a steeper one, and the change does nothing for the new
dwarfs or their size pattern. At 4/3 R_e a cusped halo's acceleration barely changes with radius, so scaling the halo's
mass with size moves every dwarf's prediction by a modest factor without giving the measured fall of acceleration with
size; absorbing the -0.44 slope would take a much steeper exponent (roughly -2, since a cusped halo's inner acceleration
scales about as the cube root of its mass), which the paper's dwarfs do not choose (-0.43) and the disks rule out. With T196 (cores do not do it either), the size pattern is not reachable by the
formula's present ingredients; it is a stated open point. sizeexp205.py -> res205.json.
