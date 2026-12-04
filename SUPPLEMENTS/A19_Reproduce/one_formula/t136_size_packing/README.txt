Follow-up after publication (SA73, 3 December 2026, 22:02 to 22:06 PST). Not in the paper.
PROTOCOL_T136.txt (SHA-256 189fec4623cf16bf..., before any score; its header says 22:03, the clock read 22:02).
szc136.py (SHA-256 f7697464445c4cc7...) -> res136.json, run136.log. One partition was run first as a plumbing and timing
test after the plan was hashed (its output is the first line of run136.log; the full run repeats it).

Question: if a disk's size tells how tightly its halo is packed rather than how heavy it is (T132, T133, T135), does a
STASH variant built that way do as well at every scale, held out, and remove the conflict with lensing?
V1 (primary, three coefficients like the rule): size exponent C = 0 in the stellar term; halo concentration times
10^(-k_s (1 - q) delta), delta = size residual about the training disks' size-mass line, q = the switch.
V2 (reported): the same with C free too.

Held out, the paper's 15 disk partitions and fold maps (fits use no lensing, so its four lensing groups are identical):
                     disks   dwarfs  early   MaNGA   CLASH ctr  CLASH 100-600  lensing chi2
  final formula      0.1531  0.3702  0.1852  0.1160  0.1020     0.1002         64.52   (Table 8's first row, reproduced)
  V1 size -> packing 0.1526  0.3704  0.1891  0.1158  0.1019     0.0997         70.20
  V2 both            0.1532  0.3800  0.1887  0.1158  0.1018     0.0995         71.87
Fits: V1 k_s = 0.23 to 0.37 over the partitions (all disks: A 11.690, B 0.664, k_s 0.315; t 0.126, kappa 0.510,
log M_t 11.246). V2 k_s 0.22 to 0.52 and C -0.08 to +0.45 (all disks: A 11.671, B 0.613, C +0.230, k_s 0.390): with
both free, the rotation curves put size into packing and give larger disks slightly heavier halos, the T132 picture.
Implied whole-halo size slope at Charlton et al.'s four blue masses (T132's statistic; 20,000 model disks per bin):
  final formula -0.55, -0.58, -0.61, -0.61 (chi-square 23.8 against the four measured values)
  V1           +0.04, -0.04, -0.13, -0.20 (4.8)       V2  +0.23, +0.15, +0.04, -0.04 (2.2)
KiDS early-late split (measured 0.21 by colour, 0.16 by Sersic index): final formula 0.051; V1 0.010; V2 -0.002.
Marks (V1 against the final formula): (1) disks within 1 percent MET (0.3 percent better); (2) dwarfs within 0.010
MET (+0.0002); (3) early types, MaNGA, CLASH within 0.005 MET (early types +0.0039); (4) lensing within 1.0 NOT MET
(+5.7); (5) implied slope chi-square at most 7.78 MET (4.8). Four of five.
Reading: rotation curves cannot tell size-sets-packing from size-sets-mass (0.1526 against 0.1531); packing removes
the conflict with the blue galaxies' lensing size trend; but the formula's size term was also giving compact, gas-free
early types heavier halos, a third of the measured early-late lensing split, and with size moved into packing that
part is lost and the KiDS stacks fit worse. In disks, size looks like packing; in compact early types, like extra mass.
A formula that uses size both ways (packing where there is cold gas, mass where there is none) would be built after
seeing this result and would need two sets of stellar-term numbers; it is not run here.
