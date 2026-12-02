Follow-up after publication (SA73, 2 December 2026, 05:49 to 06:05 PST). Not in the paper.
PROTOCOL_T124.txt (SHA-256 c48c5e12b3862372..., before any score). loc124.py -> res124.json. One code fix before the
first score: the density ratio in the M200 to M500 conversion was inverted (the run stopped on it).
Published STASH (hot gas counted) against 40 LoCuSS weak-lensing M500 (Mulroy et al. 2019; the 41 of T113 less one without a K-band BCG luminosity), central galaxy mass from
its K-band light: with the planned threshold (5e14) STASH scores 0.215 dex, mean -0.17 (too heavy); the gas rule 0.119 on the same 40;
a constant 0.182. Both marks NOT met. With threshold 1e14: 0.123, within 0.004 of the gas rule; with none: 0.229
(too light). The result rests on the selection threshold, which the formula takes from each survey's stated cut; the
gas rule needs no such choice. Reading: on single clusters the gas carries the halo better than the starlight plus a
selection threshold; the gas step is worth building into the next version.

Caveat added 2 December 2026, 06:05 PST (SA73): the gas mass here is measured inside r500 computed from the lensing mass
itself, so the test is partly circular, as Section 7 of the paper warns for benchmarks scored at R_500. Gas mass inside r
grows about as r, and r500 as M^(1/3), so an error in the lensing mass carries one third of itself into the gas mass and
only two thirds shows in the residual. If all the scatter were such noise the uncoupled spread would be about 0.16 dex,
not 0.105; the truth lies between. The clean comparison is the fixed-aperture one on XXL (T96: gas alone 0.22, formula 0.33).
