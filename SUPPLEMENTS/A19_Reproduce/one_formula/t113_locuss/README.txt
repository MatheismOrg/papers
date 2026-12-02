Follow-up after publication (SA73, 2 December 2026, 04:45 to 05:00 PST; search item c). Not in the paper.
PROTOCOL_T113.txt (SHA-256 a08acb565bc42baf..., written before any statistic). locuss113.py -> res113.json.
Rule, nothing fitted: M500 = M_gas(<r500) / f_b, against INDEPENDENT weak-lensing M500 for 41 LoCuSS clusters
(Mulroy et al. 2019, Tables 1 and 2, read from ar5iv; not copied here).
Result: median error +0.073 dex, rms 0.133 about zero, 0.105 about the median; a constant scores 0.182; the lensing errors
alone give 0.086. All four marks met. With h = 0.671: median +0.046, rms 0.118. Error falls with redshift (Spearman -0.40).
Limit: the gas mass is measured inside the lensing radius, which damps the scatter. The physics is not new (massive
clusters hold about 85 percent of the cosmic share of gas); what is new for the formula is a cluster step with no fitted
number that holds against lensing masses not used anywhere in the paper.

Caveat added 2 December 2026, 06:05 PST (SA73): the gas mass here is measured inside r500 computed from the lensing mass
itself, so the test is partly circular, as Section 7 of the paper warns for benchmarks scored at R_500. Gas mass inside r
grows about as r, and r500 as M^(1/3), so an error in the lensing mass carries one third of itself into the gas mass and
only two thirds shows in the residual. If all the scatter were such noise the uncoupled spread would be about 0.16 dex,
not 0.105; the truth lies between. The clean comparison is the fixed-aperture one on XXL (T96: gas alone 0.22, formula 0.33).
