Follow-up after publication (SA73, 1 December 2026, 20:43 to 20:55 PST). Not part of the paper.
PROTOCOL_T107.txt (SHA-256 6c1f28e5441a..., in PROTOCOL_T107.sha256, written before any prediction): the frozen formula
on the 70 SLACS strong-lens galaxies of Auger et al. (2009; VizieR J/ApJ/705/1099, fetched from the CfA mirror, not copied
here), projected mass inside the Einstein radius (median 0.51 effective radii). slacs107.py -> res107_slacs.json.
One code fix before the first score: numpy's trapz is now trapezoid (the first run stopped on that line).
Result, rms error in dex (mean): formula 0.116 (+0.062), standard Moster halos 0.104 (+0.046), MOND 0.171 (+0.141),
stars alone 0.268. Formula minus standard +0.012 (+0.007 to +0.017): a loss. Formula minus MOND -0.054 (-0.069 to -0.040).
Marks: (1) matches or beats both: NOT met (standard halos are lower); (2) mean within 0.10: met; (3) rms at most 0.15: met.
Type E alone (57): 0.101, 0.088, 0.161. Median halo: formula 10^13.48, standard 10^13.65 suns: near the threshold M_t the
switch gives these galaxies less than the full standard halo.
