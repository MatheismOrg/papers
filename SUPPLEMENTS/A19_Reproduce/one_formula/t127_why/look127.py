"""SA73 T127 LOOK (not a test; after T126's result). Why are the formula's disk halos heavier than stacked lensing?
Compares, at the Reyes 2012 bin masses: the size the formula used (power law fitted to the 149 SPARC disks, 3.6 micron)
with the SDSS late-type size relation of Shen et al. (2003, r band, Kroupa, h = 0.7; gamma 0.10 kpc, alpha 0.14,
beta 0.39, M0 3.98e10), and how the formula's halo moves if fed the SDSS sizes (halo goes as R_e^-0.712)."""
import json, numpy as np
C = -0.7119
fit = [0.2245, -1.6721]   # res126.json size_fit: log R_e = 0.2245 log M* - 1.6721
dev = {9.829: 0.253, 10.465: 0.283, 10.851: 0.103}
out = []
for lm, d in dev.items():
    m = 10 ** lm; r_sparc = 10 ** np.polyval(fit, lm); r_shen = 0.10 * m ** 0.14 * (1 + m / 3.98e10) ** (0.39 - 0.14)
    shift = C * np.log10(r_shen / r_sparc)
    out.append(dict(logMstar=lm, Re_SPARC=round(float(r_sparc), 2), R50_SDSS=round(float(r_shen), 2), halo_shift_dex=round(float(shift), 3), dev_before=d, dev_after=round(d + shift, 3)))
json.dump(out, open('t127_why/res127_look.json', 'w'), indent=1); print(json.dumps(out, indent=1))
