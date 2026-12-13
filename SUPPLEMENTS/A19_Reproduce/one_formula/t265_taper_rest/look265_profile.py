"""SA73 T265 look (after the rebuild, not a test): where along the KiDS profiles the taper and the uniformly lighter halo
differ from STASH, and the KiDS chi-square against the size of the drop (STASH's 0 to SO73's 0.25757 dex).
Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t265_taper_rest/look265_profile.py"""
import json, io, contextlib, numpy as np
src = open('t265_taper_rest/verify265.py').read(); src = src[:src.index("pred = {k: [] for k")]
N = {'__name__': 'v265'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 't265_taper_rest/verify265.py', 'exec'), N)
L, gate, T61, G43, TH, crel, rvir, arch, esd_taper = (N[k] for k in ('L', 'gate', 'T61', 'G43', 'TH', 'crel', 'rvir', 'arch', 'esd_taper'))
def models(st, drop):
    wg = T61.gl(st.ms, st.mp, st.re, 0.); m = G43.mass(TH, st.ms, st.mp, st.re, st.z, 0.) * 10 ** (T61.U['t'] * wg); g = gate(st.ms, st.mp, st.re); mu = m * 10 ** (-drop * g)
    fold = lambda e: st.w @ (np.sum(st.aw * e, axis=2) + st.bary)
    P = dict(m=m, c=crel(m), rv=rvir(m), m2=mu, c2=crel(mu), rv2=rvir(mu))
    return fold(arch(m, crel(m), st)), fold(arch(mu, crel(mu), st)), fold(esd_taper(P, st.R, 48))
out = {'ratios_to_STASH_at_the_29_radii': {}, 'chi2_vs_drop': {}}
Rm = [np.sum(st.w[:, None] * np.sum(st.aw * st.R, axis=2), axis=0) for st in L.stacks]
for j, st in enumerate(L.stacks):
    s, u, t = models(st, 0.25757); k = L.masks[j]
    out['ratios_to_STASH_at_the_29_radii']['stack_%d' % (j + 1)] = dict(R_Mpc=[round(float(x), 3) for x in Rm[j][k]], uniform=[round(float(x), 3) for x in (u / s)[k]], taper=[round(float(x), 3) for x in (t / s)[k]],
                                                                       data_over_STASH=[round(float(x), 3) for x in (L.y[j] / s[k])])
for drop in (0., 0.05, 0.10, 0.15, 0.20, 0.25757):
    ch = {'uniform': 0., 'taper': 0.}
    for j, st in enumerate(L.stacks):
        s, u, t = models(st, drop)
        for lab, e in (('uniform', u), ('taper', t)): ch[lab] += float(np.sum(np.linalg.solve(L.L[j], L.y[j] - e[L.masks[j]]) ** 2))
    out['chi2_vs_drop'][str(drop)] = {k: round(v, 2) for k, v in ch.items()}
print(json.dumps(out, indent=1)); json.dump(out, open('t265_taper_rest/look265_profile.json', 'w'), indent=1)
