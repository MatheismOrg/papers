"""SA73 T265: independent rebuild (own code; SO73's scripts not run) of the rows of SO73 T88 that T264 did not rebuild:
Reyes (3 bins), Hudson (13 blue bins), Shao (4 dwarf bins) halo masses and the KiDS profile chi-square (29 points), for
STASH, the lighter variant (archive name STASH-2: halo -0.1495 g dex, concentration x 1.15^g), the uniformly lighter
halo (-0.25757 g dex, concentration from the relation) and the taper M_new(r) = Y + (X - Y)(1 - t)^4 (1 + 4t),
t = min(r / R200_new, 1). g is the gas gate. Each benchmark keeps its original script's conventions (T126, T217, T235,
T61 lensing). The taper's lensing profile is projected here by my own quadrature (line-of-sight integral split at the
taper edge), checked against the archive's NFW projection.
Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t265_taper_rest/verify265.py"""
import json, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import szc136 as Q
H, B, K, G43, T61, S, Z, P44, T = Q.H, Q.B, Q.K, Q.G43, Q.T61, Q.S, Q.Z, Q.P44, Q.T
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229
TH = np.array([11.339]); DROP, DM2, FC2 = 0.25757, 0.1495, 1.15; hf = 0.7 / 0.671
def gate(ms, mp, re): return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(TH, ms, mp, re, 0.))
def rms(v): return round(float(np.sqrt(np.mean(np.square(v)))), 5)
def summ(rows, keys): return {k: dict(rms=rms([r[k] for r in rows]), mean=round(float(np.mean([r[k] for r in rows])), 4)) for k in keys}
out = {}

# ---- A. Reyes et al. (2012), 3 bins (T126 conventions: SPARC size and gas lines, masses h-converted, M200c)
d = H.arr(H.disk_rows(H.disks())); g0 = {}
for n, ms, mp, re_ in zip(d['name'], d['ms'], d['mp'], d['re']): g0[n] = (ms, mp, re_)
ms0, mp0, re0 = (np.array([v[i] for v in g0.values()]) for i in range(3))
pre = np.polyfit(np.log10(ms0), np.log10(re0), 1); pgas = np.polyfit(np.log10(ms0), np.log10(mp0 / ms0), 1)
rows = []
for lm, z, lr, er in [(9.792, 0.0555, 1.61, 0.13), (10.428, 0.0744, 1.36, 0.09), (10.814, 0.0762, 1.42, 0.13)]:
    ms = 10 ** lm * hf ** 2; obs = np.log10(10 ** (lm + lr) * hf); re_ = 10 ** np.polyval(pre, np.log10(ms)); mp = ms * 10 ** np.polyval(pgas, np.log10(ms))
    A = [np.array([x]) for x in (ms, mp, re_, z)]
    m = float(G43.mass(TH, A[0], A[1], A[2], A[3], 0.)[0]) * 10 ** (T61.U['t'] * float(T61.gl(A[0], A[1], A[2], 0.)[0]))
    g = float(gate(A[0], A[1], A[2])[0]); dv = np.log10(m) - obs; ds = np.log10(float(S.m_exp(A[0], A[3], 0.)[0])) - obs
    rows.append(dict(logMstar=round(float(np.log10(ms)), 3), gate=round(g, 4), STASH=dv, variant=dv - DM2 * g, taper=dv - DROP * g, standard=ds, err=er))
out['Reyes'] = dict(scores=summ(rows, ('STASH', 'variant', 'taper', 'standard')), bins=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows])

# ---- B. Hudson et al. (2015) Table 2, 13 blue bins (T217 conventions: SPARC gas, M200c, asymmetric errors)
J = json.load(open('t217_stash2_hudson/hudson_tables.json'))['table2']['rows'][2:]
HB = []
for r in J:
    mh, e = [float(x) for x in r[5].split('\\pm')]; HB.append((float(r[4]), mh, e, float(r[1])))
(p1, p0), (q1, q0) = H.pop_coeff(H.disks())
out['Hudson'] = {}
for lab, shift in (('published masses', 0.), ('masses +0.14 dex', 0.14)):
    rows = []
    for ms10, mh, e, z in HB:
        obs = np.log10(mh * 1e11 * hf); ms = ms10 * 1e10 * hf ** 2 * 10 ** shift; lm = np.log10(ms)
        A = [np.array([x]) for x in (ms, ms + 1.33 * 10 ** (q0 + q1 * lm), 10 ** (p0 + p1 * lm), z)]
        m = float(G43.mass(TH, A[0], A[1], A[2], A[3], 0.)[0]) * 10 ** (T61.U['t'] * float(T61.gl(A[0], A[1], A[2], 0.)[0]))
        g = float(gate(A[0], A[1], A[2])[0]); dv = np.log10(m) - obs
        ds = np.log10(float(S.m_exp(np.array([ms10 * 1e10 * hf ** 2]), A[3], 0.)[0])) - obs
        rows.append(dict(z=z, gate=g, STASH=dv, variant=dv - DM2 * g, taper=dv - DROP * g, standard=ds, sp=np.log10((mh + e) / mh), sm=np.log10(mh / (mh - e))))
    sc = summ(rows, ('STASH', 'variant', 'taper', 'standard'))
    for k in sc: sc[k]['chi2'] = round(float(sum((r[k] / (r['sp'] if r[k] > 0 else r['sm'])) ** 2 for r in rows)), 2)
    out['Hudson'][lab] = dict(scores=sc, gate_range=[round(min(r['gate'] for r in rows), 4), round(max(r['gate'] for r in rows), 4)])

# ---- C. Shao, Zu et al. (2026) Table 3, 4 dwarf bins (T235 conventions: M200m, concentration from the archive halo)
SH = {'__name__': 's235'}; src = open('t235_shao_shmr/shao235.py').read(); src = src[:src.index("out = {}\nfor key, group")]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, 't235_shao_shmr/shao235.py', 'exec'), SH)
D7, M7, H7, TH7 = SH['D'], SH['M'], SH['H'], SH['TH']; conv = SH['m200c_to_m200m']
out['Shao'] = {}
for lab, shift in (('+0.192 (T240 step for MPA/JHU-scale masses)', 0.192), ('+0.14 (T235 primary)', 0.14), ('no shift', 0.)):
    rows = []
    for b in SH['bins']('dwarf'):
        lm = b['logMstar'] + shift; z = b['z']; l1, l2, g, w = SH['halos'](lm, z)
        ms = 10 ** lm; re_ = 10 ** np.polyval(D7.coeff[0], lm); mhi = 10 ** np.polyval(D7.coeff[1], lm)
        a1 = H7.arr([dict(name='d', kind='disk', r=1., gb=1e-12, go=1e-12, ms=ms, mp=ms + 1.33 * mhi, re=re_, z=z)])
        c = float(np.atleast_1d(M7.halo(TH7, a1)[1])[0]); lt = l1 - DROP * g
        ct = c * float(np.atleast_1d(K.c_dm14(10 ** lt, z))[0]) / float(np.atleast_1d(K.c_dm14(10 ** l1, z))[0])
        lmo = D7.moster(b['logMstar'], z); cm = float(np.atleast_1d(K.c_dm14(10 ** lmo, z))[0])
        rows.append(dict(gate=g, STASH=conv(l1, c, z) - b['logMh_obs'], variant=conv(l2, c * FC2 ** g, z) - b['logMh_obs'], taper=conv(lt, ct, z) - b['logMh_obs'],
                         Moster=conv(lmo, cm, z) - b['logMh_obs']))
    out['Shao'][lab] = dict(scores=summ(rows, ('STASH', 'variant', 'taper', 'Moster')), gates=[round(r['gate'], 4) for r in rows])

# ---- D. KiDS-1000 isolated lenses, Brouwer et al. (2021) Fig. 9, 4 stacks, 29 points (T61 lensing conventions)
L = H.Lens(H.disks(), False); C, _ = K.load_cov(H.PKG / 'data/Lensing/KiDS/Fig-9_Massbins_covmatrix_compact.json')
rc = K.rho_crit(K.Z0)
def crel(m): return K.c_dm14(m, K.Z0) * P44.ratio_all_relaxed(m)
def rvir(m): return (3 * m / (4 * np.pi * 200 * rc)) ** (1 / 3)
def nfw(r, m, c, rv):
    k = c / rv; x = r * k; f = H.ff(c)
    return (1 - H.FB) * m * H.ff(x) / f, (1 - H.FB) * m * k * x / (1 + x) ** 2 / f
def tmass(r, P, only=None):
    X, dX = nfw(r, P['m'], P['c'], P['rv']); Y, dY = nfw(r, P['m2'], P['c2'], P['rv2'])
    if only == 'X': return X, dX
    t = np.minimum(r / P['rv2'], 1.); w = (1 - t) ** 4 * (1 + 4 * t); dw = -20 * t * (1 - t) ** 3 / P['rv2']
    return Y + (X - Y) * w, dY + (dX - dY) * w + (X - Y) * dw
def esd_taper(P, R, nq, only=None):
    xn, wn = np.polynomial.legendre.leggauss(nq); U = 9.
    P3 = {k: v[:, None, None] for k, v in P.items()}; P4 = {k: v[:, None, None, None] for k, v in P.items()}; R4 = R[..., None]
    us = np.minimum(np.arccosh(np.maximum(P4['rv2'] / R4, 1.)), U); sig = 0.; ext = 0.
    for lo, hi in ((0. * us, us), (us, U + 0. * us)):
        u = lo + (hi - lo) * (xn + 1) / 2; wu = (hi - lo) / 2 * wn
        _, dm = tmass(R4 * np.cosh(u), P4, only)
        sig = sig + np.sum(dm / np.cosh(u) * wu, axis=-1); ext = ext + np.sum(dm * (1 - np.tanh(u)) * R4 * np.sinh(u) * wu, axis=-1)
    m_in, _ = tmass(R, P3, only)
    return ((m_in + ext) / (np.pi * R ** 2) - sig / (2 * np.pi * R)) / 1e12
def arch(m, c, st):
    T.F, T.dF = Z.Fc, Z.dFc
    try: return T.esd_dm(m, c, rvir(m), st.mp, st.R, 0.)
    finally: T.F, T.dF = Z.F_ORIG, Z.DF_ORIG
pred = {k: [] for k in ('STASH', 'variant', 'uniform', 'taper', 'taper_nq200')}; checks = {}
for j, st in enumerate(L.stacks):
    wg = T61.gl(st.ms, st.mp, st.re, 0.); m = G43.mass(TH, st.ms, st.mp, st.re, st.z, 0.) * 10 ** (T61.U['t'] * wg); g = gate(st.ms, st.mp, st.re)
    m2, mu = m * 10 ** (-DM2 * g), m * 10 ** (-DROP * g)
    P = dict(m=m, c=crel(m), rv=rvir(m), m2=mu, c2=crel(mu), rv2=rvir(mu))
    fold = lambda e: st.w @ (np.sum(st.aw * e, axis=2) + st.bary)
    e_st = fold(arch(m, crel(m), st)); pred['STASH'].append(e_st)
    pred['variant'].append(fold(arch(m2, crel(m2) * FC2 ** g, st))); pred['uniform'].append(fold(arch(mu, crel(mu), st)))
    pred['taper'].append(fold(esd_taper(P, st.R, 48))); pred['taper_nq200'].append(fold(esd_taper(P, st.R, 200)))
    own_x = fold(esd_taper(P, st.R, 200, only='X'))
    checks['stack_%d' % (j + 1)] = dict(harness_STASH_vs_archive_projection=float(np.max(np.abs(H.esd('MOGF0IESBC', TH, st) / e_st - 1))),
                                       own_projection_X_only_vs_archive=float(np.max(np.abs(own_x / e_st - 1))),
                                       taper_48_vs_200_nodes=float(np.max(np.abs(pred['taper'][-1] / pred['taper_nq200'][-1] - 1))),
                                       gate_late_rows=round(float(np.mean(g[st.mp > 1.02 * st.ms])), 4) if np.any(st.mp > 1.02 * st.ms) else None,
                                       gas_holding_weight=round(float(np.sum(st.w * (st.mp > 1.02 * st.ms))), 3))
idx = np.concatenate([k + i * 15 for i, k in enumerate(L.masks)]); Cf = C[np.ix_(idx, idx)]; y = np.concatenate(L.y)
kids = {}
for k in ('STASH', 'variant', 'uniform', 'taper'):
    blocks = [float(np.sum(np.linalg.solve(L.L[j], L.y[j] - pred[k][j][L.masks[j]]) ** 2)) for j in range(4)]
    r = y - np.concatenate([pred[k][j][L.masks[j]] for j in range(4)])
    kids[k] = dict(chi2_full_covariance=round(float(r @ np.linalg.solve(Cf, r)), 2), chi2_block_by_stack=round(sum(blocks), 2), per_stack_block=[round(b, 2) for b in blocks],
                   model_over_data_by_stack=[round(float(np.mean(pred[k][j][L.masks[j]] / L.y[j])), 3) for j in range(4)])
out['KiDS'] = dict(n_points=int(len(y)), scores=kids, checks=checks)
print(json.dumps(out, indent=1)); json.dump(out, open('t265_taper_rest/res265.json', 'w'), indent=1)
