"""SA73 T148: PROTOCOL_T148.txt. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t148_gasrich/rich148.py <out.json>"""
import sys, csv, json, numpy as np
import szc136 as Q
H, B, K, G43, T61 = Q.H, Q.B, Q.K, Q.G43, Q.T61
P = {'FC': 1.15, 'DM': -0.1495}; ON = {'on': False}
def gate(th, ms, mp, re, thr): return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr))
Q.cfac = lambda th, ms, mp, re, thr: P['FC'] ** gate(th, ms, mp, re, thr)
_mass = G43.mass
def mass(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr)
    return m * 10 ** (P['DM'] * gate(th, ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass
_g, _e = Q.H.gpred, Q.H.esd
def gp(model, th, a):
    ON['on'] = model == Q.MODEL
    try: return _g(model, th, a)
    finally: ON['on'] = False
def es(model, th, st):
    ON['on'] = model == Q.MODEL
    try: return _e(model, th, st)
    finally: ON['on'] = False
H.gpred, H.esd = gp, es
sys.path.insert(0, str(H.PKG / 'code')); import A19_Lensing_v8 as L8
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
(p1, p0), (q1, q0) = H.pop_coeff(H.disks())
def pred(model, f, lm, z, mp_of):
    Q.set_state(f, model); th = np.array([f['lmt']]); ms = np.array([10 ** lm]); re = 10 ** (p0 + p1 * lm); mp = mp_of(ms, lm)
    ON['on'] = model == Q.MODEL; w = T61.gl(ms, mp, re, 0.); m = float((G43.mass(th, ms, mp, re, np.array([z]), 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
    c = float(K.c_dm14(m, z) * (Q.cfac(th, ms, mp, re, 0.)[0] if model == Q.MODEL else 1.)); return m, c
def blue(model, f):
    c2 = 0.; dev = []
    for r in MB:
        m, c = pred(model, f, float(r['logMs_eff_VAGC']), float(r['z_eff']), lambda ms, lm: ms + 1.33 * 10 ** (q0 + q1 * lm))
        d = L8.to_m200m(m, c, float(r['z_eff'])) - float(r['logM200m_hinv']); dev.append(round(d, 3)); c2 += (d / float(r['err_plus'] if d > 0 else r['err_minus'])) ** 2
    return round(c2, 2), dev
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
def reyes(model, f):
    hf = .7 / .671; c2 = 0.; dev = []
    for lm, z, lr, er in [(9.792, 0.0555, 1.61, 0.13), (10.428, 0.0744, 1.36, 0.09), (10.814, 0.0762, 1.42, 0.13)]:
        L = np.log10(10 ** lm * hf ** 2); m, _ = pred(model, f, L, z, lambda ms, l: ms * (1 + 1.33 * 10 ** np.interp(l, XL, XG)))
        d = np.log10(m) - np.log10(10 ** (lm + lr) * hf); dev.append(round(float(d), 3)); c2 += (d / er) ** 2
    return round(float(c2), 2), dev


from scipy.stats import chi2 as C2
C = {'__name__': 'c46'}; exec(compile("\nimport json, numpy as np\nfrom scipy.linalg import solve_triangular\nH = __import__('harness_T15_hashed')\ngs = H.disks()\ndef pops(etg_rows, cluster_rows):\n    cl = cluster_rows()\n    return {'disk': H.arr(H.disk_rows(gs)), 'dwarfs': H.arr(H.dwarf_rows()), 'ETG': H.arr(etg_rows()),\n            'MaNGA': H.arr([r for r in cl if r['kind'] == 'MaNGA_BCG']), 'CLASH_centre': H.arr([r for r in cl if r['kind'] == 'CLASH_centre']),\n            'CLASH_outer': H.arr([r for r in cl if r['kind'] == 'CLASH_outer'])}\nRAW = pops(H.etg_rows, H.cluster_rows)                 # before any IMF patch\nimport harness_T45 as M                                # patches the spheroid rows with the IMF trend\nS = M.S; K = H.K; T = M.P.T; Z = M.P.Z\nIMF = pops(H.etg_rows, H.cluster_rows)\nA0 = 1.2e-10\ndef nu(y): return 1 / (1 - np.exp(-np.sqrt(y)))\ndef g_mond(a): return a['gb'] * nu(a['gb'] / A0)\ndef g_lcdm(a):\n    m = S.m_exp(a['ms'], a['z'], S.thresholds(a)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8)\n    c = K.c_dm14(m, a['z']) * a.get('fac', 1.); rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3)\n    return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC\ndef score(gfun, P):\n    out = {}\n    for p, a in P.items():\n        er = np.log10(a['go'] / gfun(a)); hosts = np.unique(a['name'])\n        out[p] = round(float(np.sqrt(np.mean([np.mean(er[a['name'] == n] ** 2) for n in hosts]))), 4)\n        out[p + '_mean'] = round(float(np.mean([np.mean(er[a['name'] == n]) for n in hosts])), 4)\n    return out\nCH, SH, TH, WT = T.CH, T.SH, T.TH, T.WT\ndef esd_mond(st):\n    mp = st.mp[:, None, None, None]; R4 = st.R[..., None]\n    def parts(r):\n        y = K.GMSUN * mp / (r * K.MPC) ** 2 / A0; sy = np.sqrt(y); e = np.exp(-sy)\n        mph = mp * (nu(y) - 1); dnu = -e / (2 * sy * (1 - e) ** 2)\n        return mph, mp * dnu * (-2 * y / r)\n    md, _ = parts(R4); _, dmd = parts(R4 * CH)\n    sigma = (dmd / CH) @ WT / (2 * np.pi * st.R); mcyl = md[..., 0] + (dmd * (1 - TH) * R4 * SH) @ WT\n    e = (mcyl / (np.pi * st.R ** 2) - sigma) / 1e12\n    return st.w @ (np.sum(st.aw * e, axis=2) + st.bary)\ndef esd_lcdm(st):\n    m = S.m_exp(st.ms, st.z, 0.); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8)\n    c = K.c_dm14(m, K.Z0) * M.P.ratio_all_relaxed(m); rv = (3 * m / (4 * np.pi * 200 * K.rho_crit(K.Z0))) ** (1 / 3)\n    T.F, T.dF = Z.Fc, Z.dFc\n    try: e = T.esd_dm(m, c, rv, st.mp, st.R, 0.)\n    finally: T.F, T.dF = Z.F_ORIG, Z.DF_ORIG\n    return st.w @ (np.sum(st.aw * e, axis=2) + st.bary)\ndef lens_chi2(efun, drop):\n    L = H.Lens(gs, drop); out = []\n    for j, st in enumerate(L.stacks):\n        e = efun(st)[L.masks[j]]; z = solve_triangular(L.L[j], L.y[j] - e, lower=True); out.append(round(float(z @ z), 2))\n    return out", 'compare46_defs', 'exec'), C)
K = Q.K
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
L = H.Lens(H.disks(), False); Z = K.Z0; RHOC = K.rho_crit(Z)
Rg = np.logspace(np.log10(0.003), np.log10(3.0), 170); TH = np.linspace(0, 2 * np.pi, 96, endpoint=False)
def r200_of(M): return (3 * M / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
def sig_nfw(R, M):
    c = float(K.c_dm14(M, Z)); r200 = r200_of(M); rs = r200 / c
    rhos = (200 / 3) * c ** 3 / (np.log1p(c) - c / (1 + c)) * RHOC; x = np.maximum(R / rs, 1e-6)
    f = np.where(x < 1, (1 - 2 / np.sqrt(np.abs(1 - x ** 2)) * np.arctanh(np.sqrt(np.abs((1 - x) / (1 + x))))) / (x ** 2 - 1),
        np.where(x > 1, (1 - 2 / np.sqrt(np.abs(x ** 2 - 1)) * np.arctan(np.sqrt(np.abs((x - 1) / (1 + x))))) / (x ** 2 - 1), 1 / 3))
    return 2 * rhos * rs * f / 1e12
def mond_sigma_table(Mb):
    # phantom 3D density of a point baryon mass Mb, projected; Msun/pc^2 versus Mpc
    r = np.logspace(-4, 1.5, 3000); y = K.GMSUN * Mb / (r * K.MPC) ** 2 / C['A0']; mph = Mb * (C['nu'](y) - 1)
    rho = np.gradient(mph, r) / (4 * np.pi * r ** 2)                  # Msun / Mpc^3
    Rt = np.logspace(-4, 1.2, 400); z = np.logspace(-5, 1.5, 2500)
    S = np.array([2 * np.trapezoid(np.interp(np.sqrt(R ** 2 + z ** 2), r, rho, right=0.), z) for R in Rt]) / 1e12
    return Rt, S
def dsig_off(sigfun, roff_max, point=0.):
    offs = (np.arange(20) + .5) / 20 * roff_max; S = np.zeros_like(Rg); P = np.zeros_like(Rg)
    for ro in offs:
        d = np.sqrt(Rg[:, None] ** 2 + ro ** 2 + 2 * Rg[:, None] * ro * np.cos(TH)[None, :]); S += sigfun(d).mean(1)
        P += np.where(Rg > ro, point / (np.pi * Rg ** 2) / 1e12, 0.)
    S /= len(offs); P /= len(offs)
    cum = np.concatenate([[S[0] * Rg[0] ** 2 / 2], S[0] * Rg[0] ** 2 / 2 + np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))])
    return 2 * cum / Rg ** 2 - S + P
def stack_host(st, ds):
    e = np.interp(np.log(st.R), np.log(Rg), ds); return st.w @ np.sum(st.aw * e, axis=2)
LM = [12.5, 12.75, 13.0, 13.25, 13.5, 13.75, 14.0]; XO = [0.25, 0.5, 1.0]; FG = [0.025 * i for i in range(9)]
hostN, hostM = {}, {}
for lm in LM:
    M = 10 ** lm; Rt, St = mond_sigma_table(0.1 * M)
    for xo in XO:
        hostN[(lm, xo)] = dsig_off(lambda d: sig_nfw(d, M), xo * r200_of(M))
        hostM[(lm, xo)] = dsig_off(lambda d: np.interp(d, Rt, St), xo * r200_of(M), point=0.1 * M)
print('host profiles done', flush=True)
def efun(name):
    if name == 'STASH': Q.set_state(f0, Q.BASE); return lambda st: H.esd(Q.BASE, th, st)
    if name == 'STASH-2': Q.set_state(f0, Q.MODEL); return lambda st: H.esd(Q.MODEL, th, st)
    if name == 'MOND': return C['esd_mond']
    return C['esd_lcdm']
res = {}; GR = {}
for name in ('STASH', 'STASH-2', 'MOND', 'standard'):
    ef = efun(name); base = [ef(st)[L.masks[j]] for j, st in enumerate(L.stacks)]; hosts = hostM if name == 'MOND' else hostN
    hs = {k: [stack_host(st, v)[L.masks[j]] for j, st in enumerate(L.stacks)] for k, v in hosts.items()}
    grid = []
    for k in hosts:
        for f in FG:
            tot = 0.; ps = []
            for j in range(len(L.stacks)):
                z = np.linalg.solve(L.L[j], L.y[j] - (base[j] + f * hs[k][j])); ps.append(round(float(z @ z), 2)); tot += float(z @ z)
            grid.append((tot, f, k, ps))
    c2 = np.array([g[0] for g in grid]); b = int(np.argmin(c2)); c0 = [g[0] for g in grid if g[1] == 0.][0]
    lmarg = -2 * (np.log(np.mean(np.exp(-(c2 - c2.min()) / 2))) - c2.min() / 2)
    res[name] = dict(chi2_f0=round(c0, 2), p_f0=round(float(C2.sf(c0, 29)), 4), chi2_best=round(float(c2[b]), 2), best=dict(f=grid[b][1], logM=grid[b][2][0], x_off=grid[b][2][1]),
                     p_best_dof26=round(float(C2.sf(c2[b], 26)), 4), minus2lnL_marginal=round(float(lmarg), 2))
    print(name, res[name], flush=True)
    GR[name] = grid
for name in res: res[name]['marginal_minus_STASH'] = round(res[name]['minus2lnL_marginal'] - res['STASH']['minus2lnL_marginal'], 2)
print({n: res[n]['marginal_minus_STASH'] for n in res}); 
def marg(g):
    c = np.array([x[0] for x in g]); return float(-2 * (np.log(np.mean(np.exp(-(c - c.min()) / 2))) - c.min() / 2))
subs = {'all': lambda f, lm, xo: True, 'x_off 0.25': lambda f, lm, xo: xo == .25, 'x_off 0.5': lambda f, lm, xo: xo == .5,
        'x_off 1.0': lambda f, lm, xo: xo == 1., 'logM 12.5-13.25': lambda f, lm, xo: lm <= 13.25, 'logM 13.25-14': lambda f, lm, xo: lm >= 13.25,
        'f 0-0.1': lambda f, lm, xo: f <= .1001}
out = {}
for name, g in GR.items():
    out[name] = {k: round(marg([x for x in g if fn(x[1], x[2][0], x[2][1])]), 2) for k, fn in subs.items()}
    c0 = [x for x in g if x[1] == 0.][0]; b = min(g, key=lambda x: x[0])
    out[name]['per_stack_f0'] = c0[3]; out[name]['per_stack_best'] = b[3]
for k in subs: print(k, {n: round(out[n][k] - out['STASH'][k], 2) for n in out})
for n in out: print(n, 'per stack f0', out[n]['per_stack_f0'], 'best', out[n]['per_stack_best'])
json.dump(out, open('t164_marginal/sens164.json', 'w'), indent=1)
