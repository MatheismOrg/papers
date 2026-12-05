"""SA73 T217 (PROTOCOL_T217.txt): frozen STASH-2 on Hudson et al. (2015) Table 2, blue galaxies, as T163 (blue163.py: STASH-2 hooks as
t149_pick/pick149.py, P = FC 1.15, DM -0.1495). Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t217_stash2_hudson/blue217.py"""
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
S = Q.S
hf = 0.7 / 0.671; th = np.array([11.339]); T61.U['t'], T61.U['k'] = .1501, .6229; B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119])
J = json.load(open('t217_stash2_hudson/hudson_tables.json'))['table2']['rows'][2:]
D = []                                  # label, <M*> [1e10, h70], Mh [1e11, h70], err+, err-, <z>
for k, r in enumerate(J):
    mh, e = [float(x) for x in r[5].split('\\pm')]; D.append(('z%.2f_M%.2f' % (float(r[1]), float(r[4])), float(r[4]), mh, e, e, float(r[1])))
(p1, p0), (q1, q0) = H.pop_coeff(H.disks())
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
def pred(kind, ms, z, gas):
    lm = np.log10(ms); re = np.array([10 ** (p0 + p1 * lm)])
    mp = np.array([ms + 1.33 * 10 ** (q0 + q1 * lm)]) if gas == 'sparc' else np.array([ms * (1 + 1.33 * 10 ** np.interp(lm, XL, XG))])
    a = np.array([ms]); zz = np.array([z])
    if kind == 'standard': return float(S.m_exp(a, zz, 0.)[0])
    ON['on'] = kind == 'STASH-2'; w = T61.gl(a, mp, re, 0.); m = float((G43.mass(th, a, mp, re, zz, 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
    return m
out = {'n_bins': len(D)}
for lab, gas, shift in (('primary (SPARC gas, masses as published)', 'sparc', 0.), ('look: xGASS gas', 'xgass', 0.), ('check: SPARC gas, masses +0.14 dex to SPARC scale', 'sparc', 0.14)):
    for kind in ('STASH', 'STASH-2', 'standard'):
        c2 = 0.; rows = []
        for n, ms, mh, ep, em, z in D:
            obs = np.log10(mh * 1e11 * hf); sh = shift if kind != 'standard' else 0.
            p = np.log10(pred(kind, ms * 1e10 * hf ** 2 * 10 ** sh, z, gas)); d = p - obs
            sp = np.log10((mh + ep) / mh); sm = np.log10(mh / (mh - em)); c2 += (d / (sp if d > 0 else sm)) ** 2
            rows.append(dict(bin=n, z=z, obs=round(float(obs), 3), pred=round(float(p), 3), dev=round(float(d), 3)))
        sl = {}
        for zl, zh in ((0.2, 0.4), (0.4, 0.6), (0.6, 0.8)):
            rr = [r for r in rows if zl <= r['z'] < zh]; sl['%.1f-%.1f' % (zl, zh)] = dict(n=len(rr), mean_dev=round(float(np.mean([r['dev'] for r in rr])), 3))
        out.setdefault(lab, {})[kind] = dict(chi2=round(float(c2), 2), mean_dev=round(float(np.mean([r['dev'] for r in rows])), 3), by_slice=sl, bins=rows)
        print(lab, '|', kind, out[lab][kind]['chi2'], out[lab][kind]['mean_dev'], sl, flush=True)
out['chi2_95'] = round(float(C2.ppf(.95, len(D))), 2)
for lab in [k for k in out if isinstance(out[k], dict) and 'STASH' in out[k]]:
    s2, s1 = out[lab]['STASH-2'], out[lab]['STASH']
    out[lab]['marks'] = {'1_chi2_below_STASH': bool(s2['chi2'] < s1['chi2']), '2_chi2_le_95pct': bool(s2['chi2'] <= out['chi2_95']), '3_mean_closer_to_zero': bool(abs(s2['mean_dev']) < abs(s1['mean_dev']))}
    print(lab, out[lab]['marks'], 'chi2 95%', out['chi2_95'])
json.dump(out, open('t217_stash2_hudson/res217.json', 'w'), indent=1)
