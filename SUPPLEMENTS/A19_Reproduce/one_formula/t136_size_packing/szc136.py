"""SA73 T136: PROTOCOL_T136.txt. Size sets the halo's packing (concentration), not its mass, where the stellar term acts.
Usage (from dmfit/): PYTHONPATH=. python3 t136_size_packing/szc136.py <out.json> [npart]"""
import sys, json, csv, time
import numpy as np
from scipy.optimize import least_squares
import harness_T61 as T61
import kids_split as KS
H = T61.H; S = T61.S; K = H.K; B = T61.B; G43 = T61.G43; Z = T61.Z; P44 = T61.P44; T = T61.T; P45 = T61.P
assert KS.H is H
BASE, MODEL = 'MOGF0IESBC', 'SZC'
H.MODELS[MODEL] = H.MODELS['MOGF0']
V = {'ks': 0., 'p': (0., 0.)}                       # size-concentration strength; size-mass line (slope, intercept)

def qsw(th, ms, mp, re, thr):
    thr = np.broadcast_to(np.asarray(thr, float), np.shape(ms))
    return np.where(thr > 0, 1., Z.switch('MOG', th, ms, mp, re))
def delta(ms, re):
    p1, p0 = V['p']; return np.log10(re) - (p0 + p1 * np.log10(ms))
def cfac(th, ms, mp, re, thr): return 10 ** (-V['ks'] * (1 - qsw(th, ms, mp, re, thr)) * delta(ms, re))

_g, _e = H.gpred, H.esd
def gpred(model, th, a):
    if model != MODEL: return _g(model, th, a)
    thr = S.thresholds(a); w = T61.gl(a['ms'], a['mp'], a['re'], thr)
    m = G43.mass(th, a['ms'], a['mp'], a['re'], a['z'], thr) * 10 ** (T61.U['t'] * w)
    c = K.c_dm14(m, a['z']) * a.get('fac', 1.) * cfac(th, a['ms'], a['mp'], a['re'], thr)
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); mt = m * H.ff(a['r'] * c / rv) / H.ff(c)
    with np.errstate(all='ignore'): core = np.where(w > 0, np.tanh(a['r'] / (T61.ETA * a['re'])) ** np.tanh(T61.U['k'] * w), 1.)
    return a['gb'] + H.G * (1 - H.FB) * mt * core / a['r'] ** 2 * H.ACC
def esd(model, th, st):
    if model != MODEL: return _e(model, th, st)
    w = T61.gl(st.ms, st.mp, st.re, 0.); m = G43.mass(th, st.ms, st.mp, st.re, st.z, 0.) * 10 ** (T61.U['t'] * w)
    c = K.c_dm14(m, K.Z0) * P44.ratio_all_relaxed(m) * cfac(th, st.ms, st.mp, st.re, 0.)
    rv = (3 * m / (4 * np.pi * 200 * K.rho_crit(K.Z0))) ** (1 / 3)
    T.F, T.dF = Z.Fc, Z.dFc
    try: e = T.esd_dm(m, c, rv, st.mp, st.R, 0.)
    finally: T.F, T.dF = Z.F_ORIG, Z.DF_ORIG
    return st.w @ (np.sum(st.aw * e, axis=2) + st.bary)
H.gpred, H.esd = gpred, esd

# ---- fits for the variant (the rule's way: plain halo on benchmark points; then the core; then M_t) ----
def g_plain(p, a, cfree):
    A, Bb = p[0], p[1]; C = p[2] if cfree else 0.; ks = p[-1]
    m = a['mp'] / H.FB + 10 ** A * (a['ms'] / 1e10) ** Bb * (a['re'] / 3) ** C
    c = 10 ** (.905 - .101 * np.log10(m * H.h / 1e12)) * 10 ** (-ks * delta(a['ms'], a['re']))
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); x = a['r'] * c / rv
    return a['gb'] + H.G * (1 - H.FB) * m * H.ff(x) / H.ff(c) / a['r'] ** 2 * H.ACC
def fit_rule(dtr, cfree):
    lo = [9, -.5] + ([-2.5] if cfree else []) + [-2.]; hi = [14.5, 2] + ([1.5] if cfree else []) + [3.]
    base = [11.7481, .8178] + ([-.7119] if cfree else []); att = []
    for k0 in (0., .3, -.3):
        o = least_squares(lambda p: dtr['hw'] * np.log10(dtr['go'] / g_plain(p, dtr, cfree)) / .15, base + [k0], bounds=(lo, hi),
                          max_nfev=400, ftol=1e-9, xtol=1e-9, gtol=1e-9)
        att.append(dict(th=o.x.tolist(), loss=float(o.fun @ o.fun), success=bool(o.success)))
    best = min([x for x in att if x['success']] or att, key=lambda x: x['loss']); p = best['th']
    abc = [p[0], p[1], p[2] if cfree else 0.]; bh = [i for i, (v, l, u) in enumerate(zip(p, lo, hi)) if min(abs(v - l), abs(v - u)) < 1e-5]
    return abc, p[-1], best['loss'], bh
def fit_core(names):
    a = T61.pick(T61.ALL, np.isin(T61.ALL['name'], list(names))); nw = T61.weights(a); th0 = np.array([11.3]); att = []
    def fun(p):
        T61.U['t'], T61.U['k'] = float(p[0]), float(p[1]); return nw * np.log10(a['go'] / gpred(MODEL, th0, a))
    for s0 in ((.1, .6), (.2, 1.5), (0., .2)):
        o = least_squares(fun, list(s0), bounds=([-2., 0.], [2., 30.]), max_nfev=600, ftol=1e-9, xtol=1e-9, gtol=1e-9)
        att.append(dict(th=o.x.tolist(), loss=float(o.fun @ o.fun), success=bool(o.success)))
    best = min([x for x in att if x['success']] or att, key=lambda x: x['loss']); return best['th']
def fit_variant(dtr, gs_tr, cfree):
    V['p'] = tuple(H.pop_coeff(gs_tr)[0]); abc, ks, loss, bh = fit_rule(dtr, cfree)
    V['ks'] = ks; B.FROZEN['abc'] = np.array(abc); t, kap = fit_core(np.unique(dtr['name']).tolist()); T61.U['t'], T61.U['k'] = t, kap
    lmt, c2, edge = P45.calibrate()
    return dict(abc=abc, ks=ks, t=t, kappa=kap, lmt=lmt, rule_loss=loss, bound_hits=bh, mt_edge=bool(edge), p=list(V['p']))
def set_state(f, model):
    B.FROZEN['abc'] = np.array(f['abc']); T61.U['t'], T61.U['k'] = f['t'], f['kappa']
    if model == MODEL: V['ks'], V['p'] = f['ks'], tuple(f['p'])

# ---- scoring as the paper's harness (fits use no lensing, so one pass per disk partition) ----
def score(model, f, dte, ete, lens):
    set_state(f, model); th = np.array([f['lmt']]); l = {'disk': H.losses(model, th, dte)}
    for p, a in ete.items(): l[p] = H.losses(model, th, a)
    for kind in ['CLASH_centre', 'CLASH_outer', 'ETG_inner', 'ETG_outer']:
        a = ete['CLASH' if kind.startswith('CLASH') else 'ETG']; l[kind] = H.losses(model, th, H.sub(a, a['kind'] == kind))
    lc = []
    for j in range(4):
        z = lens.white(model, th, [j]); lc.append(float(z @ z))
    return l, lc
def summarize(recs, nper):
    pooled, lc = {}, []
    for l, c in recs:
        lc.append(c)
        for p, dd in l.items():
            for host, mse in dd.items(): pooled.setdefault(p, {}).setdefault(host, []).append(mse)
    sc = {}
    for p, dd in pooled.items():
        assert all(len(v) == nper for v in dd.values()), p
        sc[p] = round(float(np.sqrt(np.mean([np.mean(v) for v in dd.values()]))), 4)
    sc['lensing'] = round(float(np.sum(np.mean(np.array(lc), axis=0))), 2); return sc

# ---- implied whole-halo size slope (T132's statistic) ----
BLUE = [(9.308, .13, .30), (9.730, .32, .35), (10.230, .53, .40), (10.634, .22, .42)]
R0 = np.logspace(np.log10(40), np.log10(200), 10); RHOC0 = 3 * H.hz(0.) ** 2 / (8 * np.pi * H.G)
def dsig(R, m, c):
    rv = (H.G * m / (100 * H.hz(0.) ** 2)) ** (1 / 3); rs = rv / c; dc = (200 / 3) * c ** 3 / H.ff(c); x = R[None, :] / rs[:, None]
    x = np.where(np.abs(x - 1) < 1e-6, 1 + 1e-6, x); lo = x < 1
    t = np.sqrt(np.abs(1 - x) / (1 + x)); s = np.sqrt(np.abs(x * x - 1))
    h = np.where(lo, 2 / s * np.arctanh(np.where(lo, t, 0.)), 2 / s * np.arctan(np.where(lo, 0., t)))
    k = (rs * dc * RHOC0)[:, None]; return 4 * k / (x * x) * (h + np.log(x / 2)) - 2 * k / (x * x - 1) * (1 - h)
LG = np.arange(9.5, 15.0001, 0.002); STD = dsig(R0, 10 ** LG, 10 ** (.905 - .101 * np.log10(10 ** LG * H.h / 1e12)))
def lensmass(m, c):
    st = dsig(R0, m, c).mean(0); chi = ((STD - st[None, :]) ** 2 * R0[None, :] ** 2).sum(1); i = int(np.argmin(chi))
    off = 0.5 * (chi[i - 1] - chi[i + 1]) / (chi[i - 1] - 2 * chi[i] + chi[i + 1]) if 0 < i < len(LG) - 1 else 0.
    return LG[i] + off * 0.002
def implied_eta(model, f, n=20000, seed=20261203):
    set_state(f, model); (p1, p0), (q1, q0) = H.pop_coeff(H.disks()); gs = H.disks()
    sc = float(np.std(np.log10([g['Re'] for g in gs]) - (p0 + p1 * np.log10([g['Ms'] for g in gs]))))
    if model == MODEL: V['p'] = (p1, p0)
    rng = np.random.default_rng(seed); out = []
    for cen, _, _ in BLUE:
        lm = rng.uniform(cen - .2, cen + .2, n); d = sc * rng.standard_normal(n); ms = 10 ** lm; re = 10 ** (p0 + p1 * lm + d)
        mp = ms + 1.33 * 10 ** (q0 + q1 * lm); th = np.array([f['lmt']]); w = T61.gl(ms, mp, re, 0.)
        m = G43.mass(th, ms, mp, re, np.zeros(n), 0.) * 10 ** (T61.U['t'] * w)
        c = K.c_dm14(m, 0.) * (cfac(th, ms, mp, re, 0.) if model == MODEL else 1.)
        q1t, q2t = np.quantile(d, [1 / 3, 2 / 3]); cls = [d <= q1t, (d > q1t) & (d <= q2t), d > q2t]
        med = np.median(lm); lo_, hi_ = lm <= med, lm > med
        slope = (lensmass(m[hi_], c[hi_]) - lensmass(m[lo_], c[lo_])) / (lm[hi_].mean() - lm[lo_].mean())
        mall = lensmass(m, c); xs = [float(np.median(d[s])) for s in cls]
        ys = [lensmass(m[s], c[s]) - (mall + slope * (lm[s].mean() - lm.mean())) for s in cls]
        out.append(round(float(np.polyfit(xs, ys, 1)[0]), 3))
    chi2 = round(float(sum(((m_ - p) / s) ** 2 for (_, m_, s), p in zip(BLUE, out))), 2)
    return dict(eta=out, chi2_vs_charlton_blue=chi2, size_scatter=round(sc, 3))

if __name__ == '__main__':
    t0 = time.monotonic(); npart = int(sys.argv[2]) if len(sys.argv) > 2 else 15
    res = {'protocol_sha256': open(__file__.rsplit('/', 1)[0] + '/PROTOCOL_T136.sha256').read().split()[0]}
    gs = H.disks(); folds = list(csv.DictReader(open(H.PKG / 'data/SPARC/A19_Disk_Folds.csv')))
    maps = json.load(open(H.AST / 'T56_fold_maps.json'))['external_fold_maps']; cl = H.cluster_rows()
    ext = {'dwarfs': H.arr(H.dwarf_rows()), 'ETG': H.arr(H.etg_rows()), 'MaNGA': H.arr([r for r in cl if r['kind'] == 'MaNGA_BCG']),
           'CLASH': H.arr([r for r in cl if r['kind'] != 'MaNGA_BCG'])}
    R = {'base': [], 'V1': [], 'V2': []}; fits = {'V1': [], 'V2': [], 'base': []}; done = 0
    for asg in sorted(maps):
        for fold in range(5):
            if done >= npart: break
            held = {r['galaxy'] for r in folds if r[asg] == str(fold)}
            tr = [g for g in gs if g['name'] not in held]; te = [g for g in gs if g['name'] in held]
            dtr, dte = H.arr(H.disk_rows(tr)), H.arr(H.disk_rows(te)); etr, ete = {}, {}
            for p, a in ext.items():
                k = np.array([maps[asg][p][n] == fold for n in a['name']]); etr[p] = H.sub(a, ~k); ete[p] = H.sub(a, k)
            lens = H.Lens(tr, False)
            fb = T61.fit(BASE, None, dtr, etr, lens, [0, 1, 2]); fb = dict(abc=fb['abc'], t=fb['t'], kappa=fb['kappa'], lmt=fb['th'][0])
            R['base'].append(score(BASE, fb, dte, ete, lens)); fits['base'].append(fb)
            for v, cfree in (('V1', False), ('V2', True)):
                f = fit_variant(dtr, tr, cfree); R[v].append(score(MODEL, f, dte, ete, lens)); fits[v].append(f)
            done += 1; print(asg, fold, 'base', np.round(fb['abc'], 3), 'V1', np.round(fits['V1'][-1]['abc'][:2], 3), round(fits['V1'][-1]['ks'], 3),
                             'V2', np.round(fits['V2'][-1]['abc'], 3), round(fits['V2'][-1]['ks'], 3), round(time.monotonic() - t0, 1), flush=True)
    nper = 3 if npart == 15 else None
    if nper:
        res['held_out'] = {k: summarize(v, nper) for k, v in R.items()}
        b, v1 = res['held_out']['base'], res['held_out']['V1']
        res['marks'] = {'1_disks_within_1pct': bool(v1['disk'] <= 1.01 * b['disk']), '2_dwarfs_within_0.010': bool(v1['dwarfs'] <= b['dwarfs'] + .010),
                        '3_others_within_0.005': {p: bool(v1[p] <= b[p] + .005) for p in ('ETG', 'MaNGA', 'CLASH_centre', 'CLASH_outer')},
                        '4_lensing_within_1.0': bool(v1['lensing'] <= b['lensing'] + 1.0)}
        res['baseline_vs_table8'] = {'table8': dict(disk=.153, dwarfs=.370, ETG=.185, MaNGA=.116, CLASH_centre=.102, CLASH_outer=.100, lensing=64.5),
                                     'reproduced_within_0.002_and_0.5': bool(all(abs(b[k] - x) <= (.5 if k == 'lensing' else .002) for k, x in
                                       dict(disk=.153, dwarfs=.370, ETG=.185, MaNGA=.116, CLASH_centre=.102, CLASH_outer=.100, lensing=64.5).items()))}
    res['partition_fits'] = fits; print(json.dumps(res.get('held_out'), indent=1), res.get('marks'), res.get('baseline_vs_table8'), flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1, default=float)
    if not nper: sys.exit()
    # all-disk fits, implied whole-halo slope, early-late split
    dall = H.arr(H.disk_rows(gs)); lensall = H.Lens(gs, False)
    fall = {'base': dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339)}
    for v, cfree in (('V1', False), ('V2', True)): fall[v] = fit_variant(dall, gs, cfree)
    res['all_disk_fits'] = fall; SS = KS.setup(gs)
    for v in ('base', 'V1', 'V2'):
        model = BASE if v == 'base' else MODEL; res.setdefault('implied_whole_halo_slope', {})[v] = implied_eta(model, fall[v])
        set_state(fall[v], model); res.setdefault('kids_early_late_split', {})[v] = KS.check(model, np.array([fall[v]['lmt']]), SS)
        print(v, 'implied slope', res['implied_whole_halo_slope'][v], 'split', res['kids_early_late_split'][v]['S_model'], flush=True)
    if nper: res['marks']['5_implied_slope_chi2_le_7.78'] = bool(res['implied_whole_halo_slope']['V1']['chi2_vs_charlton_blue'] <= 7.78)
    print('MARKS', res.get('marks'), 'time', round(time.monotonic() - t0, 1), flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1, default=float); print('DONE')
