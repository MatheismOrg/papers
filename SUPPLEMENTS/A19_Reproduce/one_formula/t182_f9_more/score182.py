"""SA73 T182 (PROTOCOL_T182.txt): forecast 9 on two more samples, ultra-diffuse galaxies (Gannon et al. 2024) and Fornax
early-type dwarfs (SAMI-Fornax II, Eftekhari et al. 2022), and pooled with T181's SMAKCED dwarfs: the frozen formula
against the same halos with self-interaction of 1 cm^2/g. Usage (from dmfit/): PYTHONPATH=. python3 t182_f9_more/score182.py"""
import json, re, io, contextlib
import numpy as np
from multiprocessing import Pool
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T64 as M
import sidm46 as SD
H = M.H; B = M.B; T61 = M.M61; S = M.S; K = H.K
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; TH = np.array([11.339])
AS = np.pi / 180 / 3600
def nums(s): return [float(x) for x in re.findall(r'-?\d+\.?\d*', s.replace('\u2212', '-').replace('- ', '-'))]
def row(name, Re, ms, sig, sample, extra=None):
    r = 4 / 3 * Re; d = dict(name=name, kind='dwarfs', r=r, gb=H.G * (ms / 2) / r ** 2 * H.ACC, go=3 * sig ** 2 / r * H.ACC, ms=ms, mp=ms, re=Re, z=0.)
    return d, dict(name=name, sample=sample, sigma=sig, logMstar=round(float(np.log10(ms)), 3), Re_kpc=round(Re, 3), **(extra or {}))
# ---- sample A: Gannon et al. 2024 UDG catalogue
IN_PAPER = {'Andromeda XIX', 'Antlia II'}           # in the paper's 85 dwarfs (LVDB andromeda_19, antlia_2)
GAS = {'WLM'}                                        # catalogue note: gas-rich, star-forming
def sample_A(circ=True):
    G = json.load(open('t182_f9_more/gannon_tables.json')); t1 = {r[0]: r for r in G['table1']['rows'][2:]}; t2 = {r[0]: r for r in G['table2']['rows'][2:]}
    out = []
    for n in t1:
        D, mv, mu, ms8, Re, ba = (nums(c)[0] for c in t1[n][3:9]); s, sp, sm = (nums(c)[0] for c in t2[n][4:7])
        if n in IN_PAPER or n in GAS or s == -999 or sp == -999 or sm == -999 or ms8 == -999 or Re == -999 or ba == -999: continue
        out.append(row(n.replace('\\mathrm{I}', 'I').replace('  ', ' '), Re * (np.sqrt(ba) if circ else 1.), ms8 * 1e8, s, 'A_UDG', dict(D_Mpc=D, b_a=ba)))
    return out
# ---- sample B: SAMI-Fornax II early-type dwarfs
EMISSION_B = {'33', '181', '263'}; D_B = 19.7
def sample_B(circ=True):
    G = json.load(open('t182_f9_more/sami_tables.json')); t1 = {r[0]: r for r in G['table1']['rows'][3:]}; t5 = {r[0]: r for r in G['table5']['rows'][3:]}
    out = []
    for n in t5:
        cls = t5[n][1]
        if not cls.startswith('e') or n in EMISSION_B: continue
        Re_as, q = nums(t1[n][5])[0], nums(t1[n][14])[0]; sig = nums(t5[n][5])[0]; lme = nums(t5[n][9])[0]
        Re = Re_as * D_B * 1e3 * AS * (np.sqrt(q) if circ else 1.)
        out.append(row('FCC ' + n if n[0].isdigit() else 'FCC ' + n, Re, 2 * 10 ** lme, sig, 'B_Fornax', dict(cls=cls, q=q)))
    return out
# ---- T181's SMAKCED rows (primary construction, as score181.py)
def sample_V():
    T = json.load(open('t181_f9_smakced/smakced_tables.json'))
    def num(s): p = s.split('\\')[0].replace('\u2212 ', '-').replace('\u2212', '-'); return [float(x) for x in re.findall(r'-?\d+\.?\d*', p)]
    def val(s): return num(s)[0]
    t4 = {r[0]: r for r in T['table4']['rows'][3:]}; t8 = {r[0]: r for r in T['table8']['rows'][3:]}
    EM = {'VCC0170', 'VCC0781', 'VCC1304', 'VCC1684'}; kpc = 16.5 * 1e3 * AS; out = []
    for g in [g for g in t8 if g in t4 and g not in EM]:
        me = num(t8[g][1])[0]; f = num(t8[g][3])[0]; re_as = num(t4[g][4])[0]; sig = val(t4[g][14])
        out.append(row(g, re_as * kpc, 2 * 10 ** me * (1 - f), sig, 'V_SMAKCED'))
    return out
A0 = 1.2e-10; nu = lambda y: 1 / (1 - np.exp(-np.sqrt(y)))
def sidm_g(a1, s0=1.0):
    m, c, rv = (float(np.atleast_1d(v)[0]) for v in M.halo(TH, a1)); r0 = float(a1['r'][0]); ap = float(a1['re'][0])
    mb0 = float(a1['gb'][0]) / H.ACC * r0 ** 2 / H.G; norm = mb0 / (r0 ** 3 / (r0 ** 2 + ap ** 2) ** 1.5)
    mb = lambda x: norm * np.asarray(x, float) ** 3 / (np.asarray(x, float) ** 2 + ap ** 2) ** 1.5
    sol = SD.solve((1 - H.FB) * m, rv, c, mb, lambda v: SD.xs_vdep(v, s0), 10.)
    return float(a1['gb'][0] + H.G * sol['mdm'](np.array([r0]))[0] / r0 ** 2 * H.ACC), sol['flag'], float(sol['r1']), float(np.log10(m)), float(c)
def g_std(a):
    m = S.m_exp(a['ms'], a['z'], S.thresholds(a)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8); c = K.c_dm14(m, a['z'])
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC
rms = lambda e: float(np.sqrt(np.mean(e ** 2)))
def one(d):
    a1 = H.arr([d]); return sidm_g(a1)
def errors(rr, pool):
    a = H.arr([d for d, _ in rr]); gf = H.gpred('MOGF0IESBC', TH, a); sid = pool.map(one, [d for d, _ in rr])
    gs = np.array([x[0] for x in sid]); go = a['go']
    E = {'formula': np.log10(go / gf), 'SIDM 1 cm2/g': np.log10(go / gs), 'standard halos': np.log10(go / g_std(a)), 'MOND (no external field)': np.log10(go / (a['gb'] * nu(a['gb'] / A0)))}
    info = [dict(meta, logM_halo=round(x[3], 3), c=round(x[4], 2), r1_kpc=round(x[2], 3), flag=x[1], **{'e_' + k.split()[0]: round(float(E[k][i]), 4) for k in E}) for i, ((_, meta), x) in enumerate(zip(rr, sid))]
    return E, info, [x[1] for x in sid]
def score(E, info, flags, seed=20261204):
    n = len(info); idx = np.random.default_rng(seed).integers(0, n, (20000, n))
    d = np.sqrt((E['formula'][idx] ** 2).mean(1)) - np.sqrt((E['SIDM 1 cm2/g'][idx] ** 2).mean(1))
    dd = rms(E['formula']) - rms(E['SIDM 1 cm2/g']); lo, hi = np.percentile(d, [2.5, 97.5])
    return dict(n=n, rms={k: round(rms(v), 4) for k, v in E.items()}, mean={k: round(float(v.mean()), 4) for k, v in E.items()},
                formula_minus_SIDM=dict(diff=round(dd, 4), ci95=[round(float(lo), 4), round(float(hi), 4)]),
                verdict='holds' if (dd < 0 and hi < 0) else ('fails' if dd > 0 else 'undecided'), flags={f: flags.count(f) for f in set(flags)},
                logMstar_range=[min(g['logMstar'] for g in info), max(g['logMstar'] for g in info)])
if __name__ == '__main__':
    out = {}
    with Pool(8) as pool:
        parts = {}
        for key, rr in (('V_SMAKCED (T181, reproduced)', sample_V()), ('A_UDG', sample_A()), ('B_Fornax', sample_B())):
            E, info, fl = errors(rr, pool); parts[key] = (E, info, fl); out[key] = dict(score(E, info, fl), galaxies=info)
        seen, keep = set(), {k: [] for k in parts}
        for k, (E, info, fl) in parts.items():
            for i, g in enumerate(info):
                if g['name'] not in seen: seen.add(g['name']); keep[k].append(i)
        Ep = {m: np.concatenate([parts[k][0][m][keep[k]] for k in parts]) for m in parts['A_UDG'][0]}
        ip = [parts[k][1][i] for k in parts for i in keep[k]]; fp = [parts[k][2][i] for k in parts for i in keep[k]]
        out['SUMMARY pooled (T181 + A + B)'] = score(Ep, ip, fp)
        for key, rr in (('check A_UDG semi-major radii', sample_A(False)), ('check B_Fornax semi-major radii', sample_B(False))):
            E, info, fl = errors(rr, pool); out[key] = dict(score(E, info, fl), galaxies=info)
    for k, v in out.items(): print(k, json.dumps({x: v[x] for x in v if x != 'galaxies'}))
    json.dump(out, open('t182_f9_more/res182.json', 'w'), indent=1)
