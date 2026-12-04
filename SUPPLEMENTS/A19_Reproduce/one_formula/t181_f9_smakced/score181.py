"""SA73 T181 (PROTOCOL_T181.txt and its ADDENDUM): forecast 9 on the SMAKCED Virgo dwarf early types: the frozen formula
against the same halos with self-interaction of 1 cm^2/g. Usage (from dmfit/): PYTHONPATH=. python3 t181_f9_smakced/score181.py"""
import json, re, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T64 as M
import sidm46 as SD
H = M.H; B = M.B; T61 = M.M61; S = M.S; K = H.K
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); T61.U['t'], T61.U['k'] = .1501, .6229; TH = np.array([11.339])
T = json.load(open('t181_f9_smakced/smakced_tables.json'))
def num(s):
    p = s.split('\\')[0].replace('\u2212 ', '-').replace('\u2212', '-'); return [float(x) for x in re.findall(r'-?\d+\.?\d*', p)]
def val_err(s):
    v = num(s)[0]; e = re.findall(r'pm\s*(-?\d+\.?\d*)', s); return v, (float(e[-1]) if e else float('nan'))
t4 = {r[0]: r for r in T['table4']['rows'][3:]}; t8 = {r[0]: r for r in T['table8']['rows'][3:]}
EMISSION = {'VCC0170', 'VCC0781', 'VCC1304', 'VCC1684'}
D_MPC = 16.5; KPC_PER_ARCSEC = D_MPC * 1e3 * np.pi / 180 / 3600
names = [g for g in t8 if g in t4 and g not in EMISSION]
def rows(mass_mode):
    out = []
    for g in names:
        me = num(t8[g][1])[0]; f = num(t8[g][3])[0]; mr = num(t4[g][3])[0]; re_as = num(t4[g][4])[0]; sig, esig = val_err(t4[g][14])
        ms = 2 * 10 ** me * (1 - f) if mass_mode == 'Me_fDM' else 1.53 * 10 ** (-0.4 * (mr - 4.65))
        Re = re_as * KPC_PER_ARCSEC; r = 4 / 3 * Re
        out.append(dict(name=g, kind='dwarfs', r=r, gb=H.G * (ms / 2) / r ** 2 * H.ACC, go=3 * sig ** 2 / r * H.ACC, ms=ms, mp=ms, re=Re, z=0., sig=sig, esig=esig))
    return out
A0 = 1.2e-10; nu = lambda y: 1 / (1 - np.exp(-np.sqrt(y)))
def sidm_g(a1, s0=1.0):
    m, c, rv = (float(np.atleast_1d(v)[0]) for v in M.halo(TH, a1)); r0 = float(a1['r'][0]); ap = float(a1['re'][0])
    mb0 = float(a1['gb'][0]) / H.ACC * r0 ** 2 / H.G; norm = mb0 / (r0 ** 3 / (r0 ** 2 + ap ** 2) ** 1.5)
    mb = lambda x: norm * np.asarray(x, float) ** 3 / (np.asarray(x, float) ** 2 + ap ** 2) ** 1.5
    sol = SD.solve((1 - H.FB) * m, rv, c, mb, lambda v: SD.xs_vdep(v, s0), 10.)
    return float(a1['gb'][0] + H.G * sol['mdm'](np.array([r0]))[0] / r0 ** 2 * H.ACC), sol['flag'], float(sol['r1']), np.log10(m), c
def g_std(a):
    m = S.m_exp(a['ms'], a['z'], S.thresholds(a)); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8); c = K.c_dm14(m, a['z'])
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC
rms = lambda e: float(np.sqrt(np.mean(e ** 2)))
def run(mass_mode):
    rr = rows(mass_mode); a = H.arr([{k: v for k, v in r.items() if k not in ('sig', 'esig')} for r in rr])
    gf = H.gpred('MOGF0IESBC', TH, a); gs, flags, info = [], [], []
    for i in range(len(rr)):
        a1 = {k: (np.asarray(v)[i:i + 1] if hasattr(v, '__len__') and len(v) == len(rr) else v) for k, v in a.items()}
        g, fl, r1, lm, c = sidm_g(a1); gs.append(g); flags.append(fl); info.append(dict(name=rr[i]['name'], logM=round(lm, 3), c=round(c, 2), r1_kpc=round(r1, 3), r_kpc=round(rr[i]['r'], 3), flag=fl))
    gs = np.array(gs); go = a['go']
    E = {'formula': np.log10(go / gf), 'SIDM 1 cm2/g': np.log10(go / gs), 'standard halos': np.log10(go / g_std(a)), 'MOND (no external field)': np.log10(go / (a['gb'] * nu(a['gb'] / A0)))}
    n = len(rr); idx = np.random.default_rng(20261204).integers(0, n, (20000, n))
    d = np.sqrt((E['formula'][idx] ** 2).mean(1)) - np.sqrt((E['SIDM 1 cm2/g'][idx] ** 2).mean(1))
    res = dict(n=n, rms={k: round(rms(v), 4) for k, v in E.items()}, mean={k: round(float(v.mean()), 4) for k, v in E.items()},
               formula_minus_SIDM=dict(diff=round(rms(E['formula']) - rms(E['SIDM 1 cm2/g']), 4), ci95=np.percentile(d, [2.5, 97.5]).round(4).tolist()),
               flags={f: flags.count(f) for f in set(flags)}, logMstar_range=[round(float(np.log10(a['ms'].min())), 2), round(float(np.log10(a['ms'].max())), 2)],
               mean_log_gbar_over_gobs=round(float(np.mean(np.log10(a['gb'] / go))), 3), galaxies=info)
    dd, (lo, hi) = res['formula_minus_SIDM']['diff'], res['formula_minus_SIDM']['ci95']
    res['verdict'] = 'holds' if (dd < 0 and hi < 0) else ('fails' if dd > 0 else 'undecided')
    return res
out = {'primary (M* = 2 M_e (1 - f_DM))': run('Me_fDM'), 'check (M* = 1.53 L_r)': run('Lr')}
for k, v in out.items(): print(k, json.dumps({x: v[x] for x in v if x != 'galaxies'}))
json.dump(out, open('t181_f9_smakced/res181.json', 'w'), indent=1)
