"""SA73 T229 (PROTOCOL_T229.txt, a look): VIRUS-dE dark-matter densities within one effective radius against the frozen
formula's cusped halos, self-interaction 1 cm^2/g and the Moster halo. Usage (from dmfit/): PYTHONPATH=. python3 t229_vde_densities/dens229.py"""
import sys, json, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('s182', 't182_f9_more/score182.py'); P = importlib.util.module_from_spec(spec); sys.modules['s182'] = P; spec.loader.exec_module(P)
H, M, TH = P.H, P.M, P.TH
A = {r[0]: r for r in json.load(open('t229_vde_densities/vde2_tables.json'))['table1']['rows'][1:]}
B = {r[0]: r for r in json.load(open('t229_vde_densities/vde1_tables.json'))['table1']['rows'][1:]}
def nfw_dm(m, c, rv, r): return (1 - H.FB) * m * H.ff(r * c / rv) / H.ff(c)
def eta_nfw(c, rv, R=0.8, n=4000):
    rs = rv / c; r = np.linspace(R / n, R, n); x = r / rs; s = -1 - 2 * x / (1 + x); return float(np.sum(s * r ** 2) / np.sum(r ** 2))
rows, out = [], {}
for name in A:
    d = float(B[name][3]); lm = float(B[name][6]); re_kpc = float(B[name][8]) * d * 1e3 * np.pi / 180 / 3600; ms = 10 ** lm
    d0, meta = P.row(name, re_kpc, ms, 30., 'VdE', {}); a1 = H.arr([d0])
    m, c, rv = (float(np.atleast_1d(v)[0]) for v in M.halo(TH, a1)); vol = 4 / 3 * np.pi * re_kpc ** 3
    rho_f = nfw_dm(m, c, rv, re_kpc) / vol
    r0 = float(a1['r'][0]); ap = float(a1['re'][0]); mb0 = float(a1['gb'][0]) / H.ACC * r0 ** 2 / H.G; norm = mb0 / (r0 ** 3 / (r0 ** 2 + ap ** 2) ** 1.5)
    mb = lambda x: norm * np.asarray(x, float) ** 3 / (np.asarray(x, float) ** 2 + ap ** 2) ** 1.5
    sol = P.SD.solve((1 - H.FB) * m, rv, c, mb, lambda v: P.SD.xs_vdep(v, 1.0), 10.); rho_s = float(sol['mdm'](np.array([re_kpc]))[0]) / vol
    ms_ = P.S.m_exp(a1['ms'], a1['z'], P.S.thresholds(a1)); ms_ = float(np.atleast_1d((ms_ ** 8 + (10. ** P.S.LFLOOR) ** 8) ** (1 / 8))[0])
    cs = float(np.atleast_1d(P.K.c_dm14(ms_, 0.))[0]); rvs = (H.G * ms_ / (100 * H.hz(0.) ** 2)) ** (1 / 3); rho_m = nfw_dm(ms_, cs, rvs, re_kpc) / vol
    obs = float(A[name][2])
    rows.append(dict(galaxy=name, logMstar=lm, re_kpc=round(re_kpc, 3), age=float(A[name][8]), f_DM=float(A[name][7]), log_rho_obs=obs, eta_obs=float(A[name][4]),
                     logM_halo=round(np.log10(m), 3), c=round(c, 2), log_rho_formula=round(float(np.log10(rho_f)), 3), log_rho_sidm=round(float(np.log10(rho_s)), 3), sidm_flag=sol['flag'],
                     log_rho_moster=round(float(np.log10(rho_m)), 3), eta_formula=round(eta_nfw(c, rv), 3),
                     e_formula=round(obs - float(np.log10(rho_f)), 3), e_sidm=round(obs - float(np.log10(rho_s)), 3), e_moster=round(obs - float(np.log10(rho_m)), 3)))
for r in rows: print(r)
for k in ('formula', 'sidm', 'moster'):
    e = np.array([r['e_' + k] for r in rows]); out[k] = dict(mean=round(float(e.mean()), 3), rms=round(float(np.sqrt(np.mean(e ** 2))), 3), median=round(float(np.median(e)), 3))
f = out['formula']['mean']; out['reading'] = 'agree' if abs(f) <= 0.2 else ('formula high (measured lower)' if f <= -0.2 else 'formula low (measured higher)')
out['eta'] = dict(obs_mean=round(float(np.mean([r['eta_obs'] for r in rows])), 3), formula_mean=round(float(np.mean([r['eta_formula'] for r in rows])), 3))
print(json.dumps(out)); json.dump(dict(summary=out, rows=rows), open('t229_vde_densities/res229.json', 'w'), indent=1)
