"""SA73 T231 (PROTOCOL_T231.txt, a look): the star/dark-matter split inside one effective radius for the nine VIRUS-dE
dwarf ellipticals, against the frozen formula's stars and cusped halo. Usage (from dmfit/):
PYTHONPATH=. python3 t231_vde_split/split231.py"""
import sys, json, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('s182', 't182_f9_more/score182.py'); P = importlib.util.module_from_spec(spec); sys.modules['s182'] = P; spec.loader.exec_module(P)
H, M, TH = P.H, P.M, P.TH
A = {r[0]: r for r in json.load(open('t229_vde_densities/vde2_tables.json'))['table1']['rows'][1:]}
B = {r[0]: r for r in json.load(open('t229_vde_densities/vde1_tables.json'))['table1']['rows'][1:]}
C = {r[0]: r for r in json.load(open('t231_vde_split/vde1_t2.json'))['table2']['rows'][1:]}
def nfw_dm(m, c, rv, r): return (1 - H.FB) * m * H.ff(r * c / rv) / H.ff(c)
def formula(ms, re_kpc):
    d0, meta = P.row('x', re_kpc, ms, 30., 'VdE', {}); a1 = H.arr([d0])
    m, c, rv = (float(np.atleast_1d(v)[0]) for v in M.halo(TH, a1))
    return nfw_dm(m, c, rv, re_kpc), ms / 2 ** 1.5, np.log10(m), c
rows = []
for name in A:
    d = float(B[name][3]); lm = float(B[name][6]); re_kpc = float(B[name][8]) * d * 1e3 * np.pi / 180 / 3600; ms = 10 ** lm
    alpha = float(C[name][4].replace('^{*}', '')); flag = '^{*}' in C[name][4]
    vol = 4 / 3 * np.pi * re_kpc ** 3; fdm = float(A[name][7])
    dm_o = 10 ** float(A[name][2]) * vol; tot_o = dm_o / fdm; st_o = tot_o - dm_o
    dm_f, st_f, lmh, c = formula(ms, re_kpc); tot_f = dm_f + st_f
    dm_k, st_k, lmh_k, c_k = formula(ms / alpha, re_kpc)
    rows.append(dict(galaxy=name, logMstar=lm, re_kpc=round(re_kpc, 3), alpha_IMF=alpha, alpha_flag=flag, f_DM=fdm,
                     logM_star_in_re_obs=round(np.log10(st_o), 3), logM_dm_in_re_obs=round(np.log10(dm_o), 3), logM_tot_in_re_obs=round(np.log10(tot_o), 3),
                     logM_star_in_re_formula=round(np.log10(st_f), 3), logM_dm_in_re_formula=round(np.log10(dm_f), 3), logM_tot_in_re_formula=round(np.log10(tot_f), 3),
                     logM_halo=round(lmh, 3), c=round(c, 2), f_DM_formula=round(dm_f / tot_f, 3),
                     d_tot=round(np.log10(tot_o / tot_f), 3), d_star=round(np.log10(st_o / st_f), 3), d_dm=round(np.log10(dm_o / dm_f), 3),
                     star_fraction_in_re_obs=round(st_o / ms, 3),
                     kroupa_look=dict(logMstar=round(lm - np.log10(alpha), 3), d_tot=round(np.log10(tot_o / (dm_k + st_k)), 3),
                                      d_star=round(np.log10(st_o / st_k), 3), d_dm=round(np.log10(dm_o / dm_k), 3))))
for r in rows: print(r)
def stats(key, sub=None, pick=lambda r: True):
    e = np.array([(r[sub] if sub else r)[key] for r in rows if pick(r)])
    return dict(n=int(e.size), mean=round(float(e.mean()), 3), rms=round(float(np.sqrt(np.mean(e ** 2))), 3), median=round(float(np.median(e)), 3))
out = {k: stats(k) for k in ('d_tot', 'd_star', 'd_dm')}
t, dm = out['d_tot']['mean'], out['d_dm']['mean']
out['reading'] = 'split' if (abs(t) <= 0.1 and abs(dm) > 0.2) else ('total' if abs(t) > 0.2 else 'mixed')
out['f_DM_mean'] = dict(obs=round(float(np.mean([r['f_DM'] for r in rows])), 3), formula=round(float(np.mean([r['f_DM_formula'] for r in rows])), 3))
out['star_fraction_in_re_obs_mean'] = round(float(np.mean([r['star_fraction_in_re_obs'] for r in rows])), 3)
out['added_after_plan'] = dict(kroupa_masses={k: stats(k, 'kroupa_look') for k in ('d_tot', 'd_star', 'd_dm')},
                               without_vcc1910={k: stats(k, pick=lambda r: not r['alpha_flag']) for k in ('d_tot', 'd_star', 'd_dm')},
                               without_vcc856={k: stats(k, pick=lambda r: r['galaxy'] != 'VCC 856') for k in ('d_tot', 'd_star', 'd_dm')},
                               corr_d_dm_vs_log_alpha=round(float(np.corrcoef([r['d_dm'] for r in rows], [np.log10(r['alpha_IMF']) for r in rows])[0, 1]), 3),
                               corr_d_tot_vs_log_alpha=round(float(np.corrcoef([r['d_tot'] for r in rows], [np.log10(r['alpha_IMF']) for r in rows])[0, 1]), 3))
print(json.dumps(out, indent=1)); json.dump(dict(summary=out, rows=rows), open('t231_vde_split/res231.json', 'w'), indent=1)
