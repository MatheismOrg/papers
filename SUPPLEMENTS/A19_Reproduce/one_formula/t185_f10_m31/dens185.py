"""SA73 T185 (PROTOCOL_T185.txt): forecast 10 and the Andromeda dwarf spheroidals' dark-matter densities at 150 pc against
the frozen formula's halos (T65's readings). Usage (from dmfit/t65_history): PYTHONPATH=..:. python3 ../t185_f10_m31/dens185.py"""
import json, io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H; R150 = np.array([0.15]); TU = 13.8
# rho_DM(150 pc) in 1e8 Msun/kpc^3 (value, +err, -err), source; tau_90 lookback (Gyr) and its source (rule of PROTOCOL_T185)
D = {
 'And I':     ('andromeda_01', 0.3, 0.6, 0.2, 'Pickett+2026 Table 2', 5.5, 'Pickett+2026: quenched ~5-6 Gyr ago (Savino+2025)'),
 'And III':   ('andromeda_03', 1.4, 0.7, 0.6, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And V':     ('andromeda_05', 1.7, 0.4, 0.5, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And VII':   ('andromeda_07', 0.5, 0.6, 0.3, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And IX':    ('andromeda_09', 0.8, 0.6, 0.4, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And XXXI':  ('lacerta_1',    0.5, 0.3, 0.2, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And XXXII': ('cassiopeia_3', 0.3, 0.2, 0.1, 'Pickett+2026 Table 2', 5.5, 'same'),
 'And VI':    ('andromeda_06', 1.4, 0.5, 0.5, 'Pickett+2025 abstract', 6.8, 'Pickett+2025: 90% formed ~6.8 Gyr ago (Savino+2025)'),
 'And XXIII': ('andromeda_23', 0.5, 0.4, 0.3, 'Pickett+2025 abstract', 7.3, 'Pickett+2025: ~7.3 Gyr ago'),
 'And XXI':   ('andromeda_21', 0.26, 0.24, 0.15, 'Collins+2021 abstract', 5.5, 'not stated in Collins+2021; Pickett+2026: M31 satellites quenched ~5-6 Gyr ago'),
 'And XXV':   ('andromeda_25', 0.27, 0.18, 0.16, 'Charles+2023 abstract', 5.8, 'Charles+2023: 90% formed 5.8 Gyr ago (Weisz+2019)'),
}
rows = H.arr(H.dwarf_rows()); out = {}
for nm, (key, v, hi, lo, src, tau, tsrc) in D.items():
    k = rows['name'] == key; assert k.sum() == 1, key; a = {kk: np.asarray(x)[k] for kk, x in rows.items()}
    tsf = TU - tau; obs = v * 1e8; sig = 0.5 * (np.log10((v + hi) / v) + np.log10(v / (v - lo)))
    pred = {kind: float(L.reading(a, R150, kind, tsf=tsf, tk=(L.T_G, L.K_G))[1][0]) for kind in ('N', 'G', 'H1')}
    mm, rho, flag, r1 = L.sidm(a, R150, True); pred['P'] = float(rho[0]); Re = float(a['re'][0])
    out[nm] = dict(lvdb=key, rho150_obs=obs, sig_dex=round(float(sig), 3), source=src, tau90_Gyr_ago=tau, tau_source=tsrc, t_SF=round(tsf, 2), Re_kpc=round(Re, 3),
                   logMstar=round(float(np.log10(a['ms'][0])), 3), r150_over_Re=round(0.15 / Re, 3), qualifies_f10=bool(tsf >= 9 and 0.15 <= 0.3 * Re),
                   pred={kk: float('%.4g' % vv) for kk, vv in pred.items()}, err={kk: round(float(np.log10(obs / vv)), 3) for kk, vv in pred.items()}, sidm_flag=flag, sidm_r1=round(float(r1), 3))
    print('%-10s t_SF %.1f  Re %.3f  150pc/Re %.2f  obs %.2e (%.2f dex)  G %.2e  H1 %.2e  P %.2e  | e: N %+.2f G %+.2f H1 %+.2f P %+.2f' % (nm, tsf, Re, 0.15 / Re, obs, sig, pred['G'], pred['H1'], pred['P'], *[out[nm]['err'][x] for x in ('N', 'G', 'H1', 'P')]), flush=True)
q = [n for n in out if out[n]['qualifies_f10']]
res = dict(galaxies=out, forecast10=dict(n_qualifying=len(q), qualifying=q, n_SF_9Gyr=sum(out[n]['t_SF'] >= 9 for n in out), n_inside_0p3Re=sum(out[n]['r150_over_Re'] <= 0.3 for n in out),
           verdict=('not decided: fewer than four qualify' if len(q) < 4 else None)))
if len(q) >= 4:
    me = float(np.mean([out[n]['err']['G'] for n in q])); res['forecast10'].update(mean_e=round(me, 3), verdict='holds' if abs(me) < 0.2 else ('fails' if me <= -0.2 else 'not decided'))
names = list(out); E = {kk: np.array([out[n]['err'][kk] for n in names]) for kk in ('N', 'G', 'H1', 'P')}
idx = np.random.default_rng(20261204).integers(0, len(names), (10000, len(names)))
look = dict(n=len(names), rms={kk: round(float(np.sqrt(np.mean(v ** 2))), 3) for kk, v in E.items()}, mean={kk: round(float(np.mean(v)), 3) for kk, v in E.items()})
dd = np.sqrt((E['G'][idx] ** 2).mean(1)) - np.sqrt((E['H1'][idx] ** 2).mean(1))
look['G_minus_H1'] = dict(diff=round(float(np.sqrt(np.mean(E['G'] ** 2)) - np.sqrt(np.mean(E['H1'] ** 2))), 3), ci95=np.percentile(dd, [2.5, 97.5]).round(3).tolist())
look['n_below_formula_by_0p2'] = int(np.sum(E['G'] <= -0.2)); res['look_all_eleven'] = look
print(json.dumps(res['forecast10'])); print(json.dumps(look))
json.dump(res, open('../t185_f10_m31/res185.json', 'w'), indent=1)
