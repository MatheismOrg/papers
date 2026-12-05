"""SA73 T232 (PROTOCOL_T232.txt, a look): the Rys et al. (2014) dwarf ellipticals: total pull at 4/3 R_e from JAM
mass-follows-light masses, and the dark-matter fraction implied by population mass-to-light ratios, against the frozen
formula, self-interaction 1 cm^2/g and standard halos. Usage (from dmfit/): PYTHONPATH=. python3 t232_rys_split/rys232.py
Table 1's log(L) is the light inside R_e, half the total (it equals the total from m_r and the distance minus 0.27 to
0.30 dex for eight of nine Virgo objects; see README), so the mass inside the 3D half-light radius under mass-follows-
light is (M/L)_dyn x 10^log(L) and the stellar mass is (M/L)_pop x 2 x 10^log(L)."""
import sys, json, re, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
H, M, TH = P.H, P.M, P.TH
ROWS = json.load(open('t232_rys_split/rys14_tables.json'))['table1']['rows'][3:]
KPC_PER_AS = lambda d: d * 1e3 * np.pi / 180 / 3600
def first(s): return float(re.findall(r'-?\d+\.?\d*', s)[0])
def norm(n): n = n.replace(' ', ''); return 'VCC' + n[3:].lstrip('0') if n.startswith('VCC') else n
def build(ml_shift=0.0, field=False, lum='table'):
    out, mlps = [], [float(r[13]) for r in ROWS if r[13] != '-']
    for r in ROWS:
        name = r[0]
        if r[11] == '-' or r[12] == '-': continue                      # NGC 3073: no (M/L)_dyn or luminosity tabulated
        if r[13] == '-' and not field: continue
        d = first(r[1]); Re = first(r[4]) * KPC_PER_AS(d); sig = first(r[8]); mld = first(r[11])
        mlp = (float(r[13]) if r[13] != '-' else float(np.median(mlps))) * 10 ** ml_shift
        if lum == 'table': lhalf = 10 ** float(r[12])
        else: lhalf = 0.5 * 10 ** (-0.4 * (first(r[7]) - 5 * np.log10(d * 1e5) - 4.65))
        ms = mlp * 2 * lhalf
        d0, meta = P.row(name, Re, ms, sig, 'Rys14', dict(ml_dyn=mld, ml_pop=round(mlp, 3), field=r[13] == '-'))
        d0['g_jam'] = H.G * mld * lhalf / d0['r'] ** 2 * H.ACC
        out.append((d0, meta))
    return out
def run(rr, pool):
    a = H.arr([{k: v for k, v in d.items() if k != 'g_jam'} for d, _ in rr]); gj = np.array([d['g_jam'] for d, _ in rr]); go = a['go']
    gf = H.gpred('MOGF0IESBC', TH, a); sid = pool.map(P.one, [{k: v for k, v in d.items() if k != 'g_jam'} for d, _ in rr])
    gs = np.array([x[0] for x in sid]); gm = P.g_std(a); gb = a['gb']
    res = {}
    for tag, gobs in (('a_JAM', gj), ('b_dispersion', go)):
        E = {'formula': np.log10(gobs / gf), 'SIDM': np.log10(gobs / gs), 'standard': np.log10(gobs / gm)}
        n = len(gf); idx = np.random.default_rng(20261204).integers(0, n, (20000, n))
        dd = np.sqrt((E['formula'][idx] ** 2).mean(1)) - np.sqrt((E['SIDM'][idx] ** 2).mean(1)); lo, hi = np.percentile(dd, [2.5, 97.5])
        res[tag] = dict(n=n, mean={k: round(float(v.mean()), 3) for k, v in E.items()}, rms={k: round(float(np.sqrt((v ** 2).mean())), 3) for k, v in E.items()},
                        median={k: round(float(np.median(v)), 3) for k, v in E.items()},
                        formula_rms_minus_SIDM_rms=round(float(np.sqrt((E['formula'] ** 2).mean()) - np.sqrt((E['SIDM'] ** 2).mean())), 4), ci95_info_only=[round(float(lo), 4), round(float(hi), 4)],
                        per_galaxy={m['name']: {k: round(float(v[i]), 3) for k, v in E.items()} for i, (_, m) in enumerate(rr)})
    f_obs = np.array([1 - m['ml_pop'] / m['ml_dyn'] for _, m in rr]); f_for = 1 - gb / gf; f_sid = 1 - gb / gs
    res['dm_fraction'] = dict(obs_mean=round(float(f_obs.mean()), 3), formula_mean=round(float(f_for.mean()), 3), sidm_mean=round(float(f_sid.mean()), 3),
                              mean_obs_minus_formula=round(float((f_obs - f_for).mean()), 3),
                              per_galaxy={m['name']: dict(obs=round(float(f_obs[i]), 3), formula=round(float(f_for[i]), 3)) for i, (_, m) in enumerate(rr)})
    res['jam_over_dispersion_mean_dex'] = round(float(np.mean(np.log10(gj / go))), 3)
    res['flags'] = {f: [x[1] for x in sid].count(f) for f in set(x[1] for x in sid)}
    return res
if __name__ == '__main__':
    out = {}
    with Pool(8) as pool:
        for key, rr in (('primary (Virgo, (M/L)_pop as given)', build()), ('check Kroupa ((M/L)_pop - 0.15 dex)', build(-0.15)),
                        ('check all (field objects at the median (M/L)_pop)', build(field=True)),
                        ('added check: luminosity from m_r and distance, halved', build(lum='mr'))):
            out[key] = run(rr, pool); print(key, json.dumps({k: v for k, v in out[key].items() if k not in ('dm_fraction',)} | {'dm': {k: v for k, v in out[key]['dm_fraction'].items() if k != 'per_galaxy'}}, default=str)[:1500], flush=True)
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    f9 = {norm(m['name']) for rr in (P.sample_V(), P.sample_B(), C, D, E) for _, m in rr}
    vde = {norm('VCC ' + x) for x in ('200', '308', '543', '856', '1261', '1528', '1861', '1910', '2048')}
    names = [r[0] for r in ROWS]
    out['overlap'] = dict(forecast9_128=[n for n in names if norm(n) in f9], virus_de=[n for n in names if norm(n) in vde], n_forecast9=len(f9))
    print(json.dumps(out['overlap']))
    json.dump(out, open('t232_rys_split/res232.json', 'w'), indent=1)
