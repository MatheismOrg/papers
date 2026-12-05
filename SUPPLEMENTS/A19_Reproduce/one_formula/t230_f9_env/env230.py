"""SA73 T230 (PROTOCOL_T230.txt, a look): forecast 9's 128 compact dwarfs split by environment.
Usage (from dmfit/): PYTHONPATH=. python3 t230_f9_env/env230.py"""
import sys, json, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
def env_of(meta):
    n, s = meta['name'], meta['sample']
    if s in ('V_SMAKCED', 'E_Geha'): return 'Virgo'
    if s == 'B_Fornax': return 'Fornax'
    if s == 'C_Coma': return 'Coma'
    if s == 'E_Perseus': return 'Perseus'
    if s == 'D_Penny': return 'Virgo' if n.startswith('VCC') else 'groups (NGC 1023, NGC 1407)'
    return 'other'
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    with Pool(8) as pool:
        parts = [P.errors(rr, pool) for rr in (P.sample_V(), P.sample_B(), C, D, E)]
    seen, ef, es, envs = set(), [], [], []
    for Ed, info, fl in parts:
        for i, g in enumerate(info):
            if g['name'] in seen: continue
            seen.add(g['name']); ef.append(Ed['formula'][i]); es.append(Ed['SIDM 1 cm2/g'][i]); envs.append(env_of(g))
    ef, es, envs = np.array(ef), np.array(es), np.array(envs); out = dict(n=len(ef))
    groups = {k: envs == k for k in sorted(set(envs))}; groups['clusters (Virgo, Fornax, Coma, Perseus)'] = np.isin(envs, ['Virgo', 'Fornax', 'Coma', 'Perseus']); groups['all'] = np.ones(len(ef), bool)
    for k, sel in groups.items():
        f, s = ef[sel], es[sel]; n = len(f); idx = np.random.default_rng(20261204).integers(0, n, (20000, n))
        d = np.sqrt((f[idx] ** 2).mean(1)) - np.sqrt((s[idx] ** 2).mean(1)); lo, hi = np.percentile(d, [2.5, 97.5])
        out[k] = dict(n=int(n), mean_formula=round(float(f.mean()), 3), mean_sidm=round(float(s.mean()), 3), rms_formula=round(float(np.sqrt((f ** 2).mean())), 4), rms_sidm=round(float(np.sqrt((s ** 2).mean())), 4),
                      formula_minus_SIDM=round(float(np.sqrt((f ** 2).mean()) - np.sqrt((s ** 2).mean())), 4), ci95=[round(float(lo), 4), round(float(hi), 4)])
        print('%-40s' % k, json.dumps(out[k]), flush=True)
    json.dump(out, open('t230_f9_env/res230.json', 'w'), indent=1)
