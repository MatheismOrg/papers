"""SA73 T234 (PROTOCOL_T234.txt, a look): forecast 9 with the sources (teams) resampled as well as the galaxies.
Usage (from dmfit/): PYTHONPATH=. python3 t234_f9_sources/src234.py"""
import sys, json, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
rmsd = lambda f, s: float(np.sqrt((f ** 2).mean()) - np.sqrt((s ** 2).mean()))
def marks(d, lo, hi): return 'holds' if (d < 0 and hi < 0) else ('fails' if d > 0 else 'undecided')
def two_level(ef, es, src, n_draw=20000, seed=20261204):
    rng = np.random.default_rng(seed); groups = [np.flatnonzero(src == k) for k in sorted(set(src))]; out = np.empty(n_draw)
    for j in range(n_draw):
        pick = rng.integers(0, len(groups), len(groups)); idx = np.concatenate([g[rng.integers(0, len(g), len(g))] for g in (groups[p] for p in pick)])
        out[j] = rmsd(ef[idx], es[idx])
    lo, hi = np.percentile(out, [2.5, 97.5]); d = rmsd(ef, es)
    return dict(n_sources=len(groups), difference=round(d, 4), median_draw=round(float(np.median(out)), 4), ci95=[round(float(lo), 4), round(float(hi), 4)],
                fraction_draws_above_zero=round(float((out > 0).mean()), 3), marks=marks(d, lo, hi))
def paired(ef, es, seed=20261204):
    n = len(ef); idx = np.random.default_rng(seed).integers(0, n, (20000, n))
    dd = np.sqrt((ef[idx] ** 2).mean(1)) - np.sqrt((es[idx] ** 2).mean(1)); lo, hi = np.percentile(dd, [2.5, 97.5]); d = rmsd(ef, es)
    return dict(n=n, difference=round(d, 4), ci95=[round(float(lo), 4), round(float(hi), 4)], marks=marks(d, lo, hi))
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    with Pool(8) as pool:
        parts = [P.errors(rr, pool) for rr in (P.sample_V(), P.sample_B(), C, D, E)]
    seen, rows = set(), []
    for Ed, info, fl in parts:
        for i, g in enumerate(info):
            if g['name'] in seen: continue
            seen.add(g['name']); rows.append(dict(name=g['name'], sample=g['sample'], sigma=g['sigma'], e_formula=float(Ed['formula'][i]), e_sidm=float(Ed['SIDM 1 cm2/g'][i])))
    json.dump(rows, open('t234_f9_sources/pool234.json', 'w'), indent=0)
    ef = np.array([r['e_formula'] for r in rows]); es = np.array([r['e_sidm'] for r in rows]); src = np.array([r['sample'] for r in rows])
    src5 = np.where(np.isin(src, ['E_Geha', 'E_Perseus']), 'E_Geha+Perseus', src)
    out = dict(n=len(rows), sources={k: int((src == k).sum()) for k in sorted(set(src))})
    out['galaxy-level paired bootstrap (reproduces T225)'] = paired(ef, es)
    out['PRIMARY: two-level bootstrap, six sources'] = two_level(ef, es, src)
    out['check 1: two-level bootstrap, five sources'] = two_level(ef, es, src5)
    out['check 2: leave one source out'] = {k: paired(ef[src != k], es[src != k]) for k in sorted(set(src))}
    per = {k: rmsd(ef[src == k], es[src == k]) for k in sorted(set(src))}
    out['check 3: sources weighted equally'] = dict(per_source={k: round(v, 4) for k, v in per.items()}, mean=round(float(np.mean(list(per.values()))), 4),
                                                   n_sources_favoring_cusps=int(sum(v < 0 for v in per.values())))
    for k, v in out.items(): print(k, json.dumps(v), flush=True)
    json.dump(out, open('t234_f9_sources/res234.json', 'w'), indent=1)
