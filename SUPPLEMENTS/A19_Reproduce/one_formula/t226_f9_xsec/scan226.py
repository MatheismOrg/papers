"""SA73 T226 (PROTOCOL_T226.txt, a look): self-interaction cross-section scan on T225's 128 compact dwarfs.
Usage (from dmfit/): PYTHONPATH=. python3 t226_f9_xsec/scan226.py"""
import sys, json, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
def one(args):
    d, s0 = args; return P.sidm_g(P.H.arr([d]), s0)
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    rows, seen = [], set()
    for rr in (P.sample_V(), P.sample_B(), C, D, E):
        for d, meta in rr:
            if meta['name'] in seen: continue
            seen.add(meta['name']); rows.append((d, meta))
    a = P.H.arr([d for d, _ in rows]); go = a['go']; ef = np.log10(go / P.H.gpred('MOGF0IESBC', P.TH, a)); n = len(rows)
    idx = np.random.default_rng(20261204).integers(0, n, (20000, n)); rf = float(np.sqrt(np.mean(ef ** 2)))
    out = dict(n=n, formula=dict(rms=round(rf, 4), mean=round(float(ef.mean()), 4)), scan={})
    with Pool(8) as pool:
        for s0 in (0.1, 0.3, 1.0, 3.0):
            sol = pool.map(one, [(d, s0) for d, _ in rows]); gs = np.array([x[0] for x in sol]); es = np.log10(go / gs)
            dd = np.sqrt((ef[idx] ** 2).mean(1)) - np.sqrt((es[idx] ** 2).mean(1)); lo, hi = np.percentile(dd, [2.5, 97.5]); diff = rf - float(np.sqrt(np.mean(es ** 2)))
            flags = [x[1] for x in sol]
            out['scan'][str(s0)] = dict(rms=round(float(np.sqrt(np.mean(es ** 2))), 4), mean=round(float(es.mean()), 4), formula_minus_SIDM=round(diff, 4), ci95=[round(float(lo), 4), round(float(hi), 4)],
                                        disfavored=bool(diff < 0 and hi < 0), flags={f: flags.count(f) for f in set(flags)}, median_r1_over_r=round(float(np.median([x[2] for x in sol] / (4 / 3 * a['re']))), 2))
            print(s0, json.dumps(out['scan'][str(s0)]), flush=True)
    dis = [float(k) for k, v in out['scan'].items() if v['disfavored']]; out['limit'] = ('s0 below %g cm^2/g (smallest disfavored on the grid: %g)' % (min(dis), min(dis))) if dis else 'none disfavored'
    print(out['formula'], out['limit']); json.dump(out, open('t226_f9_xsec/res226.json', 'w'), indent=1)
