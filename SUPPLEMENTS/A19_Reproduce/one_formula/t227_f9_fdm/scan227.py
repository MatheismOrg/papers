"""SA73 T227 (PROTOCOL_T227.txt, a look): fuzzy dark matter particle-mass scan on T225's 128 compact dwarfs (harness_T64
MOGF0IESBF). Usage (from dmfit/): PYTHONPATH=. python3 t227_f9_fdm/scan227.py"""
import sys, json, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('s225', 't225_f9_more/score225.py'); S5 = importlib.util.module_from_spec(spec); sys.modules['s225'] = S5; spec.loader.exec_module(S5)
S, Q, P = S5.S, S5.Q, S5.P
M64 = P.M                                                  # harness_T64 (score182 imports it as M)
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss); D, _ = S.sample_D(); E, _ = S5.sample_E()
    rows, seen = [], set()
    for rr in (P.sample_V(), P.sample_B(), C, D, E):
        for d, meta in rr:
            if meta['name'] in seen: continue
            seen.add(meta['name']); rows.append((d, meta))
    a = P.H.arr([d for d, _ in rows]); go = a['go']; n = len(rows)
    ef = np.log10(go / P.H.gpred('MOGF0IESBC', P.TH, a)); rf = float(np.sqrt(np.mean(ef ** 2)))
    idx = np.random.default_rng(20261204).integers(0, n, (20000, n)); out = dict(n=n, formula=dict(rms=round(rf, 4), mean=round(float(ef.mean()), 4)), scan={})
    m, c, rv = M64.halo(P.TH, a)
    for m22 in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
        M64.V['lm22'] = float(np.log10(m22)); g = M64.gpred('MOGF0IESBF', P.TH, a); e = np.log10(go / g)
        rc, _ = M64.soliton(m, a['z'], m22); dd = np.sqrt((ef[idx] ** 2).mean(1)) - np.sqrt((e[idx] ** 2).mean(1)); lo, hi = np.percentile(dd, [2.5, 97.5])
        diff = rf - float(np.sqrt(np.mean(e ** 2)))
        out['scan'][str(m22)] = dict(rms=round(float(np.sqrt(np.mean(e ** 2))), 4), mean=round(float(e.mean()), 4), formula_minus_FDM=round(diff, 4), ci95=[round(float(lo), 4), round(float(hi), 4)],
                                     disfavored=bool(diff < 0 and hi < 0), median_rc_over_r=round(float(np.median(rc / a['r'])), 3))
        print(m22, json.dumps(out['scan'][str(m22)]), flush=True)
    dis = [float(k) for k, v in out['scan'].items() if v['disfavored']]
    out['limit'] = ('m22 above %g (largest disfavored on the grid)' % max(dis)) if dis else 'none disfavored'
    print(out['formula'], out['limit']); json.dump(out, open('t227_f9_fdm/res227.json', 'w'), indent=1)
