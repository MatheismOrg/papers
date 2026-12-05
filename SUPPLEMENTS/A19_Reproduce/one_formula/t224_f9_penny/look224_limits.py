"""SA73 T224 LOOK (decided after the primary result, not in the plan): the three dwarfs with only an upper limit on the
central dispersion (VCC 50, VCC 158, NGC 1407_47) counted at their limits, to see whether leaving them out (as the plan
requires) moves the verdict. Usage (from dmfit/): PYTHONPATH=. python3 t224_f9_penny/look224_limits.py"""
import sys, json, importlib.util
import numpy as np
from multiprocessing import Pool
spec = importlib.util.spec_from_file_location('s224', 't224_f9_penny/score224.py'); S = importlib.util.module_from_spec(spec); sys.modules['s224'] = S; spec.loader.exec_module(S)
Q, P = S.Q, S.P
_measured = S.measured
S.measured = lambda s: s.strip() not in ('\u2026', '...', '')            # upper limits '<x' now kept at x
_first = S.first
S.first = lambda s: _first(s.replace('<', ''))
if __name__ == '__main__':
    sdss = json.load(open('t183_f9_coma/sdss183.json')); C, _ = Q.sample_C(sdss)
    with Pool(8) as pool:
        base = [P.errors(rr, pool) for rr in (P.sample_V(), P.sample_B(), C)]
        D, log = S.sample_D(); ED = P.errors(D, pool)
    seen, Ep, ip, fp = set(), None, [], []
    for E, info, fl in base + [ED]:
        if Ep is None: Ep = {m: [] for m in E}
        for i, g in enumerate(info):
            if g['name'] in seen: continue
            seen.add(g['name']); ip.append(g); fp.append(fl[i]); [Ep[m].append(E[m][i]) for m in Ep]
    Ep = {m: np.array(v) for m, v in Ep.items()}
    out = dict(selection=log, n_D=len(D), D_alone=P.score(*ED), summary=P.score(Ep, ip, fp))
    print(json.dumps({k: (v if k in ('selection', 'n_D') else {x: v[x] for x in ('n', 'rms', 'formula_minus_SIDM', 'verdict')}) for k, v in out.items()}))
    json.dump(out, open('t224_f9_penny/look224_limits.json', 'w'), indent=1, default=str)
