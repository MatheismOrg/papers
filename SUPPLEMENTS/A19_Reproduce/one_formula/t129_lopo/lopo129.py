"""SA73 T129: PROTOCOL_T129.txt. Usage: PYTHONPATH=<dmfit> python3 lopo129.py <out.json>  (writes progress lines to stdout)"""
import sys, json, time, io, contextlib, numpy as np
from scipy.optimize import minimize
with contextlib.redirect_stdout(io.StringIO()):
    import harness_T61 as M61
    import compare46 as C
H = M61.H; B = M61.B; P = M61.P
M61.U['t'], M61.U['k'] = 0.1501, 0.6229
POPS = C.IMF; NAMES = list(POPS); PUB = np.array([11.7481, .8178, -.7119])
_cal = {}
def lmt_for(abc):
    k = tuple(np.round(abc, 6))
    if k not in _cal:
        B.FROZEN['abc'] = np.array(abc)
        with contextlib.redirect_stdout(io.StringIO()): _cal[k] = float(P.calibrate()[0])
    return _cal[k]
def scores(abc):
    lmt = lmt_for(abc); B.FROZEN['abc'] = np.array(abc); th = np.array([lmt]); out = {}
    for p, a in POPS.items():
        er = np.log10(a['go'] / M61.gpred('MOGF0IESBC', th, a)); hosts = np.unique(a['name'])
        out[p] = float(np.sqrt(np.mean([np.mean(er[a['name'] == n] ** 2) for n in hosts])))
    return out, lmt
def fit(train):
    def loss(x):
        s, _ = scores(x); return float(np.mean([s[p] ** 2 for p in train]))
    best = None
    for x0 in (PUB, np.array([11.5, .7, -.5])):
        o = minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-7, maxiter=400))
        if best is None or o.fun < best.fun: best = o
    return best.x
t0 = time.time(); res = {}
base, lb = scores(PUB); res['baseline'] = dict(abc=PUB.tolist(), logMt=lb, scores=base); print('baseline', {k: round(v, 4) for k, v in base.items()}, round(lb, 3), flush=True)
for p in NAMES:
    tr = [q for q in NAMES if q != p]; x = fit(tr); s, l = scores(x)
    d = s[p] - base[p]; res['leave_out_' + p] = dict(abc=x.tolist(), logMt=l, heldout=s[p], baseline=base[p], diff=d, verdict='gain' if d <= -.01 else 'loss' if d >= .01 else 'tie', train_scores={q: s[q] for q in tr})
    print('left out', p, round(s[p], 4), 'baseline', round(base[p], 4), 'abc', np.round(x, 4).tolist(), round(time.time() - t0), 's', flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
x = fit(NAMES); s, l = scores(x); res['all_six_in_sample'] = dict(abc=x.tolist(), logMt=l, scores=s)
v = [res['leave_out_' + p]['verdict'] for p in NAMES]; losses = [res['leave_out_' + p]['diff'] for p in NAMES if res['leave_out_' + p]['verdict'] == 'loss']
res['reading'] = dict(gains=v.count('gain'), ties=v.count('tie'), losses=v.count('loss'), supported=bool(v.count('gain') > v.count('loss') and all(d <= .03 for d in losses)))
json.dump(res, open(sys.argv[1], 'w'), indent=1); print('DONE', res['reading'], round(time.time() - t0), 's', flush=True)
