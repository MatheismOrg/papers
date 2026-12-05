"""SA73 T201 (PROTOCOL_T201.txt): T156's gas step on the 12 X-COP clusters. Reuses t198_f3_xcop/score198.py's inputs.
Usage (from dmfit/): PYTHONPATH=. python3 t201_gas_step_xcop/step201.py"""
import sys, json, io, contextlib, importlib.util
import numpy as np
from scipy.stats import spearmanr
spec = importlib.util.spec_from_file_location('s198', 't198_f3_xcop/score198.py'); S = importlib.util.module_from_spec(spec); sys.modules['s198'] = S
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(S)
H = S.H; M = S.M; TH = S.TH; num = S.num
def run(ml):
    rows = []
    for name in S.GH:
        e = S.ET[name]; z = num(e[1]); M200 = num(e[9]) * 1e14; M500 = num(e[7]) * 1e14; R500 = num(e[6]) * 1e3; fg = num(S.EG[name][3])
        dl, da = S.dist(z); src = S.XSC[name]['sources'][0]; LK = 10 ** (-0.4 * (float(src['K.ext']) - 5 * np.log10(dl * 1e3 / 10) - 3.28)); ms = ml * LK
        Re = float(src['Kr.eff']) * da * np.pi / 180 / 3600; a = Re / 1.8153
        mb500 = fg * M500 * float(S.F(500. / R500)) + ms * 500. ** 2 / (500. + a) ** 2
        pred = 10 ** 1.606 * mb500
        a1 = H.arr([dict(name=name, kind='CLASH_outer', r=500., gb=1e-12, go=1e-12, ms=ms, mp=ms, re=Re, z=z)])
        mh = float(np.atleast_1d(M.halo(TH, a1)[0])[0])
        rows.append(dict(name=name, logM200_obs=round(float(np.log10(M200)), 3), logMb500=round(float(np.log10(mb500)), 3), e_step=round(float(np.log10(M200 / pred)), 3), e_formula=round(float(np.log10(M200 / mh)), 3)))
    o = {}
    for k in ('e_step', 'e_formula'):
        e = np.array([r[k] for r in rows]); obs = np.array([r['logM200_obs'] for r in rows]); pr = obs - e
        o[k] = dict(mean=round(float(e.mean()), 3), rms=round(float(np.sqrt(np.mean(e ** 2))), 3), spearman=round(float(spearmanr(pr, obs)[0]), 3))
    s = o['e_step']; marks = [abs(s['mean']) <= 0.10, s['rms'] <= 0.25, s['spearman'] >= 0.4]
    return dict(scores=o, marks_met=int(sum(marks)), marks=['|mean| <= 0.10', 'rms <= 0.25', 'Spearman >= 0.4'], met=[bool(x) for x in marks], clusters=rows)
out = {'primary (M/L_K 0.8)': run(0.8), 'check M/L_K 0.6': run(0.6), 'check M/L_K 1.0': run(1.0)}
for k, v in out.items(): print(k, json.dumps({x: v[x] for x in ('scores', 'marks_met', 'met')}))
for r in out['primary (M/L_K 0.8)']['clusters']: print('  ', json.dumps(r))
json.dump(out, open('t201_gas_step_xcop/res201.json', 'w'), indent=1)
