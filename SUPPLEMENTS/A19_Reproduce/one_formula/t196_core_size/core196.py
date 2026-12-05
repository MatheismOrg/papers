"""SA73 T196 (PROTOCOL_T196.txt): does a core that scales with galaxy size (history recipe form) remove the size pattern?
Usage (from dmfit/): PYTHONPATH=.:t65_history python3 t196_core_size/core196.py"""
import sys, json, io, contextlib, importlib.util
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import lib65 as L
H = L.H; TU = 13.8
fit = json.load(open('t65_history/res65_alldata_fit.json')); TK = (fit['t'], fit['kappa'])
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); sys.modules[name] = m; spec.loader.exec_module(m); return m
with contextlib.redirect_stdout(io.StringIO()):
    P = load('s182', 't182_f9_more/score182.py'); Q = load('s183', 't183_f9_coma/score183.py')
C, _ = Q.sample_C(json.load(open('t183_f9_coma/sdss183.json')))
new = P.sample_V() + P.sample_A() + P.sample_B() + C; assert len(new) == 118
def g_of(a, kind, tsf):
    r = a['r']; return float((a['gb'] + H.G * L.reading(a, r, kind, tsf=tsf, tk=TK)[0] / r ** 2 * H.ACC)[0])
def errs(a, readings):
    go = float(a['go'][0]); return {k: float(np.log10(go / g_of(a, kind, t))) for k, (kind, t) in readings.items()}
rows = []
for d, meta in new:
    a = H.arr([d]); e = errs(a, {'G': ('G', 1.0), 'C_full': ('H1', TU)})
    rows.append(dict(name=meta['name'], sample=meta['sample'], logRe=float(np.log10(d['re'])), logM=float(np.log10(d['ms'])), **e))
t186 = json.load(open('t186_history_dwarfs/res186.json'))['galaxies']; dr = H.arr(H.dwarf_rows()); rows27 = []
for key, v in t186.items():
    k = dr['name'] == key; a = {kk: np.asarray(x)[k] for kk, x in dr.items()}
    e = errs(a, {'G': ('G', 1.0), 'H1': ('H1', v['t_SF']), 'C_full': ('H1', TU)})
    rows27.append(dict(name=key, logRe=float(np.log10(a['re'][0])), logM=float(np.log10(a['ms'][0])), **e))
def slope(sel, key, seed=20261204):
    X = np.column_stack([np.ones(len(sel)), [r['logRe'] for r in sel], [r['logM'] for r in sel]]); y = np.array([r[key] for r in sel])
    b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(seed)
    bs = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0] for i in (rng.integers(0, len(sel), len(sel)) for _ in range(10000))])
    return dict(n=len(sel), b=round(float(b[1]), 3), ci95=np.round(np.percentile(bs[:, 1], [2.5, 97.5]), 3).tolist(), rms=round(float(np.sqrt(np.mean(y ** 2))), 4), mean=round(float(y.mean()), 3))
out = {'check: G here vs score182/183 formula errors': None}
out['new 118 (primary)'] = {k: slope(rows, k) for k in ('G', 'C_full')}
out['new 103 compact'] = {k: slope([r for r in rows if r['sample'] != 'A_UDG'], k) for k in ('G', 'C_full')}
out['paper dwarfs with times (27)'] = {k: slope(rows27, k) for k in ('G', 'H1', 'C_full')}
for k, v in out.items(): print(k, json.dumps(v))
g, c = out['new 118 (primary)']['G'], out['new 118 (primary)']['C_full']
inc = lambda s: s['ci95'][0] <= 0 <= s['ci95'][1]
out['mark'] = ('CORE REMOVES THE PATTERN' if (inc(c) and not inc(g) and c['rms'] - g['rms'] <= 0.02) else
               ('PARTLY' if (c['b'] - g['b'] >= 0.15 and not inc(c)) else 'NO'))
print('mark:', out['mark']); json.dump(dict(out, rows=rows, rows27=rows27), open('t196_core_size/res196.json', 'w'), indent=1)
