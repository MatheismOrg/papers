"""SA73 T218 (PROTOCOL_T218.txt, a look): STASH-2's two changes taken apart on Iorio et al.'s outside dwarfs (T216's
data and method). Usage (from dmfit/): PYTHONPATH=.:t59_outside python3 t218_stash2_parts/parts218.py t59_outside"""
import sys, json, importlib.util, io, contextlib
import numpy as np
import types
src = open('t216_stash2_iorio/iorio216.py').read(); src = src[:src.index("test = [n for n, g in gal.items()")]   # definitions only: no scoring, no file written
I = types.ModuleType('i216'); I.__dict__['__file__'] = 't216_stash2_iorio/iorio216.py'; sys.argv = [sys.argv[0], sys.argv[1]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 't216_stash2_iorio/iorio216.py', 'exec'), I.__dict__)
M, H, C, th = I.M, I.H, I.C, I.th
a = I.rows([n for n, g in I.gal.items() if g['sparc'] is None], 9.)
def g_variant(dm, fc):
    I.DM, I.FC = dm, fc; g, _ = I.g_stash2(a); I.DM, I.FC = -0.1495, 1.15; return g
I.B.FROZEN['abc'] = I.ABC; M.U['t'], M.U['k'] = I.TK
e = {'STASH': np.log10(a['go'] / H.gpred('MOGF0IESBC', th, a)), 'STASH-2': np.log10(a['go'] / g_variant(-0.1495, 1.15)),
     'mass factor only': np.log10(a['go'] / g_variant(-0.1495, 1.0)), 'concentration factor only': np.log10(a['go'] / g_variant(0.0, 1.15)), 'MOND': np.log10(a['go'] / C.g_mond(a))}
un, gi = np.unique(a['name'], return_inverse=True); ct = np.bincount(gi); f = {m: np.bincount(gi, v ** 2) / ct for m, v in e.items()}
rng = np.random.default_rng(2180); idx = rng.integers(0, len(un), (10000, len(un))); out = dict(galaxies=len(un), points=int(len(gi)))
for m in e:
    o = dict(rms=round(float(np.sqrt(f[m].mean())), 4), mean=round(float(e[m].mean()), 3))
    if m not in ('STASH', 'MOND'):
        dd = np.sqrt(f[m][idx].mean(1)) - np.sqrt(f['STASH'][idx].mean(1)); r95 = np.percentile(dd, [2.5, 97.5])
        o.update(minus_STASH=round(float(o['rms'] - np.sqrt(f['STASH'].mean())), 4), boot95=np.round(r95, 4).tolist(), n_higher=int(np.sum(f[m] > f['STASH'])),
                 rule='better' if r95[1] < 0 else ('worse' if r95[0] > 0 else 'tied'))
    out[m] = o; print('%-26s' % m, o)
json.dump(out, open('t218_stash2_parts/res218.json', 'w'), indent=1)
