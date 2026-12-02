"""SA73 T88, 1 December 2026: the 16 early types of the benchmark, each model's predicted acceleration at every point.
Two runs, each in its own process, because the formula and the comparison scripts each set up the shared harness:
    PYTHONPATH=. python3 t88_early_types/pred88.py A19       the final formula, on all data with the frozen coefficients
    PYTHONPATH=. python3 t88_early_types/pred88.py MOSTER    standard halos and MOND's relation (compare46.py, Table 8's rows)
A look after the results, under no protocol. Output: t88_early_types/etg_A19.npz, etg_MOSTER.npz, etg_gmond.npy."""
import sys, io, contextlib, numpy as np
which = sys.argv[1]
if which == 'A19':
    with contextlib.redirect_stdout(io.StringIO()): import final_T62 as F
    H = F.P.H; F.P.B.FROZEN["abc"] = np.array([11.7481, 0.8178, -0.7119]); thr = np.array([11.339])
    a = H.arr(H.etg_rows()); g = H.gpred(F.P.MODEL, thr, a)
elif which == 'MOSTER':
    with contextlib.redirect_stdout(io.StringIO()): import compare46 as C
    a = C.IMF['ETG']; g = C.g_lcdm(a); np.save('t88_early_types/etg_gmond.npy', C.g_mond(a))
else: raise SystemExit(__doc__)
out = {k: np.asarray(v) for k, v in a.items() if isinstance(v, np.ndarray) and v.dtype.kind in 'fiu'}
out['name'] = np.asarray(a['name']).astype(str); out['gpred'] = g
np.savez('t88_early_types/etg_%s.npz' % which, **out)
print(which, 'points', len(g), 'galaxies', len(set(out['name'])))
