"""SA73 T245 (PROTOCOL_T245.txt): T178's late-type line scores at the direct-ladder steps. Usage (from dmfit/):
PYTHONPATH=.:t136_size_packing python3 t245_t178_direct/line245.py"""
import json, io, contextlib
src = open('t178_disk_line/line178.py').read(); src = src[:src.index('res = {}')]
N = {'__name__': 's178'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 't178_disk_line/line178.py', 'exec'), N)
out = {}
for lab, s in (('SPARC scale +0.177 (T178 reproduced)', 0.177), ('direct, elpetro route +0.062', 0.062), ('direct, Sersic route +0.068', 0.068)):
    N['SPARC'] = s; rows = N['late_scores']('own'); best = min(rows, key=lambda x: x['late'])
    out[lab] = dict(rows=rows, best=best, marks={'2_own_best_le_40': bool(best['late'] <= 40), '3_own_best_inside_range': bool(best['F'] < 1.4)})
    print(lab, [r['late'] for r in rows], 'best', best, flush=True)
json.dump(out, open('t245_t178_direct/res245.json', 'w'), indent=1)
