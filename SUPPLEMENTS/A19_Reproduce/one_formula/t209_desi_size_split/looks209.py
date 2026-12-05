"""SA73 T209 looks (not scored): DES color split (blue minus red) and DES surface-brightness split (high minus low) from
digitized209_looks.json, with each point's stellar mass read from its row (y axis calibrated on the major ticks of the
panel's left frame). Usage: python3 -I looks209.py fig.png digitized209_looks.json res209.json out.json"""
import sys, json
import numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int); blk = a.max(axis=2) < 90
L = json.load(open(sys.argv[2])); R = json.load(open(sys.argv[3])); out = {}
for pn, (y0, y1), pair in (('color', (19, 468), ('blue', 'red')), ('sb', (557, 1006), ('high', 'low'))):
    tk = [y for y in range(y0 + 3, y1 - 2) if blk[y, 1353:1363].all()]
    g = []
    for y in tk:
        if g and y - g[-1][-1] <= 1: g[-1].append(y)
        else: g.append([y])
    ty = [float(np.mean(t)) for t in g]            # major ticks from top: 1e10, 1e9, 1e8
    p = np.polyfit(ty, [10., 9., 8.][:len(ty)], 1)
    pts = L[pn]; rows = []
    for b in sorted({q['bin'] for q in pts}):
        A = [q for q in pts if q['bin'] == b and q['sample'] == pair[0]][0]; B = [q for q in pts if q['bin'] == b and q['sample'] == pair[1]][0]
        ea = 0.5 * (A['err_lo'] + A['err_hi']); eb = 0.5 * (B['err_lo'] + B['err_hi'])
        rows.append(dict(bin=b, logMstar_a=round(float(np.polyval(p, A['y_px'])), 2), logMstar_b=round(float(np.polyval(p, B['y_px'])), 2),
                         d=round(A['logM'] - B['logM'], 3), err=round(float(np.hypot(ea, eb)), 3)))
    d = np.array([r['d'] for r in rows]); e = np.array([r['err'] for r in rows]); w = 1 / e ** 2
    dm = np.array([r['logMstar_a'] - r['logMstar_b'] for r in rows])
    res = dict(pair=f'{pair[0]} minus {pair[1]}', y_ticks_px=ty, rows=rows, mean_d=round(float((w * d).sum() / w.sum()), 3), E=round(float(w.sum() ** -0.5), 3),
               mean_dlogMstar=round(float((w * dm).sum() / w.sum()), 3))
    if pn == 'sb':
        dp = np.array([r['d_pred'] for r in R['primary (+0.14 dex to SPARC scale)']['rows']])[::-1]    # bins low to high mass
        res['formula_d_pred_same_delta'] = round(float((w * dp[:len(d)]).sum() / w.sum()), 3)
    out[pn] = res; print(pn, json.dumps({k: v for k, v in res.items() if k != 'rows'})); [print('   ', r) for r in rows]
json.dump(out, open(sys.argv[4], 'w'), indent=1)
