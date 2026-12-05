"""SA73 T209 (PROTOCOL_T209.txt): medians of the two surface-brightness histograms in Treiber et al. (2025) Figure 9,
bottom left (DESI large and small). Pixel reading only. Usage: python3 -I hist209.py fig.png out.json"""
import sys, json
import numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int); blk = a.max(axis=2) < 90
REF = {'large': (138, 58, 84), 'small': (34, 60, 66)}
MK = {c: np.sqrt(((a - np.array(v)) ** 2).sum(axis=2)) < 50 for c, v in REF.items()}
sub = blk[1080:1560, 100:620]
rows = [1080 + i for i in range(sub.shape[0]) if sub[i].sum() > 300]; cols = [100 + j for j in range(sub.shape[1]) if sub[:, j].sum() > 300]
yb, xl, xr = max(rows), min(cols), max(cols)
ticks = [x for x in range(xl + 3, xr - 2) if blk[yb - 10:yb - 1, x].all()]
print('frame rows', rows, 'cols', cols, 'major ticks', ticks)
tk = []
for x in ticks:
    if tk and x - tk[-1][-1] <= 1: tk[-1].append(x)
    else: tk.append([x])
tx = [float(np.mean(t)) for t in tk]; print('tick centers', tx)
# the 18 tick lies on the left frame (x 124.5), so the inner major ticks are 20, 22, 24 (as the labels under them read)
lab = [20., 22., 24.][:len(tx)]; p = np.polyfit(tx, lab, 1); print('mag per px', p[0], 'fit resid', np.round(np.polyval(p, tx) - lab, 4))
out = {'ticks_px': tx, 'mag_per_px': p[0]}
# baseline: the lowest row of colored line pixels over the outer columns
for c in REF:
    m = MK[c]; ys = {}
    for x in range(xl + 3, xr - 2):
        yy = np.where(m[rows[0] + 3:yb - 2, x])[0] + rows[0] + 3
        if len(yy) and (yy.max() - yy.min()) <= 7: ys[x] = float(yy.mean())
    xs = np.array(sorted(ys)); yv = np.array([ys[x] for x in xs]); base = float(np.percentile(yv, 99))
    xx = np.arange(xs.min(), xs.max() + 1); h = np.clip(base - np.interp(xx, xs, yv), 0, None)
    cum = np.cumsum(h); xm = float(np.interp(0.5 * cum[-1], cum, xx)); mu = float(np.polyval(p, xm))
    q16 = float(np.polyval(p, np.interp(0.16 * cum[-1], cum, xx))); q84 = float(np.polyval(p, np.interp(0.84 * cum[-1], cum, xx)))
    pk = float(np.polyval(p, xx[np.argmax(h)]))
    out[c] = dict(baseline_px=base, n_cols=int(len(xs)), median_mu=round(mu, 3), q16=round(q16, 3), q84=round(q84, 3), peak_mu=round(pk, 3))
    print(c, out[c])
out['delta_mu_large_minus_small'] = round(out['large']['median_mu'] - out['small']['median_mu'], 3)
out['delta_logRe'] = round(out['delta_mu_large_minus_small'] / 5, 3); print('Delta mu', out['delta_mu_large_minus_small'], 'Delta log Re', out['delta_logRe'])
json.dump(out, open(sys.argv[2], 'w'), indent=1)
