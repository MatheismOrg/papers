"""SA73 T209 (PROTOCOL_T209.txt): digitize Treiber et al. (2025) Figure 9, bottom right (DESI large vs small, NFW halo
masses). Pixel reading only. Search windows were set by eye; every position is refined on the pixels. Caps hidden behind
the other color's marker are given that marker's extent (midpoint, half-range as extra error) and flagged.
Usage: python3 -I digitize209.py fig.png out.json overlay.png"""
import sys, json
import numpy as np
from PIL import Image, ImageDraw
img = Image.open(sys.argv[1]).convert('RGB'); a = np.asarray(img).astype(int)
REF = {'large': (138, 58, 84), 'small': (34, 60, 66)}
def mask(col): return np.sqrt(((a - np.array(REF[col])) ** 2).sum(axis=2)) < 50
MK = {c: mask(c) for c in REF}
X10, DEC = 1362.5, 234.0                      # major ticks: 1e10 at 1362.5 px, 1e11 at 1596.5, 1e12 at 1830.5 (axis209.py)
def lg(x): return 10 + (x - X10) / DEC
def row_of(col, xe, ye):
    m = MK[col]; c = [m[y, int(xe) - 30:int(xe) + 31].sum() for y in range(int(ye) - 6, int(ye) + 7)]; return int(ye) - 6 + int(np.argmax(c))
def vcol(col, xe, y, half, win):
    m = MK[col]; xs = list(range(int(xe) - win, int(xe) + win + 1)); c = [m[y - half:y + half + 1, x].sum() for x in xs]
    best = max(c); top = [x for x, v in zip(xs, c) if v == best]; return float(np.mean(top)), int(best)
# eye windows (x of marker, left cap, right cap; y of the row); None = hidden, with (lo, hi) of the occluding marker
EYE = [
    (1, 'small', 1174, 1601, 1510, 1652), (1, 'large', 1174, 1735, 1695, 1770),
    (2, 'small', 1224, 1649, 1582, 1694), (2, 'large', 1224, 1677, (1639, 1659), 1714),
    (3, 'large', 1273, 1525, 1420, 1599), (3, 'small', 1273, 1552, 1426, 1646),
    (4, 'large', 1322, 1659, 1608, 1706), (4, 'small', 1322, 1681, (1650, 1670), 1739),
    (5, 'large', 1370, 1442, 1368, 1545), (5, 'small', 1370, 1608, 1463, 1694),
    (6, 'large', 1430, 1444, 1368, 1542), (6, 'small', 1430, 1651, 1457, 1815)]
pts = []; dr = ImageDraw.Draw(img)
for rowi, col, ye, xm, xl, xr in EYE:
    y = row_of(col, xm, ye); xc, nc = vcol(col, xm, y, 25, 8)
    rec = dict(row=rowi, sample=col, y_px=y, x_marker=xc, logM=round(lg(xc), 3), marker_votes=nc)
    for side, xe in (('lo', xl), ('hi', xr)):
        if isinstance(xe, tuple):
            x = 0.5 * (xe[0] + xe[1]); rec[side + '_hidden'] = True; rec[side + '_extra_dex'] = round(0.5 * (xe[1] - xe[0]) / DEC, 3)
        else:
            x, v = vcol(col, xe, y, 9, 7); rec[side + '_votes'] = v
        rec['x_' + side] = x; rec['logM_' + side] = round(lg(x), 3)
        dr.line([(x, y - 14), (x, y + 14)], fill=(0, 200, 0), width=1)
    dr.line([(xc, y - 20), (xc, y + 20)], fill=(255, 160, 0), width=1); dr.line([(xc - 6, y), (xc + 6, y)], fill=(255, 160, 0), width=1)
    rec['err_lo'] = round(rec['logM'] - rec['logM_lo'], 3); rec['err_hi'] = round(rec['logM_hi'] - rec['logM'], 3); pts.append(rec)
json.dump(dict(axis=dict(x_1e10=X10, px_per_decade=DEC), points=pts), open(sys.argv[2], 'w'), indent=1)
img.crop((1340, 1090, 1850, 1560)).resize((1020, 940), Image.NEAREST).save(sys.argv[3])
for p in pts: print(p)
