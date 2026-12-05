"""SA73 T209 looks (not scored): digitize Treiber et al. (2025) Figure 9 top right (DES red vs blue) and middle right (DES
low vs high surface brightness). Same method as digitize209.py (eye windows, pixel refinement, hidden caps flagged).
Usage: python3 -I digitize209b.py fig.png out.json overlay_prefix"""
import sys, json
import numpy as np
from PIL import Image, ImageDraw
img = Image.open(sys.argv[1]).convert('RGB'); a = np.asarray(img).astype(int)
X10, DEC = 1362.5, 234.0
def lg(x): return 10 + (x - X10) / DEC
PANELS = {
 'color': dict(ref={'red': (176, 64, 72), 'blue': (24, 88, 176)}, tol=50, box=(1340, 10, 1850, 480), eye=[
    (1, 'red', 335, 1440, 1375, 1524), (1, 'blue', 355, 1441, 1375, 1521),
    (2, 'blue', 297, 1555, 1505, 1596), (2, 'red', 280, 1582, 1552, 1615),
    (3, 'red', 231, 1605, 1576, 1631), (3, 'blue', 250, 1639, 1608, 1667),
    (4, 'blue', 200, 1695, 1672, 1714), (4, 'red', 185, 1722, 1701, 1742),
    (5, 'blue', 156, 1718, 1688, 1738), (5, 'red', 137, 1741, 1721, 1761),
    (6, 'blue', 115, 1761, 1738, 1784), (6, 'red', 86, 1780, 1760, 1799)]),
 'sb': dict(ref={'low': (136, 56, 80), 'high': (72, 56, 80)}, tol=30, box=(1340, 550, 1850, 1020), eye=[
    (1, 'low', 882, 1415, 1364, 1491), (1, 'high', 884, 1482, 1396, 1550),
    (2, 'low', 830, 1572, 1539, 1612), (2, 'high', 826, 1588, 1545, 1629),
    (3, 'low', 779, 1596, 1563, (1622, 1639)), (3, 'high', 779, 1630, (1587, 1605), 1661),
    (4, 'low', 731, 1710, 1687, 1733), (4, 'high', 732, 1718, 1699, 1738),
    (5, 'low', 689, 1690, 1670, 1726), (5, 'high', 682, 1749, 1727, 1768),
    (6, 'high', 639, 1749, 1726, 1770), (6, 'low', 641, 1783, 1764, 1803)])}
out = {}
for pn, P in PANELS.items():
    MK = {c: np.sqrt(((a - np.array(v)) ** 2).sum(axis=2)) < P['tol'] for c, v in P['ref'].items()}
    def row_of(col, xe, ye):
        m = MK[col]; c = [m[y, int(xe) - 20:int(xe) + 21].sum() for y in range(int(ye) - 6, int(ye) + 7)]; return int(ye) - 6 + int(np.argmax(c))
    def vcol(col, xe, y, half, win):
        m = MK[col]; xs = list(range(int(xe) - win, int(xe) + win + 1)); c = [m[y - half:y + half + 1, x].sum() for x in xs]
        best = max(c); top = [x for x, v in zip(xs, c) if v == best]; return float(np.mean(top)), int(best)
    im2 = img.copy(); dr = ImageDraw.Draw(im2); pts = []
    for b, col, ye, xm, xl, xr in P['eye']:
        y = row_of(col, xm, ye); xc, nc = vcol(col, xm, y, 20, 6)
        rec = dict(bin=b, sample=col, y_px=y, x_marker=xc, logM=round(lg(xc), 3), marker_votes=nc)
        for side, xe in (('lo', xl), ('hi', xr)):
            if isinstance(xe, tuple):
                x = 0.5 * (xe[0] + xe[1]); rec[side + '_hidden'] = True; rec[side + '_extra_dex'] = round(0.5 * (xe[1] - xe[0]) / DEC, 3)
            else:
                x, v = vcol(col, xe, y, 8, 5); rec[side + '_votes'] = v
            rec['x_' + side] = x; rec['logM_' + side] = round(lg(x), 3); dr.line([(x, y - 12), (x, y + 12)], fill=(0, 200, 0), width=1)
        dr.line([(xc, y - 16), (xc, y + 16)], fill=(255, 160, 0), width=1); dr.line([(xc - 6, y), (xc + 6, y)], fill=(255, 160, 0), width=1)
        rec['err_lo'] = round(rec['logM'] - rec['logM_lo'], 3); rec['err_hi'] = round(rec['logM_hi'] - rec['logM'], 3); pts.append(rec)
    out[pn] = pts; im2.crop(P['box']).resize((1020, 940), Image.NEAREST).save(sys.argv[3] + pn + '.png')
    for p in pts: print(pn, {k: p[k] for k in ('bin', 'sample', 'logM', 'err_lo', 'err_hi', 'marker_votes')}, {k: v for k, v in p.items() if k.endswith('votes') and k != 'marker_votes'})
json.dump(out, open(sys.argv[2], 'w'), indent=1)
