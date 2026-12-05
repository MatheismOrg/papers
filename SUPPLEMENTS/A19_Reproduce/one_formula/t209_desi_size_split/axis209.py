"""SA73 T209: find the bottom-right panel's frame and major x ticks (pixel reading only). Usage: python3 -I axis209.py fig.png"""
import sys
import numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int); blk = (a.max(axis=2) < 90)
sub = blk[1080:1560, 1330:1850]
rows = [1080 + i for i in range(sub.shape[0]) if sub[i].sum() > 300]; cols = [1330 + j for j in range(sub.shape[1]) if sub[:, j].sum() > 300]
print('frame rows', rows, 'frame cols', cols)
yb = max(rows); xl, xr = min(cols), max(cols)
for L in (4, 8, 12, 16):
    t = [x for x in range(xl, xr + 1) if blk[yb - L - 2:yb - 1, x].all()]
    print('ticks of length >=', L, ':', t)
