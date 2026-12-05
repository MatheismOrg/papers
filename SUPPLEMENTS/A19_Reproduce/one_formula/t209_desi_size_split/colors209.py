"""SA73 T209: list the dominant non-gray colors inside a pixel box of a figure (reads pixels only). Usage:
python3 -I colors209.py fig.png x0 y0 x1 y1"""
import sys
from collections import Counter
from PIL import Image
im = Image.open(sys.argv[1]).convert('RGB'); x0, y0, x1, y1 = map(int, sys.argv[2:6])
c = Counter()
for y in range(y0, y1):
    for x in range(x0, x1):
        r, g, b = im.getpixel((x, y))
        if max(r, g, b) - min(r, g, b) > 25: c[(r // 8 * 8, g // 8 * 8, b // 8 * 8)] += 1
for k, v in c.most_common(12): print(k, v)
