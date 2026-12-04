"""Minimal FITS reader for a binary-table extension chosen by EXTNAME (no astropy). Scalar and fixed-length array columns."""
import re, numpy as np
def _header(f):
    cards = []
    while True:
        blk = f.read(2880)
        if len(blk) < 2880: return None
        for i in range(36):
            c = blk[80 * i: 80 * (i + 1)].decode('ascii', 'replace'); cards.append(c)
            if c.startswith('END') and c[3:].strip() == '': return cards
def _val(cards, key):
    for c in cards:
        if c[:8].strip() == key and c[8:10] == '= ':
            v = c[10:].split('/')[0].strip()
            return v.strip("'").strip() if v.startswith("'") else (int(v) if re.fullmatch(r'[-+]?\d+', v) else v)
    return None
def _datasize(h):
    n = 1; nax = _val(h, 'NAXIS') or 0
    if nax == 0: return 0
    for k in range(1, nax + 1): n *= _val(h, 'NAXIS%d' % k)
    n = (n + (_val(h, 'PCOUNT') or 0)) * abs(_val(h, 'BITPIX')) // 8
    return ((n + 2879) // 2880) * 2880
def list_ext(path):
    out = []
    with open(path, 'rb') as f:
        while True:
            h = _header(f)
            if h is None: break
            out.append((_val(h, 'EXTNAME'), _val(h, 'NAXIS2'))); f.seek(_datasize(h), 1)
    return out
def read_ext(path, extname, columns):
    MAP = {'L': 'i1', 'B': 'u1', 'I': '>i2', 'J': '>i4', 'K': '>i8', 'E': '>f4', 'D': '>f8'}
    with open(path, 'rb') as f:
        while True:
            h = _header(f)
            if h is None: raise KeyError(extname)
            if _val(h, 'EXTNAME') == extname: break
            f.seek(_datasize(h), 1)
        nb, nr, nf = _val(h, 'NAXIS1'), _val(h, 'NAXIS2'), _val(h, 'TFIELDS'); names, fmts = [], []
        for i in range(1, nf + 1):
            t = str(_val(h, 'TFORM%d' % i)).strip(); m = re.fullmatch(r'(\d*)([A-Z])', t); r, code = int(m.group(1) or 1), m.group(2)
            names.append(str(_val(h, 'TTYPE%d' % i)).strip()); fmts.append(('S%d' % r) if code == 'A' else (MAP[code] if r == 1 else '(%d,)%s' % (r, MAP[code])))
        dt = np.dtype({'names': names, 'formats': fmts}); assert dt.itemsize == nb, (dt.itemsize, nb)
        data = np.frombuffer(f.read(nb * nr), dtype=dt, count=nr)
    return {c: data[c] for c in columns}
