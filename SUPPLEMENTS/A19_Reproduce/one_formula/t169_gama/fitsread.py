"""Minimal reader for the first binary-table extension of a FITS file (no astropy). Returns a numpy record array."""
import re, numpy as np
def _header(f):
    cards = []
    while True:
        blk = f.read(2880)
        if len(blk) < 2880: raise ValueError('truncated header')
        for i in range(36):
            c = blk[80 * i: 80 * (i + 1)].decode('ascii', 'replace'); cards.append(c)
            if c.startswith('END') and c[3:].strip() == '': return cards
def _val(cards, key):
    for c in cards:
        if c[:8].strip() == key and c[8:10] == '= ':
            v = c[10:].split('/')[0].strip()
            return v.strip("'").strip() if v.startswith("'") else (int(v) if re.fullmatch(r'[-+]?\d+', v) else v)
    return None
def read_table(path, columns=None):
    with open(path, 'rb') as f:
        h0 = _header(f); n0 = 1
        for k in range(1, (_val(h0, 'NAXIS') or 0) + 1): n0 *= _val(h0, 'NAXIS%d' % k)
        if (_val(h0, 'NAXIS') or 0) > 0: f.seek(((n0 * abs(_val(h0, 'BITPIX')) // 8 + 2879) // 2880) * 2880, 1)
        h = _header(f); nb, nr, nf = _val(h, 'NAXIS1'), _val(h, 'NAXIS2'), _val(h, 'TFIELDS')
        MAP = {'L': 'i1', 'B': 'u1', 'I': '>i2', 'J': '>i4', 'K': '>i8', 'E': '>f4', 'D': '>f8'}
        names, fmts = [], []
        for i in range(1, nf + 1):
            t = _val(h, 'TFORM%d' % i).strip(); m = re.fullmatch(r'(\d*)([A-Z])', t); r, code = int(m.group(1) or 1), m.group(2)
            names.append(_val(h, 'TTYPE%d' % i).strip()); fmts.append(('S%d' % r) if code == 'A' else ((r,) and (MAP[code] if r == 1 else '(%d,)%s' % (r, MAP[code]))))
        dt = np.dtype({'names': names, 'formats': fmts}); assert dt.itemsize == nb, (dt.itemsize, nb)
        data = np.frombuffer(f.read(nb * nr), dtype=dt, count=nr)
    if columns: return {c: np.asarray(data[c]).astype(data[c].dtype.newbyteorder('=')) if data[c].dtype.kind in 'iuf' else data[c] for c in columns}
    return data
