"""SA73 T202 (PROTOCOL_T202.txt): X-COP accelerations with the gas step's halo. Usage (from dmfit/): PYTHONPATH=. python3 t202_step_accel/accel202.py"""
import sys, json, io, contextlib, importlib.util
import numpy as np
spec = importlib.util.spec_from_file_location('s198', 't198_f3_xcop/score198.py'); S = importlib.util.module_from_spec(spec); sys.modules['s198'] = S
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(S)
H = S.H; K = S.K; num = S.num
rr, meta = S.rows(0.8, True); a = H.arr(rr); e_out = []
for i, m in enumerate(meta):
    name = m['name']; e = S.ET[name]; z = num(e[1]); M500 = num(e[7]) * 1e14; R500 = num(e[6]) * 1e3; fg = num(S.EG[name][3])
    ms = 10 ** m['logMstar']; aH = m['Re_kpc'] / 1.8153
    mb500 = fg * M500 * float(S.F(500. / R500)) + ms * 500. ** 2 / (500. + aH) ** 2; M200 = 10 ** 1.606 * mb500
    c = K.c_dm14(M200, z); rv = (H.G * M200 / (100 * H.hz(z) ** 2)) ** (1 / 3)
    for j in range(4):
        k = 4 * i + j; r = a['r'][k]
        g = a['gb'][k] + H.G * (1 - H.FB) * M200 * H.ff(r * c / rv) / H.ff(c) / r ** 2 * H.ACC
        e_out.append(float(np.log10(a['go'][k] / g)))
e = np.array(e_out); off, err = float(e.mean()), float(np.sqrt(np.mean(e ** 2)))
mark = 'HOLDS' if (abs(off) <= 0.05 and err < 0.13) else ('FAILS' if (abs(off) > 0.10 or err > 0.16) else 'NOT DECIDED')
t198 = json.load(open('t198_f3_xcop/res198.json'))['primary (M/L_K 0.8, gas counted)']['scores']
out = dict(gas_step=dict(offset=round(off, 4), error=round(err, 4), mark=mark), t198_formula=t198['formula'], t198_standard=t198['standard halos'],
           per_cluster={m['name']: [round(x, 3) for x in e[4 * i:4 * i + 4]] for i, m in enumerate(meta)})
print(json.dumps({k: v for k, v in out.items() if k != 'per_cluster'})); [print('  ', k, v) for k, v in out['per_cluster'].items()]
json.dump(out, open('t202_step_accel/res202.json', 'w'), indent=1)
