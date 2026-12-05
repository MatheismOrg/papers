"""SA73 T218 (PROTOCOL_T218.txt, a look): STASH-2's two changes taken apart on the Milky Way (T215's inputs).
Usage (from dmfit/): PYTHONPATH=. python3 t218_stash2_parts/mwparts218.py"""
import sys, json, types, io, contextlib
import numpy as np
src = open('t215_stash2_mw/mw215.py').read(); src = src[:src.index('out = {}')]     # definitions only (T200 runs inside, rewriting res200.json identically)
W = types.ModuleType('mw215'); W.__dict__['__file__'] = 't215_stash2_mw/mw215.py'
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, 't215_stash2_mw/mw215.py', 'exec'), W.__dict__)
H, TH, G43 = W.H, W.TH, W.G43; out = {}
for lab, (R, V) in W.W.curves().items():
    gb, g1, a = W.W.model(R); go = V ** 2 / R * H.ACC; thr = W.M.S.thresholds(a); gt = W.gate(a['ms'], a['mp'], a['re'], thr); res = {}
    for nm, dm, fc in (('STASH', None, None), ('STASH-2', -0.1495, 1.15), ('mass factor only', -0.1495, 1.0), ('concentration factor only', 0.0, 1.15)):
        if dm is None: gm = g1
        else:
            W.DM = dm; a2 = dict(a); a2['fac'] = fc ** gt; W.ON['on'] = True
            try: gm = H.gpred('MOGF0IESBC', TH, a2)
            finally: W.ON['on'] = False; W.DM = -0.1495
        vm = np.sqrt(gm / H.ACC * R)
        res[nm] = dict(rms_all=round(float(np.sqrt(np.mean(np.log10(go / gm) ** 2))), 4), v_ratio_in15=round(float(np.mean((vm / V)[R <= 15])), 3), v_ratio_out15=round(float(np.mean((vm / V)[R > 15])), 3))
    out[lab] = res; print(lab, json.dumps(res))
json.dump(out, open('t218_stash2_parts/res218_mw.json', 'w'), indent=1)
