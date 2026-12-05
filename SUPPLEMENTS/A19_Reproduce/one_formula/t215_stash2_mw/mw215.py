"""SA73 T215 (PROTOCOL_T215.txt): the frozen STASH-2 candidate on the Milky Way's rotation curve (T200's inputs), beside
STASH. Usage (from dmfit/): PYTHONPATH=. python3 t215_stash2_mw/mw215.py"""
import json, importlib.util, io, contextlib, sys
import numpy as np
spec = importlib.util.spec_from_file_location('mw200', 't200_milkyway/mw200.py')
W = importlib.util.module_from_spec(spec); sys.modules['mw200'] = W
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(W)          # T200 exactly (rewrites res200.json identically)
M = W.M; H = W.H; T61 = W.T61; TH = W.TH; G43 = M.M61.G43
DM, FC = -0.1495, 1.15                  # FREEZE_STASH2.txt
_mass = G43.mass; ON = {'on': False}
def gate(ms, mp, re, thr):
    q = np.where(np.asarray(thr) > 0, 1., G43.Z.switch('MOG', TH, ms, mp, re)); return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - q)
def mass2(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr); return m * 10 ** (DM * gate(ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass2
out = {}
for lab, (R, V) in W.curves().items():
    gb, g1, a = W.model(R)                                     # STASH (T200)
    thr = M.S.thresholds(a); gt = gate(a['ms'], a['mp'], a['re'], thr); a2 = dict(a); a2['fac'] = FC ** gt
    ON['on'] = True
    try:
        g2 = H.gpred('MOGF0IESBC', TH, a2)
        m2 = float(np.atleast_1d(G43.mass(TH, a['ms'][:1], a['mp'][:1], a['re'][:1], a['z'][:1], thr if np.ndim(thr) == 0 else np.asarray(thr)[:1]))[0])
    finally: ON['on'] = False
    w = float(np.atleast_1d(T61.gl(a['ms'][:1], a['mp'][:1], a['re'][:1], thr if np.ndim(thr) == 0 else np.asarray(thr)[:1]))[0]); m2 *= 10 ** (T61.U['t'] * w)
    go = V ** 2 / R * H.ACC; res = dict(n=len(R), gate=round(float(np.atleast_1d(gt)[0]), 5), stash2_halo_logM=round(float(np.log10(m2)), 3))
    for nm, gm in (('STASH', g1), ('STASH-2', g2)):
        vm = np.sqrt(gm / H.ACC * R); r = {}
        for part, k in (('inside 15 kpc', R <= 15), ('beyond 15 kpc', R > 15), ('all', R > 0)):
            r[part] = dict(n=int(k.sum()), mean_vmodel_over_vobs=round(float(np.mean(vm[k] / V[k])), 3), rms_log_g=round(float(np.sqrt(np.mean(np.log10(go[k] / gm[k]) ** 2))), 4),
                           mean_log_g=round(float(np.mean(np.log10(go[k] / gm[k]))), 3))
        r['v_model_first_last'] = [round(float(vm[0]), 1), round(float(vm[-1]), 1)]; res[nm] = r
    d = res['STASH-2']['all']['rms_log_g'] - res['STASH']['all']['rms_log_g']; res['mark'] = 'STASH-2 better' if d < -0.005 else ('STASH-2 worse' if d > 0.005 else 'tied')
    out[lab] = res; print(lab, json.dumps(res))
json.dump(out, open('t215_stash2_mw/res215.json', 'w'), indent=1)
