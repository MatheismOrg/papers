"""SA73 T229 LOOK (added after the result; not in the plan): the paper's text also defines the average DM density inside a
sphere of 0.8 kpc; if Table 1 lists that value, the formula's prediction must be taken at 0.8 kpc. Usage (from dmfit/):
PYTHONPATH=. python3 t229_vde_densities/look229_08kpc.py"""
import json
import numpy as np
import importlib.util, sys
spec = importlib.util.spec_from_file_location('s182', 't182_f9_more/score182.py'); P = importlib.util.module_from_spec(spec); sys.modules['s182'] = P; spec.loader.exec_module(P)
H = P.H; R = json.load(open('t229_vde_densities/res229.json'))['rows']; out = []
for r in R:
    m = 10 ** r['logM_halo']; c = r['c']; rv = (H.G * m / (100 * H.hz(0.) ** 2)) ** (1 / 3); R8 = 0.8
    rho = (1 - H.FB) * m * H.ff(R8 * c / rv) / H.ff(c) / (4 / 3 * np.pi * R8 ** 3); out.append(dict(galaxy=r['galaxy'], log_rho_formula_08=round(float(np.log10(rho)), 3), e_formula_08=round(r['log_rho_obs'] - float(np.log10(rho)), 3)))
e = np.array([o['e_formula_08'] for o in out]); s = dict(mean=round(float(e.mean()), 3), rms=round(float(np.sqrt(np.mean(e ** 2))), 3))
print(out); print(s); json.dump(dict(summary=s, rows=out), open('t229_vde_densities/look229_08kpc.json', 'w'), indent=1)
