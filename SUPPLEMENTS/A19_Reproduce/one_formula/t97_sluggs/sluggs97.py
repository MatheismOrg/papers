"""SA73 T97, 1 December 2026: early types outside the benchmark, at five half-light radii, with masses from globular-cluster
motions (Alabi et al. 2017, MNRAS 468, 3949; SLUGGS). The sample, inputs and scoring rules are those that an outside
analyst (session SO73, T69) wrote down before scoring; this script recomputes them independently from the same input
table. Retrospective: SA73 knew the outside analyst's scores before running this. Under no A19 protocol.
Usage: python3 -I t97_sluggs/sluggs97.py <external_inputs.csv> <out.json>     (run from one_formula/)
Rules (SO73's PRE_SCORE.txt): E, S0 or E/S0; a mass at 5 R_e that is not extrapolated (tracers reach 5 R_e); a stellar
dispersion sigma_e in Cappellari et al. (2013); not in any A19 sample; NGC 720 and NGC 4474 left out (their rows were seen
while the table was read). Stars: the published Kroupa mass in a deprojected Sersic profile, no gas; the stellar pull is
raised by the IMF trend alpha = 10^(0.38 log10(sigma_e/200) - 0.06 + 0.180); the halo rules take the mass on the Chabrier
scale (x 0.61/0.66). Target: g = G M(<5 R_e) / (5 R_e)^2. Error: rms of log10(predicted/observed), one point a galaxy."""
import sys, os, io, csv, re, json, contextlib
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.special import gammainc, gammaincinv
with contextlib.redirect_stdout(io.StringIO()): import final_T62 as F
H = F.P.H; K = H.K; R = F.T; S37 = F.P.S
F.P.B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); TH = np.array([11.339])
def norm(n): return re.sub(r'^(NGC|UGC)0+', r'\1', n)
used = {norm(x['name']) for x in H.etg_rows()} | {norm(x['name']) for x in H.dwarf_rows()} | {norm(x['name']) for x in H.disk_rows(H.disks())}
rows = list(csv.DictReader(open(sys.argv[1]))); keep = []; skip = {}
for r in rows:
    why = []
    if norm(r['name']) in used: why.append('in an A19 sample')
    if r['name'] in ('NGC720', 'NGC4474'): why.append('row seen before scoring')
    if r['morph'] not in ('E', 'S0', 'E/S0'): why.append('morphology')
    if not r['mass'] or float(r['rmax']) < 5: why.append('no mass at 5 R_e within the tracers')
    if not r['sigma_e']: why.append('no sigma_e')
    if why: skip[r['name']] = why
    else: keep.append(r)
name = np.array([r['name'] for r in keep]); re_ = np.array([float(r['re']) for r in keep]); rad = 5 * re_
mk = 10 ** np.array([float(r['lgmass']) for r in keep]); n = np.array([float(r['n']) for r in keep]); sig = np.array([float(r['sigma_e']) for r in keep])
p = 1 - .6097 / n + .05463 / n ** 2; inside = gammainc((3 - p) * n, gammaincinv(2 * n, .5) * 5 ** (1 / n))     # Prugniel and Simien deprojection
unit = H.G / rad ** 2 * H.ACC; gb = unit * mk * inside * 10 ** (.38 * np.log10(sig / 200) - .06 + .180); go = unit * np.array([float(r['mass']) for r in keep])
a = H.arr([dict(kind='ETG_outer', name=q, r=x, gb=b, go=t, ms=m * .61 / .66, mp=m * .61 / .66, re=e, z=0.) for q, x, b, t, m, e in zip(name, rad, gb, go, mk, re_)])
formula = H.gpred(F.P.MODEL, TH, a)
hm = S37.m_exp(a['ms'], a['z'], S37.thresholds(a)); hm = (hm ** 8 + (10. ** S37.LFLOOR) ** 8) ** (1 / 8); c = K.c_dm14(hm, a['z']); rv = (H.G * hm / (100 * H.hz(a['z']) ** 2)) ** (1 / 3)
standard = gb + unit * (1 - H.FB) * hm * H.ff(rad * c / rv) / H.ff(c)
mond = gb / (-np.expm1(-np.sqrt(gb / 1.2e-10)))
E = {'formula': np.log10(formula / go), 'standard_halos': np.log10(standard / go), 'MOND': np.log10(mond / go), 'stars_alone': np.log10(gb / go), 'equal_mix_of_formula_and_standard_halo': np.log10((formula + standard) / 2 / go)}
rms = lambda v: float(np.sqrt(np.mean(v ** 2))); rng = np.random.default_rng(97); ix = rng.integers(0, len(name), (20000, len(name)))
boot = {k: np.sqrt(np.mean(v[ix] ** 2, axis=1)) for k, v in E.items()}
out = dict(galaxies=name.tolist(), N=int(len(name)), left_out=skip, log_error_by_galaxy={k: [round(float(x), 5) for x in v] for k, v in E.items()}, rms={k: round(rms(v), 4) for k, v in E.items()}, mean={k: round(float(v.mean()), 4) for k, v in E.items()},
           formula_minus={k: dict(difference=round(rms(E['formula']) - rms(E[k]), 4), ci95=[round(float(x), 4) for x in np.percentile(boot['formula'] - boot[k], [2.5, 97.5])],
                                   galaxies_formula_closer=int(np.sum(np.abs(E['formula']) < np.abs(E[k])))) for k in ('standard_halos', 'MOND', 'equal_mix_of_formula_and_standard_halo')},
           median_target_error_dex=round(float(np.median([float(r['mass_err']) / float(r['mass']) / np.log(10) for r in keep])), 3),
           logMstar_Kroupa_range=[round(float(np.log10(mk).min()), 2), round(float(np.log10(mk).max()), 2)], radius_kpc_range=[round(float(rad.min()), 1), round(float(rad.max()), 1)])
json.dump(out, open(sys.argv[2], 'w'), indent=1); print(json.dumps(out, indent=1))
