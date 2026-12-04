"""SA73 T135: independent checks of SO78 T1945 (Bonferroni), T1946 (power) and T1892 tracer-disk derivatives."""
import json, numpy as np
from scipy.stats import norm
from scipy.integrate import quad
from scipy.optimize import brentq
out = {}
blue = [(9.308, .13, .30), (9.730, .32, .35), (10.230, .53, .40), (10.634, .22, .42)]
t132 = [0.025, 0.035, 0.128, 0.328]
def bonf(pred):
    z = [abs(m - p) / s for (_, m, s), p in zip(blue, pred)]; k = int(np.argmax(z))
    return dict(max_abs_z=round(z[k], 3), bin=k + 1, p_bonferroni=round(min(1., 4 * 2 * norm.sf(z[k])), 4))
out['T1945'] = {'-0.6': bonf([-.6] * 4), 'zero': bonf([0.] * 4), 'T132': bonf(t132)}
def power(true, null, se): d = (true - null) / se; return float(norm.cdf(d - 1.96) + norm.cdf(-d - 1.96))
out['T1946'] = dict(power_vs_minus0p6=[round(power(t, -.6, .15), 4) for t in t132], power_vs_zero=[round(power(t, 0., .15), 4) for t in t132],
                    se_80pct_vs_zero=[round(abs(t) / (1.96 + norm.ppf(.8)), 4) for t in t132])
# T1892 tracer case (m_d = 0): c = 10, R_d/R_200 = 0.015, gamma = -0.101; direct finite differences, own code
F = lambda x: np.log1p(x) - x / (1 + x)
def j_of(Rd, M, c0=10., R0=1., M0=1., gam=-0.101, tmax=np.inf):
    R200 = R0 * (M / M0) ** (1 / 3); c = c0 * (M / M0) ** gam
    V = lambda r: np.sqrt(M * F(c * r / R200) / (r * F(c)))          # G = 1
    return Rd * quad(lambda t: t * t * np.exp(-t) * V(t * Rd), 0, tmax, limit=200)[0]
for tmax in (np.inf, 8.):
    Rd0 = .015; j0 = j_of(Rd0, 1., tmax=tmax); e = 1e-4
    spin = 1 / ((np.log(j_of(Rd0 * (1 + e), 1., tmax=tmax)) - np.log(j_of(Rd0 * (1 - e), 1., tmax=tmax))) / (np.log(1 + e) - np.log(1 - e)))
    def Rd_at(M, jt): return brentq(lambda r: j_of(r, M, tmax=tmax) - jt, 1e-4, 1.)
    fixed_j = (np.log(Rd_at(1 + e, j0)) - np.log(Rd_at(1 - e, j0))) / (np.log(1 + e) - np.log(1 - e))
    fixed_spin = (np.log(Rd_at(1 + e, j0 * (1 + e) ** (2 / 3))) - np.log(Rd_at(1 - e, j0 * (1 - e) ** (2 / 3)))) / (np.log(1 + e) - np.log(1 - e))
    out['T1892_tracer_' + ('full' if tmax == np.inf else '8Rd')] = dict(spin_response=round(spin, 4), fixed_j_mass_slope=round(fixed_j, 4), fixed_spin_mass_slope=round(fixed_spin, 4))
print(json.dumps(out, indent=1)); json.dump(out, open('res135_referee.json', 'w'), indent=1)
