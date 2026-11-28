"""
rfc_core.py - core routines for the rapid-flash (RFC) sign study
Author: Kamran Babaei

General two-parameter cubic EOS  P = RT/(v-b) - a/((v+d1 b)(v+d2 b)), all k_ij = 0.
Units: P [MPa], T [K], R = 0.0083144 MPa m3/(kmol K)  (as in the course code).

Fugacity-coefficient routes
  lnphi_standard : full-mixture expression (Danesh E4.5 / Michelsen Eq. 7)
  lnphi_rapid    : q0 + q_alpha*alpha_i + q_beta*b_i  with
                   q_beta = (1/b)(Pv/RT-1) + sign*(alpha/2b)*q_alpha
                   sign = -1 : corrected (this work)
                   sign = +1 : as printed in Michelsen (1986) Eq. 13c / Danesh (1998) Eq. 5.15
"""
import math
import os
import numpy as np
from scipy.optimize import brentq

R = 0.0083144
S2 = math.sqrt(2.0)
NAMES = ['Methane', 'Ethane', 'Propane', 'i-Butane', 'n-Butane',
         'i-Pentane', 'n-Pentane', 'Hexane', 'Heptane plus']

EOS = {
    # course-code parameterisation of Peng-Robinson (m(w) cubic form)
    'PR':   dict(d1=1 + S2, d2=1 - S2, OA=0.457235, OB=0.077796,
                 m=lambda w: 0.3796 + 1.485 * w - 0.1644 * w**2 + 0.01667 * w**3),
    # original Peng-Robinson (1976) constants - used for the library cross-check
    'PR76': dict(d1=1 + S2, d2=1 - S2, OA=0.45724, OB=0.07780,
                 m=lambda w: 0.37464 + 1.54226 * w - 0.26992 * w**2),
    # constants and kappa switch exactly as used by the open-source 'thermo' library (validation only)
    'PR_T': dict(d1=1 + S2, d2=1 - S2, OA=0.457235528921382, OB=0.0777960739038885,
                 m=lambda w: (0.37464 + 1.54226 * w - 0.26992 * w**2) if w <= 0.491
                 else (0.379642 + 1.48503 * w - 0.164423 * w**2 + 0.016666 * w**3)),
    'SRK':  dict(d1=1.0, d2=0.0, OA=0.42748, OB=0.08664,
                 m=lambda w: 0.480 + 1.574 * w - 0.176 * w**2),
}


# ------------------------------------------------------------------ component data
def heptane_plus(Mw, SG):
    """Riazi-Daubert Tc, Pc, Tb and Edmister omega (as in the course code)."""
    Tc = 3.0800E+02 * math.exp(-1.3478E-04 * Mw - 0.61641 * SG) * Mw**0.2998 * SG**1.0555
    Pc = 3.1166E+02 * math.exp(-1.8078E-03 * Mw - 0.30840 * SG) * Mw**(-0.8063) * SG**1.6015
    Tb = 3.7659E+00 * math.exp(3.7741E-03 * Mw + 2.984036 * SG - 4.2529E-03 * Mw * SG) \
        * Mw**0.401673 * SG**(-1.58262)
    w = (3.0 / 7.0 * math.log10(Pc / 0.10135) / (Tc / Tb - 1.0)) - 1.0
    return Tc, Pc, w


def load_components(Mw_c7, SG_c7, xlsx=None):
    import pandas as pd
    xlsx = xlsx or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'RFC.xlsx')
    df = pd.read_excel(xlsx)
    feats = ['Mw', 'Tb', 'Tc', 'Pc', 'vc', 'zc', 'w', 'ZRA', 'Sp.Gr', 'SE']
    comps = {}
    for i, name in enumerate(df[df.columns[0]]):
        row = {feats[j]: df[c][i] for j, c in enumerate(df.columns[1:])}
        comps[name] = dict(Tc=float(row['Tc']), Pc=float(row['Pc']), w=float(row['w']))
    Tc, Pc, w = heptane_plus(Mw_c7, SG_c7)
    comps['Heptane plus'] = dict(Tc=Tc, Pc=Pc, w=w)
    return comps


def eos_parameters(eos, comps, T):
    e = EOS[eos]
    b, alpha = [], []
    for n in NAMES:
        c = comps[n]
        ac = e['OA'] * R**2 * c['Tc']**2 / c['Pc']
        a_i = ac * (1.0 + e['m'](c['w']) * (1.0 - math.sqrt(T / c['Tc'])))**2
        b.append(e['OB'] * R * c['Tc'] / c['Pc'])
        alpha.append(math.sqrt(a_i))
    return np.array(b), np.array(alpha)


# ------------------------------------------------------------------ EOS helpers
def z_roots(eos, A, B):
    e = EOS[eos]; d1, d2 = e['d1'], e['d2']
    c2 = (d1 + d2 - 1.0) * B - 1.0
    c1 = A + (d1 * d2 - d1 - d2) * B**2 - (d1 + d2) * B
    c0 = -(A * B + d1 * d2 * B**2 * (B + 1.0))
    r = np.roots([1.0, c2, c1, c0])
    r = np.sort(r[np.abs(r.imag) < 1e-9].real)
    return r[r > B]


def AB(am, bm, T, P):
    return am**2 * P / (R * T)**2, bm * P / (R * T)


def liquid_z(eos, A, B):
    return z_roots(eos, A, B)[0]


def vapour_z(eos, A, B):
    return z_roots(eos, A, B)[-1]


# ------------------------------------------------------------------ fugacity coefficients
def lnphi_standard(eos, Z, alpha_m, b_m, alpha_i, b_i, T, P):
    e = EOS[eos]; d1, d2 = e['d1'], e['d2']
    a_m = alpha_m**2
    A, B = a_m * P / (R * T)**2, b_m * P / (R * T)
    ai_prime = alpha_i * alpha_m
    return (b_i / b_m * (Z - 1.0) - math.log(Z - B)
            - A / (B * (d1 - d2)) * (2.0 * ai_prime / a_m - b_i / b_m)
            * math.log((Z + d1 * B) / (Z + d2 * B)))


def lnphi_rapid(eos, Z, alpha_m, b_m, alpha_i, b_i, T, P, sign):
    e = EOS[eos]; d1, d2 = e['d1'], e['d2']
    v = Z * R * T / P
    q0 = -math.log(P * (v - b_m) / (R * T))
    q_a = -2.0 * alpha_m / (b_m * R * T * (d1 - d2)) * math.log((v + d1 * b_m) / (v + d2 * b_m))
    q_b = (P * v / (R * T) - 1.0) / b_m + sign * alpha_m / (2.0 * b_m) * q_a
    return q0 + q_a * alpha_i + q_b * b_i


def delta_lnphi_closed_form(eos, Z, alpha_m, b_m, b_i, T, P):
    """Analytical error of the printed sign:  ln phi(+) - ln phi(-) = (alpha/b) q_alpha b_i
       = -(b_i/b) * 2A/((d1-d2)B) * ln[(Z+d1 B)/(Z+d2 B)]."""
    e = EOS[eos]; d1, d2 = e['d1'], e['d2']
    A, B = AB(alpha_m, b_m, T, P)
    return -(b_i / b_m) * 2.0 * A / ((d1 - d2) * B) * math.log((Z + d1 * B) / (Z + d2 * B))


# ------------------------------------------------------------------ flash
def wilson_K(comps, T, P):
    return np.array([comps[n]['Pc'] / P * math.exp(5.37 * (1 + comps[n]['w']) * (1 - comps[n]['Tc'] / T))
                     for n in NAMES])


def rachford_rice(z, K):
    present = z > 0
    Kp = K[present]
    if Kp.max() <= 1.0 or Kp.min() >= 1.0:
        return None
    lo, hi = 1.0 / (1.0 - Kp.max()) + 1e-12, 1.0 / (1.0 - Kp.min()) - 1e-12
    f = lambda beta: np.sum(z[present] * (Kp - 1.0) / (1.0 + beta * (Kp - 1.0)))
    try:
        return brentq(f, lo, hi, xtol=1e-14)
    except ValueError:
        return None


def flash_reference(eos, z, b, alpha, T, P, K0, tol=1e-12, maxit=3000):
    n = len(z)
    K = K0.copy()
    for it in range(1, maxit + 1):
        beta = rachford_rice(z, K)
        if beta is None:
            return dict(converged=False, it=it, reason='trivial')
        x = z / (1 + beta * (K - 1.0)); x /= x.sum()
        y = K * z / (1 + beta * (K - 1.0)); y /= y.sum()
        al_, bl_ = x @ alpha, x @ b
        av_, bv_ = y @ alpha, y @ b
        try:
            Zl = liquid_z(eos, *AB(al_, bl_, T, P)); Zv = vapour_z(eos, *AB(av_, bv_, T, P))
            lnl = np.array([lnphi_standard(eos, Zl, al_, bl_, alpha[i], b[i], T, P) for i in range(n)])
            lnv = np.array([lnphi_standard(eos, Zv, av_, bv_, alpha[i], b[i], T, P) for i in range(n)])
        except (ValueError, IndexError):
            return dict(converged=False, it=it, reason='no root')
        Kn = np.exp(lnl - lnv)
        err = np.max(np.abs(np.log(Kn[z > 0] / K[z > 0])))
        K = Kn
        if err < tol:
            beta = rachford_rice(z, K)
            if beta is None:
                return dict(converged=False, it=it, reason='trivial')
            x = z / (1 + beta * (K - 1.0)); y = K * x
            return dict(converged=True, beta=beta, x=x, y=y, K=K, Zl=Zl, Zv=Zv, it=it)
    return dict(converged=False, it=maxit, reason='max iterations')


def flash_rapid(eos, z, b, alpha, T, P, K0, sign, tol=1e-12, maxit=3000):
    """Rapid flash: unknowns alpha_v, b_v, beta; liquid parameters from the balances."""
    n = len(z)
    aF, bF = z @ alpha, z @ b
    beta = rachford_rice(z, K0)
    if beta is None:
        return dict(converged=False, it=0, reason='trivial')
    y = K0 * z / (1 + beta * (K0 - 1.0)); y /= y.sum()
    av, bv = y @ alpha, y @ b
    for it in range(1, maxit + 1):
        al = (aF - beta * av) / (1.0 - beta)
        bl = (bF - beta * bv) / (1.0 - beta)
        if min(al, bl, av, bv) <= 0:
            return dict(converged=False, it=it, reason='negative parameter')
        try:
            Zl = liquid_z(eos, *AB(al, bl, T, P)); Zv = vapour_z(eos, *AB(av, bv, T, P))
            lnl = np.array([lnphi_rapid(eos, Zl, al, bl, alpha[i], b[i], T, P, sign) for i in range(n)])
            lnv = np.array([lnphi_rapid(eos, Zv, av, bv, alpha[i], b[i], T, P, sign) for i in range(n)])
        except (ValueError, IndexError):
            return dict(converged=False, it=it, reason='no root')
        K = np.exp(lnl - lnv)
        bn = rachford_rice(z, K)
        if bn is None:
            return dict(converged=False, it=it, reason='trivial')
        x = z / (1 + bn * (K - 1.0)); y = K * x
        avn, bvn = y @ alpha, y @ b
        err = abs(avn / av - 1) + abs(bvn / bv - 1) + abs(bn - beta) + abs(np.sum(y - x))
        beta, av, bv = bn, avn, bvn
        if err < tol:
            return dict(converged=True, beta=beta, x=x, y=y, K=K, Zl=Zl, Zv=Zv, it=it)
    return dict(converged=False, it=maxit, reason='max iterations')


def printed_K_at(eos, ref, alpha, b, T, P, sign):
    """K-values obtained by evaluating the rapid expression (given sign) at the converged phases."""
    x, y = ref['x'], ref['y']
    al_, bl_ = x @ alpha, x @ b
    av_, bv_ = y @ alpha, y @ b
    Zl = liquid_z(eos, *AB(al_, bl_, T, P)); Zv = vapour_z(eos, *AB(av_, bv_, T, P))
    return np.array([math.exp(lnphi_rapid(eos, Zl, al_, bl_, alpha[i], b[i], T, P, sign)
                              - lnphi_rapid(eos, Zv, av_, bv_, alpha[i], b[i], T, P, sign))
                     for i in range(len(x))])


def feed_single_phase(eos, z, b, alpha, T, P, root='vapour'):
    am, bm = z @ alpha, z @ b
    A, B = AB(am, bm, T, P)
    if root == 'stable':      # root with the lower Gibbs energy: sum z_i ln(phi_i)
        cand = z_roots(eos, A, B)
        g = [np.sum(z[z > 0] * np.array([lnphi_standard(eos, Zc, am, bm, alpha[i], b[i], T, P)
                                         for i in range(len(z))])[z > 0]) for Zc in cand]
        Z = cand[int(np.argmin(g))]
    else:
        Z = vapour_z(eos, A, B) if root == 'vapour' else liquid_z(eos, A, B)
    std = np.array([lnphi_standard(eos, Z, am, bm, alpha[i], b[i], T, P) for i in range(len(z))])
    neg = np.array([lnphi_rapid(eos, Z, am, bm, alpha[i], b[i], T, P, -1) for i in range(len(z))])
    pos = np.array([lnphi_rapid(eos, Z, am, bm, alpha[i], b[i], T, P, +1) for i in range(len(z))])
    clo = np.array([delta_lnphi_closed_form(eos, Z, am, bm, b[i], T, P) for i in range(len(z))])
    return dict(Z=Z, A=A, B=B, std=std, neg=neg, pos=pos, closed=clo)


def two_phase(res):
    """True only for a converged solution with 0 < V/F < 1 (physical two-phase split)."""
    return bool(res and res.get('converged') and 0.0 < res['beta'] < 1.0)


# ------------------------------------------------------------------ stability analysis (Michelsen 1986, Eqs. 23-25)
def _stable_root(eos, y, b, alpha, T, P):
    """Root of the cubic with lowest Gibbs energy for composition y (standard expression;
    deliberately independent of the q_beta sign so that root selection is not part of the test)."""
    am, bm = y @ alpha, y @ b
    cand = z_roots(eos, *AB(am, bm, T, P))
    if len(cand) == 1:
        return cand[0]
    g = []
    for Zc in cand:
        lp = np.array([lnphi_standard(eos, Zc, am, bm, alpha[i], b[i], T, P) for i in range(len(y))])
        g.append(np.sum(y[y > 0] * lp[y > 0]))
    return cand[int(np.argmin(g))]


def _lnphi_vec(eos, y, b, alpha, T, P, method):
    """method: 'std' | -1 | +1 (sign of q_beta)."""
    am, bm = y @ alpha, y @ b
    Z = _stable_root(eos, y, b, alpha, T, P)
    if method == 'std':
        return np.array([lnphi_standard(eos, Z, am, bm, alpha[i], b[i], T, P) for i in range(len(y))])
    return np.array([lnphi_rapid(eos, Z, am, bm, alpha[i], b[i], T, P, method) for i in range(len(y))])


def stability_trial(eos, z, b, alpha, T, P, start, method, tol=1e-12, maxit=20000):
    """One trial of the reduced stability test: lnY_i = ln z_i + ln phi_i(z) - ln phi_i(alpha*, b*).
    start: index of the pure component used as initial trial phase (lightest or heaviest).
    Returns (sum Y - 1, converged, trivial)."""
    n = len(z)
    lnphi_z = _lnphi_vec(eos, z, b, alpha, T, P, method)
    y = np.zeros(n); y[start] = 1.0
    present = z > 0
    for it in range(maxit):
        lnphi_y = _lnphi_vec(eos, y, b, alpha, T, P, method)
        lnY = np.full(n, -np.inf)
        lnY[present] = np.log(z[present]) + lnphi_z[present] - lnphi_y[present]
        Y = np.exp(lnY)
        ynew = Y / Y.sum()
        if np.max(np.abs(ynew - y)) < tol:
            y = ynew
            break
        y = ynew
    else:
        return Y.sum() - 1.0, False, False
    trivial = np.max(np.abs(y - z)) < 1e-6
    return Y.sum() - 1.0, True, trivial


def stability_test(eos, z, b, alpha, T, P, method):
    """Two trials as recommended by Michelsen (lightest and heaviest component present)."""
    idx = np.where(z > 0)[0]
    light, heavy = idx[0], idx[-1]
    out = []
    for s in (light, heavy):
        out.append(stability_trial(eos, z, b, alpha, T, P, s, method))
    unstable = any(c and (not t) and (sy > 1e-8) for sy, c, t in out)
    return unstable, out
