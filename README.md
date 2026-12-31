# Erratum: sign of `q_beta` in Michelsen's simplified flash method

**Short version.** In the fugacity-coefficient expression `ln(phi_i) = q0 + q_alpha*alpha_i + q_beta*b_i` for cubic
equations of state with zero binary interaction coefficients, the coefficient

```
q_beta = (1/b)(Pv/RT - 1)  -  (alpha/2b) * q_alpha        <-- correct (minus sign)
q_beta = (1/b)(Pv/RT - 1)  +  (alpha/2b) * q_alpha        <-- as printed (plus sign)
```

is printed with a **plus** sign in

* M. L. Michelsen, *Ind. Eng. Chem. Process Des. Dev.* **1986**, 25, 184-188, Eq. (13c);
* F. Gozalpour, A. Danesh, A. C. Todd, D. H. Tehrani, *Chem. Eng. Res. Des.* **1998**, 76 (A5), 594-603, Eq. (A.3c);
* A. Danesh, *PVT and Phase Behaviour of Petroleum Reservoir Fluids*, Elsevier, **1998**, p. 180, Eq. (5.15)
  (`q2 = (1/b)(Pv/RT - 1) + (a'/2b) q1`; the correct form has `- (a'/2b) q1`).

`q0` and `q_alpha` (`q1`) are correct as printed.

**Derivation (3 lines).** Insert `a = alpha^2`, `a_i' = alpha_i*alpha` into the standard expression
`ln(phi_i) = (b_i/b)(Z-1) - ln[P(v-b)/RT] - a/((d1-d2) b R T) * ln[(v+d1 b)/(v+d2 b)] * (2 a_i'/a - b_i/b)`.
The term in `b_i` is `+ alpha^2 / ((d1-d2) b^2 R T) * ln[(v+d1 b)/(v+d2 b)]`, and since
`ln[...]/((d1-d2) b R T) = -q_alpha/(2 alpha)` it equals `-(alpha/2b) q_alpha`.

**Size of the error.** `ln(phi_i)[printed] - ln(phi_i)[correct] = -(b_i/b) * 2A/((d1-d2)B) * ln[(Z+d1 B)/(Z+d2 B)]`.
In the tested cases the printed form is wrong by 1.7 to 25.6 in `ln(phi_i)`, and a rapid flash coded from it found no
two-phase solution in any of the 67 conditions tested. Reproduce with `python run_analysis.py`.

---

# RFC sign study - code

Code accompanying the article *a sign error in the fugacity-coefficient coefficients of
Michelsen's simplified flash method for cubic equations of state* (Kamran Babaei).

The printed coefficient `q_beta = (1/b)(Pv/RT - 1) + (alpha/2b) q_alpha` (Michelsen 1986, Eq. 13c;
Danesh 1998, Eq. 5.15) should read `... - (alpha/2b) q_alpha`.

## Files
| File | Purpose |
|---|---|
| `rfc_core.py` | EOS (PR, SRK, PR76 and library-matched PR), standard and rapid fugacity coefficients (`sign = -1` corrected, `+1` as printed), closed-form error, conventional and rapid flash, reduced stability test (Michelsen Eqs. 23-25) |
| `run_analysis.py` | Generates all figures (`../figures`) and tables (`../tables`) of the article |
| `thermo_check.py` | Cross-check of the reference flash against the open-source `thermo` library |
| `RFC.xlsx` | Component data (Mw, Tb, Tc, Pc, omega, ...) used for C1-C6 |

## Usage
```
pip install -r requirements.txt
python run_analysis.py
```
Units: P in MPa, T in K, R = 0.0083144 MPa m3/(kmol K). All k_ij = 0 (required by the method).
C7+ is characterised with Riazi-Daubert (Tc, Pc, Tb) and Edmister (omega).

## Licence
MIT (see `LICENSE`).
