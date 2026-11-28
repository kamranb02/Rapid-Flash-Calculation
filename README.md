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
