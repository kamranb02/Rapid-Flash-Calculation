"""
run_analysis.py - generates every figure and table of the article.
Usage:  python run_analysis.py        (needs numpy, scipy, pandas, matplotlib; 'thermo' optional)
Outputs: ../figures/*.pdf, ../tables/*.tex
"""
import os, warnings
warnings.filterwarnings('ignore')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import rfc_core as m

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, '..', 'figures'); TAB = os.path.join(HERE, '..', 'tables')
os.makedirs(FIG, exist_ok=True); os.makedirs(TAB, exist_ok=True)

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9,
                     'axes.labelsize': 9, 'legend.fontsize': 8, 'axes.linewidth': 0.7,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'savefig.bbox': 'tight',
                     'axes.grid': True, 'grid.alpha': 0.25, 'grid.linewidth': 0.5})
CB = {'ref': '#222222', 'neg': '#0072B2', 'pos': '#D55E00', 'srk': '#009E73', 'g': '#999999'}
SHORT = ['C1', 'C2', 'C3', 'iC4', 'nC4', 'iC5', 'nC5', 'C6', 'C7+']

FLUID_A = {'Methane': .27357, 'Ethane': .10929, 'Propane': .08559, 'i-Butane': .0146, 'n-Butane': .0473,
           'i-Pentane': .0177, 'n-Pentane': .0277, 'Hexane': .0387, 'Heptane plus': .38555}
FLUID_B = {'Methane': .5741, 'Ethane': .0412, 'Propane': .0378, 'i-Butane': .0072, 'n-Butane': .0241,
           'i-Pentane': .0059, 'n-Pentane': .0151, 'Hexane': .0277, 'Heptane plus': .2669}
FLUID_GC = {'Methane': .70, 'Ethane': .08, 'Propane': .05, 'i-Butane': .01, 'n-Butane': .02,
            'i-Pentane': .01, 'n-Pentane': .01, 'Hexane': .02, 'Heptane plus': .10}

# label, EOS, T[K], P[MPa], composition, Mw_C7+, SG_C7+, description
CASES = [
    ('A', 'PR',  650.0, 5.00, FLUID_A, 210., 0.8399, 'Reservoir fluid I (9 comp.)'),
    ('B', 'PR',  325.0, 9.00, FLUID_B, 208., 0.8382, 'Reservoir fluid II (9 comp.)'),
    ('C', 'PR',  396.0, 3.86, {'Propane': .5, 'n-Butane': .5}, 210., 0.8399, 'C3/nC4 binary'),
    ('D', 'PR',  360.0, 5.00, {'Methane': .5, 'n-Butane': .5}, 210., 0.8399, 'C1/nC4 binary'),
    ('E', 'PR',  350.0, 15.0, FLUID_GC, 150., 0.78, 'Gas condensate (9 comp.)'),
    ('F', 'SRK', 650.0, 5.00, FLUID_A, 210., 0.8399, 'Reservoir fluid I, SRK'),
    ('G', 'SRK', 325.0, 9.00, FLUID_B, 208., 0.8382, 'Reservoir fluid II, SRK'),
]


def setup(eos, T, comp_dict, Mw, SG):
    comps = m.load_components(Mw, SG)
    z = np.array([comp_dict.get(n, 0.0) for n in m.NAMES]); z /= z.sum()
    b, al = m.eos_parameters(eos, comps, T)
    return comps, z, b, al


def run_flashes(eos, P, T, comp_dict, Mw, SG):
    comps, z, b, al = setup(eos, T, comp_dict, Mw, SG)
    K0 = m.wilson_K(comps, T, P)
    ref = m.flash_reference(eos, z, b, al, T, P, K0)
    neg = m.flash_rapid(eos, z, b, al, T, P, K0, -1)
    pos = m.flash_rapid(eos, z, b, al, T, P, K0, +1)
    return comps, z, b, al, ref, neg, pos


def save(fig, name):
    fig.savefig(os.path.join(FIG, name)); plt.close(fig)


# =============================================================== 1. cases table
rows = []; case_data = {}
for lab, eos, T, P, cd, Mw, SG, desc in CASES:
    comps, z, b, al, ref, neg, pos = run_flashes(eos, P, T, cd, Mw, SG)
    assert m.two_phase(ref) and m.two_phase(neg), lab
    fs = m.feed_single_phase(eos, z, b, al, T, P, root='stable')
    fsV = m.feed_single_phase(eos, z, b, al, T, P, root='vapour')
    fsL = m.feed_single_phase(eos, z, b, al, T, P, root='liquid')
    sel = z > 0
    dpos = np.abs(fs['pos'] - fs['std'])[sel].max()
    dneg = np.abs(fs['neg'] - fs['std'])[sel].max()
    dx = np.abs(neg['x'] - ref['x']).max(); dy = np.abs(neg['y'] - ref['y']).max()
    dB = abs(neg['beta'] - ref['beta'])
    if m.two_phase(pos):
        pos_txt = f"{pos['beta']:.4f}"
    else:
        pos_txt = 'no 2-phase solution'
    case_data[lab] = dict(eos=eos, T=T, P=P, cd=cd, Mw=Mw, SG=SG, z=z, b=b, al=al, comps=comps,
                          ref=ref, neg=neg, pos=pos, fs=fs, fsV=fsV, fsL=fsL)
    rows.append((lab, desc, eos, int(T), P, ref['beta'], ref['it'], neg['it'], dB, max(dx, dy), dneg, dpos, pos_txt))
    print(lab, desc, f"VF={ref['beta']:.6f} its {ref['it']}/{neg['it']} dVF={dB:.1e} dxy={max(dx,dy):.1e} "
          f"|dlnphi| corr={dneg:.1e} printed={dpos:.2f}  RFC+: {pos_txt}")

with open(os.path.join(TAB, 'cases.tex'), 'w') as f:
    f.write("\\begin{tabular}{llccccccccc}\n\\toprule\n")
    f.write("Case & Fluid & EOS & $T$ (K) & $P$ (MPa) & $V/F$ (REF) & $N_{\\mathrm{it}}$ REF/RFC$-$ & "
            "$|\\Delta(V/F)|$ & $\\max|\\Delta x,\\Delta y|$ & RFC$-$ \\\\\n"
            "&&&&&&&& (RFC$-$ vs REF)& \\\\\n\\midrule\n".replace("& RFC$-$ \\\\", "\\\\").replace("&&&&&&&& (RFC$-$ vs REF)& \\\\\n", ""))
    f.write("\\bottomrule\n\\end{tabular}\n")
# (rewritten properly below, after all data are available)

# =============================================================== 2. Fig 1: ln-phi errors, case A feed
cA = case_data['A']; fs = cA['fs']
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7))
idx = np.arange(9); w = 0.38
ax[0].bar(idx - w / 2, fs['pos'] - fs['std'], w, color=CB['pos'], label='printed sign ($+$)')
ax[0].bar(idx + w / 2, fs['neg'] - fs['std'], w, color=CB['neg'], label='corrected sign ($-$)')
ax[0].plot(idx, fs['closed'], 'k_', ms=12, mew=1.2, label='closed form')
ax[0].set_xticks(idx); ax[0].set_xticklabels(SHORT, fontsize=7.5)
ax[0].set_ylabel(r'$\ln\phi_i^{\mathrm{rapid}}-\ln\phi_i^{\mathrm{std}}$'); ax[0].legend(loc='lower left')
ax[0].set_title('(a) deviation from the standard expression', fontsize=9)
ax[1].plot(fs['std'], fs['neg'], 'o', color=CB['neg'], label='corrected sign ($-$)', ms=5)
ax[1].plot(fs['std'], fs['pos'], 's', color=CB['pos'], label='printed sign ($+$)', ms=5, mfc='none')
lim = [min(fs['pos'].min(), fs['std'].min()) - 0.3, fs['std'].max() + 0.3]
ax[1].plot(lim, lim, '-', color=CB['g'], lw=0.8); ax[1].set_xlim(lim); ax[1].set_ylim(lim)
ax[1].set_xlabel(r'$\ln\phi_i$ standard'); ax[1].set_ylabel(r'$\ln\phi_i$ rapid'); ax[1].legend(loc='upper left')
ax[1].set_title('(b) parity plot', fontsize=9)
fig.tight_layout(); save(fig, 'fig1_lnphi_error.pdf')

# =============================================================== 3. Fig 2: flash results case A (x,y,K)
d = case_data['A']
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7))
Kneg = d['neg']['K']; Kpos = m.printed_K_at(d['eos'], d['ref'], d['al'], d['b'], d['T'], d['P'], +1)
ax[0].semilogy(idx, d['ref']['K'], 'k-', lw=1, label='REF (standard)')
ax[0].semilogy(idx, Kneg, 'o', color=CB['neg'], ms=5, label='RFC$-$ (corrected)')
ax[0].semilogy(idx, Kpos, 's', color=CB['pos'], ms=5, mfc='none', label='printed sign, at REF phases')
ax[0].axhline(1.0, color=CB['g'], lw=0.8, ls='--')
ax[0].set_xticks(idx); ax[0].set_xticklabels(SHORT, fontsize=7.5); ax[0].set_ylabel(r'$K_i$'); ax[0].legend(fontsize=7)
ax[0].set_title('(a) K-values, case A', fontsize=9)
ax[1].bar(idx - w / 2, np.abs(d['neg']['x'] - d['ref']['x']) + 1e-17, w, color=CB['neg'], label=r'$|x^{\mathrm{RFC-}}-x^{\mathrm{REF}}|$')
ax[1].bar(idx + w / 2, np.abs(d['neg']['y'] - d['ref']['y']) + 1e-17, w, color=CB['srk'], label=r'$|y^{\mathrm{RFC-}}-y^{\mathrm{REF}}|$')
ax[1].set_yscale('log'); ax[1].set_ylim(1e-17, 1e-8)
ax[1].set_xticks(idx); ax[1].set_xticklabels(SHORT, fontsize=7.5); ax[1].legend(fontsize=7)
ax[1].set_ylabel('absolute difference'); ax[1].set_title('(b) corrected rapid flash vs reference', fontsize=9)
fig.tight_layout(); save(fig, 'fig2_flash_case_A.pdf')

# =============================================================== 4. Fig 3: (T,P) map of the error
comps, z, b, al = setup('PR', 650.0, FLUID_A, 210., 0.8399)
Ts = np.linspace(300, 700, 101); Ps = np.linspace(0.2, 30, 90)
E = np.zeros((len(Ts), len(Ps))); Zmap = np.zeros_like(E)
for i, T in enumerate(Ts):
    b_, al_ = m.eos_parameters('PR', comps, T)
    for j, P in enumerate(Ps):
        r = m.feed_single_phase('PR', z, b_, al_, T, P, root='stable')
        E[i, j] = np.max(np.abs(r['pos'] - r['std']))
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.8))
cs = ax[0].contourf(Ps, Ts, E, levels=np.arange(0, np.ceil(E.max() / 3) * 3 + 3, 3), cmap='viridis')
fig.colorbar(cs, ax=ax[0], label=r'$\max_i|\Delta\ln\phi_i|$')
ax[0].set_xlabel('$P$ (MPa)'); ax[0].set_ylabel('$T$ (K)'); ax[0].set_title('(a) fluid A, PR, printed sign', fontsize=9)
for T, ls in ((350, '-'), (500, '--'), (650, ':')):
    b_, al_ = m.eos_parameters('PR', comps, T)
    ee = [np.max(np.abs((lambda r: r['pos'] - r['std'])(m.feed_single_phase('PR', z, b_, al_, T, P, root='stable')))) for P in Ps]
    ax[1].plot(Ps, ee, ls, color=CB['pos'], label=f'$T$ = {T} K')
Pl = np.linspace(0.02, 2.0, 40); T0 = 650; b_, al_ = m.eos_parameters('PR', comps, T0)
ax[1].set_xlabel('$P$ (MPa)'); ax[1].set_ylabel(r'$\max_i|\Delta\ln\phi_i|$'); ax[1].legend(loc='center right')
ax[1].set_title('(b) isotherms (stable root)', fontsize=9)
fig.tight_layout(); save(fig, 'fig3_error_map.pdf')
# low-pressure asymptote check:  Delta ln phi_i ~ -2 (b_i/b) A
b_, al_ = m.eos_parameters('PR', comps, 650.0)
r = m.feed_single_phase('PR', z, b_, al_, 650.0, 0.01)
asym = -2.0 * b_ / (z @ b_) * r['A']
asym_rel = np.max(np.abs((r['pos'] - r['std']) - asym) / np.abs(asym))
print('low-P asymptote max rel. deviation at 0.01 MPa:', asym_rel)
cf = np.max(np.abs((r['pos'] - r['std']) - r['closed']))
print('closed form vs numerical (max abs):', cf)

# =============================================================== 5. Fig 4: composition sweep (binary C1/nC4 & C3/nC4)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7))
for (lab, comp_pair, T, P, ls) in (('C1/nC4', ('Methane', 'n-Butane'), 360.0, 5.0, '-'),
                                   ('C3/nC4', ('Propane', 'n-Butane'), 396.0, 3.86, '--')):
    comps = m.load_components(210., 0.8399)
    b_, al_ = m.eos_parameters('PR', comps, T)
    xs = np.linspace(0.01, 0.99, 50); d1_, d2_ = [], []
    i1, i2 = m.NAMES.index(comp_pair[0]), m.NAMES.index(comp_pair[1])
    for xl in xs:
        zz = np.zeros(9); zz[i1] = 1 - xl; zz[i2] = xl
        r = m.feed_single_phase('PR', zz, b_, al_, T, P, root='stable')
        d1_.append(r['pos'][i1] - r['std'][i1]); d2_.append(r['pos'][i2] - r['std'][i2])
    ax[0].plot(xs, d1_, ls, color=CB['neg'], label=f'{lab}: light'); ax[0].plot(xs, d2_, ls, color=CB['pos'], label=f'{lab}: heavy')
ax[0].set_xlabel('mole fraction of heavy component'); ax[0].set_ylabel(r'$\Delta\ln\phi_i$ (printed sign)')
ax[0].legend(fontsize=7); ax[0].set_title('(a) composition dependence', fontsize=9)
# error vs pure-component size b_i/b  (all cases, all components, vapour root)
for lab, dd in case_data.items():
    fs_ = dd['fs']; sel = dd['z'] > 0
    ax[1].plot((dd['b'] / (dd['z'] @ dd['b']))[sel], (fs_['pos'] - fs_['std'])[sel], '.', ms=5,
               marker='os^vDp<'[list(case_data).index(lab)], mfc='none', label=f'case {lab}')
ax[1].set_xlabel(r'$b_i/b$'); ax[1].set_ylabel(r'$\Delta\ln\phi_i$ (printed sign)')
ax[1].legend(fontsize=6.5, ncol=2); ax[1].set_title('(b) error scales with $b_i/b$', fontsize=9)
fig.tight_layout(); save(fig, 'fig4_composition_size.pdf')

# =============================================================== 6. Fig 5: pressure sweep of the flash (fluid A, 650 K)
Pgrid = np.arange(2.6, 9.05, 0.2)
beta_ref, beta_neg, its_ref, its_neg, Kc, Kp = [], [], [], [], [], []
for P in Pgrid:
    comps, z, b, al, ref, neg, pos = run_flashes('PR', P, 650.0, FLUID_A, 210., 0.8399)
    ok = m.two_phase(ref)
    beta_ref.append(ref['beta'] if ok else np.nan)
    beta_neg.append(neg['beta'] if m.two_phase(neg) else np.nan)
    its_ref.append(ref['it'] if ok else np.nan); its_neg.append(neg['it'] if m.two_phase(neg) else np.nan)
    if ok:
        Kc.append(ref['K']); Kp.append(m.printed_K_at('PR', ref, al, b, 650.0, P, +1))
    else:
        Kc.append(np.full(9, np.nan)); Kp.append(np.full(9, np.nan))
    assert not m.two_phase(pos) or not ok, 'RFC+ unexpectedly found a solution'
Kc, Kp = np.array(Kc), np.array(Kp)
fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.6))
ax[0].plot(Pgrid, beta_ref, 'k-', lw=1, label='REF'); ax[0].plot(Pgrid, beta_neg, 'o', color=CB['neg'], ms=3.5, label='RFC$-$')
ax[0].set_xlabel('$P$ (MPa)'); ax[0].set_ylabel('$V/F$'); ax[0].legend(); ax[0].set_title('(a) vapour fraction', fontsize=9)
for k, (j, col) in enumerate(((0, CB['neg']), (2, CB['srk']), (8, CB['pos']))):
    ax[1].semilogy(Pgrid, Kc[:, j], '-', color=col, label=SHORT[j] + ' correct')
    ax[1].semilogy(Pgrid, Kp[:, j], '--', color=col, label=SHORT[j] + ' printed')
ax[1].axhline(1, color=CB['g'], lw=0.8, ls=':'); ax[1].set_xlabel('$P$ (MPa)'); ax[1].set_ylabel('$K_i$')
ax[1].legend(fontsize=5.5, ncol=1, loc='lower left', bbox_to_anchor=(0.0, 0.0), framealpha=0.9); ax[1].set_ylim(1e-4, 20); ax[1].set_title('(b) K-values at REF phases', fontsize=9)
ax[2].plot(Pgrid, its_ref, 'k-', lw=1, label='REF'); ax[2].plot(Pgrid, its_neg, 'o', color=CB['neg'], ms=3.5, label='RFC$-$')
ax[2].set_yscale('log'); ax[2].set_xlabel('$P$ (MPa)'); ax[2].set_ylabel('iterations'); ax[2].legend()
ax[2].set_title('(c) convergence effort', fontsize=9)
fig.tight_layout(); save(fig, 'fig5_pressure_sweep.pdf')
okmask = ~np.isnan(beta_ref)
print('P sweep: max |dV/F| =', np.nanmax(np.abs(np.array(beta_ref) - np.array(beta_neg))),
      ' two-phase pts', okmask.sum(), 'of', len(Pgrid))

# =============================================================== 7. Fig 6: C7+ characterisation sensitivity (fluid A, 650 K, 5 MPa)
Mws = np.linspace(150, 300, 16); SGs = np.linspace(0.75, 0.92, 16)
def sweep(vals, which):
    out = []
    for v in vals:
        Mw, SG = (v, 0.8399) if which == 'Mw' else (210., v)
        comps, z, b, al, ref, neg, pos = run_flashes('PR', 5.0, 650.0, FLUID_A, Mw, SG)
        fs_ = m.feed_single_phase('PR', z, b, al, 650.0, 5.0, root='stable')
        out.append((ref['beta'] if m.two_phase(ref) else np.nan,
                    abs(neg['beta'] - ref['beta']) if m.two_phase(ref) and m.two_phase(neg) else np.nan,
                    np.max(np.abs(fs_['pos'] - fs_['std'])), m.two_phase(pos)))
    return np.array(out, dtype=float)
sM, sS = sweep(Mws, 'Mw'), sweep(SGs, 'SG')
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7))
for a, xv, s, lab in ((ax[0], Mws, sM, r'$M_{\mathrm{C7+}}$ (kg/kmol)'), (ax[1], SGs, sS, r'$\gamma_{\mathrm{C7+}}$')):
    a.plot(xv, s[:, 0], 'k-', label='$V/F$ (REF = RFC$-$)')
    a.set_xlabel(lab); a.set_ylabel('$V/F$')
    a2 = a.twinx(); a2.plot(xv, s[:, 2], '--', color=CB['pos'], label='printed-sign error'); a2.set_ylabel(r'$\max_i|\Delta\ln\phi_i|$', color=CB['pos'])
    a2.grid(False)
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); a.legend(h1 + h2, l1 + l2, fontsize=7, loc='best')
ax[0].set_title('(a) heavy-fraction molecular weight', fontsize=9); ax[1].set_title('(b) heavy-fraction specific gravity', fontsize=9)
fig.tight_layout(); save(fig, 'fig6_c7plus_sensitivity.pdf')
print('C7+ sweep: max |dV/F| RFC- vs REF =', np.nanmax(sM[:, 1]), np.nanmax(sS[:, 1]),
      ' RFC+ found two-phase in', int(sM[:, 3].sum() + sS[:, 3].sum()), 'of', len(Mws) + len(SGs))
print('error range over Mw sweep:', sM[:, 2].min(), sM[:, 2].max(), ' SG sweep:', sS[:, 2].min(), sS[:, 2].max())

# =============================================================== 8. EOS comparison (PR vs SRK) per component, fluid A
fig, ax = plt.subplots(1, 1, figsize=(3.4, 2.6))
for k, (eos, col) in enumerate((('PR', CB['neg']), ('SRK', CB['srk']))):
    comps, z, b, al = setup(eos, 650.0, FLUID_A, 210., 0.8399)
    fs_ = m.feed_single_phase(eos, z, b, al, 650.0, 5.0, root='stable')
    ax.bar(idx + (k - 0.5) * w, fs_['pos'] - fs_['std'], w, color=col, label=eos)
ax.set_xticks(idx); ax.set_xticklabels(SHORT, fontsize=7); ax.set_ylabel(r'$\Delta\ln\phi_i$ (printed sign)'); ax.legend()
fig.tight_layout(); save(fig, 'fig7_eos_comparison.pdf')

# =============================================================== 9. Tables
def fmt(x): return f"{x:.1e}".replace('e-0', 'e-').replace('e+0', 'e+')
def sci(x):
    if x == 0: return '0'
    mant, ex = f"{x:.1e}".split('e'); return f"${mant}\\times10^{{{int(ex)}}}$"

with open(os.path.join(TAB, 'cases.tex'), 'w') as f:
    f.write("\\begin{tabular}{llcrrccccc}\n\\toprule\n")
    f.write("Case & Fluid & EOS & $T$ (K) & $P$ (MPa) & $V/F$ & $N_{\\mathrm{it}}$ & "
            "$|\\Delta(V/F)|$ & $\\max|\\Delta x,\\Delta y|$ & RFC$+$ outcome \\\\\n\\midrule\n")
    for (lab, desc, eos, T, P, beta, itr, itn, dB, dxy, dneg, dpos, ptxt) in rows:
        f.write(f"{lab} & {desc} & {eos} & {T} & {P:.2f} & {beta:.6f} & {itr}/{itn} & {sci(max(dB,1e-17))} & "
                f"{sci(max(dxy,1e-17))} & {ptxt.replace('no 2-phase solution','no two-phase solution')} \\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

with open(os.path.join(TAB, 'lnphi.tex'), 'w') as f:
    f.write("\\begin{tabular}{lccccccc}\n\\toprule\n")
    f.write("Case & Stable root & $Z$ & corrected & printed & printed (V) & printed (L) & closed-form residual \\\\\n\\midrule\n")
    for lab, dd in case_data.items():
        fs_ = dd['fs']; sel = dd['z'] > 0
        a = np.abs(fs_['neg'] - fs_['std'])[sel].max(); bb = np.abs(fs_['pos'] - fs_['std'])[sel].max()
        cc = np.abs((fs_['pos'] - fs_['std']) - fs_['closed'])[sel].max()
        eV = np.abs(dd['fsV']['pos'] - dd['fsV']['std'])[sel].max(); eL = np.abs(dd['fsL']['pos'] - dd['fsL']['std'])[sel].max()
        kind = 'liquid-like' if abs(fs_['Z'] - dd['fsL']['Z']) < 1e-12 and abs(dd['fsL']['Z'] - dd['fsV']['Z']) > 1e-9 else \
               ('vapour-like' if abs(dd['fsV']['Z'] - dd['fsL']['Z']) > 1e-9 else 'single root')
        f.write(f"{lab} & {kind} & {fs_['Z']:.4f} & {sci(max(a,1e-17))} & {bb:.3f} & {eV:.3f} & {eL:.3f} & {sci(max(cc,1e-17))} \\\\\n")
        print('lnphi table', lab, kind, round(fs_['Z'], 4), round(bb, 3), round(eV, 3), round(eL, 3))
    f.write("\\bottomrule\n\\end{tabular}\n")

with open(os.path.join(TAB, 'caseA_K.tex'), 'w') as f:
    d = case_data['A']
    f.write("\\begin{tabular}{lccccc}\n\\toprule\nComponent & $z_i$ & $x_i$ & $y_i$ & $K_i$ (correct) & $K_i$ (printed sign) \\\\\n\\midrule\n")
    names_tex = ['Methane', 'Ethane', 'Propane', '$i$-Butane', '$n$-Butane', '$i$-Pentane', '$n$-Pentane', 'Hexane', 'C$_{7+}$']
    for i in range(9):
        f.write(f"{names_tex[i]} & {d['z'][i]:.5f} & {d['ref']['x'][i]:.5f} & {d['ref']['y'][i]:.5f} & "
                f"{d['ref']['K'][i]:.5f} & {Kpos[i]:.4f} \\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

# =============================================================== 9b. stability analysis (Michelsen Eqs. 23-25)
stab_cases = [('A', 'PR', 650.0, 5.0, FLUID_A, 210., 0.8399), ('B', 'PR', 325.0, 9.0, FLUID_B, 208., 0.8382),
              ('C', 'PR', 396.0, 3.86, {'Propane': .5, 'n-Butane': .5}, 210., 0.8399),
              ('E', 'PR', 350.0, 15.0, FLUID_GC, 150., 0.78),
              ('A$_{1}$', 'PR', 650.0, 1.0, FLUID_A, 210., 0.8399), ('A$_{2}$', 'PR', 650.0, 15.0, FLUID_A, 210., 0.8399)]
descr = {'A': '650 K, 5 MPa', 'B': '325 K, 9 MPa', 'C': '396 K, 3.86 MPa', 'E': '350 K, 15 MPa',
         'A$_{1}$': '650 K, 1 MPa', 'A$_{2}$': '650 K, 15 MPa'}
with open(os.path.join(TAB, 'stability.tex'), 'w') as f:
    f.write("\\begin{tabular}{llcccccc}\n\\toprule\n")
    f.write("Case & $T$, $P$ & \\multicolumn{2}{c}{standard} & \\multicolumn{2}{c}{corrected ($-$)} & "
            "\\multicolumn{2}{c}{printed ($+$)} \\\\\n")
    f.write("& & $\\sum Y{-}1$ (L, H) & verdict & $\\sum Y{-}1$ (L, H) & verdict & $\\sum Y{-}1$ (L, H) & verdict \\\\\n\\midrule\n")
    for lab, eos, T, P, cd, Mw, SG in stab_cases:
        comps, z, b, al = setup(eos, T, cd, Mw, SG)
        cells = []
        for meth in ('std', -1, +1):
            u, o = m.stability_test(eos, z, b, al, T, P, meth)
            def fm(v):
                return '0' if abs(v) < 1e-9 else (f"{v:.3g}" if abs(v) < 1e3 else f"{v:.2e}")
            cells.append(f"{fm(o[0][0])}, {fm(o[1][0])} & {'unstable' if u else 'stable'}")
            print('stability', lab, meth, 'unstable' if u else 'stable', [round(v[0], 6) for v in o])
        f.write(f"{lab} & {descr[lab]} & " + " & ".join(cells) + " \\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")

# =============================================================== 10. independent library cross-check
try:
    import thermo_check as tc
    saveR = m.R; m.R = 0.008314462618
    vrows = []
    for lab, eos, T, P, cd, Mw, SG, desc in CASES:
        if eos != 'PR':
            continue
        comps, z, b, al = setup('PR_T', T, cd, Mw, SG)
        K0 = m.wilson_K(comps, T, P)
        ref = m.flash_reference('PR_T', z, b, al, T, P, K0)
        # thermo needs only the components present
        res = tc.thermo_flash(comps, z, T, P)
        vf = res.VF; yv = np.array(res.gas.zs); xl = np.array(res.liquid0.zs)
        vrows.append((lab, desc, abs(vf - ref['beta']), np.abs(yv - ref['y']).max(), np.abs(xl - ref['x']).max()))
        print('thermo', lab, vrows[-1][2:], vf, ref['beta'])
    m.R = saveR
    with open(os.path.join(TAB, 'thermo.tex'), 'w') as f:
        f.write("\\begin{tabular}{llccc}\n\\toprule\nCase & Fluid & $|\\Delta(V/F)|$ & $\\max|\\Delta y_i|$ & $\\max|\\Delta x_i|$ \\\\\n\\midrule\n")
        for r_ in vrows:
            f.write(f"{r_[0]} & {r_[1]} & {sci(r_[2])} & {sci(r_[3])} & {sci(r_[4])} \\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
except Exception as e:  # library not available
    print('thermo cross-check skipped:', e)
print('done')
