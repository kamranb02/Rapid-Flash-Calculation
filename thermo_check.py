"""Independent cross-check of the reference flash against the open-source 'thermo' library
(PR EOS, k_ij = 0, original PR-1976 constants)."""
import warnings
warnings.filterwarnings('ignore')
import numpy as np
import rfc_core as m
from thermo import ChemicalConstantsPackage, PropertyCorrelationsPackage, FlashVL, CEOSGas, CEOSLiquid, PRMIX
from thermo.heat_capacity import HeatCapacityGas


def thermo_flash(comps, z, T, P_MPa):
    N = len(m.NAMES)
    Tcs = [comps[n]['Tc'] for n in m.NAMES]; Pcs = [comps[n]['Pc'] * 1e6 for n in m.NAMES]
    ws = [comps[n]['w'] for n in m.NAMES]
    const = ChemicalConstantsPackage(Tcs=Tcs, Pcs=Pcs, omegas=ws, MWs=[100.0] * N, names=m.NAMES)
    cp = [HeatCapacityGas(poly_fit=(50.0, 2000.0, [0.0] * 8 + [35.0])) for _ in range(N)]
    cor = PropertyCorrelationsPackage(constants=const, HeatCapacityGases=cp)
    kw = dict(Tcs=Tcs, Pcs=Pcs, omegas=ws, kijs=[[0.0] * N for _ in range(N)])
    gas = CEOSGas(PRMIX, eos_kwargs=kw, HeatCapacityGases=cp)
    liq = CEOSLiquid(PRMIX, eos_kwargs=kw, HeatCapacityGases=cp)
    fl = FlashVL(const, cor, liquid=liq, gas=gas)
    res = fl.flash(T=T, P=P_MPa * 1e6, zs=list(z))
    return res
