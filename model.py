"""
Two-group microbial trait model along a moisture gradient.

A deliberately small, conceptual consumer-resource model:

  * litter carbon L is depolymerised into an available carbon pool C by
    extracellular enzymes, whose activity scales with each group's biomass and
    its moisture-dependent activity (so community composition affects decomposition),
  * two microbial groups take up C with Monod kinetics:
        Y  - high growth yield (high CUE) but drought sensitive
        S  - stress tolerant   (keeps working when dry) but lower growth yield
    The two groups differ ONLY in these two traits (CUE and moisture response);
    uptake kinetics, maintenance and mortality are identical.
  * each group respires part of its uptake (1 - CUE) plus maintenance,
  * dead biomass returns to the available carbon pool.

State vector: [L, C, B_Y, B_S, CO2]   (mg C per g soil; time in days)
Carbon is conserved: L + C + B_Y + B_S + CO2 = constant (tested in test_mass_balance.py).

Parameters are ILLUSTRATIVE and were chosen a priori for plausible magnitudes.
They are not fitted to any dataset.
"""
from dataclasses import dataclass, replace
import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Params:
    # litter / substrate supply
    k_enz: float = 0.08        # d^-1 per unit biomass   enzyme-driven depolymerisation capacity (same for both groups)
    K_L: float = 5.0           # mg C g^-1   litter level at half-saturation of depolymerisation
    diff_exp: float = 1.5      # -      substrate diffusion limitation: g(theta) = theta**diff_exp
    # traits shared by both groups (so the trade-off below is the only difference)
    vmax: float = 0.8          # d^-1   max specific uptake
    K: float = 0.3             # mg C g^-1  half-saturation
    maint: float = 0.010       # d^-1   maintenance respiration
    death: float = 0.020       # d^-1   mortality (returned to C pool)
    # group Y: high yield, drought sensitive
    cue_Y: float = 0.6         # -      carbon-use efficiency
    theta50_Y: float = 0.50    # -      relative saturation at half activity (needs wet soil)
    # group S: stress tolerant, lower yield
    cue_S: float = 0.3
    theta50_S: float = 0.20    # stays active when dry
    # moisture response steepness (shared)
    steep: float = 12.0


def moisture_response(theta, theta50, steep):
    """Logistic activity factor in [0, 1]; lower theta50 = more drought tolerant."""
    return 1.0 / (1.0 + np.exp(-steep * (theta - theta50)))


def rhs(t, y, p: Params, theta: float):
    L, C, BY, BS, _ = y
    g = theta ** p.diff_exp
    fY = moisture_response(theta, p.theta50_Y, p.steep)
    fS = moisture_response(theta, p.theta50_S, p.steep)

    depoly = p.k_enz * g * (fY * BY + fS * BS) * L / (p.K_L + L)
    UY = p.vmax * fY * BY * C / (p.K + C)
    US = p.vmax * fS * BS * C / (p.K + C)

    dL = -depoly
    dC = depoly - UY - US + p.death * (BY + BS)
    dBY = p.cue_Y * UY - (p.maint + p.death) * BY
    dBS = p.cue_S * US - (p.maint + p.death) * BS
    dCO2 = (1 - p.cue_Y) * UY + (1 - p.cue_S) * US + p.maint * (BY + BS)
    return [dL, dC, dBY, dBS, dCO2]


def simulate(theta, frac_Y, p: Params = Params(), B0=1.0, L0=10.0, C0=0.5,
             days=90.0, n_out=181):
    """Run one incubation. Total starting biomass is B0 split as frac_Y : (1 - frac_Y)."""
    y0 = [L0, C0, B0 * frac_Y, B0 * (1.0 - frac_Y), 0.0]
    t_eval = np.linspace(0, days, n_out)
    sol = solve_ivp(rhs, (0, days), y0, args=(p, theta), t_eval=t_eval,
                    method="LSODA", rtol=1e-9, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.t, sol.y   # y rows: L, C, BY, BS, CO2


def summarize(theta, frac_Y, p: Params = Params(), **kw):
    """Day-end summaries: cumulative CO2, litter C lost, biomass, and carbon-use efficiency."""
    t, y = simulate(theta, frac_Y, p, **kw)
    L, C, BY, BS, CO2 = y[:, -1]
    L0 = y[0, 0]
    lost = L0 - L
    B_end = BY + BS
    return dict(theta=theta, frac_Y=frac_Y, co2=CO2, litter_lost=lost,
                biomass_end=B_end, frac_Y_end=BY / B_end if B_end > 0 else np.nan)
