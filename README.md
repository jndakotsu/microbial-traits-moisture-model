# Microbial traits and moisture: a small two-group decomposition model

A deliberately small, conceptual model that asks one question: **if two soils start with the same total microbial biomass but a different mix of microbial strategies, does decomposition differ, and does the answer depend on soil moisture?**

It is an exercise in turning a biological question into equations, solving them numerically, checking the model against basic conservation rules, and testing how much the conclusions depend on assumptions. It is **not** fitted to data and makes no claims about any real soil.

## The model

Litter carbon `L` is broken down by extracellular enzymes into an available carbon pool `C`. Two microbial groups, with biomass `B_Y` and `B_S`, take up `C` with Monod kinetics. Each respires part of what it takes up and pays a maintenance cost, and dead biomass returns to `C`. The state is `[L, C, B_Y, B_S, CO2]`, in mg C per g soil, with time in days, solved with `scipy.integrate.solve_ivp`.

The two groups follow the high-yield / stress-tolerance trade-off described in the Y-A-S trait framework (Malik et al., 2020), and they differ in **only two traits**. Everything else (uptake kinetics, maintenance, mortality, enzyme capacity) is identical.

| Group | Growth yield (CUE) | Moisture needed for half activity |
|---|---|---|
| **Y**, high yield | 0.6 | 0.50 (drought sensitive) |
| **S**, stress tolerant | 0.3 | 0.20 (stays active when dry) |

Moisture enters in two ways: as a logistic activity factor for each group, and as a shared diffusion limit on depolymerisation. Moisture is held constant within each 90-day run. The depolymerisation rate scales with the biomass and activity of both groups, so community composition can change decomposition itself and not only where the carbon ends up.

**All parameter values are illustrative.** I chose them for plausible magnitudes and did not fit them. The sensitivity analysis below is there because of that.

## What I ran

1. **Composition along a moisture gradient.** Total starting biomass is fixed, and the share of Y is varied from 0 to 100%, across relative saturation from 0.1 to 0.9.
2. **Trait ablation.** Make the groups differ only in yield, only in drought tolerance, or in neither, to see which trait produces which part of the result.
3. **One-at-a-time sensitivity.** Vary each of 12 parameters by plus or minus 25% and see whether the conclusion changes.
4. **Checks.** Carbon is conserved at every time step, nothing goes negative, and two identical groups give exactly no composition effect (`test_mass_balance.py`).

## Results (within the model)

![Moisture gradient](figures/fig2_moisture_gradient.png)

- **There is a crossover.** In dry soil the stress-tolerant community decomposes more litter, and in wet soil the high-yield community does. The two are equal at a relative saturation of about **0.55**.
- **Wet side:** at relative saturation 0.80, an all-Y community decomposes about **4.4** mg C g⁻¹ of litter in 90 days, against about **2.2** for an all-S community. Higher yield means more biomass, more enzymes and faster breakdown.
- **Dry side:** at relative saturation 0.25, the all-S community decomposes about **0.19** against about **0.01** for all-Y, because the Y group is largely inactive. This effect is real but small in absolute terms, since decomposition is slow in dry soil whatever the community.
- **CO₂ follows the same pattern** (all-S 1.52 vs all-Y 0.90 when dry; 3.35 vs 4.35 when wet).

![Trait ablation](figures/fig4_trait_ablation.png)

The ablation shows where each half of the result comes from. The wet-soil advantage comes from the yield trait, and the dry-soil advantage comes from drought tolerance. With no trait differences the composition effect is exactly zero.

![Sensitivity](figures/fig5_sensitivity.png)

Changing any single parameter by plus or minus 25% never flips the direction of the effect: it stays negative in dry soil (-0.43 to -0.15 mg C g⁻¹) and positive in wet soil (+0.85 to +4.09). **The direction is robust, but the size is not.** In wet soil the effect is most sensitive to the yield of group Y and to enzyme capacity, and in dry soil to the diffusion exponent.

Other figures: [time courses](figures/fig1_time_courses.png) and [heatmap](figures/fig3_heatmap.png).

## What this can and cannot tell you

- It shows that, **if** microbes face a trade-off between growth yield and drought tolerance, community composition can change decomposition in opposite directions at different moisture levels, even at the same total biomass. That follows from the assumptions, and exploring such consequences is what the model is for.
- It does **not** show that real soils behave this way. There is no calibration or validation against measurements, and the parameter values are illustrative.
- It leaves out many things: temperature, multiple substrates, more than two groups, changing moisture, priming, mineral protection of carbon, and shifts in community composition over time.

## Development notes

An early version let the two groups differ in several traits at once, and made depolymerisation independent of the microbes. I changed both so that the yield–tolerance trade-off is the only difference and so that composition can affect decomposition. I also fixed a labelling bug in the sensitivity plot, where a shared axis mislabelled one panel.

## Run it

```bash
pip install -r requirements.txt
python test_mass_balance.py      # conservation and sanity checks
python run_experiments.py        # figures + results CSVs
```

Files: `model.py` (the model), `run_experiments.py` (experiments and figures), `test_mass_balance.py` (checks), `results_*.csv` (outputs), `figures/`.

## Reference

Malik, A. A., Martiny, J. B. H., Brodie, E. L., Martiny, A. C., Treseder, K. K., & Allison, S. D. (2020). Defining trait-based microbial strategies with consequences for soil carbon cycling under climate change. *The ISME Journal, 14*(1), 1–9. https://doi.org/10.1038/s41396-019-0510-0
