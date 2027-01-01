# Integrity Code Series — Week 11

## Coupled Erosion-Corrosion in Multiphase Oil & Gas Production Piping at Bends

[![CI](https://github.com/felipearocha/integrity-code-series-week11-erosion-corrosion-multiphase/actions/workflows/ci.yml/badge.svg)](https://github.com/felipearocha/integrity-code-series-week11-erosion-corrosion-multiphase/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![Tests: 477 passing](https://img.shields.io/badge/tests-483%20passing-brightgreen.svg)](tests)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21114866.svg)](https://doi.org/10.5281/zenodo.21114866)

---

**Service:** sand-laden CO2 (sweet) multiphase production piping, carbon steel, 90 deg elbows
**Standards:** NORSOK M-506:2017 (Rev.3), DNV-RP-O501 Rev.4.2, NORSOK P-002, ASTM G119, API 571 Sec.3.27, API 579-1 Part 5, ASME B31.3, API 570
**Reference data:** Kim et al. (KAERI) Nucl Eng Tech 53 (2021) 3003-3011 (single-phase FAC rates plotted for context); El-Gammal et al. Nucl Eng Des 240 (2010) 1589-1598 (wear locations, abstract only); Madani Sani et al. Wear 426-427 (2019) 620-636. The coupled model is **not validated**; see [Comparison with measurements](#comparison-with-measurements)

## Problem Statement

A 90 degree elbow carrying a sand-laden gas-liquid stream degrades by two coupled
mechanisms that neither acts alone: mechanical **erosion** from impacting sand, and
**CO2 corrosion** of carbon steel. The coupling is physical - high wall shear and
particle impact strip the protective iron-carbonate (FeCO3) scale, re-exposing bare
steel whose corrosion reverts to high rates. This erosion-corrosion **synergy**
(ASTM G119) localises wall loss at the elbow, where the flow field concentrates
both shear and impact.

API RP 14E reduces this to a single density-based velocity limit and gives no
erosion rate and no solids guidance (Madani Sani et al. 2019). This package instead
resolves the hydrodynamics and runs the codified erosion and corrosion models
together.

**The question:** where on the elbow, and how fast, does the wall thin - and which
operating parameters govern it?

## Key Result

![Heatmap of 3-year wall loss over a 90 deg elbow (bend angle vs circumference) and extrados vs intrados loss profiles](assets/hero_erosion_corrosion_week11.png)

The elbow wall-loss field uses a PRESCRIBED angular shear profile (an extrados
feature ~37 deg plus a stronger intrados inlet peak, which carries the global
maximum). It is an assumed shape, not a resolved CFD field and **not validated**.
It borrows two wear features from El-Gammal et al. 2010 (abstract; hydrocal
elbows, single-phase water, Re 40,000): high wear at the intrados inlet, and on
the extrados from 37 deg to the exit. It does not reproduce them in detail: the
extrados curve peaks near 38 deg and falls toward the exit, and the
intrados/extrados maximum is 1.10 in shear (1.02 in wall loss at the figure's
operating point) against about 1.37 in measured wear. Kim et al. 2021 reports no
37 deg location and finds the extrados of its first elbow more susceptible to
FAC than the intrados, the opposite of this profile's global maximum. Metal loss is clamped to the pipe wall (10.97 mm, NPS 6 Sch 80) and
the visuals report time-to-perforation.

Under the sampled operating envelope the wall loss is **CO2-corrosion-dominated**:
the median total rate is 9.8 mm/yr (p95 44.9), sand erosion contributes ~3% of
the median and the erosion-corrosion synergy ~5%. These rates carry a large
caveat: wall shear is outside the NORSOK M-506 input range in 45% of the samples
(5406 of 12,000) and is held at the limit there. The Monte Carlo surrogate accordingly ranks pH, temperature and
CO2 as the dominant drivers with wall shear secondary; the erosion/sand drivers
are near zero. "Erosion-corrosion" is the standard damage-mechanism name
(API 571 3.27 / ASTM G119), not a 50/50 numerical split.

## Coupling Chain

```
multiphase flow (Beggs-Brill regime + holdup)
        |
        v
mixture density / velocity / viscosity
        |
        +--> wall shear stress S  (NORSOK M-506:2017 Eq.21-22)
        +--> mass-transfer coefficient (Berger-Hau)
        |
        v
erosion (DNV-RP-O501 bend model) + corrosion (NORSOK M-506:2017 with S-term)
        |
        v
ASTM G119 synergy (scale-removal driven)
        |
        v
wall-loss field on elbow (extrados ~37 deg feature + intrados inlet peak)
        |
        v
API 579-1 Part 5 RSF + remaining life
        |
        +--> Monte Carlo (>=10k) -> GBR surrogate -> sensitivity
        +--> SHA-256 audit chain + sensor validation
```

## Governing Equations

Standard-derived constants in `src/constants.py` are tagged to their source
standard or paper. A full styled reference is in
[`docs/equations.html`](docs/equations.html) —
[**view it rendered**](https://htmlpreview.github.io/?https://github.com/felipearocha/integrity-code-series-week11-erosion-corrosion-multiphase/blob/main/docs/equations.html).

### Sand erosion — DNV-RP-O501 Rev.4.2 (referenced by NORSOK P-002 Clause 8.6.4)

Characteristic bend impact angle (Eq. 8.15) and bend erosion rate (Eq. 8.21):

```math
\alpha = \arctan\left(\frac{1}{\sqrt{2R/D}}\right)
```

```math
\dot{E}_L = \frac{K\,\dot{m}_p\,U_p^{n}\,F(\alpha)}{\rho_t\,A_t}\,C_1\,C_\mathrm{unit}, \qquad A_t = \frac{\pi D^2}{4\sin\alpha}
```

Symbols: $\dot E_L$ wall loss rate [mm/yr]; $\alpha$ impact angle; $R/D$ bend radius in pipe diameters; $\dot m_p$ sand mass flow [kg/s]; $U_p$ particle velocity [m/s]; $\rho_t$ steel density, 7800 kg/m³; $D$ pipe diameter [m]; $C_\mathrm{unit}=3.15\times10^{10}$ converts m/s to mm/yr.

The angle dependence is carried by $F(\alpha)$ and by the $1/\sin\alpha$ inside $A_t$ — there is **no extra** $\sin\alpha$ in the numerator (adding one underpredicts bend erosion by a factor $\sin\alpha$). Carbon steel $K=2.0\times10^{-9}$, $n=2.6$ (Table 7-2); $C_1=2.5$ (Sec. 8.4); $F(\alpha)$ is the 8-term polynomial (Table 7-1).

### CO₂ corrosion — NORSOK M-506:2017 (Rev.3)

```math
\mathrm{CR}_t = K_t\, f_{\mathrm{CO_2}}^{0.62} \left(\frac{S}{19}\right)^{0.146 + 0.0324\log_{10} f_{\mathrm{CO_2}}} f(\mathrm{pH})_t
```

```math
f_{\mathrm{CO_2}} = a\,p_{\mathrm{CO_2}}, \qquad a = 10^{\,P(0.0031 - 1.4/T)}
```

Symbols: $CR_t$ corrosion rate [mm/yr]; $K_t$ temperature constant; $f_{\mathrm{CO_2}}$ CO₂ fugacity [bar]; $S$ wall shear stress [Pa]; $p_{\mathrm{CO_2}}$ CO₂ partial pressure [bar]; $P$ total pressure [bar], capped at 250; $T$ temperature [K].

9-node $K_t$ table (5–150 °C). The 15 °C node uses fugacity exponent 0.36, and the 5 °C node uses 0.36 with no shear term. Wall shear $S$ comes from Eqs. 21–22, the pH factor from Table 2, $f_{\mathrm{CO_2}}$ is clamped to the $[0.1,\,10]$ bar window and $S$ to $[1,\,150]$ Pa (Clause 7.1, Table 3). The liquid viscosity of the oil/water mixture follows Eqs. 23-26 (Clause 8.4).

### Multiphase flow — Beggs-Brill (1973)

```math
\lambda_L = \frac{q_L}{q_L+q_g}, \qquad E_L(0) = \frac{a\,\lambda_L^{b}}{\mathrm{Fr}^{c}}
```

```math
E_L^{\text{trans}} = A\,E_L^{\text{seg}} + (1-A)\,E_L^{\text{int}}, \qquad A = \frac{L_3-\mathrm{Fr}}{L_3-L_2}
```

Symbols: $q_L$, $q_g$ liquid and gas volumetric flow [m³/s]; $\lambda_L$ no-slip holdup; $E_L(0)$ horizontal holdup; $\mathrm{Fr}$ mixture Froude number; $a$, $b$, $c$ regime coefficients; $L_2$, $L_3$ regime boundaries.

### Wall shear and mass transfer (NORSOK Eqs. 21–22 · Berger-Hau)

```math
\tau_w = \tfrac{1}{2}\rho_m f\,u_m^2, \qquad f = 0.001375\left[1 + \left(\frac{2\times10^4\,\varepsilon}{D} + \frac{10^6\,\mu_m}{\rho_m u_m D}\right)^{0.33}\right]
```

```math
\mathrm{Sh} = 0.0165\,\mathrm{Re}^{0.86}\,\mathrm{Sc}^{0.33}
```

Symbols: $\tau_w$ wall shear stress, the $S$ above [Pa]; $\rho_m$ mixture density [kg/m³]; $u_m$ mixture velocity [m/s]; $\mu_m$ mixture viscosity [Pa·s]; $\varepsilon$ wall roughness [m].

### Erosion-corrosion synergy — ASTM G119

```math
T = W_0 + C_0 + S, \qquad S = \Delta C_w + \Delta W_c
```

Symbols, all in mm/yr: $T$ total wastage; $W_0$ pure erosion; $C_0$ pure corrosion; $S$ here is the synergy, not wall shear; $\Delta C_w$ erosion-enhanced corrosion; $\Delta W_c$ corrosion-enhanced erosion. The scale-removal split is driven by wall shear and erosion; its coefficients are heuristic (see [Model-fidelity notes](#model-fidelity-notes-honest-scope)).

### Wall-loss field on the elbow

```math
\mathrm{loss}(\theta,\varphi,t) = \min\left(\dot{L}(\theta,\varphi)\,t,\; t_\mathrm{wall}\right)
```

Symbols: $\theta$ position around the bend; $\varphi$ circumferential position; $\dot{L}$ local $T$ rate [mm/yr]; $t_\mathrm{wall}=10.97$ mm. Local corrosion scales as the local-to-mean shear ratio raised to the NORSOK shear exponent above, and local erosion as the velocity ratio to the power $n$.

### Fitness-for-service — API 579-1 Part 5 (RSF with Folias factor)

```math
\mathrm{RSF} = \frac{1 - R_t}{1 - R_t/M_t}, \qquad M_t = \sqrt{1 + 0.48\,\lambda^2}, \qquad \lambda = \frac{1.285\,L}{\sqrt{D\,t}}, \qquad \mathrm{RSF}_a = 0.90
```

Symbols: $R_t$ fractional wall loss $(t_\mathrm{nom}-t_\mathrm{act})/t_\mathrm{nom}$, as coded in `rsf_part5()`; $M_t$ Folias bulging factor; $L$ flaw length [mm]; $D$ diameter [mm]; $t$ nominal wall [mm].

### Pressure design and remaining life — ASME B31.3 para. 304.1.2 · API 570 Sec. 7.2

```math
t_\mathrm{req} = \frac{P\,D_o}{2\,(S_a E W + P\,Y)}, \qquad \mathrm{RL} = \frac{t_\mathrm{act} - t_\mathrm{req}}{\dot{L}}
```

Symbols: $P$ pressure [MPa]; $D_o$ outside diameter [mm]; $S_a$ allowable stress [MPa]; $E$ quality factor; $W$ weld strength reduction factor; $Y=0.4$ coefficient (T3); $\mathrm{RL}$ remaining life [yr].

## Quickstart

```bash
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_all.py                 # benchmarks + dataset + all visuals
python validation/benchmarks.py   # QC Gate 1 (14 hand-calcs)
python -m pytest tests/ -q        # 483 tests
```

## Repository Structure

```
src/
  constants.py          standard-derived constants, each [SOURCE]-tagged
  multiphase_flow.py    Beggs-Brill regime + holdup, mixture properties
  hydrodynamics.py      NORSOK wall shear, Berger-Hau MTC, elbow profile
  erosion_dnv.py        DNV-RP-O501 straight + bend erosion
  corrosion_norsok.py   NORSOK M-506:2017 CO2 corrosion rate
  synergy_g119.py       ASTM G119 erosion-corrosion synergy
  elbow_field.py        2D wall-loss field over the elbow
  ffs_api579.py         API 579-1 Part 5 RSF, B31.3 thickness, remaining life
  ec_model.py           coupled-model coordinator
  monte_carlo.py        >=10k MC dataset
  surrogate_gbr.py      GBR surrogate (sklearn, pure-python fallback)
  cybersecurity.py      audit chain + sensor validation + fingerprint
validation/benchmarks.py   QC Gate 1 analytical hand-calcs (verification)
validation/measured/       published measurements and compare.py
viz/                    plot_hero.py, plot_secondary.py, plot_gif.py
tests/                  483 tests across 13 modules
assets/                 hero, 6 secondary PNGs, GIF, dataset, surrogate metrics
docs/equations.html     rendered (MathJax) governing-equations reference
```

## Model-fidelity notes (honest scope)

- Wall shear above 150 Pa (5322 of the 12,000 Monte Carlo samples, up to 1169 Pa)
  or below 1 Pa (84) is held at the limit and flagged `shear_clamped`. NORSOK
  M-506 Clause 8.4 warns that high shear can cause attack well above the model's
  estimate, so the rate in those samples can be an underestimate.
- The bare-steel proxy, NORSOK at max(3S, 50) Pa, saturates at 150 Pa whenever S
  exceeds 50 Pa (8369 samples). Erosion-enhanced corrosion shrinks there and
  vanishes at S of 150 Pa or more, a consequence of the proxy, not a measured effect.
- Gas density is fixed at 50 kg/m³ over the whole 10 to 150 bar range; the
  Clause 8.4 expression (Z = 0.9, specific gravity 0.8, 60 °C) gives about 9 to
  139 kg/m³.
- `remaining_life_years` uses the mean total rate, not the higher local peak of
  the elbow field.
- The G119 synergy split (scale-removal threshold, bare-steel proxy, d_wc
  coefficient) uses **heuristic (T3)** constants; ASTM G119 supplies the additive
  framework, not the predictive coefficients.
- Beggs-Brill liquid holdup and the Berger-Hau mass-transfer coefficient are
  computed as **diagnostics**; the flow effect on corrosion is carried by the
  NORSOK wall-shear term (as NORSOK M-506 intends), not by holdup or MTC.
- The particle-size correction G of DNV-RP-O501 Eq. 8.21 is not applied (equivalent
  to G = 1), and particle impact velocity is taken as the mixture velocity.
- `ffs_api579.rsf_part5()` implements the true Part-5 Level-1 RSF with the Folias
  bulging factor Mt; `remaining_strength_factor()` is a depth-only screening proxy.
- Pressure thickness uses the straight-pipe formula. Bend-specific design
  corrections are not applied.

## Comparison with measurements

The hand-calcs and unit tests are **verification**: they check that the code
evaluates its equations. This section is the only place where output is set
against measurements. The model runs as it is; nothing is fitted or tuned, and
no constant here was derived from these data.

```bash
python validation/measured/compare.py
```

![Predicted versus measured for slug-flow elbows and X65 CO2 rates, and the velocity exponent on a copper bend](assets/measured_comparison.png)

Ratios are predicted / measured (dotted lines in the figure: factor of 2).

| Comparison | n | mean | median | range | within x2 |
|---|---|---|---|---|---|
| DNV bend erosion, 90 deg steel elbow, slug flow | 3 | 0.31 | 0.36 | 0.16-0.42 | 0% |
| same prediction against 30 and 60 deg elbows (outside the model) | 2 | 1.55 | 1.55 | 1.18-1.93 | 100% |
| NORSOK, rotating cylinder, S = 1 Pa, vs peak rate | 5 | 0.33 | 0.38 | 0.22-0.40 | 0% |
| NORSOK, rotating cylinder, S = 150 Pa, vs peak rate | 5 | 0.69 | 0.79 | 0.45-0.83 | 80% |
| NORSOK, rotating cylinder, S = 1 Pa, vs final rate | 4 | 1.74 | 1.71 | 1.24-2.29 | 75% |
| NORSOK, static cell, S = 1 Pa, vs peak rate | 7 | 0.92 | 0.59 | 0.35-2.51 | 43% |
| NORSOK, static cell, S = 1 Pa, vs final rate | 7 | 7.68 | 3.43 | 1.46-32.1 | 29% |
| NORSOK, pH 6.8 (above the model range), S = 1 Pa, vs peak rate | 21 | 0.41 | 0.24 | 0.21-1.74 | 19% |
| NORSOK, pH 6.8, S = 1 Pa, vs final rate | 12 | 2.99 | 1.55 | 0.75-8.72 | 67% |

**Erosion at elbows** (Khan et al. 2019, *Materials* 12:3898; 2020, *Materials*
13:4601; CC BY 4.0). Carbon steel, 50.8 mm, air-water slug flow, mixture velocity
3 m/s, 50 um sand at 2, 5 and 10 wt.%. The 90 deg rate is **under-predicted by
2.4 to 6 times**. Differences that matter:

- the measurement is erosion plus corrosion (aerated tap water), the prediction
  is erosion alone, and NORSOK M-506 does not cover that water;
- the model has no slug flow: particle velocity is taken as the mixture velocity;
- R/D = 1.5 is read from "long radius", the sand loading is taken as a fraction of
  the water flow, and the paper does not give the area behind its kg/m2/s;
- from 2 to 10 wt.% the measured rate grows 1.9 times, the model 5 times.

The missing particle-size factor G of Eq. 8.21 is a reduction (at most 1), so
adding it could not close this gap. These data neither confirm nor size it.

**CO2 corrosion of X65** (Alzahrani and Sayghe 2026,
[doi:10.5281/zenodo.21617130](https://doi.org/10.5281/zenodo.21617130), CC BY 4.0).
LPR rates **digitised** by those authors from a thesis that was not checked here;
33 of 36 runs (they flag 3 as unfaithful to the thesis, and note that the static
60 C curves at pH 6.3 are unconfirmed). 40-80 C, pCO2 1 bar as listed, 1-10 wt.%
NaCl (not a model input). **No run has every model input inside range**: pH 6.8
exceeds 6.5 (held at 6.5), static cells have no wall shear (the model floor is
1 Pa), and the rotating-cylinder diameter is not in the data, so no shear was
computed and the 1 and 150 Pa limits are shown instead. Peak rate is the early,
weakly filmed value; final is after about 20 h of scale growth. The same
prediction is set against both, and the ratio moves from below 1 to above 1, so
neither reading supports the model.

**Velocity exponent only** (Wang et al. 2024, *Sci. Rep.* 14:6880, CC BY 4.0).
Water and quartz sand, **copper** bend: at equal duration, loss grows as
v^2.62 to v^2.64 (three sets of 2 to 3 speeds, 1 wt.% 0.85 mm), against n = 2.6
in the model. It says nothing about K, geometry or steel. Sample 11 of that table
is inconsistent with its neighbours and is not used.

**Dry specimens** (Brown et al. 2025, *Tribology International* 211:110903).
Gas-blast and similar tests, room-temperature steels, `E = K v^n F(alpha)` per kg
of particles. This tests the specimen law, not the bend model.

| Erodent | rows | predicted/measured mean, median, within x2 | velocity exponent, median (range) | angle curve |
|---|---|---|---|---|
| silica sand | 102 | 0.75, 0.49, 40% | 1.89 (0.86-2.29), 11 sweeps | 1 sweep only: measured peak 60 deg, model 36 deg |
| SiC, Al2O3 and others (harder, outside the model basis) | 96 | 0.61, 0.27, 18% | 2.55 (2.04-2.58), 7 sweeps | 10 sweeps: mean difference 0.09 of peak, median peak 25 deg |

The silica-sand exponents sit below the model's 2.6 (carbon and stainless steels
pooled); the constant is left as the standard gives it. The rows are not
redistributed (the repository states no licence): download
`Metals_full_database_names_v1.1_no_MDS.csv` from
[github.com/stebrown/MLforSPE](https://github.com/stebrown/MLforSPE) and run
`compare.py --brown <file>` (needs pandas).

**Not validated**

- the coupled erosion-corrosion rate and the G119 synergy split;
- the elbow wall-loss field, its shear profile and any location on the bend;
- bend erosion in gas-dominated, annular or dispersed-bubble flow, at other R/D,
  diameters or particle sizes, and the absolute value for dry steel elbows;
- the particle-size factor G (not implemented);
- NORSOK M-506 with known wall shear in flowing multiphase service, its pCO2,
  temperature range below 40 C and above 80 C, and oil/water mixtures;
- Beggs-Brill holdup, the mass-transfer coefficient, API 579 RSF and remaining life.

## Source Confidence Tiers

Standard-derived equations and constants carry an explicit `[SOURCE: ...]` tag with tier
(T1 standard/paper, T2 derived, T3 practitioner). The NORSOK M-506 model was
transcribed from the controlled 2017 (Rev.3) copy - not the older Rev.1 widely
posted online, which lacks the 5 C / 15 C nodes and the pH2S applicability limit.

The tiers are applied honestly. Where a coupling term is a modelling assumption
rather than a standard value it is tagged **T3** and called out in the
"Model-fidelity notes" section above - specifically the ASTM G119 synergy split
coefficients, the bare-steel-corrosion proxy, and the prescribed elbow shear
profile (assumed, not resolved by CFD and not validated).
The NORSOK Kt table and the DNV `F(alpha)` polynomial are exercised by QC Gate
hand-calcs. The Beggs-Brill holdup coefficients have unit-test bounds only (no
hand-calc in the gate).

## Escalation Table

| Week | Topic | Key escalation |
|------|-------|---------------|
| 9 | CUI | 2 coupled PDEs + Butler-Volmer, Strang splitting |
| 10 | NNpHSCC | Chen-Sutherby-Xing crack growth, crack colony, COV=61.2% epistemic |
| **11** | **Erosion-corrosion** | **Coupled DNV erosion + NORSOK CO2 + Beggs-Brill flow + G119 synergy + API 579 Part 5 FFS** |

## Cybersecurity (STRIDE)

SHA-256 hash-chain audit for all runs; sensor-envelope validation; coefficient
fingerprint; surrogate out-of-distribution fallback. See `src/cybersecurity.py`.

## Disclaimer

Research tool only. Not for design, fitness-for-service, or safety-critical
decisions without site-specific calibration and independent PE review.

## How to Cite

If this software contributes to your work, please cite the archived release:

> Rocha, F. (2026). *Integrity Code Series — Week 11 — Coupled Erosion-Corrosion in Multiphase Piping at Bends* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21114866

**BibTeX:**

```bibtex
@software{rocha_2026_erosion_corrosion,
  author    = {Rocha, Felipe},
  title     = {{Integrity Code Series --- Week 11 --- Coupled
               Erosion-Corrosion in Multiphase Piping at Bends}},
  year      = 2026,
  publisher = {Zenodo},
  version   = {v1.0.0},
  doi       = {10.5281/zenodo.21114866},
  url       = {https://doi.org/10.5281/zenodo.21114866}
}
```

| DOI | Points to |
|-----|-----------|
| [`10.5281/zenodo.21114866`](https://doi.org/10.5281/zenodo.21114866) (concept) | Always resolves to the latest version — use for citation. |
| [`10.5281/zenodo.21114867`](https://doi.org/10.5281/zenodo.21114867) (version) | Pinned to v1.0.0 — use when reproducibility matters. The archived v1.0.0 predates the fixes listed under Unreleased in the [CHANGELOG](CHANGELOG.md). |

A machine-readable [`CITATION.cff`](CITATION.cff) drives GitHub's "Cite this repository" widget.

## License

MIT - Felipe Rocha. See [LICENSE](LICENSE).

## Integrity Code Series

Part of an ongoing series of physics-first integrity simulators by Felipe Rocha:

| # | Repo | Domain |
|---|---|---|
| Week 3 | [integrity-code-series-week3-f1-lap-simulation](https://github.com/felipearocha/integrity-code-series-week3-f1-lap-simulation) | F1 lap simulation (six-state model) |
| Week 6 | [integrity-code-series-week6-smartphone-galvanic](https://github.com/felipearocha/integrity-code-series-week6-smartphone-galvanic) | Smartphone galvanic corrosion (Laplace + Butler-Volmer) |
| Week 7 | [integrity-code-series-week7-h2-lferw](https://github.com/felipearocha/integrity-code-series-week7-h2-lferw) | LF-ERW H2 conversion (H diffusion + HA-FCG + B31.12-form MAOP) |
| Week 8 | [integrity-code-series-week8-creep-fatigue-heater](https://github.com/felipearocha/integrity-code-series-week8-creep-fatigue-heater) | Creep-fatigue 9Cr-1Mo (Norton/Omega + Coffin-Manson) |
| Week 9 | [integrity-code-series-week9-cui](https://github.com/felipearocha/integrity-code-series-week9-cui) | CUI thermohygro-electrochemical (2 PDEs + Butler-Volmer, Strang) |
| Week 10 | [integrity-code-series-week10-nnph-scc](https://github.com/felipearocha/integrity-code-series-week10-nnph-scc) | NNpHSCC full-physics (Chen-Sutherby-Xing + BS 7910) |
| **Week 11** | **[integrity-code-series-week11-erosion-corrosion-multiphase](https://github.com/felipearocha/integrity-code-series-week11-erosion-corrosion-multiphase)** | **Erosion-corrosion multiphase (NORSOK M-506 + DNV-RP-O501 + G119 + API 579) — this repo** |
