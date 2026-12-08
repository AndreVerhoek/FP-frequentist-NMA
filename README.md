# Frequentist fractional polynomial network meta-analysis with variable powers

R code and data to reproduce every table and figure of the paper *Frequentist Fractional Polynomial Network Meta-Analysis with Variable Powers*.

The method fits second-order fractional polynomial (FP) survival models for network meta-analysis by maximum likelihood, with the two FP powers either fixed (p1 = −1, p2 = 1) or estimated from the data. It runs in base R with two common packages; no Stan, MCMC or prior distributions are needed.

## Quick start

```sh
Rscript run_all.R
```

Run from the repository root. The full analysis of the three networks takes about 1–2 minutes per network on a standard desktop. Results are written to `results/`.

**Requirements:** R ≥ 4.1 with `ggplot2` and `survival`. The session information of the reference run is in `results/sessionInfo.txt`.

## How the estimator works

For each treatment arm in each study, the log-hazard is a second-order FP in time:

```
log h_jk(t) = (beta0_k + gamma0_j) + (beta1_k + gamma1_j) f1(t) + (beta2_k + gamma2_j) f2(t)
```

where `beta` are treatment effects (zero for the reference treatment) and `gamma` are study effects.

The FP terms are written in Box-Cox form, `f(t; p) = (t^p - 1) / p`, which equals `log(t)` at `p = 0`. With repeated powers (`p1 = p2 = p`) the second term is the derivative `d f(t; p) / dp`, which equals `(log t)^2 / 2` at `p = 0`. Because every arm has its own intercept, these terms span exactly the same functions as the conventional Royston-Altman terms (`t^p`, `log(t)`, `t^p log(t)`). The likelihood, the fitted curves and the estimated powers are therefore identical. Only the coefficients differ: they stay well conditioned when a power is close to zero, where `t^p` is nearly constant and would be almost collinear with the intercept. The intercepts are log-hazards at t = 1 month.

The likelihood uses the observed event and censoring times. Within each arm the distinct observed times are the integration nodes, and the cumulative hazard is the trapezoidal rule over those nodes.

Estimation has two layers:

1. **Coefficients, for given powers.** For fixed (p1, p2) the log-likelihood is, up to a constant, a Poisson log-likelihood over the arm nodes. It is therefore concave in the coefficients, and iteratively reweighted least squares (`glm.fit`) returns the global optimum.
2. **Powers.** The profile log-likelihood is evaluated on a grid over [−3, 3]² (step 0.05; about 7,400 fits per network) and refined with L-BFGS-B from five well-separated starting points. Agreement between the five refined optima is reported as a check that the global maximum was found.

Uncertainty in the powers is given by profile-likelihood 95% confidence intervals and the joint 95% region shown in the profile figures. Coefficient standard errors come from the Fisher information at the estimated powers (that is, conditional on them).

## Repository contents

| Path | Content |
|---|---|
| `run_all.R` | Runs the complete analysis |
| `R/fp_nma.R` | Likelihood, estimator, confidence intervals, predictions |
| `R/plots.R` | Figures |
| `data/fp_nma_pseudo_ipd.csv` | Pseudo-individual patient data for the three networks |
| `results/tables/` | Model comparison, power estimates, coefficients, profile grids, Royston-Altman 36-pair search, mPC two-trial sensitivity analysis (`mpc_two_trial.csv`) |
| `results/figures/` | Figures 1–3 (survival with extrapolation), plus follow-up-only, hazard and profile-likelihood figures (PDF and PNG) |
| `results/fits/` | Fitted model objects (`.rds`) |

## Data

`data/fp_nma_pseudo_ipd.csv` has one row per reconstructed patient:

| Column | Meaning |
|---|---|
| `dataset` | Network: `mNSCLC`, `mPC` or `eBC` |
| `study`, `s` | Study name and index |
| `treatment`, `tx` | Treatment name and index (1 = reference/control) |
| `time_months` | Time to event or censoring, in months |
| `event` | 1 = event, 0 = censored |

The data are pseudo-individual patient data reconstructed with the Guyot et al. algorithm (BMC Med Res Methodol 2012;12:9) from published Kaplan-Meier curves:

| Network (endpoint) | Studies (source figure) |
|---|---|
| mNSCLC (overall survival) | CheckMate 227 (Brahmer et al., J Clin Oncol 2022, Fig 2A); IMpower150 (Socinski et al., N Engl J Med 2018, Fig 3); KEYNOTE-189 (Gandhi et al., N Engl J Med 2018, Fig 1A) |
| mPC (radiographic progression-free survival) | ARCHES (Armstrong et al., J Clin Oncol 2019); STAMPEDE (James et al., N Engl J Med 2017); TITAN (Chi et al., N Engl J Med 2019) |
| eBC (event-free survival) | BrighTNess (Loibl et al., Lancet Oncol 2018); CALGB 40603 (Sikov et al., J Clin Oncol 2015); KEYNOTE-522 (Schmid et al., N Engl J Med 2020) |

CALGB 40603 is a 2×2 factorial trial and enters the network as two pseudo-studies (40603a: bevacizumab vs matched control; 40603b: carboplatin vs matched control). The control arm of each study is coded as treatment 1.

The reconstructed data approximate, but do not reproduce, the original trial data. They are provided only to reproduce the analyses in the paper.

## Licence

Code: MIT licence (see `LICENSE`). Data: reconstructed from published figures; cite the original trial publications when reusing them.
