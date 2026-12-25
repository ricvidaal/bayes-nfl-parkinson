<div align="center">

# 🧠 Longitudinal Modeling of Motor Progression in Parkinson's Disease Using Baseline Serum NfL and Bayesian Multilevel Models

**Is baseline serum neurofilament light chain (NfL) associated with faster motor progression in Parkinson's disease?**

![Python](https://img.shields.io/badge/Python-3.13.14-3776AB?logo=python&logoColor=white)
![PyMC](https://img.shields.io/badge/PyMC-6.0.1-blue)
![Sampler](https://img.shields.io/badge/Sampler-NUTS%20(HMC)-orange)
![Data](https://img.shields.io/badge/Data-PPMI-green)
![Convergence](https://img.shields.io/badge/R--hat-%E2%89%A4%201.01-brightgreen)
![Paper](https://img.shields.io/badge/Paper-Interspeech%20template-lightgrey)

*Ricardo Vidal Cuadrado · Universidad San Pablo CEU, Madrid, Spain*

</div>

---

## 📑 Table of Contents

1. TL;DR
2. Background
3. Data
4. Model
5. Sampling Setup
6. Results
7. Interpretation
8. Reproducibility
9. Limitations
10. Citation
11. Acknowledgments
12. Generative AI Use Disclosure

---

## ⚡ TL;DR

- 🎯 **Goal:** evaluate whether **baseline serum NfL** is associated with faster longitudinal motor deterioration in Parkinson's disease (PD), measured with the **MDS-UPDRS Part III** scale (H1), and test whether hierarchical **partial pooling** outperforms independent patient-level regressions (**no-pooling**) out of sample (H2).
- 📊 **Data:** the **Parkinson's Progression Markers Initiative (PPMI)** cohort; genetic consensus release 20251025), strictly filtered to serum NfL measurements across **1,189 patients** and **5,693 longitudinal observations** (up to 6.50 years of follow-up), retaining patients with 1 or 2 visits via partial pooling.
- 🧮 **Method:** a **Bayesian linear mixed-effects model** (correlated random intercept + random slope via a non-centered Cholesky LKJ prior) adjusting for baseline age, sex, **ON/OFF dopaminergic medication state**, **APOE ε4**, and **GBA** carrier status, fitted with **PyMC 6.0.1** and **NUTS**.
- ✅ **Result (H1):** the **time × NfL interaction** ($\beta_5$) is positive with a 95% highest density interval (HDI) excluding zero: **0.287 [0.044, 0.539]**, posterior probability **$P(\beta_5 > 0) = 0.988$**.
- 📉 **Result (H2):** in held-out final-visit validation, hierarchical partial pooling reduced **RMSE by 33.5%** overall (**6.90 vs. 10.37**, $n = 1,052$) and by **58.7%** in patients with only 3 visits (**5.24 vs. 12.67**, $n = 201$).
- 🔁 **Convergence:** $\hat{R} \le 1.01$ for all monitored parameters, **0 divergent transitions**, bulk ESS $\ge 582$ (tail ESS $\ge 1,016$), and max MCSE/SD of **4.16%** ($< 5\%$).

---

## 🔬 Background

Parkinson's disease (PD) is a progressive and clinically heterogeneous neurodegenerative disorder characterized by the loss of dopaminergic neurons in the substantia nigra pars compacta and the accumulation of misfolded $\alpha$-synuclein into Lewy bodies. Motor severity is routinely assessed using the **MDS-UPDRS Part III**, a clinician-rated scale that is inherently subjective and sensitive to symptomatic dopaminergic therapy (**ON/OFF medication states**), which complicates prognosis and clinical trial design.

**Neurofilament light chain (NfL)** is expressed in large-caliber myelinated axons and is released into the cerebrospinal fluid (CSF) and bloodstream in association with axonal injury and neurodegeneration. Because blood and CSF NfL levels are strongly correlated, **serum NfL** provides a minimally invasive proxy for tracking neurodegeneration.

To avoid attributing NfL variations solely to PD progression, the model jointly adjusts for **baseline age**, **sex**, **ON/OFF medication state**, and genetic markers (**APOE ε4** and **GBA** mutation carrier status).

<p align="center">
  <img src="docs/figures/nfl_csf_plasma.png" width="70%">
  <br>
  <em>Figure 1. Comparison of plasma and CSF NfL concentrations across experimental groups, illustrating their parallel increase and strong correlation.</em>
</p>

---

## 🗂 Data

| Item | Description |
|---|---|
| **Source** | [Parkinson's Progression Markers Initiative (PPMI)](https://www.ppmi-info.org/) |
| **Design** | Longitudinal, observational, multi-visit cohort (no $\ge 3$ visits exclusion filter) |
| **Outcome** | MDS-UPDRS Part III motor score |
| **Key predictor** | Baseline serum NfL (strictly serum, pg/mL; $\log_2$-transformed, mean-centered) |
| **Covariates** | Baseline age (mean-centered), sex, ON/OFF medication state, APOE ε4 carrier status, GBA mutation carrier status |
| **Final sample** | **1,189 patients** · **5,693 longitudinal observations** (9 with 1 visit, 128 with 2 visits, 1,052 with $\ge 3$ visits) |

### Cohort Summary ($N = 1,189$)

| Variable | Summary |
|---|---:|
| Patients ($N$) | 1,189 |
| Total longitudinal observations | 5,693 |
| Visits per patient, median (IQR) | 5.00 (3.00–6.00) |
| Follow-up duration (years), median (IQR) | 3.00 (1.30–5.00) |
| Baseline age (years), mean ± SD | 62.19 ± 9.50 |
| Sex, male $n$ (%) | 667 (56.1%) |
| APOE ε4 carriers, $n$ (%) | 262 (22.0%) |
| GBA mutation carriers, $n$ (%) | 227 (19.1%) |
| Observations in ON medication state, $n$ (%) | 1,543 (27.1%) |
| Baseline serum NfL (pg/mL), median (IQR) | 11.70 (8.65–16.00) |
| Baseline MDS-UPDRS Part III, mean ± SD | 12.66 ± 12.46 |

### Preprocessing

- **Strict serum filtering:** biospecimen records are filtered exclusively to serum NfL (`pg/mL`), averaging technical replicates within the same visit.
- **$\log_2$ transform** of baseline serum NfL, so a 1-unit increase corresponds to a doubling of concentration.
- **Mean-centering** of continuous predictors (baseline age and $\log_2$ baseline serum NfL) to improve MCMC sampling geometry.
- **Binarization** of APOE ε4 status, GBA pathogenic variant carrier status (e.g., N409S, L483P), and medication state (`1` = ON medication, `0` = OFF/untreated).
- **Time** $t_{ij}$ is measured in **years since the baseline visit** (up to 6.50 years).

> ⚠️ **PPMI data is not redistributed in this repository.** Access must be requested directly from PPMI under their data use agreement.

<p align="center">
  <img src="docs/figures/spaghetti_plot_hito1_real.png" width="70%">
  <br>
  <em>Figure 2. Spaghetti plot of individual MDS-UPDRS Part III trajectories over time since baseline visit in the PPMI cohort, grouped by baseline serum NfL quartiles.</em>
</p>

The trajectories illustrate substantial inter-patient variability, supporting a hierarchical **random-effects** formulation.

---

## 🧮 Model

A **Bayesian hierarchical (mixed-effects) linear model**. For patient *i* at visit *j*:

$$
y_{ij} \sim \mathcal{N}(\mu_{ij}, \sigma^2)
$$

$$
\mu_{ij} = (\beta_0 + u_{0i}) + (\beta_1 + u_{1i})\,t_{ij} + \beta_2\,\text{Age}_i + \beta_3\,\text{Sex}_i + \beta_4\,\text{NfL}_{i,0} + \beta_5\,(t_{ij} \times \text{NfL}_{i,0}) + \beta_6\,\text{MedON}_{ij} + \beta_7\,\text{APOE}_i + \beta_8\,\text{GBA}_i
$$

| Parameter | Meaning |
|---|---|
| $\beta_0$ | Population intercept (baseline motor score) |
| $\beta_1$ | Population-level annual progression rate (MDS-UPDRS III points / year) |
| $\beta_2$ | Effect of baseline age (mean-centered) |
| $\beta_3$ | Effect of sex (male vs. female) |
| $\beta_4$ | Effect of baseline serum NfL ($\log_2$, mean-centered) on baseline motor score |
| **$\beta_5$** | **Time × NfL interaction: change in annual motor progression slope per doubling of baseline NfL** ⭐ |
| $\beta_6$ | Effect of ON dopaminergic medication state |
| $\beta_7$ | Effect of APOE ε4 carrier status |
| $\beta_8$ | Effect of GBA mutation carrier status |
| $u_{0i}, u_{1i}$ | Correlated patient-specific random intercept and random slope |
| $\sigma$ | Residual observation noise standard deviation |

### Priors and Hierarchy

- **Intercept** $\beta_0$: $\mathcal{N}(20.0, 10.0^2)$ (mean 20.0, SD 10.0).
- **Fixed effects** $\beta_1 \dots \beta_8$: weakly informative $\mathcal{N}(0.0, 5.0^2)$ (mean 0.0, SD 5.0).
- **Random-effects covariance:** non-centered Cholesky parameterization using an **LKJ correlation prior** ($\eta = 2.0$) with **$\text{Exponential}(1.0)$** priors for both random-effect SDs.
- **Residual SD** $\sigma$: $\text{Exponential}(1.0)$.

<p align="center">
  <img src="graphics/DAG.png" width="85%">
  <br>
  <em>Figure 3. Directed Acyclic Graph (DAG) of the Bayesian hierarchical mixed-effects model, illustrating observed visit- and patient-level covariates, correlated random effects, and population-level priors.</em>
</p>

---

## ⚙️ Sampling Setup

| Setting | Value |
|---|---|
| Python | **3.13.14** |
| Libraries | **PyMC 6.0.1**, **ArviZ 1.1.0**, **Pandas 2.2.3**, **NumPy 2.4.4**, **Matplotlib 3.10.6** |
| Sampler | **NUTS** (No-U-Turn Sampler, Hamiltonian Monte Carlo) |
| Chains | 4 independent chains |
| Warm-up (tuning) | **2,000** iterations per chain |
| Sampling draws | **2,000** per chain |
| Total posterior samples | **8,000** |
| Target acceptance rate | **0.95** |
| Random seed | **42** |

---

## 📈 Results

### ✅ Convergence Diagnostics

All monitored parameters converged with **0 divergent transitions**, $\hat{R} \le 1.01$, bulk ESS $\ge 582$ (tail ESS $\ge 1,016$), and MCSE $< 4.16\%$ of the corresponding posterior SDs (all $< 5\%$).

**Table 1. MCMC diagnostics for fixed effects and residual SD**

| Parameter | | Mean | SD | 95% HDI | ESS (bulk) | $\hat{R}$ |
|---|---|---:|---:|---:|---:|---:|
| $\beta_0$ | Intercept | 12.640 | 0.606 | [11.461, 13.805] | 584 | 1.00 |
| $\beta_1$ | Time | 1.379 | 0.091 | [1.205, 1.555] | 3366 | 1.00 |
| $\beta_2$ | Age | −0.069 | 0.050 | [−0.170, 0.025] | 661 | 1.01 |
| $\beta_3$ | Sex | 1.940 | 0.728 | [0.557, 3.384] | 662 | 1.01 |
| $\beta_4$ | NfL₀ | 3.504 | 0.659 | [2.267, 4.855] | 610 | 1.01 |
| **$\beta_5$** | **Time × NfL₀** | **0.287** | **0.127** | **[0.044, 0.539]** | **2883** | **1.00** |
| $\beta_6$ | Med ON | −5.783 | 0.211 | [−6.197, −5.373] | 10148 | 1.00 |
| $\beta_7$ | APOE ε4 | 0.181 | 0.852 | [−1.433, 1.906] | 647 | 1.01 |
| $\beta_8$ | GBA | −2.077 | 0.886 | [−3.783, −0.347] | 582 | 1.01 |
| $\sigma$ | Residual SD | 5.252 | 0.061 | [5.139, 5.378] | 5025 | 1.00 |

### 📉 Motor Progression Trajectories & Fixed Effects (H1)

<p align="center">
  <img src="docs/figures/bayesian_stratification_panel.png" width="95%">
  <br>
  <em>Figure 4. Posterior predictive motor progression trajectories by baseline serum NfL percentiles (A) and 95% HDI forest plot of fixed-effect parameters (B).</em>
</p>

### 🎯 The Key Parameter: $\beta_5$

<p align="center">
  <img src="docs/figures/beta5_posterior_real.png" width="70%">
  <br>
  <em>Figure 5. Posterior distribution of the interaction parameter ($\beta_5$), showing the posterior mean, 95% HDI, and posterior probability $P(\beta_5 > 0) = 0.9876$.</em>
</p>

| Quantity | Estimate |
|---|---:|
| Posterior mean of $\beta_5$ | **0.287** points/year per $\log_2$ NfL |
| 95% HDI of $\beta_5$ | **[0.044, 0.539]** (excludes 0) |
| Posterior probability $P(\beta_5 > 0)$ | **0.988** (98.76%) |
| Mean progression rate $\beta_1$ | **1.379** MDS-UPDRS III points/year |

### 🧪 Partial Pooling vs. No-Pooling Validation (H2)

Out-of-sample evaluation was performed by holding out the final visit of every participant with $\ge 3$ visits ($n = 1,052$), refitting the hierarchical model on the remaining observations, and comparing predictions against independent patient-level OLS regressions (no-pooling):

| Subgroup | $n$ | Partial Pooling (RMSE / MAE) | No-Pooling OLS (RMSE / MAE) | RMSE Improvement |
|---|---:|---:|---:|---:|
| All patients ($\ge 3$ visits) | 1,052 | **6.90 / 4.90** | 10.37 / 6.71 | **−33.5%** |
| Few visits ($= 3$ visits, 2 in train) | 201 | **5.24 / 3.71** | 12.67 / 6.49 | **−58.7%** |
| Multiple visits ($\ge 4$ visits) | 851 | **7.24 / 5.18** | 9.74 / 6.76 | **−25.7%** |

---

## 💡 Interpretation

- **Baseline NfL association:** the 95% HDI of $\beta_5$ lies entirely above zero ($P(\beta_5 > 0) = 0.988$), supporting an association between higher baseline serum NfL and steeper annual MDS-UPDRS Part III worsening even after adjusting for ON-medication state and APOE/GBA genotypes.
- **Medication & genetic covariates:** the large negative posterior estimate for ON medication ($\beta_6 = -5.783$) reflects symptomatic dopaminergic relief and underscores the need to control for ON/OFF state. The negative baseline offset for GBA carriers ($\beta_8 = -2.077$) reflects the composition of the PPMI genetic cohort, which enrolls both symptomatic and unaffected mutation carriers with minimal baseline motor deficits.
- **Value of partial pooling:** shrinking noisy patient-specific slopes toward the population trajectory substantially reduces out-of-sample error in unequal follow-up cohorts, especially in patients with short follow-up.
- **Clinical relevance:**
  - 🧑‍⚕️ **Patient stratification:** helps identify individuals at higher risk of faster motor worsening for clinical planning.
  - 🧪 **Clinical trials:** baseline serum NfL stratification can help balance treatment and control arms against PD progression heterogeneity.
  - 🩸 **Practicality:** serum sampling is far less invasive than lumbar puncture and strongly correlates with CSF NfL.

---

## 🔁 Reproducibility

- Exact software versions (**Python 3.13.14**, **PyMC 6.0.1**, **ArviZ 1.1.0**, **Pandas 2.2.3**, **NumPy 2.4.4**, **Matplotlib 3.10.6**), model priors, and NUTS configuration are documented above.
- Sampling uses a fixed random seed (`random_seed=42`) and diagnostics are checked via $\hat{R}$, bulk/tail ESS, MCSE/SD, and divergent transitions.
- Raw PPMI CSV files must be obtained directly from PPMI under their data use agreement.

---

## ⚠️ Limitations

- 🔗 **Association, not causation:** observational cohort data support prognostic association rather than causal inference.
- 🩸 **Baseline biomarker only:** the model uses baseline serum NfL rather than repeated longitudinal NfL measurements over time.
- 🧬 **Non-specificity:** NfL rises in other neurodegenerative conditions and is not a standalone diagnostic biomarker for PD.
- 📏 **Clinical scale & unmodeled covariates:** MDS-UPDRS Part III retains inter-rater subjectivity, and additional covariates such as levodopa equivalent daily dose (LEDD) and disease subtype were not modeled here.
- 📐 **Linear trajectories:** progression is modeled linearly over time; non-linear motor trajectories are not captured.

---

## 📚 Citation

If you use this work, please cite it:

```bibtex
@misc{vidalcuadrado_nfl_pd,
  author       = {Vidal Cuadrado, Ricardo},
  title        = {Longitudinal Modeling of Motor Progression in Parkinson's Disease
                  Using Baseline Serum NfL and Bayesian Multilevel Models},
  howpublished = {\url{[https://github.com/ricvidaal/bayes-nfl-parkinson](https://github.com/ricvidaal/bayes-nfl-parkinson)}},
  note         = {Universidad San Pablo CEU, Madrid, Spain}
}
