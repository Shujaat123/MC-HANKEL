# MC-HANKEL

## Model-Consistent 3D Structured-Hankel Completion for Electromagnetic Source Reconstruction

MATLAB implementation of **MC-Hankel**, a model-consistent three-dimensional structured-Hankel completion framework for reconstructing electromagnetic current sources from sparse multifrequency far-field measurements.

The method combines joint 3D structured-Hankel low-rank completion with an explicit projection onto the admissible Maxwell source model, helping keep reconstructed vector Fourier coefficients physically consistent during completion.

### Authors

**Shujaat Khan and Abdul Wahab**

---

## Overview

For a known polarization vector $\widehat{\mathbf p}$, the Fourier-domain current model is

$$
\widehat{\mathbf J}(\boldsymbol{\ell})
=
\widehat{\mathbf p}\,\widehat f(\boldsymbol{\ell})
+
i\left(\widehat{\mathbf p}\times\boldsymbol{\kappa}_{\boldsymbol{\ell}}\right)
\widehat g(\boldsymbol{\ell}).
$$

Standard multichannel structured-Hankel completion can exploit common low-rank structure across the three current components, but it does not explicitly guarantee that every reconstructed Fourier coefficient satisfies this Maxwell source decomposition.

MC-Hankel alternates between:

1. joint low-rank 3D structured-Hankel completion;
2. projection onto the Maxwell source subspace;
3. conjugate-symmetry enforcement for real-valued spatial sources; and
4. measured-data consistency.

For the purely curl-type source $J_1$, the longitudinal term is suppressed by enforcing $\widehat f=0$. For the mixed source $J_2$, both $\widehat f$ and $\widehat g$ are estimated.

---

## Main Features

- Model-consistent joint 3D structured-Hankel completion.
- Closed-form Maxwell-model projection during reconstruction.
- Two source models:
  - **J1:** curl-type source;
  - **J2:** mixed $f\widehat{\mathbf p}+\widehat{\mathbf p}\times\nabla g$ source.
- Sampling rates of **30%, 40%, and 50%**.
- Clean measurements and **10 dB AWGN** experiments.
- Comparison with:
  - zero-filled subsampling;
  - complex $\ell_1$-compressed sensing;
  - standard joint 3D ALOHA;
  - proposed MC-Hankel.
- Full-volume evaluation using PSNR, tri-planar SSIM, NMSE, relative $\ell_2$ error, Dice overlap, and Maxwell-model residual.
- Deterministic paired Monte Carlo trials.
- Paired Wilcoxon signed-rank tests, Holm correction, bootstrap confidence intervals, effect sizes, and win rates.

---

## Repository Contents

```text
MC-HANKEL/
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── START_HERE.m
├── START_HERE_MODEL_CONSISTENT.m
├── run_model_consistent_comparison.m
├── validate_installation.m
├── validate_model_projection.m
├── source_registry_model_consistent.m
├── mc_aloha3d_maxwell.m
├── aloha3d_joint_admm.m
├── project_maxwell_model.m
├── maxwell_model_residual.m
├── hankelize3d.m
├── dehankelize3d.m
├── l1cs_dct3_admm.m
├── l1cs_joint_group_fista.m
├── volume_metrics_3d.m
├── paired_significance_analysis.m
├── data/
│   ├── J1_farfield.mat
│   └── J2_farfield.mat
└── results_model_consistent/
    ├── configuration.txt
    ├── MC3D_summary_metrics.csv
    ├── MC3D_detailed_metrics.csv
    ├── MC3D_paired_significance.csv
    ├── Table1_MC3D_results.tex
    ├── Fig1_MC3D_qualitative.png
    ├── Fig2_MC3D_full_volume_metrics.png
    └── Fig3_MC3D_model_residual.png
```

Additional MATLAB helper functions used by the reconstruction and visualization pipelines are included at the repository root.

Large generated reconstruction checkpoints and high-resolution PDF renderings are intentionally excluded from Git tracking.

---

## Requirements

- MATLAB **R2019b or newer** is recommended.
- CVX is **not required** by the supplied reconstruction pipeline.
- The supplied paired statistical routines are implemented locally.

Clone the repository:

```bash
git clone https://github.com/Shujaat123/MC-HANKEL.git
cd MC-HANKEL
```

Then open MATLAB in the repository directory.

---

## Quick Start

Run the main entry point:

```matlab
START_HERE
```

This first validates the public package and then runs the model-consistent MC-Hankel experiment.

You can also run the model-specific entry point directly:

```matlab
START_HERE_MODEL_CONSISTENT
```

To validate only the Maxwell projection:

```matlab
validate_model_projection
```

---

## Experimental Configuration

The supplied experiment driver currently uses:

```matlab
cfg.num_trials = 5;
```

This is intended as a relatively quick reproducibility run. For the intended final Monte Carlo experiment, use:

```matlab
cfg.num_trials = 30;
cfg.volume_ssim_slice_stride = 1;
```

The default experimental settings are:

| Setting | Value |
|---|---|
| Sources | J1, J2 |
| Sampling rates | 30%, 40%, 50% |
| Noise conditions | Clean, 10 dB AWGN |
| Spatial reconstruction grid | $101^3$ |
| Hankel patch size | $3\times3\times3$ |
| J1 Hankel rank | 22 |
| J2 Hankel rank | 30 |
| ALOHA penalty $\mu$ | 10 |
| Structured-Hankel iterations | 30 |
| Model relaxation | 1.0 |

Standard joint 3D ALOHA and MC-Hankel use the same patch size, rank, penalty, and iteration budget for each source. The explicit Maxwell-model projection is therefore the principal algorithmic distinction in the proposed reconstruction.

---

## Reproducibility

Sampling masks and AWGN realizations use deterministic trial-dependent random seeds. All reconstruction methods are evaluated using the same mask and noise realization within each paired trial.

Running the full experiment generates outputs under:

```text
results_model_consistent/
```

including detailed metrics, summary metrics, paired statistics, figures, and optional reconstruction checkpoints.

The repository intentionally tracks only compact CSV/PNG/TeX outputs. Large generated `.mat` checkpoints and high-resolution PDFs are ignored by `.gitignore`.

---

## Evaluation Metrics

The implementation reports:

- PSNR;
- tri-planar SSIM;
- NMSE;
- relative $\ell_2$ error;
- Dice overlap at two relative thresholds;
- Maxwell-model residual; and
- reconstruction runtime.

The paired Monte Carlo analysis additionally reports mean and median paired improvement, bootstrap 95% confidence intervals, paired Wilcoxon signed-rank tests, Holm-adjusted $p$-values, paired Cohen's $d_z$, rank-biserial effect size, and trial win rate.

---

## Example Results

### Qualitative reconstruction

![MC-Hankel qualitative reconstruction](results_model_consistent/Fig1_MC3D_qualitative.png)

### Full-volume metrics

![MC-Hankel full-volume metrics](results_model_consistent/Fig2_MC3D_full_volume_metrics.png)

### Maxwell-model residual

![MC-Hankel model residual](results_model_consistent/Fig3_MC3D_model_residual.png)

> **Statistical note:** The compact results currently included in this repository were generated using 5 paired trials for implementation/reproducibility checking. Final inferential statistical claims should use the intended larger Monte Carlo experiment.

---

## Key Files

| File | Purpose |
|---|---|
| `START_HERE.m` | Main public entry point |
| `run_model_consistent_comparison.m` | Main J1/J2 Monte Carlo experiment |
| `mc_aloha3d_maxwell.m` | Proposed model-consistent 3D structured-Hankel reconstruction |
| `project_maxwell_model.m` | Projection onto the Maxwell source subspace |
| `maxwell_model_residual.m` | Measures deviation from the assumed source model |
| `aloha3d_joint_admm.m` | Standard joint 3D ALOHA baseline |
| `l1cs_dct3_admm.m` | Complex $\ell_1$-CS baseline |
| `validate_model_projection.m` | Numerical validation of the physical projection |
| `volume_metrics_3d.m` | Full-volume quantitative metrics |
| `paired_significance_analysis.m` | Paired statistical analysis |

---

## Data

The repository includes the supplied benchmark far-field files:

```text
data/J1_farfield.mat
data/J2_farfield.mat
```

These files are required by the default experiment scripts.

---

## Citation

If you use this code, please cite the associated work:

**Shujaat Khan and Abdul Wahab,  
“Model-Consistent Three-Dimensional Structured-Hankel Completion for Sparse Multifrequency Electromagnetic Source Reconstruction.”**

Publication venue, year, DOI, and final BibTeX information can be added after publication. GitHub citation metadata are also provided in `CITATION.cff`.

---

## License

This project is licensed under the **MIT License**. See the [`LICENSE`](LICENSE) file for the full license text.

---

## Contact

For implementation questions, bug reports, or reproducibility issues, please open an issue in this GitHub repository.
