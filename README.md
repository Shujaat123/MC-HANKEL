# MC-HANKEL

## Model-Consistent 3D Structured-Hankel Completion for Electromagnetic Source Reconstruction

MATLAB implementation of **MC-Hankel**, a model-consistent three-dimensional structured-Hankel completion method for reconstructing electromagnetic current sources from sparse multifrequency far-field measurements.

The method augments joint 3D ALOHA-style low-rank Hankel completion with an explicit projection onto the admissible Maxwell source model. This prevents the completed vector Fourier coefficients from drifting outside the physical source subspace while retaining the structured low-rank prior.

The accompanying manuscript is titled:

> **Model-Consistent Three-Dimensional Structured-Hankel Completion for Sparse Multifrequency Electromagnetic Source Reconstruction**

### Authors

Atyab Khalifa Al-Shaqsi, Heba Mohammed Al-Subhi, Xianchao Wang, Shujaat Khan, and Abdul Wahab

---

## Overview

For a known polarization vector \(\widehat{\mathbf p}\), the Fourier-domain current model is

\[
\widehat{\mathbf J}(\boldsymbol{\ell})
=
\widehat{\mathbf p}\,\widehat f(\boldsymbol{\ell})
+
i\left(\widehat{\mathbf p}\times\boldsymbol{\kappa}_{\boldsymbol{\ell}}\right)
\widehat g(\boldsymbol{\ell}).
\]

Standard multichannel structured-Hankel completion can exploit common low-rank structure across the three current components, but it does not explicitly guarantee that every reconstructed Fourier coefficient satisfies this Maxwell source decomposition.

MC-Hankel alternates between:

1. joint low-rank 3D structured-Hankel completion;
2. projection onto the Maxwell source subspace;
3. conjugate-symmetry enforcement for real-valued spatial sources; and
4. measured-data consistency.

For the purely curl-type source \(J_1\), the longitudinal term is suppressed by enforcing \(\widehat f=0\). For the mixed source \(J_2\), both \(\widehat f\) and \(\widehat g\) are estimated.

---

## Main Features

- Model-consistent joint 3D structured-Hankel completion.
- Closed-form Maxwell-model projection at every reconstruction iteration.
- Two source models:
  - **J1:** curl-type source;
  - **J2:** mixed \(f\widehat{\mathbf p}+\widehat{\mathbf p}\times\nabla g\) source.
- Sampling rates of **30%, 40%, and 50%**.
- Clean measurements and **10 dB AWGN** experiments.
- Comparison with:
  - zero-filled subsampling;
  - complex \(\ell_1\)-compressed sensing;
  - standard joint 3D ALOHA;
  - proposed MC-Hankel.
- Full-volume evaluation using PSNR, tri-planar SSIM, NMSE, relative \(\ell_2\) error, Dice overlap, and Maxwell-model residual.
- Reproducible paired Monte Carlo trials.
- Paired Wilcoxon signed-rank tests, Holm correction, bootstrap confidence intervals, effect sizes, and win rates.
- Manuscript-ready figures, CSV summaries, and LaTeX tables.

---

## Repository Structure

A compact public repository is recommended:

```text
MC-HANKEL/
├── README.md
├── LICENSE
│
├── START_HERE_MODEL_CONSISTENT.m
├── run_model_consistent_comparison.m
├── validate_model_projection.m
├── source_registry_model_consistent.m
│
├── mc_aloha3d_maxwell.m
├── aloha3d_joint_admm.m
├── project_maxwell_model.m
├── maxwell_model_residual.m
├── hankelize3d.m
├── dehankelize3d.m
├── symmetrize_fourier_volume.m
│
├── l1cs_dct3_admm.m
├── l1cs_joint_group_fista.m
├── dct3_apply.m
├── orthonormal_dct_matrix.m
│
├── maxwell_current_coefficients.m
├── maxwell_fg_coefficients.m
├── reconstruct_current_from_fourier.m
├── reconstruct_current_components_from_fourier.m
├── volume_metrics_3d.m
├── image_metrics.m
│
├── make_nested_symmetric_masks.m
├── make_nested_random_masks.m
├── add_complex_awgn.m
│
├── paired_significance_analysis.m
├── write_model_consistent_tables.m
├── write_significance_tables.m
│
├── plot_model_consistent_qualitative.m
├── plot_model_consistent_metrics.m
├── plot_model_residual_ablation.m
├── plot_paired_improvements.m
├── render_model_consistent_3D.m
├── run_final_MC3D_figures.m
│
├── data/
│   ├── J1_farfield.mat
│   └── J2_farfield.mat
│
└── results_model_consistent/
    ├── configuration.txt
    ├── MC3D_summary_metrics.csv
    ├── MC3D_detailed_metrics.csv
    ├── MC3D_paired_significance.csv
    ├── Fig1_MC3D_qualitative.png
    ├── Fig2_MC3D_full_volume_metrics.png
    └── Fig3_MC3D_model_residual.png
```

Additional plotting and diagnostic utilities may also be included, but large generated checkpoints and duplicate figures are better distributed separately.

---

## Requirements

- MATLAB **R2019b or newer** is recommended.
- The core reconstruction and statistical analysis do **not** require CVX.
- The paired statistical routines are implemented locally and do not require the Statistics and Machine Learning Toolbox.

Clone the repository:

```bash
git clone https://github.com/Shujaat123/MC-HANKEL.git
cd MC-HANKEL
```

Then open MATLAB in the repository directory.

---

## Quick Start

Run:

```matlab
START_HERE_MODEL_CONSISTENT
```

This executes the Maxwell-model validation, runs the J1/J2 comparison, and generates the main reconstruction outputs.

The supplied experiment driver uses:

```matlab
cfg.num_trials = 5;
```

for a relatively quick reproducibility run.

For final Monte Carlo experiments, change the configuration in `run_model_consistent_comparison.m` to:

```matlab
cfg.num_trials = 30;
cfg.volume_ssim_slice_stride = 1;
```

The second setting evaluates SSIM on every non-negligible slice in all three orientations and therefore increases runtime.

---

## Experimental Configuration

The default experiments use:

| Setting | Value |
|---|---|
| Sources | J1, J2 |
| Sampling rates | 30%, 40%, 50% |
| Noise conditions | Clean, 10 dB AWGN |
| Spatial reconstruction grid | \(101^3\) |
| Hankel patch size | \(3\times3\times3\) |
| J1 Hankel rank | 22 |
| J2 Hankel rank | 30 |
| ALOHA penalty \(\mu\) | 10 |
| Structured-Hankel iterations | 30 |
| Model relaxation | 1.0 |

The same Hankel patch size, penalty, and iteration budget are used for standard joint 3D ALOHA and MC-Hankel so that the primary algorithmic difference is the Maxwell-model projection.

---

## Validation

The Maxwell projection can be checked independently by running:

```matlab
validate_model_projection
```

The validation verifies that:

- an already model-consistent coefficient volume is unchanged by projection;
- the projector is numerically idempotent;
- a perturbed coefficient volume is projected back onto the admissible source model.

The script uses numerical assertions and will terminate if the projection errors exceed the specified tolerances.

---

## Reproducibility

Sampling masks and AWGN realizations use deterministic trial-dependent random seeds. The compared reconstruction methods operate on the same mask and noise realization within each trial, enabling paired statistical analysis.

The experiment produces:

```text
results_model_consistent/
├── MC3D_detailed_metrics.csv
├── MC3D_summary_metrics.csv
├── MC3D_paired_significance.csv
├── MC3D_complete_results.mat
├── Fig1_MC3D_qualitative.png/.pdf
├── Fig2_MC3D_full_volume_metrics.png/.pdf
├── Fig3_MC3D_model_residual.png/.pdf
└── reconstruction_3D/
```

For a public GitHub repository, it is recommended to commit the compact CSV summaries and selected PNG figures, while keeping large `.mat` checkpoints and high-resolution intermediate PDFs outside normal Git history.

---

## Evaluation Metrics

The code reports full-volume and structural metrics including:

- PSNR;
- tri-planar SSIM;
- NMSE;
- relative \(\ell_2\) error;
- Dice overlap at two relative thresholds;
- Maxwell-model residual;
- reconstruction runtime.

For paired Monte Carlo analysis, the package additionally reports:

- mean and median paired improvement;
- bootstrap 95% confidence interval;
- paired Wilcoxon signed-rank test;
- Holm-adjusted \(p\)-value;
- paired Cohen's \(d_z\);
- rank-biserial effect size;
- trial win rate.

---

## Example Figures

When the supplied compact results are included in the repository, the main figures can be displayed directly from GitHub.

### Qualitative reconstruction

![MC-Hankel qualitative reconstruction](results_model_consistent/Fig1_MC3D_qualitative.png)

### Full-volume metrics

![MC-Hankel full-volume metrics](results_model_consistent/Fig2_MC3D_full_volume_metrics.png)

### Maxwell-model residual

![MC-Hankel model residual](results_model_consistent/Fig3_MC3D_model_residual.png)

---

## Important Note on Statistical Results

The compact example results currently supplied with the code were generated using **5 paired trials**. They are useful for checking the implementation and reproducing the workflow, but final inferential statistical claims should be based on the intended **30-trial** experiment.

Because exact paired tests with only five trials have limited resolution, the example significance files should not be interpreted as final manuscript evidence.

---

## Key Files

| File | Purpose |
|---|---|
| `mc_aloha3d_maxwell.m` | Proposed model-consistent 3D structured-Hankel reconstruction |
| `project_maxwell_model.m` | Closed-form projection onto the Maxwell source subspace |
| `maxwell_model_residual.m` | Measures deviation from the assumed source model |
| `aloha3d_joint_admm.m` | Standard joint 3D ALOHA baseline |
| `run_model_consistent_comparison.m` | Main J1/J2 Monte Carlo experiment |
| `validate_model_projection.m` | Numerical unit tests for the physical projection |
| `volume_metrics_3d.m` | Full-volume PSNR, SSIM, NMSE, relative error, and Dice metrics |
| `paired_significance_analysis.m` | Paired statistical analysis |
| `run_final_MC3D_figures.m` | Generates manuscript-oriented figures |

---

## Data

The repository uses the supplied benchmark far-field data:

```text
data/J1_farfield.mat
data/J2_farfield.mat
```

These files are required by the default experiment scripts.

If the data are redistributed publicly, please ensure that their provenance and redistribution permissions are compatible with the repository license.

---

## Citation

If you use this code, please cite the associated manuscript:

**A. K. Al-Shaqsi, H. M. Al-Subhi, X. Wang, S. Khan, and A. Wahab,  
“Model-Consistent Three-Dimensional Structured-Hankel Completion for Sparse Multifrequency Electromagnetic Source Reconstruction.”**

Publication venue, year, DOI, and BibTeX information can be added here once available.

---

## License

A license should be added before public reuse of the code. MIT or BSD-3-Clause are common permissive choices, subject to the authors' and institutions' requirements.

---

## Contact

For questions regarding the implementation, please open a GitHub issue in this repository.
