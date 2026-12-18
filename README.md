# MC-HANKEL

**3D electromagnetic source reconstruction from sparse multi-frequency magnetic far fields**

Shujaat Khan and Abdul Wahab · MATLAB · [MIT license](LICENSE) · [Release notes](RELEASE_NOTES.md)

MC-Hankel alternates joint structured-Hankel completion of the three current components with projection onto a source model with **known polarization**. This repository contains the two input datasets, the MATLAB solvers, the experimental controls and the trial-level results.

![Central magnitude slices for J1 and J2 at 30 percent sampling](docs/slices.png)

*Trial 1 at 30% sampling. Each row uses its reference peak for the color scale. IF projects the input and final estimate. MC also projects during every iteration. The J2 reconstructions share a mean estimated from the acquired data.*

## Quick start

Open the repository root in MATLAB. Keep it as the Current Folder and leave the historical code off your MATLAB path. The reference experiments used MATLAB R2024a Update 6 on 64-bit Windows. The scripts use base MATLAB.

| Goal | MATLAB command |
| --- | --- |
| Inspect the archived benchmark and count significant reductions | `verify_results('reference')` |
| Run six small test cases and display the J2 example | `START_HERE` |
| Compare the six cases with the archived scores | `verify_results('smoke')` |
| Recompute all 24 primary conditions | `run_mc_hankel('benchmark')` |
| Run the separate projection, DC, geometry and mismatch controls | `run_mc_hankel('controls')` |
| Recompute both studies | `run_mc_hankel('all')` |

The full run computes all four noise settings from the two input MAT files. No precomputed scores are used to reconstruct the currents. A run writes to `results/<study>/` and saves a checkpoint after each acquisition. Repeat the same command to resume. Use a fresh output folder after changing the data or code. Run one process per working copy.

After a full run, compare the trial scores by source, trial, SNR, rate and method. Control comparisons also match the variant.

```matlab
verify_results('benchmark')
verify_results('controls')
view_trial('J2',10,50)
[volumes,snapshot] = view_trial('J1',Inf,30);
```

The comparison checks the DC inputs, reference means and seven scores with absolute tolerance 1e-5. Timings are excluded. Numerical differences can depend on the MATLAB release and linear algebra libraries.

### Inspect the volumes without rerunning the solvers

Download **MC-HANKEL-v2.0-results.zip** from [Releases](https://github.com/Shujaat123/MC-HANKEL/releases) and extract it in the repository root. The expected path is `published/spectra/`. The archive contains all 24 first-trial spectra, copies of the reference tables and SHA-256 checksums.

```matlab
view_trial('J2',10,50,'reference')
[volumes,snapshot] = view_trial('J1',Inf,30,'reference');
```

Rates in MATLAB viewer calls use percent. The CSV files use fractions. `Inf` denotes clean data.

## What the benchmark measures

J1 is a pure curl current. J2 combines a polarized term with a curl term. The primary comparison uses 30 independent paired trials per condition, two sources, 30%, 40% and 50% sampling, and clean, 20, 10 and 5 dB fields. Each acquisition is shared by all seven methods. This gives 720 acquisitions and 5,040 method evaluations.

| Comparator | Lower vector current error with MC | Lower held-out field error with MC |
| --- | ---: | ---: |
| Joint ALOHA | 24/24 | 24/24 |
| Independent scalar completion | 24/24 | 24/24 |
| Final projection only | 22/24 | 17/24 |
| Input and final projection (IF) | 22/24 | 18/24 |

Counts require a positive mean error reduction and a two-sided Holm-adjusted signed-rank probability below 0.05. Each metric and comparator has its own family of 24 conditions. [Paired results](reference/benchmark/paired.csv) include wins and pointwise 95% bootstrap intervals.

![Paired changes in current and prediction errors when adding internal projection](docs/paired.png)

*IF minus MC, in percentage points. Filled symbols mark significant differences. Both methods use the same projected target, input and final projections, symmetry, data weight, ranks and iteration count.*

**Scope.** For clean J2 at 50% sampling the mean current gain over IF is only 0.04 percentage points. In the two additional geometries at 40% sampling and 10 dB, independent scalar completion gives lower mean current and field errors than MC. A projection residual near machine precision shows that the estimate satisfies the imposed model. It cannot establish reconstruction accuracy.

## Files and reproducibility

- [Protocol and column definitions](docs/protocol.md) describes sampling, noise, projection controls and the zero-frequency estimate.
- [Primary results](reference/benchmark/) contain trial scores, summary statistics, paired comparisons and timing diagnostics.
- [Controls](reference/controls/) contain 3,240 method evaluations and 120 iteration histories. Shared acquisitions are analyzed separately.
- [Solver code](private/) includes the acquisition, scalar pilot, forward map, reconstruction and statistical analysis.
- [Historical implementation](legacy/) preserves the original five-trial study at [fe82feb](https://github.com/Shujaat123/MC-HANKEL/tree/fe82feb6a5e5bc4355199206102ed1af75b59c7f). It supplies the exact J2 mean and uses the original noise calibration. Use the root entry points for v2.

## Citation

Use [CITATION.cff](CITATION.cff) for the software citation. The associated preprint is Shujaat Khan and Abdul Wahab, *Model-consistent structured-Hankel matrix completion for 3D sparse multi-frequency electromagnetic source reconstruction*, [arXiv:2608.12044](https://arxiv.org/abs/2608.12044). The v2 protocol and results are documented above.
