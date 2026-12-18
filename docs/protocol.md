# Experimental protocol

[Back to the quick start](../README.md)

## Measurements and prior

For a prescribed unit polarization $p$ and Fourier lattice vector $k_\ell=2\pi\ell/a$, the current model is

$$
X_\ell=p f_\ell + i(p\times k_\ell) g_\ell .
$$

J1 sets $f=0$. J2 uses both densities. The magnetic observation at nonzero $\ell$ is proportional to the cross product of the unit observation direction and $X_\ell$. This measurement does not observe the longitudinal component of a general current. The projection restricts each vector to the source subspace above.

Each input in [data](../data/) contains a fully sampled reference and acquisition geometry. [prepare_source.m](../private/prepare_source.m) constructs the scoring reference and passes only geometry to the inversion routines. [run_case.m](../private/run_case.m) applies the acquired mask before inversion. It also computes predictions on the complementary clean field.

- The lattice contains 9,260 nonzero sites in a 21 × 21 × 21 cube. Nested conjugate-pair masks acquire 2,778, 3,704 or 4,630 sites. Prediction excludes the origin and uses the remaining 6,482, 5,556 or 4,630 sites. Other frequencies on a held-out ray may be acquired.
- Circular complex noise is added to the acquired far field. Its variance is calibrated from the acquired signal power. The noisy data weight is the larger of 0.65 and $1-(1+10^{s/10})^{-1/2}$ for SNR $s$ in dB. Clean observations use unit weight.
- J1 uses zero DC. For J2, [scalar_pilot.m](../private/scalar_pilot.m) completes the measured scalar spectrum with a free origin. Its real central value is the common input to all primary methods. Soft data fidelity may change the final estimate. The pilot depends on a low-rank prior because the nonzero samples alone cannot identify the mean.
- The exact current sets the reference for scoring. Only the separate **MC_oracle** control uses its mean as reconstruction input. The reference DC recorded in a CSV is a scoring value.
- The mask seed is 20260730 + 100000 × source number + 1000 × trial. The noise seed is 20260730 + 1000000 × source number + 10000 × trial + SNR. Each trial shares noise draws across nested masks, with separate power calibration for each rate.

## Methods

| CSV identifier | Computation |
| --- | --- |
| sub | Zero-fill missing nonzero coefficients |
| L1 | Complex DCT recovery of the scalar densities |
| ALOHA | Joint three-channel Hankel completion |
| scalar_independent | Complete each active scalar density at rank 12 |
| final_only | Apply symmetry during iteration and project the final estimate |
| initial_final | Also project the initial estimate and the target used for fidelity |
| MC | Add projection during every iteration to the initial_final configuration |

The vector solvers use 3 × 3 × 3 patches, rank 22 for J1 or 30 for mixed sources, penalty 10 and 30 iterations. The scalar pilot uses rank 12. The DCT baseline uses penalty 20, at most 800 iterations and tolerance 1e-6. Synthesis uses a 101 × 101 × 101 grid.

## Results and checks

| File under reference/ | Contents |
| --- | --- |
| benchmark/trials.csv | 5,040 primary scores keyed by Source, Trial, SNR, Rate and Method |
| benchmark/summary.csv | 168 method-condition means and sample standard deviations |
| benchmark/paired.csv | 1,008 comparisons of MC with six alternatives on seven metrics |
| benchmark/diagnostics.csv | A subset of the same trials with timing, residuals and seeds at 5 and 20 dB |
| controls/trials.csv | 3,240 evaluations with Variant in the key |
| controls/summary.csv and controls/paired.csv | 108 groups and 665 contrasts in separate testing families |
| controls/histories.csv | Objective, primal and dual residuals over 30 iterations in 120 runs |
| clean_J2_matched.csv | Historical comparison of the first five clean J2 masks with reference and estimated DC |

The original benchmark was computed in two batches, clean and 10 dB followed by 5 and 20 dB. Trial 1 at clean and 10 dB was regenerated for the spectra. The v2 launcher schedules each primary acquisition once and uses the same numerical kernels for every SNR. It writes the same primary score columns in a different row order. The new driver uses a common benchmark label across both batches. Archived timing metadata retains its original labels. The comparison routine matches keys, so row order is immaterial.

VectorRel is the relative full-vector current error. HeldRel is the relative magnetic prediction error on withheld nonzero sites. MagRel is relative magnitude error. Multiply these fractions by 100 for percentages. The remaining metrics are full-volume PSNR in dB, tri-planar SSIM and Dice overlap at 25% and 55% of the reference peak. ModelFloor is the excluded norm fraction for a specified source subspace. TotalSec includes preparation, solver and synthesis. Preparation already includes the pilot.

Positive Gain favors MC. For relative errors the sign is comparator minus MC. For other scores it is MC minus comparator. Intervals use 10,000 paired bootstrap samples with seed 108. The exact two-sided signed-rank test removes zero differences and uses average ranks for ties. Holm adjustment groups comparisons by comparator and metric separately within each study. Numerical ties between equivalent controls can change rank after decimal export. Use the archived statistics for the original full-precision run.

## Control variants

- **matched** tests input, internal and final projection, internal symmetry and relaxation values 0, 0.25, 0.5, 0.75 and 1 at 40% with clean and 10 dB data. It includes the two-block scalar control and DC replacements for J2.
- **dc** extends the zero, estimated and reference DC comparisons to 30% and 50% for clean and 10 dB J2.
- **rotation** changes the assumed J2 polarization by 5 degrees. **extra_current** adds an orthogonal current of relative norm 0.1. **variable** changes the sampling density, which also changes the prediction set.
- **phantom** evaluates a smooth Gaussian mixture (J3) and a discontinuous torus (J4). These and the three preceding perturbation studies use 40% sampling at 10 dB.

Each condition uses 30 paired trials. The extra controls share some primary cases. Do not add the diagnostic, historical or control rows to the primary trial count.
