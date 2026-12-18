# MC-HANKEL v2.0

This release reconstructs three-dimensional electromagnetic currents with a known polarization. Run the study in MATLAB from the repository root.

- Estimate the mixed-source mean from the acquired coefficients with a rank-12 scalar pilot.
- Compare joint ALOHA, independent scalar completion, final projection, matched input and final projection, MC-Hankel, zero filling and DCT recovery.
- Evaluate full-vector current and held-out field errors across 24 conditions with 30 paired trials per condition.
- Examine polarization error, an additional current outside the assumed model, variable-density sampling, relaxation, symmetry and two additional geometries.

Use **START_HERE** in MATLAB for the six-case demonstration. Use **run_mc_hankel('all')** for a new computation of the benchmark and controls. The reference CSV files are included in the repository.

The optional **MC-HANKEL-v2.0-results.zip** asset adds all 24 first-trial spectra, the reference tables and file checksums. Extract the archive into the repository root to create the **published/** folder. Use **view_trial('J2',10,50,'reference')** to inspect the stored data.

The historical five-trial implementation is preserved under **legacy/**. Its mixed-source input uses the reference mean. The v2 benchmark estimates that quantity separately for each acquisition.
