# Preprocessing and DTI / DKI fit

The script [Example1_Preprocessing.m](Example1_Preprocessing.m) applies common preprocessing steps to diffusion MRI data in the `.nii/.bval/.bvec` format and exports the DTI metrics to NIfTI. Set the `RawNii` folder of the example dataset as working directory and run the script section by section.

| Step | Function |
|---|---|
| Save outputs as `.nii.gz` (optional) | `MRTQuant.EnforceNiiGz` |
| b-matrix from `.bval/.bvec` | `MRTQuant.b_Matrix_from_bval_bvec` |
| Consistent image orientation | `MRTQuant.FlipPermuteSpatialDimensions` |
| Resample the T1 to 2 mm | `MRTQuant.ResampleDataSpatially` |
| Signal drift correction (optional) | `MRTQuant.PerformSignalDriftCorrection` |
| MP-PCA denoising (optional) | `MRTQuant.PerformMPPCADenoising` |
| Gibbs ringing correction (optional) | `MRTQuant.PerformGibbsRingingCorrection` |
| DTI/DKI fit, conversion to `.mat` | `MRTQuant.PerformDTI_DKIFit` |
| Motion, eddy current and EPI correction | `MRTQuant.PerformMocoEPI` |
| Export DTI metrics to NIfTI | `MRTQuant.MatMetrics2Nii` |

Notes:

- **Orientation:** `FlipPermuteSpatialDimensions` discards the orientation matrix of the header and keeps only the data matrix. Inspect the `_FP` output in a viewer such as MRIcron to check whether a flip or permutation is needed. The diffusion data of the example dataset needs a left-right flip (`'flip',[0 1 0]`).
- **File names:** always refer to NIfTI files with the `.nii` extension in function calls, also when they are compressed on disk.
- **Requirements:** Elastix must be configured for `PerformMocoEPI` (see the [main README](../../../README.md#installation)).

The final `_MD_C_trafo.mat` file is the input of the [spherical deconvolution examples](../3_SphericalDeconv). The same pipeline is also available as a single command, `mrtd_preproc` (see [Example 0](../0_CommandLine)).
