# Complete pipeline with the command line tools

The script [Example0_CommandLinePipeline.m](Example0_CommandLinePipeline.m) processes the example dataset from raw `.nii/.bval/.bvec` files to whole-brain fiber tractography, with one command per step:

| Step | Tool | Output |
|---|---|---|
| Check the image orientation | `mrtd_coordsys_check` | screenshot |
| Check the gradient directions | `mrtd_test_gradients` | screenshot |
| Denoising, motion / eddy current / EPI correction | `mrtd_preproc` | preprocessed `.nii/.bval/.bvec` |
| DTI (or DKI) fit | `mrtd_dti_dki` | FA, MD, ... maps |
| Spherical deconvolution (GRL) | `mrtd_deconv_fod` | FOD and tissue fractions |
| Fiber tractography | `mrtd_track` | `.mat` and `.tck` tractography |

The command line tools work with NIfTI files only (NIfTI in, NIfTI out), so every output can be used directly in other software. They currently run within MATLAB:

```matlab
mrtd_dti_dki -nii dwi_preproc.nii -bval dwi_preproc.bval -bvec dwi_preproc.bvec -out dwi_dti
```

Put values containing spaces in single quotes, e.g. `-flip '0 1 0'`. Run a tool without arguments to print its usage. All tools and options are described in [CommandLine/Readme.md](../../../CommandLine/Readme.md).

**Requirements:** Elastix must be configured for `mrtd_preproc` (see the [main README](../../../README.md#installation)). Set the `RawNii` folder of the example dataset as the working directory.
