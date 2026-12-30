# Spherical deconvolution and fiber tractography

MRIToolkit estimates fiber orientation distributions (FOD) with spherical deconvolution and performs deterministic fiber tractography, based on either DTI or an FOD. The FODs can also be exported to MRtrix3 or Dipy (see [example 4](../4_MRTrix_Dipy)).

Available deconvolution methods:

| Method | Function | Reference |
|---|---|---|
| GRL with automatic settings (recommended) | `MRTTrack.PerformGRL` | [Guo et al.](https://arxiv.org/abs/1910.05372) |
| GRL, damped Richardson-Lucy, mFOD (customizable) | the `MRTTrack` class | [Guo et al.](https://arxiv.org/abs/1910.05372), [Dell'Acqua et al.](https://www.ncbi.nlm.nih.gov/pubmed/19781650), [De Luca et al.](https://www.biorxiv.org/content/10.1101/739136v1) |
| CSD and multi-shell CSD | `MRTTrack.PerformCSD` | [Tournier et al.](https://www.ncbi.nlm.nih.gov/pubmed/18583153), [Jeurissen et al.](https://www.sciencedirect.com/science/article/pii/S1053811914006442) |

## Examples

- [Example2_mFOD_GRL.m](Example2_mFOD_GRL.m): GRL (one call, or with user-defined response functions) and mFOD on the output of the [preprocessing example](../2_Preprocessing_DTI), followed by whole-brain tractography, termination of the streamlines at the tissue interfaces and export to MRtrix3 `.tck`.
- [Example3_CSD.m](Example3_CSD.m): CSD and tractography on data in the Human Connectome Project format.

## DTI-based tractography

```matlab
MRTTrack.PerformDTIBased_FiberTracking('mat_file','sub-MRI_ses-1/dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1_FP_denoised_MD_C_trafo.mat',...
    'SeedPointRes',[2 2 2],'AngleThresh',30,'StepSize',1,...
    'output','sub-MRI_ses-1/dwi/DTI_Tracking.mat')
```

## Visualization

Tractography is saved in the ExploreDTI `.mat` format, which can be visualized in [ExploreDTI](http://www.exploredti.com) or converted to other formats with `MRTTrack.ConvertMatTractography2TCK` (MRtrix3), `ConvertMatTractography2TRK` (TrackVis) and `ConvertMatTractography2VTK` (Slicer).
