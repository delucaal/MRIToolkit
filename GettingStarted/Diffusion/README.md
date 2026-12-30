# MRIToolkit - Diffusion MRI examples

Examples of common diffusion MRI processing steps, in a typical processing order. Unless stated otherwise, they use the [example dataset](https://surfdrive.surf.nl/files/index.php/s/kAYfZ0xugHKOC4t) (for testing only - **do not publish or redistribute it without consent**).

| | Topic | Files |
|---|---|---|
| 0 | [Complete pipeline with the command line tools](0_CommandLine) | [Example0_CommandLinePipeline.m](0_CommandLine/Example0_CommandLinePipeline.m) |
| 1 | [Organizing DICOM data in a BIDS-like structure](1_BIDSformat) | instructions only |
| 2 | [Preprocessing and DTI/DKI fit](2_Preprocessing_DTI) | [Example1_Preprocessing.m](2_Preprocessing_DTI/Example1_Preprocessing.m) |
| 3 | [Spherical deconvolution (GRL, mFOD, CSD) and fiber tractography](3_SphericalDeconv) | [Example2_mFOD_GRL.m](3_SphericalDeconv/Example2_mFOD_GRL.m), [Example3_CSD.m](3_SphericalDeconv/Example3_CSD.m) |
| 3b | [Fiber tractography with different trackers](3b_AdvancedTractography) | [Example5_MultipleTrackers.m](3b_AdvancedTractography/Example5_MultipleTrackers.m) |
| 4 | [Exchanging data with MRtrix3 and Dipy](4_MRTrix_Dipy) | instructions only |
| 5 | [Quality control reports of a whole study](5_StudyQA) | [Example4_MakeDataReport.m](5_StudyQA/Example4_MakeDataReport.m) |
| 6 | [IVIM and spectral (Laplace) fit](6_IVIM_SpectralFit) | instructions only |
| 7 | [Automatic bundle segmentation with WMA](7_WMA) | instructions only |
