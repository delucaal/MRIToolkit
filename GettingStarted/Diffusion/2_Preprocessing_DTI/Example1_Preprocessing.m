%% Example 1 - Preprocessing and DTI/DKI fit of diffusion MRI data
% This example applies common preprocessing steps to diffusion MRI data in
% the .nii/.bval/.bvec format, corrects motion, eddy currents and EPI
% distortions, and exports the DTI metrics to NIfTI.
%
% Requirements:
%   - MRIToolkit on the MATLAB path (run MRIToolkitInit)
%   - Elastix configured (see the main README), for PerformMocoEPI
%   - The example dataset (see ../README.md). Set its RawNii folder as the
%     working directory before running this script.
%
% The same pipeline is available as a single command line call, see
% ../0_CommandLine/Example0_CommandLinePipeline.m

%% File names
% All file names are relative to the RawNii folder of the example dataset.
dwi = 'sub-MRI_ses-1/dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1';
t1 = 'sub-MRI_ses-1/anat/sub-MRI_ses-1_sT1W_3D_TFE_1_brain';

%% Optional: save all outputs as compressed NIfTI (.nii.gz)
% Always refer to the files with the .nii extension in function calls, also
% when they are compressed on disk.
MRTQuant.EnforceNiiGz(true);

%% Generate the b-matrix (.txt) from the .bval and .bvec files
% The b-matrix is used by the ExploreDTI engine behind many of the calls
% below.
MRTQuant.b_Matrix_from_bval_bvec('bval_file',[dwi '.bval'],'output',[dwi '.txt']);

%% Make the orientation of the images consistent
% FlipPermuteSpatialDimensions discards the orientation matrix of the
% header and keeps only the data matrix. Inspect the output ("_FP") in a
% viewer to verify whether a flip/permutation is needed to obtain the
% correct anatomical orientation. The command line tools mrtd_coordsys_check
% and mrtd_test_gradients help with this check.

% The T1-weighted image, used as target for the EPI correction
MRTQuant.FlipPermuteSpatialDimensions('nii_file',[t1 '.nii'],'output',[t1 '_FP.nii']);
% Resample the T1 to 2x2x2 mm3 to save memory and computation time
MRTQuant.ResampleDataSpatially('nii_file',[t1 '_FP.nii'],'output',[t1 '_FP_ds.nii'],'res',[2 2 2]);
% The diffusion data of this dataset needs a left-right flip
MRTQuant.FlipPermuteSpatialDimensions('nii_file',[dwi '.nii'],'output',[dwi '_FP.nii'],'flip',[0 1 0]);

%% Optional: signal drift correction
% Requires data in acquisition order with interspersed b = 0 s/mm2 volumes,
% which is not the case for this dataset.
% MRTQuant.PerformSignalDriftCorrection('nii_file',[dwi '_FP.nii'],'output',[dwi '_FP_sdc.nii']);

%% Optional: MP-PCA denoising
% The output name is a prefix: "_denoised.nii" is added automatically.
MRTQuant.PerformMPPCADenoising('nii_file',[dwi '_FP.nii'],'output',[dwi '_FP']);

%% Optional: Gibbs ringing correction
% MRTQuant.PerformGibbsRingingCorrection('nii_file',[dwi '_FP_denoised.nii'],'output',[dwi '_FP_denoised_GR.nii']);

%% Initial DTI fit
% Converts the data to the ExploreDTI-like .mat format used by the
% following steps.
MRTQuant.PerformDTI_DKIFit('nii_file',[dwi '_FP_denoised.nii'],'txt_file',[dwi '.txt'],...
    'output',[dwi '_FP_denoised.mat']);

%% Motion, eddy current and EPI distortion correction
% The EPI correction registers the data to the down-sampled T1. The data is
% fitted again with weighted least squares after the correction.
% The output is the "_MD_C_trafo.mat" file.
MRTQuant.PerformMocoEPI('mat_file',[dwi '_FP_denoised.mat'],...
    'epi_tgt',[t1 '_FP_ds.nii'],'fit_mode','wls');

%% Export the DTI metrics (FA, MD, ...) to NIfTI
MRTQuant.MatMetrics2Nii([dwi '_FP_denoised_MD_C_trafo.mat']);

%% Next steps
% - Spherical deconvolution and fiber tractography:
%   ../3_SphericalDeconv/Example2_mFOD_GRL.m
% - Export the preprocessed data to .nii/.bval/.bvec, e.g. for MRtrix3:
%   MRTQuant.EDTI_Data_2_Nii('mat_file',[dwi '_FP_denoised_MD_C_trafo.mat'],'output','preprocessed_data')
