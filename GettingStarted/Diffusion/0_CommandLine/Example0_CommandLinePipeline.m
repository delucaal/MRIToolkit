%% Example 0 - Complete diffusion MRI pipeline with the command line tools
% From raw .nii/.bval/.bvec data to whole-brain fiber tractography, with
% one command per step. The command line tools work with NIfTI files only
% (NIfTI in, NIfTI out), so the results can be used directly in other
% software. Run any tool without arguments to print its usage, or see
% CommandLine/Readme.md.
%
% Requirements:
%   - MRIToolkit on the MATLAB path (run MRIToolkitInit)
%   - Elastix configured (see the main README), for mrtd_preproc
%   - The example dataset (see ../README.md). Set its RawNii folder as the
%     working directory before running this script.

%% Input files
cd sub-MRI_ses-1

%% 1. Check the orientation of the data
% Saves check_orientation.png: compare the original (left) and flipped
% (right) images. mrtd_preproc conforms the orientation automatically
% using the NIfTI header; if this fails on your data, fix it first with
% mrtd_coordsys_fix and check the result in dwi_preproc.gif.
mrtd_coordsys_check -nii dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.nii -bval dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bval -bvec dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bvec -out check_orientation -flip '0 1 0'

%% 2. Check the gradient directions
% Saves check_gradients.png with the principal diffusion directions over
% the FA. If the orientations do not follow the anatomy (e.g. the corpus
% callosum is not left-right), try other -grad_perm / -grad_flip values and
% use the same values in the following steps.
mrtd_test_gradients -nii dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.nii -bval dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bval -bvec dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bvec -out check_gradients

%% 3. Preprocessing
% MP-PCA denoising, then motion, eddy current and EPI distortion correction
% using the T1-weighted image as target. Writes dwi_preproc.nii/.bval/.bvec
% and dwi_preproc.gif (animated quality check).
mrtd_preproc -nii dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.nii -bval dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bval -bvec dwi/sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1.bvec -out dwi_preproc -denoise 1 -epi anat/sub-MRI_ses-1_sT1W_3D_TFE_1_brain.nii

%% 4. DTI fit
% Writes dwi_dti.mat and the DTI metrics: dwi_dti_FA.nii, dwi_dti_MD.nii, ...
% With multi-shell data, use -dki 1 to also fit DKI.
mrtd_dti_dki -nii dwi_preproc.nii -bval dwi_preproc.bval -bvec dwi_preproc.bvec -out dwi_dti -estimator wls

%% 5. Spherical deconvolution with GRL
% Writes GRL_CSD_FOD.nii (FOD), GRL_fractions.nii (WM, GM, CSF fractions)
% and GRL_RSS.nii. Other methods: -method csd, mscsd, grl, mfod, lasso.
mrtd_deconv_fod -method grl_auto -nii dwi_preproc.nii -bval dwi_preproc.bval -bvec dwi_preproc.bvec -out GRL

%% 6. Whole-brain fiber tractography
% Writes tracts.mat (ExploreDTI format) and tracts.tck (MRtrix3 format).
mrtd_track -nii dwi_preproc.nii -bval dwi_preproc.bval -bvec dwi_preproc.bvec -fod GRL_CSD_FOD.nii -out tracts.mat -seed_res 2 -angle 30

cd ..
