%% Example 3 - Constrained spherical deconvolution (CSD) and fiber tractography
% This example computes the fiber orientation distribution (FOD) with CSD
% and performs FOD-based fiber tractography. It assumes data in the Human
% Connectome Project (HCP) format: data.nii, bvals, bvecs and
% nodif_brain_mask.nii in the working directory.
%
% The same steps are available on the command line, e.g.:
%   mrtd_deconv_fod -method csd -nii data.nii -bval data.bval -bvec data.bvec -out data_CSD

%% Prepare the gradient files
% MRIToolkit expects .bval/.bvec extensions
copyfile('bvals','data.bval');
copyfile('bvecs','data.bvec');

%% Optional: save all outputs as compressed NIfTI (.nii.gz)
MRTQuant.EnforceNiiGz(true);

%% Generate the b-matrix (data.txt)
MRTQuant.b_Matrix_from_bval_bvec('bval_file','data.bval');

%% Make the orientation consistent with the ExploreDTI convention
% The ExploreDTI convention disregards the orientation matrix of the
% header, so the data matrix itself needs to be flipped for HCP data.
MRTQuant.FlipPermuteSpatialDimensions('nii_file','data.nii','flip',[0 1 0],'permute',[1 2 3]);
MRTQuant.FlipPermuteSpatialDimensions('nii_file','nodif_brain_mask.nii','flip',[0 1 0],'permute',[1 2 3]);

%% DTI fit and conversion to the ExploreDTI-like .mat format
% On other datasets, check whether the gradients need to be flipped or
% permuted, e.g. with the command line tool mrtd_test_gradients.
MRTQuant.PerformDTI_DKIFit('nii_file','data_FP.nii','txt_file','data.txt',...
    'grad_perm',2,'grad_flip',2,'fit_mode','ols','mask_file','nodif_brain_mask_FP.nii');

%% CSD
% Use 'mscsd',1 for multi-shell multi-tissue CSD, together with a 'T1seg'
% tissue segmentation. Type "help MRTTrack.PerformCSD" for all options.
MRTTrack.PerformCSD('mat_file','data_FP.mat','output','data_FP_CSD_FOD.nii','mscsd',0,'Lmax',8);

%% CSD-based fiber tractography
MRTTrack.PerformFODBased_FiberTracking('mat_file','data_FP.mat','fod_file','data_FP_CSD_FOD.nii',...
    'SeedPointRes',[1.25 1.25 1.25],'StepSize',0.6,'FODThresh',0.3,'AngleThresh',45,...
    'FiberLengthRange',[30 500],'output','data_FP_Tracts.mat');
