%% Example 2 - GRL / mFOD spherical deconvolution and fiber tractography
% This example estimates fiber orientation distributions (FOD) with the
% Generalized Richardson-Lucy (GRL, https://arxiv.org/abs/1910.05372) and
% mFOD (https://www.biorxiv.org/content/10.1101/739136v1) methods, then
% performs FOD-based fiber tractography and stops the streamlines at the
% tissue interfaces.
%
% Requirements:
%   - The output of ../2_Preprocessing_DTI/Example1_Preprocessing.m.
%     Set the RawNii folder of the example dataset as working directory.
%   - mFOD only: the NODDI toolbox on the MATLAB path
%
% The same steps are available on the command line with mrtd_deconv_fod and
% mrtd_track, see ../0_CommandLine/Example0_CommandLinePipeline.m

%% File names
folder = 'sub-MRI_ses-1/dwi';
mat_file = fullfile(folder,'sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1_FP_denoised_MD_C_trafo.mat');

%% Option A (recommended): GRL with automatic settings, in one call
% The white matter response function is calibrated on the data and
% combined with two isotropic response functions (GM and CSF).
% Outputs: GRL_auto_CSD_FOD.nii (FOD), GRL_auto_fractions.nii (WM, GM and
% CSF signal fractions), GRL_auto_RSS.nii (residuals).
MRTTrack.PerformGRL('mat_file',mat_file,'output',fullfile(folder,'GRL_auto'));

%% Option B: GRL with user-defined response functions
% Load the data in the MRIToolkit format
mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',mat_file);
% Prepare the spherical deconvolution on this dataset
SD = MRTTrack('data',mrt_data);
% Anisotropic response function (WM) with the DKI model: eigenvalues in
% mm2/s and kurtosis. MRTTrack.Eigenval_IsoK_WM_FromData can estimate them
% from the data.
SD.AddAnisotropicRF_DKI([1.7e-3 0.2e-3 0.2e-3],0); % WM
SD.AddIsotropicRF(0.7e-3); % GM
SD.AddIsotropicRF(3e-3);   % CSF
SD.setInnerShellWeighting(0.2); % Do not lose angular resolution due to the lower shells
SD.AutomaticDRLDamping();       % see Dell'Acqua et al. 2013
SD.setDeconvMethod('dRL');      % damped Richardson-Lucy
GRL_Results = SD.PerformDeconv();
% Writes GRL_custom_CSD_FOD.nii, GRL_custom_fractions.nii, GRL_custom_RSS.nii
SD.SaveOutputToNii(GRL_Results,fullfile(folder,'GRL_custom'));

%% Option C: mFOD (requires the NODDI toolbox)
SD = MRTTrack('data',mrt_data);
SD.AddAnisotropicRF_DKI([1.7e-3 0.2e-3 0.2e-3],0); % WM
% Anisotropic response function with the NODDI model, see
% "help MRTTrack.AddAnisotropicRF_NODDI" for the meaning of the parameters
SD.AddAnisotropicRF_NODDI({[0.4 1.7E-9 1 0.0 3E-9 1]}); % GM
SD.AddIsotropicRF(3e-3); % CSF
SD.setInnerShellWeighting(1.0);
SD.setL2REG(0.01);
SD.setDeconvMethod('L2LSQ');
mFOD_Results = SD.PerformDeconv();
SD.SaveOutputToNii(mFOD_Results,fullfile(folder,'mFOD'));

%% Whole-brain FOD-based fiber tractography
% Uses the FOD of option A. Type "help MRTTrack.PerformFODBased_FiberTracking"
% for all parameters.
MRTTrack.PerformFODBased_FiberTracking('mat_file',mat_file,...
    'fod_file',fullfile(folder,'GRL_auto_CSD_FOD.nii'),...
    'SeedPointRes',[2 2 2],'AngleThresh',30,'StepSize',1,'FODThresh',0.1,...
    'output',fullfile(folder,'GRL_auto_Tracking.mat'));

%% Stop the streamlines at the tissue interfaces
% Uses the WM/GM/CSF fractions estimated by GRL.
% Stop at the WM-GM interface
MRTTrack.TerminateTractsWithFraction('mat_file',mat_file,...
    'tract_file',fullfile(folder,'GRL_auto_Tracking.mat'),...
    'fraction_file',fullfile(folder,'GRL_auto_fractions.nii'),'mask_mode','wm',...
    'out_file',fullfile(folder,'GRL_auto_Tracking_wmborder.mat'));
% Stop at the GM-CSF interface
MRTTrack.TerminateTractsWithFraction('mat_file',mat_file,...
    'tract_file',fullfile(folder,'GRL_auto_Tracking.mat'),...
    'fraction_file',fullfile(folder,'GRL_auto_fractions.nii'),'mask_mode','gm',...
    'out_file',fullfile(folder,'GRL_auto_Tracking_gmborder.mat'));

%% Export the tractography to MRtrix3 (.tck)
MRTTrack.ConvertMatTractography2TCK('mat_file',fullfile(folder,'GRL_auto_Tracking_gmborder.mat'),...
    'output',fullfile(folder,'GRL_auto_Tracking_gmborder.tck'));

% The .mat tractography can be visualized in ExploreDTI.
