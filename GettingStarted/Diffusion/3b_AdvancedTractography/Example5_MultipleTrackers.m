%% Example 5 - Fiber tractography with different trackers
% This example compares the default deterministic tracker with the
% experimental semi-deterministic tracker, seeding in a region of interest.
%
% Requirements:
%   - The output of ../3_SphericalDeconv/Example2_mFOD_GRL.m (option A).
%     Set the folder containing it as working directory.
%   - SEED_CT.nii: a seeding mask. Draw your favorite region of interest,
%     or remove the 'SeedMask' parameter for whole-brain tractography.

global MRIToolkit

mat_file = 'sub-MRI_ses-1_dMRI_B2500_S15_MB2_v2_1_FP_denoised_MD_C_trafo.mat';
fod_file = 'GRL_auto_CSD_FOD.nii';

%% Default deterministic tracker
% An empty tracker type selects the standard deterministic tractography.
MRIToolkit.fibertracker.type = '';
MRTTrack.PerformFODBased_FiberTracking('mat_file',mat_file,'fod_file',fod_file,...
    'StepSize',1,'FODThresh',0.01,'AngleThresh',50,'FiberLengthRange',[30 500],...
    'SeedPointRes',[2 2 2],'SeedMask','SEED_CT.nii',...
    'output','GRL_DetTracking_CT.mat');

%% Experimental semi-deterministic tracker (DistProbSHTracker)
% At each step this tracker either follows the main orientation or samples
% one of the FOD peaks. Step size and angle threshold are also randomly
% perturbed, and tracking is repeated 10 times from each seed point.
% Its defaults are 10 iterations, standard deviation 0.3 for the step size
% and 10 for the angle threshold, and uniform peak sampling (weight_mode 0).
% Any tracker property can be changed with MRIToolkit.fibertracker.parameters,
% e.g. MRIToolkit.fibertracker.parameters.number_of_iterations = 5;
MRIToolkit.fibertracker.type = 'DistProbSHTracker';
MRTTrack.PerformFODBased_FiberTracking('mat_file',mat_file,'fod_file',fod_file,...
    'StepSize',1,'FODThresh',0.01,'AngleThresh',50,'FiberLengthRange',[30 500],...
    'SeedPointRes',[4 4 4],'SeedMask','SEED_CT.nii',...
    'output','GRL_DistProbTracking_CT.mat');

% Restore the default tracker
MRIToolkit.fibertracker.type = '';
