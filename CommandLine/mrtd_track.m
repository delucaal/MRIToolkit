function mrtd_track(varargin)
%MRTD_TRACK Whole-brain deterministic fiber tractography based on DTI or an FOD.
%
%   Usage:
%     DTI-based: mrtd_track -nii file.nii -bval file.bval -bvec file.bvec -out tracts.mat [options]
%     FOD-based: mrtd_track -nii file.nii -bval file.bval -bvec file.bvec -fod fod.nii -out tracts.mat [options]
%
%   Required:
%     -nii              4D diffusion MRI data (.nii or .nii.gz)
%     -bval             b-values file (FSL format)
%     -bvec             gradient directions file (FSL format)
%     -mat              alternatively, an ExploreDTI-compatible .mat file.
%                       Replaces -nii, -bval and -bvec
%     -out              output tractography (.mat)
%
%   Options:
%     -fod              FOD in spherical harmonics (.nii), e.g. from
%                       mrtd_deconv_fod. If omitted, DTI-based tracking is used
%     -grad_perm        permutation of the gradient directions:
%                       1=[x y z] 2=[y x z] 3=[z y x] 4=[x z y] 5=[y z x] 6=[z x y]
%     -grad_flip        sign flip of the gradient directions:
%                       1=[x y z] 2=[-x y z] 3=[x -y z] 4=[x y -z]
%     -seed_res         seeding resolution in mm (default 2)
%     -seed_mask        seeding mask (.nii). Default: whole volume
%     -step             step size in mm (default 1)
%     -angle            angle threshold in degrees (default 30)
%     -fod_thresh       FOD amplitude threshold to stop tracking
%                       (default 0.1; FOD-based only)
%     -minfiberlength   minimum fiber length in mm (default 30)
%     -maxfiberlength   maximum fiber length in mm (default 500)
%
%   Outputs:
%     tracts.mat        tractography in ExploreDTI format
%     tracts.tck        the same tractography in MRtrix format
%
%   Example:
%     mrtd_track -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -fod GRL_CSD_FOD.nii -out tracts.mat
%
%   See also MRTTrack.PerformDTIBased_FiberTracking, MRTTrack.PerformFODBased_FiberTracking

    coptions = mrtd_parse_options('mrtd_track', varargin, {'-nii','-bval','-bvec','-mat','-out','-fod','-grad_perm','-grad_flip','-seed_res','-seed_mask','-step','-angle','-fod_thresh','-minfiberlength','-maxfiberlength'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_track');
        return
    end
    disp('mrtd_track');

nii_file = '';
bval_file = '';
bvec_file = '';
outfile = '';
fod = '';
grad_perm = [];
grad_flip = [];
seed_res = [2 2 2];
step_size = 1;
angle_thresh = 30;
fod_thresh = 0.1;
fiberlength = [30 500];
mat_file = '';
seed_mask_file = '';

for input_id =1:2:length(coptions)
    value = coptions{input_id};
    if(strcmp(value,'-nii'))
        nii_file = coptions{input_id+1};
    elseif(strcmp(value,'-bval'))
        bval_file = coptions{input_id+1};
    elseif(strcmp(value,'-bvec'))
        bvec_file = coptions{input_id+1};
    elseif(strcmp(value,'-out'))
        outfile = coptions{input_id+1};
    elseif(strcmp(value,'-fod'))
        fod = (coptions{input_id+1});
    elseif(strcmp(value,'-seed_res'))
        seed_res = str2double(coptions{input_id+1});
        seed_res = [seed_res seed_res seed_res];
    elseif(strcmp(value,'-step'))
        step_size = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-angle'))
        angle_thresh = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-fod_thresh'))
        fod_thresh = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-grad_perm'))
        grad_perm = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-grad_flip'))
        grad_flip = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-minfiberlength'))
        fiberlength(1) = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-maxfiberlength'))
        fiberlength(2) = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-mat'))
        mat_file = coptions{input_id+1};
    elseif(strcmp(value,'-seed_mask'))
        seed_mask_file = coptions{input_id+1};
    end
    
end

if(isempty(outfile))
    error('Missing mandatory argument -out');
end

if(isempty(mat_file))
    if(isempty(nii_file))
        error('Missing mandatory argument -nii or -fod');
    elseif(isempty(bval_file))
        error('Missing mandatory argument -bval');
    elseif(isempty(bvec_file))
        error('Missing mandatory argument -bvec');
    end
    temp_mat_file = MRTQuant.QuickNiiBvalBvecToMat('nii_file',nii_file,...
    'bval_file',bval_file,'bvec_file',bvec_file,'grad_perm',grad_perm,...
    'grad_flip',grad_flip);
else
    temp_mat_file = mat_file;
end

if(contains(outfile,'.mat') < 1)
    outfile = [outfile '.mat'];
end

if(isempty(fod))
    disp('Performing DTI based tractography');
    MRTTrack.PerformDTIBased_FiberTracking('mat_file',temp_mat_file,...
        'SeedPointRes', seed_res, 'AngleThresh', angle_thresh,...
        'StepSize', step_size, 'SeedMask', seed_mask_file,...
        'output',outfile,'FiberLengthRange',fiberlength);    
else
    disp('Performing FOD based tractography');
    MRTTrack.PerformFODBased_FiberTracking('mat_file',temp_mat_file,...
        'fod_file',fod,'SeedPointRes', seed_res, 'AngleThresh', angle_thresh,...
        'StepSize', step_size, 'SeedMask', seed_mask_file,...
        'FODThresh',fod_thresh,'output',outfile,'FiberLengthRange',fiberlength);
end

MRTTrack.ConvertMatTractography2TCK('mat_file',outfile,'output',strrep(outfile,'.mat','.tck'));

end
