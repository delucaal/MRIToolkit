function mrtd_deconv_fod(varargin)
%MRTD_DECONV_FOD Estimate fiber orientation distributions (FOD) with spherical deconvolution.
%
%   Usage:
%     mrtd_deconv_fod -method method -nii file.nii -bval file.bval -bvec file.bvec -out prefix [options]
%     mrtd_deconv_fod -method method -mat file.mat -out prefix [options]
%
%   Required:
%     -method           'csd', 'mscsd', 'grl', 'grl_auto', 'mfod' or 'lasso'
%                       (default 'csd')
%     -nii              4D diffusion MRI data (.nii or .nii.gz)
%     -bval             b-values file (FSL format)
%     -bvec             gradient directions file (FSL format)
%     -mat              alternatively, an ExploreDTI-compatible .mat file.
%                       Replaces -nii, -bval and -bvec
%     -out              output prefix
%
%   Options:
%     -grad_perm        permutation of the gradient directions:
%                       1=[x y z] (default) 2=[y x z] 3=[z y x] 4=[x z y] 5=[y z x] 6=[z x y]
%     -grad_flip        sign flip of the gradient directions:
%                       1=[x y z] (default) 2=[-x y z] 3=[x -y z] 4=[x y -z]
%     -lmax             spherical harmonics order (default 8; csd and mscsd)
%     -t1_seg           T1 segmentation from 'fsl_anat' (mscsd only)
%
%   Options for grl, mfod and lasso:
%     -aniso_rf_dti     add an anisotropic response function (DTI model).
%                       Eigenvalues in um2/ms, e.g. '1.7 0.2 0.2'
%     -aniso_rf_dki     add an anisotropic response function (DKI model).
%                       Eigenvalues in um2/ms and mean kurtosis, e.g.
%                       '1.7 0.2 0.2 1', or 'auto' to estimate it from the data
%     -aniso_rf_noddi   add an anisotropic response function (NODDI model).
%                       Six values: 'intra-cellular-volume free-diffusivity*10^9
%                       watson-concentration isotropic-fraction
%                       isotropic-diffusivity b0-amplitude'
%     -iso_rf           add an isotropic response function (ADC model).
%                       Diffusivity in um2/ms, e.g. 0.7 for GM, 3 for CSF.
%                       Can be repeated
%     -shell_weight     inner-shell weighting factor (grl only, default 0.2)
%     -reg_factor       regularization factor (mfod and lasso only, default 0.01)
%
%   Methods:
%     csd       Constrained Spherical Deconvolution (Tournier et al. 2007)
%     mscsd     Multi-shell CSD (Jeurissen et al. 2014), using -t1_seg
%     grl       Generalized Richardson-Lucy with user-defined response functions
%     grl_auto  Generalized Richardson-Lucy with automatic default settings
%     mfod      multi-compartment FOD (De Luca et al.); requires the NODDI toolbox
%                for -aniso_rf_noddi
%     lasso     L1-regularized deconvolution
%
%   Outputs (grl, mfod, lasso):
%     prefix_CSD_FOD.nii    FOD in spherical harmonics
%     prefix_fractions.nii  signal fractions of the response functions
%     prefix_RSS.nii        residual sum of squares
%
%   Examples:
%     mrtd_deconv_fod -method grl_auto -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -out GRL
%     mrtd_deconv_fod -method mfod -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -out mFOD ...
%         -aniso_rf_dki auto -aniso_rf_noddi '0.4 1.7 1 0 3 1' -iso_rf 3
%
%   See also MRTTrack.PerformCSD, MRTTrack.PerformGRL, MRTTrack, mrtd_track

    coptions = mrtd_parse_options('mrtd_deconv_fod', varargin, {'-method','-nii','-bval','-bvec','-mat','-out','-grad_perm','-grad_flip','-lmax','-t1_seg','-aniso_rf_dti','-aniso_rf_dki','-aniso_rf_noddi','-iso_rf','-shell_weight','-reg_factor'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_deconv_fod');
        return
    end
    disp('mrtd_deconv_fod');

nii_file = '';
bval_file = '';
bvec_file = '';
mat_file = '';
outfile = '';
grad_perm = 1;
grad_flip = 1;
deconv_method = 'csd';
t1_seg = '';
aniso_rf = {};
iso_rf = {};
lmax = 8;
reg_factor = 0.01;
shell_weight = 0.2;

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
    elseif(strcmp(value,'-grad_perm'))
        grad_perm = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-grad_flip'))
        grad_flip = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-method'))
        deconv_method = coptions{input_id+1};
    elseif(strcmp(value,'-lmax'))
        lmax = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-t1_seg'))
        t1_seg = coptions{input_id+1};
    elseif(strcmp(value,'-aniso_rf_dti'))
        aniso_rf(end+1) = {{'dti',coptions{input_id+1}}};
    elseif(strcmp(value,'-aniso_rf_dki'))
        aniso_rf(end+1) = {{'dki',coptions{input_id+1}}};
    elseif(strcmp(value,'-aniso_rf_noddi'))
        aniso_rf(end+1) = {{'aniso_rf_noddi',coptions{input_id+1}}};
    elseif(strcmp(value,'-iso_rf'))
        iso_rf(end+1) = {coptions{input_id+1}};
    elseif(strcmp(value,'-mat'))
        mat_file = coptions{input_id+1};
    elseif(strcmp(value,'-reg_factor'))
        reg_factor = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-shell_weight'))
        shell_weight = str2double(coptions{input_id+1});
    end
    
end

if(isempty(deconv_method))
    error('Missing mandatory argument -method');
end

if(isempty(mat_file))
    if(isempty(nii_file))
        error('Missing mandatory argument -nii');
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

if(strcmp(deconv_method,'csd') || strcmp(deconv_method,'mscsd'))
    if(strcmp(deconv_method,'mscsd'))
        mscsd = 1;
    else
        mscsd = 0;
    end
    MRTTrack.PerformCSD('mat_file',temp_mat_file,'mscsd',mscsd,...
        'T1seg',t1_seg,'output',outfile,'lmax',lmax,'test_mode',1);

elseif(strcmp(deconv_method,'grl') || strcmp(deconv_method,'mfod') || strcmp(deconv_method,'lasso'))
    % Converts a .MAT to the MRIToolkit format
    mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',temp_mat_file,'preserve_header',1);
    other_props = load(temp_mat_file,'FA');
    % Prepare the spherical deconvolution class on this dataset
    SD = MRTTrack('data',mrt_data);
    SD.preserve_header = true;
    SD.sh_basis = 2;
    % Add an anisotropic response function using the DKI model
    for rf_id=1:length(aniso_rf)
        requested_rf = aniso_rf{rf_id};
        eigvals = requested_rf{2};
        if(contains(requested_rf{1},'dki') > 0 && contains(eigvals,'auto'))
            [eigvals,isok] = MRTTrack.Eigenval_IsoK_WM_FromData(mrt_data,other_props.FA,~isnan(other_props.FA));
            SD.AddAnisotropicRF_DKI(eigvals,isok); % WM
        else
            J = strsplit(eigvals,' ');
            eigvals = [];
            for ikk=1:length(J)
               eigvals = [eigvals str2double(J{ikk})]; 
            end
            if(contains(requested_rf{1},'dti'))
                isok = 0;
                eigvals = eigvals(1:3)*1e-3;
                SD.AddAnisotropicRF_DKI(eigvals,isok); % WM
            elseif(contains(requested_rf{1},'dki'))
                isok = eigvals(4);
                eigvals = eigvals(1:3)*1e-3;
                SD.AddAnisotropicRF_DKI(eigvals,isok); % WM
            elseif(contains(requested_rf{1},'noddi'))
                SD.AddAnisotropicRF_NODDI(eigvals);
            end
        end
    end
    
    for rf_id=1:length(iso_rf)
        SD.AddIsotropicRF(str2double(iso_rf{rf_id})*1e-3);  
    end
    
    if(strcmp(deconv_method,'grl'))
        SD.setInnerShellWeighting(shell_weight); % Default 0.2: do not lose angular resolution due to the lower shells
        SD.AutomaticDRLDamping(); % see Dell'Acqua 2013
        SD.setDeconvMethod('dRL'); % damped Richardson Lucy
    elseif(strcmp(deconv_method,'mfod'))
        SD.setInnerShellWeighting(1.0); % in mFOD this parameter has not been investigated
        SD.setL2REG(reg_factor);
        SD.setDeconvMethod('L2LSQ');
    elseif(strcmp(deconv_method,'lasso'))
        SD.setInnerShellWeighting(1.0); % in mFOD this parameter has not been investigated
        SD.setL2REG(reg_factor);
        SD.setDeconvMethod('LASSO');
    end
    
    GRL_Results = SD.PerformDeconv();
    SD.SaveOutputToNii(GRL_Results,outfile);
elseif(strcmp(deconv_method,'grl_auto'))
    MRTTrack.PerformGRL('mat_file',temp_mat_file,'output',outfile); 
else
    error(['Unknown deconvolution method ' deconv_method]);
end

end

