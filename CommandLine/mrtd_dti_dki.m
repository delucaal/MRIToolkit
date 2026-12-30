function mrtd_dti_dki(varargin)
%MRTD_DTI_DKI Fit the diffusion tensor (DTI) or kurtosis (DKI) model.
%
%   Usage:
%     mrtd_dti_dki -nii file.nii -bval file.bval -bvec file.bvec -out prefix [options]
%
%   Required:
%     -nii              4D diffusion MRI data (.nii or .nii.gz)
%     -bval             b-values file (FSL format)
%     -bvec             gradient directions file (FSL format)
%     -out              output prefix (no extension)
%
%   Options:
%     -dki              0 = DTI fit (default), 1 = DKI fit
%     -estimator        "ols" (default, ordinary least squares), "wls"
%                       (weighted least squares), "nls" (non-linear least
%                       squares) or "rekindle" (robust, outlier rejection)
%     -grad_perm        permutation of the gradient directions:
%                       1=[x y z] 2=[y x z] 3=[z y x] 4=[x z y] 5=[y z x] 6=[z x y]
%     -grad_flip        sign flip of the gradient directions:
%                       1=[x y z] 2=[-x y z] 3=[x -y z] 4=[x y -z]
%     -grad_header      (experimental) 0 = use -grad_perm/-grad_flip (default),
%                       1 = permute/flip the gradients according to the header
%     -grad_conform     (experimental) 0 (default) or 1 = apply to the gradients
%                       the same conformation applied to the data
%     -dki_constraints  stabilize the DKI fit by constraining the diagonal
%                       kurtosis values to "min max", e.g. "0 Inf". Do not
%                       combine with -mkcurve
%     -mkcurve          0 (default) or 1 = stabilize the DKI fit with the
%                       MK-curve method
%     -preserve_header  0 (default) = normalized ExploreDTI-like header,
%                       1 = keep the original world coordinates. Use 0 if you
%                       plan to continue the analysis in ExploreDTI
%
%   Outputs:
%     prefix.mat        ExploreDTI-compatible fit results
%     prefix_FA/MD/L1/RD/FE/FEFA/DT/DTmrtrix.nii   DTI metrics
%     prefix_MK/AK/RK/KA.nii                       DKI metrics (-dki 1 only)
%
%   Example:
%     mrtd_dti_dki -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -out dwi_dki -dki 1 -estimator wls
%
%   See also MRTQuant.PerformDTI_DKIFit, mrtd_dti_dki_folder

    coptions = mrtd_parse_options('mrtd_dti_dki', varargin, {'-nii','-bval','-bvec','-out','-dki','-estimator','-grad_perm','-grad_flip','-grad_header','-grad_conform','-dki_constraints','-mkcurve','-preserve_header'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_dti_dki');
        return
    end
    disp('mrtd_dti_dki');

nii_file = '';
bval_file = '';
bvec_file = '';
outfile = '';
grad_perm = [];
grad_flip = [];
estimator = 'ols';
mkcurve = 0;
dki = 0;
dki_constraints = '';
preserve_header = 0;
grad_header = 0;
grad_conform = 0;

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
    elseif(strcmp(value,'-estimator'))
        estimator = coptions{input_id+1};
    elseif(strcmp(value,'-dki'))
        dki = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-mkcurve'))
        mkcurve = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-dki_constraints'))
        % Normalize "min max" or "[min max]" to the "[min max]" text expected by PerformDTI_DKIFit
        dki_constraints = strtrim(regexprep(char(coptions{input_id+1}),'[\[\]]',''));
        if(~isempty(dki_constraints))
            dki_constraints = ['[' regexprep(dki_constraints,'\s+',' ') ']'];
        end
    elseif(strcmp(value,'-preserve_header'))
        preserve_header = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-grad_header'))
        grad_header = str2double(coptions{input_id+1});
    elseif(strcmp(value,'-grad_conform'))
        grad_conform = str2double(coptions{input_id+1});
    end
    
end

if(isnan(grad_perm))
    grad_perm = [];
end
if(isnan(grad_flip))
    grad_flip = [];
end

if(isempty(nii_file))
    error('Missing mandatory argument -nii');
elseif(isempty(bval_file))
    error('Missing mandatory argument -bval');
elseif(isempty(bvec_file))
    error('Missing mandatory argument -bvec');
elseif(isempty(outfile))
    error('Missing mandatory argument -out');
end

while(true)
    dest_basename = fullfile(tempdir,['mrtd_' num2str(randi(500000))]);
    if(isempty(dir([dest_basename '*'])))
        break
    end
end

MRTQuant.b_Matrix_from_bval_bvec('bval_file',bval_file,'bvec_file',bvec_file,...
    'output',[dest_basename '.txt']);

while(true)
    temp_file = fullfile(tempdir,['tempnii_' num2str(randi(100000)) '.nii']);
    if(exist(temp_file,'file') < 1)
        break
    end
end

MRTQuant.ApplyRescaleSlope('nii_file',nii_file,'output',temp_file);
if(preserve_header == 0)
    MRTQuant.ConformSpatialDimensions('nii_file',temp_file,'output',temp_file);
end

MRTQuant.PerformDTI_DKIFit('nii_file',temp_file,'txt_file',[dest_basename '.txt'],...
    'grad_perm',grad_perm,'grad_flip',grad_flip,'dki',dki,...
    'dki_constraints',dki_constraints,'output',[outfile '.mat'],...
    'mk_curve',mkcurve,'fit_mode',estimator,'grad_header',grad_header,'grad_conform',grad_conform);

MRTQuant.MatMetrics2Nii([outfile '.mat'],dki,preserve_header);
delete([dest_basename '*']);
delete([temp_file '*']);

end
