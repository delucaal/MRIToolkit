
function mrtd_dti_dki_folder(varargin)
%MRTD_DTI_DKI_FOLDER Fit DTI or DKI to all datasets in a folder (in parallel).
%
%   Usage:
%     mrtd_dti_dki_folder -folder target_folder [options]
%
%   Every file.bval in target_folder is processed together with the
%   corresponding file.nii and file.bvec, using mrtd_dti_dki with output
%   prefix 'file'. Datasets that already have a file_L1.nii output are
%   skipped. Requires the Parallel Computing Toolbox.
%
%   Required:
%     -folder           folder containing the .nii/.bval/.bvec files
%
%   Options:
%     -dki              0 = DTI fit (default), 1 = DKI fit
%     -estimator        'ols' (default), 'wls', 'nls' or 'rekindle'
%     -grad_perm        permutation of the gradient directions (see mrtd_dti_dki)
%     -grad_flip        sign flip of the gradient directions (see mrtd_dti_dki)
%     -dki_constraints  constrain the diagonal kurtosis values to 'min max',
%                       e.g. '0 Inf'. Do not combine with -mkcurve
%     -mkcurve          0 (default) or 1 = stabilize DKI with the MK-curve method
%
%   Outputs:
%     The outputs of mrtd_dti_dki, next to each input dataset.
%
%   Example:
%     mrtd_dti_dki_folder -folder /data/study -dki 1 -estimator wls
%
%   See also mrtd_dti_dki

    coptions = mrtd_parse_options('mrtd_dti_dki_folder', varargin, {'-folder','-dki','-estimator','-grad_perm','-grad_flip','-dki_constraints','-mkcurve'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_dti_dki_folder');
        return
    end
    disp('mrtd_dti_dki_folder');

tgt_folder = '';
grad_perm = '';
grad_flip = '';
estimator = 'ols';
mkcurve = '0';
dki = '0';
dki_constraints = '';

for input_id =1:2:length(coptions)
    value = coptions{input_id};
    if(strcmp(value,'-folder'))
        tgt_folder = coptions{input_id+1};
    elseif(strcmp(value,'-grad_perm'))
        grad_perm = coptions{input_id+1};
    elseif(strcmp(value,'-grad_flip'))
        grad_flip = coptions{input_id+1};
    elseif(strcmp(value,'-estimator'))
        estimator = coptions{input_id+1};
    elseif(strcmp(value,'-dki'))
        dki = coptions{input_id+1};
    elseif(strcmp(value,'-mkcurve'))
        mkcurve = (coptions{input_id+1});
    elseif(strcmp(value,'-dki_constraints'))
        dki_constraints = (coptions{input_id+1});
    end
    
end

if(isempty(tgt_folder))
    error('Missing mandatory argument -folder');
end

files2fit = dir(fullfile(tgt_folder,'*.bval'));
gcp;
pctRunOnAll('MRIToolkitInit');

parfor fileid=1:length(files2fit)
    basename = fullfile(files2fit(fileid).folder,files2fit(fileid).name(1:end-5));
    if(~isempty(dir([basename '_L1.nii*'])))
        disp('Already processed, not overriding');
        continue
    end
    try
        bval = [basename '.bval'];
        bvec = [basename '.bvec'];
        nii = [basename '.nii'];
        mrtd_dti_dki('-nii',nii,'-bval',bval,'-bvec',bvec,...
          '-out',basename,'-dki',dki,'-mkcurve',mkcurve,'-dki_constraints',...
          dki_constraints,'-estimator',estimator,'-grad_perm',grad_perm,...
          '-grad_flip',grad_flip);
    catch err
        disp(['Error while fitting ' basename]);
        for ij=1:length(err.stack)
            disp(err.stack(ij).name)
            disp(err.stack(ij).line)
        end
    end
end

end
