function mrtd_neuro(varargin)
%MRTD_NEURO Run common neuroimaging pipelines on structural images.
%
%   Usage:
%     mrtd_neuro -apply pipeline -t1 t1.nii -out output [options]
%
%   Required:
%     -apply            'cat12pipeline' = segmentation with CAT12 (requires
%                       SPM12 and CAT12), or 'brainextraction' = brain
%                       extraction by registration to the MNI template
%     -t1               T1-weighted image (.nii or .nii.gz)
%     -out              output folder (cat12pipeline) or output file
%                       (brainextraction)
%
%   Options:
%     -flair            FLAIR image (.nii or .nii.gz), cat12pipeline only
%
%   Example:
%     mrtd_neuro -apply brainextraction -t1 T1.nii -out T1_brain.nii
%
%   See also Neuro.CAT12Pipeline, Neuro.BrainExtractionWithRegistration

    coptions = mrtd_parse_options('mrtd_neuro', varargin, {'-apply','-t1','-flair','-out'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_neuro');
        return
    end
    disp('mrtd_neuro');

t1_file = '';
flair_file = '';
outfile = '';
method = '';

for input_id = 1:2:length(coptions)
    value = coptions{input_id};
    if(strcmp(value,'-t1'))
        t1_file = coptions{input_id+1};
    elseif(strcmp(value,'-flair'))
        flair_file = coptions{input_id+1};
    elseif(strcmp(value,'-out'))
        outfile = coptions{input_id+1};
    elseif(strcmp(value,'-apply'))
        method = (coptions{input_id+1});
    end
    
end

if(isempty(outfile))
    error('Missing mandatory argument -out');
end

if(isempty(t1_file))
    error('Missing mandatory argument -t1');
end

try
%     cat_defaults
%     cat12
%     close all
catch err
    disp(err.message);
end

if(strcmpi(method,'cat12pipeline'))
    if(isempty(t1_file))
        error('Missing mandatory argument -t1');
    end
    should_remove_t1 = 0;
    if(contains(t1_file,'nii.gz'))
        t1_file = gunzip(t1_file);
        should_remove_t1 = 1;
    end
    should_remove_flair = 0;
    if(contains(flair_file,'nii.gz'))
        flair_file = gunzip(flair_file);      
        should_remove_flair = 1;
    end
    t1_file = fullfile(pwd,t1_file);
    flair_file = fullfile(pwd,flair_file);
    Neuro.CAT12Pipeline('nii_file',t1_file,'flair_file',flair_file,...
        'output',outfile);
    if(should_remove_t1 == 1)
        delete(t1_file);
    end
    if(should_remove_flair == 1)
        delete(flair_file);
    end
elseif(strcmpi(method,'brainextraction'))
    Neuro.BrainExtractionWithRegistration('nii_file',t1_file,'output',outfile);
end
end
