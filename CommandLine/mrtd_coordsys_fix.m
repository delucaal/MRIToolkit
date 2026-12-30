function mrtd_coordsys_fix(varargin)
%MRTD_COORDSYS_FIX Flip or permute the spatial dimensions of a NIfTI file.
%
%   Usage:
%     mrtd_coordsys_fix -nii file.nii -out fixed.nii [options]
%
%   Required:
%     -nii              input image (.nii or .nii.gz)
%     -out              output image (.nii)
%
%   Options:
%     -perm             permutation of the spatial dimensions, e.g. "2 1 3"
%                       (default "1 2 3")
%     -flip             flip of the spatial dimensions, e.g. "0 1 0"
%                       (default "0 0 0")
%     -auto             0 (default) or 1 = conform the dimensions
%                       automatically based on the header. Overrides -perm
%                       and -flip
%
%   Example:
%     mrtd_coordsys_fix -nii dwi.nii -out dwi_fixed.nii -flip "0 1 0"
%
%   See also mrtd_coordsys_check, MRTQuant.FlipPermuteSpatialDimensions,
%   MRTQuant.ConformSpatialDimensions

    coptions = mrtd_parse_options('mrtd_coordsys_fix', varargin, {'-nii','-out','-perm','-flip','-auto'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_coordsys_fix');
        return
    end
    disp('mrtd_coordsys_fix');
        
    file_in = GiveValueForName(coptions,'-nii');
    if(isempty(file_in))
        error('Need to specify the target .nii file');
    end
    auto_fix = GiveValueForName(coptions,'-auto');
    if(isempty(auto_fix))
        auto_fix = 0;
    elseif(ischar(auto_fix))
        auto_fix = str2double(auto_fix);
    end
    output_file = GiveValueForName(coptions,'-out');
    if(isempty(output_file))
        error('Need to specify the output name!');
    end
    if(auto_fix == 0)
        spat_perm = GiveValueForName(coptions,'-perm');
        if(isempty(spat_perm))
            spat_perm = [1 2 3];
        else
            C = strsplit(spat_perm,' ');
            spat_perm = [str2double(C(1)) str2double(C(2)) str2double(C(3))];
        end
        spat_flip = GiveValueForName(coptions,'-flip');
        if(isempty(spat_flip))
            spat_flip = [0 0 0];
        else
            C = strsplit(spat_flip,' ');
            spat_flip = [str2double(C(1)) str2double(C(2)) str2double(C(3))];
        end  

        MRTQuant.FlipPermuteSpatialDimensions('nii_file',file_in,'flip',spat_flip,...
            'permute',spat_perm,'output',output_file);
    else
        MRTQuant.ConformSpatialDimensions('nii_file',file_in,'output',output_file);
    end

    
end

% Helper: finds a parameter by name when using varargin
function value = GiveValueForName(coptions,name)
value = [];
for ij=1:2:length(coptions)
    if(strcmpi(coptions{ij},name))
        value = coptions{ij+1};
        return
    end
end
end
