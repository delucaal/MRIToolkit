function mrtd_coordsys_check(varargin)
%MRTD_COORDSYS_CHECK Check whether the spatial dimensions need to be flipped or permuted.
%
%   Saves a screenshot comparing the original data with the data after the
%   requested flip/permutation, to verify the orientation before processing.
%
%   Usage:
%     mrtd_coordsys_check -nii file.nii -bval file.bval -bvec file.bvec -out screenshot [options]
%
%   Required:
%     -nii              diffusion MRI data (.nii or .nii.gz)
%     -bval             b-values file (FSL format)
%     -bvec             gradient directions file (FSL format)
%     -out              screenshot name, without extension
%
%   Options:
%     -perm             permutation of the spatial dimensions, e.g. '2 1 3'
%                       (default '1 2 3')
%     -flip             flip of the spatial dimensions, e.g. '0 1 0'
%                       (default '0 0 0')
%
%   Outputs:
%     screenshot.png    original (left) and flipped/permuted (right) data
%
%   Example:
%     mrtd_coordsys_check -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -out check -flip '0 1 0'
%
%   See also mrtd_coordsys_fix, mrtd_test_gradients

    coptions = mrtd_parse_options('mrtd_coordsys_check', varargin, {'-nii','-bval','-bvec','-out','-perm','-flip'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_coordsys_check');
        return
    end
    disp('mrtd_coordsys_check');
        
    file_in = GiveValueForName(coptions,'-nii');
    if(isempty(file_in))
        error('Need to specify the target .nii file');
    end
    bval_file = GiveValueForName(coptions,'-bval');
    if(isempty(bval_file))
        error('Need to specify the target .bval file');
    end
    bvec_file = GiveValueForName(coptions,'-bvec');
    if(isempty(bvec_file))
        error('Need to specify the target .bvec file');
    end
    output_file = GiveValueForName(coptions,'-out');
    if(isempty(output_file))
        error('Need to specify the output name!');
    end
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
    
    try
        orig_file = load_nii(file_in);
    catch
        reslice_nii(file_in,fullfile(tempdir,'reslice_nii.nii'));
        file_in = fullfile(tempdir,'reslice_nii.nii');
        orig_file = load_nii(file_in);
    end
        
    if(ndims(orig_file.img) == 4)
        orig_file.img = permute(orig_file.img,[2 1 3 4]);
    elseif(ndims(orig_file.img) == 3)
        orig_file.img = permute(orig_file.img,[2 1 3]);
    else
        error('Unexpected spatial dimensions');
    end
    orig_file.img = flip(orig_file.img,1);
    orig_file.img = flip(orig_file.img,2);
    
    MRTQuant.FlipPermuteSpatialDimensions('nii_file',file_in,'flip',spat_flip,...
        'permute',spat_perm,'output',fullfile(tempdir,'reslice_nii_test.nii'));
    
    data = MRTQuant.LoadNifti(fullfile(tempdir,'reslice_nii_test.nii'));
    
    h = figure('Visible','off','Color','k','InvertHardCopy','off');

    filename = [output_file '.png'];
    
    V2 = data.img(:,:,round(end/2),1);
    V1 = orig_file.img(:,:,round(end/2),1);
    
    subplot(2,2,1);
    imagesc(V1,[0 prctile(V1(:),95)]);
    axis image;
    axis off
    colormap gray;
    subplot(2,2,2);
    imagesc(V2,[0 prctile(V1(:),95)]);
    axis image;
    axis off
    colormap gray;

    V2 = rot90(squeeze(data.img(round(end/2),:,:,1)));
    V1 = rot90(squeeze(orig_file.img(round(end/2),:,:,1)));
    
    subplot(2,2,3);
    imagesc(V1,[0 prctile(V1(:),95)]);
    axis image;
    axis off
    colormap gray;
    subplot(2,2,4);
    imagesc(V2,[0 prctile(V1(:),95)]);
    axis image;
    axis off
    colormap gray;
    
    print(h,filename,'-dpng','-r300');
%     % Capture the plot as an image 
%     frame = getframe(h); 
%     im = frame2im(frame); 
%     [imind,cm] = rgb2ind(im,256); 
%     % Write to the GIF File 
%     imwrite(imind,cm,filename); 
% 
%     close all;
    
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
