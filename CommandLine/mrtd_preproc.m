function mrtd_preproc(varargin)
%MRTD_PREPROC Preprocess diffusion MRI data.
%
%   Optionally performs signal drift correction, MP-PCA denoising and Gibbs
%   ringing correction, then motion, eddy current and (optionally) EPI
%   distortion correction. The b-matrix is reoriented automatically.
%
%   Usage:
%     mrtd_preproc -nii file.nii -bval file.bval -bvec file.bvec -out corrected [options]
%
%   Required:
%     -nii              4D diffusion MRI data (.nii or .nii.gz)
%     -bval             b-values file (FSL format)
%     -bvec             gradient directions file (FSL format)
%     -out              output name (without extension)
%
%   Options:
%     -grad_perm        permutation of the gradient directions:
%                       1=[x y z] 2=[y x z] 3=[z y x] 4=[x z y] 5=[y z x] 6=[z x y]
%     -grad_flip        sign flip of the gradient directions:
%                       1=[x y z] 2=[-x y z] 3=[x -y z] 4=[x y -z]
%     -sdc              0 (default) or 1 = signal drift correction. Requires
%                       data in acquisition order with interspersed b=0 volumes
%     -denoise          0 (default) or 1 = MP-PCA denoising
%     -gibbs            0 (default) or 1 = Gibbs ringing correction
%     -epi              structural image (T1 or T2, .nii) for EPI distortion
%                       correction
%     -epi_constraint   axes along which deformation is allowed, as a three
%                       digit number, e.g. 010 (default 111)
%     -epi_reg_mode     image registered to the structural: 'fa' (default),
%                       'b0' or 'dwis'
%     -epi_normcorr     1 (default) = normalized correlation, 0 = mutual
%                       information as registration metric
%     -use_fsl          0 (default) or 1 = motion/eddy correction with FSL
%     -topup            reverse phase-encoding volume (.nii). Implies -use_fsl 1
%
%   Outputs:
%     corrected.nii, corrected.bval, corrected.bvec   preprocessed data
%     corrected.gif                                   animated quality check
%
%   Example:
%     mrtd_preproc -nii dwi.nii -bval dwi.bval -bvec dwi.bvec -out dwi_preproc -denoise 1 -gibbs 1 -epi T1.nii
%
%   See also MRTQuant.PerformMocoEPI, MRTQuant.PerformMocoEPI_FSL

    global MRIToolkit;
    coptions = mrtd_parse_options('mrtd_preproc', varargin, {'-nii','-bval','-bvec','-out','-grad_perm','-grad_flip','-sdc','-denoise','-gibbs','-epi','-epi_constraint','-epi_reg_mode','-epi_normcorr','-use_fsl','-topup'});
    if(isempty(coptions) || isempty(coptions{1}) || strcmpi(coptions{1},'-help'))
        mrtd_print_help('mrtd_preproc');
        return
    end
    disp('mrtd_preproc');
    
    if(~isfield(MRIToolkit,'Elastix'))
        if(ismac)
           MRIToolkit.Elastix.ElastixCMD = fullfile(pwd,'MD_cor_E','macOSX64','elastix_Mac_64');
           MRIToolkit.Elastix.TransformixCMD = fullfile(pwd,'MD_cor_E','macOSX64','transformix_Mac_64');
           MRIToolkit.Elastix.Location = fullfile(pwd,'MD_cor_E','macOSX64');
%            disp('Locations:');
%            disp(MRIToolkit.Elastix.Location);
%            disp(MRIToolkit.Elastix.ElastixCMD);
%            disp('Current path');
%            disp(pwd);
%            disp('Code path');
%            disp(which('mrtd_moco_epi'));
        else
        end
    else
        disp('Already initialized');
    end
    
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
    grad_perm = GiveValueForName(coptions,'-grad_perm');
    if(isempty(grad_perm))
        grad_perm = [];
    else
        grad_perm = str2double(grad_perm);
    end
    grad_flip = GiveValueForName(coptions,'-grad_flip');
    if(isempty(grad_flip))
        grad_flip = [];
    else
        grad_flip = str2double(grad_flip);
    end
    epi_tgt = GiveValueForName(coptions,'-epi');
    if(isempty(epi_tgt))
        epi_tgt = [];
    end   
    epi_constraint = GiveValueForName(coptions,'-epi_constraint');
    if(isempty(epi_constraint))
        epi_constraint = [1 1 1];
    else
        pieces = strsplit(epi_constraint,' ');
        epi_constraint = [str2double(pieces{1}(1)) str2double(pieces{1}(2)) str2double(pieces{1}(3))];
    end      
    epi_reg_mode = GiveValueForName(coptions,'-epi_reg_mode');
    if(isempty(epi_reg_mode))
        epi_reg_mode = 'fa';
    end      
    epi_normcorr = GiveValueForName(coptions,'-epi_normcorr');
    if(isempty(epi_normcorr))
        epi_normcorr = 1;
    else
        epi_normcorr = str2double(epi_normcorr);
    end      
    sdc = GiveValueForName(coptions,'-sdc');
    if(isempty(sdc))
        sdc = 0;
    else
        sdc = str2double(sdc);
    end      
    gibbs = GiveValueForName(coptions,'-gibbs');
    if(isempty(gibbs))
        gibbs = 0;
    else
        gibbs = str2double(gibbs);
    end      
    denoise = GiveValueForName(coptions,'-denoise');
    if(isempty(denoise))
        denoise = 0;
    else
        denoise = str2double(denoise);
    end      

    use_fsl = GiveValueForName(coptions,'-use_fsl');
    if(isempty(use_fsl))
        use_fsl = 0;
    else
        use_fsl = str2double(use_fsl);
    end      

    topup = GiveValueForName(coptions,'-topup');
    if(isempty(topup))
        topup = [];
    else
        use_fsl = 1;
    end      
    
    ext = '.nii';
    shift = 4;
%     if(contains(file_in,'.nii.gz'))
%         ext = '.nii.gz';
%         shift = 7;
%     end
    while(true)
        temp_file = fullfile(tempdir,['tempnii_' num2str(randi(10000)) ext]);
        if(exist(temp_file,'file') < 1)
            break
        end
    end

    disp(['Temp file is ' temp_file]);
%     system(['cp ' file_in ' '  temp_file]);
    MRTQuant.ApplyRescaleSlope('nii_file',file_in,'output',temp_file);
    MRTQuant.ConformSpatialDimensions('nii_file',temp_file,'output',temp_file);
    MRTQuant.b_Matrix_from_bval_bvec('bval_file',bval_file,'bvec_file',bvec_file,'output',[temp_file(1:end-shift) '.txt']);
    if(sdc == 1)
        new_file = [temp_file(1:end-shift) '_sdc.nii'];
        disp('Performing signal drift correction');
        disp('Please be sure the data is in acquisition order and contains multiple interdispersed b = 0s/mm2 volumes, or the correction will fail.');
        MRTQuant.PerformSignalDriftCorrection('nii_file',temp_file,'output',new_file);
        temp_file = new_file;
    end
    if(denoise == 1)
        new_file = [temp_file(1:end-shift) '_denoised.nii'];
        disp('MPPCA denoising');
        MRTQuant.PerformMPPCADenoising('nii_file',temp_file,'output',temp_file(1:end-shift));
        temp_file = new_file;
    end
    if(gibbs == 1)
        new_file = [temp_file(1:end-shift) '_gibbs.nii'];
        disp('Gibbs Ringing correction');
        MRTQuant.PerformGibbsRingingCorrection('nii_file',temp_file,'output',new_file);
        temp_file = new_file;
    end
    
    temp_mat_file = MRTQuant.QuickNiiBvalBvecToMat('nii_file',temp_file,...
        'bval_file',bval_file,'bvec_file',bvec_file,'grad_perm',grad_perm,...
        'grad_flip',grad_flip);
    
    disp('Motion correction');
    % If an EPI tgt is specified, make sure it is Elastix 'friendly'
    if(~isempty(epi_tgt))
        temp_tgt = strrep(temp_file,'.nii','_target.nii');
        MRTQuant.ConformSpatialDimensions('nii_file',epi_tgt,'output',temp_tgt);
    else
        temp_tgt = [];
    end

    if(use_fsl == 0)
        if(~isempty(epi_tgt))
            MRTQuant.PerformMocoEPI('mat_file',temp_mat_file,'epi_tgt',temp_tgt,'constraint_epi',epi_constraint,'epi_reg_mode',epi_reg_mode,'use_normcorr',epi_normcorr);
            mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',[temp_mat_file(1:end-4) '_MD_C_trafo.mat']);
        else
            MRTQuant.PerformMocoEPI('mat_file',temp_mat_file);
            mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',[temp_mat_file(1:end-4) '_MD_C_native.mat']);
        end
    else
        % First correct for motion and eventually EPI using FSL
        fsl_preproc = strrep(temp_mat_file,'.mat','_fsl.nii');
        if(~isempty(topup))
            MRTQuant.PerformMocoEPI_FSL('mat_file',temp_mat_file,'output',fsl_preproc,...
                'topup_nii',topup);
        else
            MRTQuant.PerformMocoEPI_FSL('mat_file',temp_mat_file,'output',fsl_preproc);
        end
        temp_mat_file_fsl = MRTQuant.QuickNiiBvalBvecToMat('nii_file',fsl_preproc,...
        'bval_file',strrep(fsl_preproc,'.nii','.bval'),'bvec_file',strrep(fsl_preproc,'.nii','.bvec'),'grad_perm',grad_perm,...
        'grad_flip',grad_flip);

        if(~isempty(epi_tgt))
            MRTQuant.PerformMocoEPI('mat_file',temp_mat_file_fsl,'epi_tgt',temp_tgt,'constraint_epi',epi_constraint,'epi_reg_mode',epi_reg_mode,'use_normcorr',epi_normcorr,'do_moco',0);
            mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',[temp_mat_file_fsl(1:end-4) '_MD_C_trafo.mat']);
        else
            mrt_data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',temp_mat_file_fsl);
        end
        delete([temp_mat_file_fsl(1:end-4) '*'])
    end
    delete([temp_mat_file(1:end-4) '*'])
%     [fp,fn,~] = fileparts(output_file);
%     output_file = fullfile(fp,fn);
    % -out can be a name without extension, .nii or .nii.gz. Without
    % extension, the output follows the compression of the input.
    [output_file,out_ext] = MRTQuant.NiiBaseName(output_file);
    if(isempty(out_ext))
        out_ext = MRTQuant.NiiOutputExt(file_in);
    end

    MRTQuant.WriteNifti(mrt_data,[output_file out_ext]);

    json.CallFunction = 'mrtd_preproc';
    json.Description = 'Preprocessing with the mrtd_preproc command line tool';
    json.ReferenceFile = file_in;
    json.ProcessingType = 'Preprocessing';
    json.Parameters.options = coptions;
    NiftiIO_basic.WriteJSONDescription('output',[output_file out_ext],'props',json);
    
    fout = fopen([output_file '.bval'],'wt');
    for ij=1:length(mrt_data.bvals)
       fprintf(fout,'%f ',mrt_data.bvals(ij)); 
    end
    fclose(fout);
    
    fout = fopen([output_file '.bvec'],'wt');
    for ij=1:size(mrt_data.bvecs,2)
        for ik=1:size(mrt_data.bvecs,1)
           fprintf(fout,'%f ',mrt_data.bvecs(ik,ij)); 
        end
        fprintf(fout,'%s',newline);
    end
    fclose(fout);
    
    h = figure('Visible','off');

    filename = [output_file '.gif'];
    delay = 0.2;
    for n = 1:size(mrt_data.img,4)
      V = rot90(squeeze(mrt_data.img(round(end/2),:,:,n)));
      V2 = squeeze(mrt_data.img(:,:,round(end/2),n));
      V(~isfinite(V)) = 0;
      V2(~isfinite(V2)) = 0;
      subplot(1,2,1)
      max_value = prctile(V(:),95);
      if(max_value == 0)
          max_value = eps;
      end
      imagesc(V,[0 max_value]);
      axis image; % this ensures that getframe() returns a consistent size
      axis off;
      drawnow 
      subplot(1,2,2)
      max_value = prctile(V2(:),95);
      if(max_value == 0)
          max_value = eps;
      end      
      imagesc(V2,[0 max_value]);
      axis image; % this ensures that getframe() returns a consistent size
      axis off;
      drawnow 
      colormap gray;
            
      % Capture the plot as an image 
      frame = getframe(h); 
      im = frame2im(frame); 
      [imind,cm] = rgb2ind(im,256); 
      % Write to the GIF File 
      if n == 1 
          imwrite(imind,cm,filename,'gif', 'Loopcount',inf, 'DelayTime',delay); 
      else 
          imwrite(imind,cm,filename,'gif','WriteMode','append', 'DelayTime',delay); 
      end 
    end
    
    close(h);
    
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
