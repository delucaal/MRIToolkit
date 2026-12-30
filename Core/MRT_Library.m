% This class transforms the processing methods originally implemented in ExploreDTI
% into a library, made consistent into a class enforcing its consistency,
% ease of use and availability for scripting / command line tools without
% need for a GUI.
% Author: Alberto De Luca - alberto@isi.uu.nl - alberto.deluca.06@gmail.com
% Many of the methods here included were originally implemented by Alexander Leemans.
% First version 29/10/2019 as part of the class EDTI
% 24/10/2020: All ExploreDTI are adapted and moved to this class as static
% methods

%%%$ Included in MRIToolkit (https://github.com/delucaal/MRIToolkit) %%%
%%% Alberto De Luca - alberto@isi.uu.nl $%%%
%%% Distributed under the terms of LGPLv3  %%%

classdef MRT_Library < handle
    
    methods(Static)
        
        % Private function to select a subset of b-values
        function fitted_indexes = DW_GetFittedIndexes(data,fitted_bvalues)
            
            fitted_indexes = [];
            for j=1:length(fitted_bvalues)
                fitted_indexes = [fitted_indexes;MRT_Library.ascolumn(find(data.bvals==fitted_bvalues(j)))];
            end
            
        end
        
        % Generate a b-matrix from bval/bvec
        function [G,WG,GoodIndexes] = DW_BuildDTMat(data,bvalues,fit_S0)
            if(nargin < 2)
                bvalues_range = [min(data.bvals(data.bvals>=1)) max(data.bvals)];
            end
            GoodIndexes = MRT_Library.DW_GetFittedIndexes(data,bvalues);
            G = [data.bvecs(GoodIndexes,1).^2 data.bvecs(GoodIndexes,1).*data.bvecs(GoodIndexes,2) data.bvecs(GoodIndexes,1).*data.bvecs(GoodIndexes,3) ...
                data.bvecs(GoodIndexes,2).^2 data.bvecs(GoodIndexes,2).*data.bvecs(GoodIndexes,3) data.bvecs(GoodIndexes,3).^2];
            %     G = [data.bvecs(GoodIndexes,1).^2 2*data.bvecs(GoodIndexes,1).*data.bvecs(GoodIndexes,2) 2*data.bvecs(GoodIndexes,1).*data.bvecs(GoodIndexes,3) ...
            %         data.bvecs(GoodIndexes,2).^2 2*data.bvecs(GoodIndexes,2).*data.bvecs(GoodIndexes,3) data.bvecs(GoodIndexes,3).^2];
            for j=1:6
                G(:,j) = -G(:,j).*data.bvals(GoodIndexes);
            end
            if(nargin > 2 && fit_S0 == 1)
                %         G = [G data.bvals(GoodIndexes)==0];
                G = [G ones(size(G,1),1)];
            end
            %     bvals = data.bvals(GoodIndexes);
            %     bvecs = data.bvecs(GoodIndexes,:);
            if(nargout > 1)
                WG = G;
                for h=1:6%size(WG,2)
                    WG(:,h) = WG(:,h).*(data.bvals(GoodIndexes));
                    WG(isnan(WG)) = 0;
                    WG(~isfinite(WG)) = 0;
                end
            end
        end
        
        % Private function assembling the DTI/DKI kernels
        function [bmat,LRKernel,HRKernel] = mDRLMT_MakeDKIKernel_multicomp(data,nreconstruction_vertices,lambdas,K,offset,isoDs,shell_data)

            shells = single(unique(int16(round(data.bvals)/1)*1)); % automatic detection of number of shells.
            % This shell splitting works only for b-value spaced more than 100. To be fixed for other datasets.
            ndirections = zeros(length(shells),1);
            for ij=1:length(shells)
                ndirections(ij) = sum(abs(data.bvals-shells(ij))<1);
            end
            
            
            if(shell_data > 0)
                bmat = cell(length(shells),1); % bmat = [bvecs bvals]
                Kernel = cell(length(shells),1);
                Kernel_LR = cell(length(shells),1);
            else
                bmat{1} = [data.bvecs data.bvals];
                Kernel = cell(1,1);
                Kernel_LR = cell(1,1);
            end
            
            super_scheme = MRT_Library.gen_scheme(nreconstruction_vertices,4); % the reconstruction scheme. Change 300 to any number
            HRKernel = zeros(sum(ndirections),nreconstruction_vertices+length(isoDs));
            [phi, theta] = cart2sph(super_scheme.vert(:,1),super_scheme.vert(:,2),super_scheme.vert(:,3)); % polar decomposition
            % lr_scheme = gen_scheme(min(length(data.bvals),90),4);
            lr_scheme = MRT_Library.gen_scheme(min(length(data.bvals),45),4);
            [phi_LR, theta_LR] = cart2sph(lr_scheme.vert(:,1),lr_scheme.vert(:,2),lr_scheme.vert(:,3));
            LRKernel = zeros(sum(ndirections),size(lr_scheme.vert,1)+length(isoDs));
            
            if(shell_data > 0)
                
                bvals = zeros(sum(ndirections),1);
                
                index = 1;
                
                for ij=1:length(shells)
                    bmat{ij} = zeros(ndirections(ij),4);
                    bmat{ij}(:,4) = shells(ij);
                    bmat{ij}(:,1:3) = data.bvecs(index:index+ndirections(ij)-1,:);
                    
                    % Here the deconvolution dictionary is actually built
                    Kernel{ij} = zeros(ndirections(ij),length(phi));
                    for i=1:length(phi)
                        anglesFi = [phi(i), theta(i)];%*(180/pi); % in degrees
                        Kernel{ij}(:,i) = MRT_Library.create_signal_multi_tensor_dki(anglesFi, 1, lambdas, ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0, K,offset);
                    end
                    for l=1:length(isoDs)
                        Kernel{ij}(:,end+1) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0);
                    end
                    
                    Kernel_LR{ij} = zeros(ndirections(ij),length(phi_LR));
                    for i=1:length(phi_LR)
                        anglesFi = [phi_LR(i), theta_LR(i)]*(180/pi); % in degrees
                        Kernel_LR{ij}(:,i) = MRT_Library.create_signal_multi_tensor_dki(anglesFi, 1, lambdas, ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0, K,offset);
                    end
                    for l=1:length(isoDs)
                        Kernel_LR{ij}(:,end+1) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0);
                    end
                    
                    bvals(index:index+ndirections(ij)-1) = bmat{ij}(:,4);
                    HRKernel(index:index+ndirections(ij)-1,:) = Kernel{ij};
                    LRKernel(index:index+ndirections(ij)-1,:) = Kernel_LR{ij};
                    
                    % Just for the simulated signal - not needed in production version
                    %    R = eye(3,3);
                    %    D = diag(lambdas);
                    %    S_WM = exp(-bmat{ij}(:,4).*diag(bmat{ij}(:,1:3)*R*D*R'*bmat{ij}(:,1:3)'));
                    %    S_GM = exp(-bmat{ij}(:,4)*D_gm);
                    %    S_CSF = exp(-bmat{ij}(:,4)*D_csf);
                    %    S{ij} = f_wm*S_WM+f_gm*S_GM+f_csf*S_CSF;
                    %    Ssim(index:index+ndirections(ij)-1) = S{ij};
                    
                    %
                    index = index+ndirections(ij);
                end
                
            else
                N = length(data.bvals);
                bmat{1} = zeros(N,4);
                bmat{1}(:,1:3) = data.bvecs;
                bmat{1}(:,4) = data.bvals;
                
                for i=1:length(phi)
                    anglesFi = [phi(i), theta(i)]*(180/pi); % in degrees
                    HRKernel(:,i) = MRT_Library.create_signal_multi_tensor_dki(anglesFi, 1, lambdas, ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0, K,offset);
                end
                for l=1:length(isoDs)
                    HRKernel(:,length(phi)+l) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0);
                end
                
                for i=1:length(phi_LR)
                    anglesFi = [phi_LR(i), theta_LR(i)]*(180/pi); % in degrees
                    LRKernel(:,i) = MRT_Library.create_signal_multi_tensor_dki(anglesFi, 1, lambdas, ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0, K,offset);
                end
                for l=1:length(isoDs)
                    LRKernel(:,length(phi_LR)+l) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0);
                end
            end
            
        end
        
        % Private function assembling the NODDI based kernels.
        function [bmat,LRKernel,HRKernel,super_scheme] = mDRLMT_MakeNODDIKernel_multicomp(data,nreconstruction_vertices,noddi_values,isoDs,shell_data)
            global MRIToolkit
            if(isempty(which('SynthMeasWatsonSHStickTortIsoV_B0')))
                if(isfield(MRIToolkit,'noddi_path') && exist(MRIToolkit.noddi_path,'dir') > 0)
                    addpath(genpath(MRIToolkit.noddi_path))
                else
                    error('Cannot find the NODDI toolbox. Please, add it to the MATLAB path');
                end
            end
            
            shells = single(unique(int16(round(data.bvals)/1)*1)); % automatic detection of number of shells.
            % This shell splitting works only for b-value spaced more than 100. To be fixed for other datasets.
            ndirections = zeros(length(shells),1);
            for ij=1:length(shells)
                ndirections(ij) = sum(abs(data.bvals-shells(ij))<1);
            end
            
            bvals = data.bvals';
            save('temp_bvals.bval','bvals','-ascii');
            bvecs = data.bvecs';
            % bvecs(:,1) = -bvecs(:,1);
            % bvecs(:,3) = -bvecs(:,3);
            save('temp_bvecs.bvec','bvecs','-ascii');
            clear bvals bvecs
            NODDI_protocol = FSL2Protocol('temp_bvals.bval','temp_bvecs.bvec');
            delete('temp_bvals.bval');
            delete('temp_bvecs.bvec');
            
            lr_nreconstruction_vertices = min(length(data.bvals),90);
            
            if(shell_data > 0)
                bmat = cell(length(shells),1); % bmat = [bvecs bvals]
                Kernel = cell(length(shells),1);
                Kernel_LR = cell(length(shells),1);
            else
                bmat{1} = [data.bvecs data.bvals];
                Kernel = cell(1,1);
                Kernel_LR = cell(1,1);
            end
            
            % nreconstruction_vertices = 300; % 20/12/2017
            nlr_vert = 0;
            nhr_vert = sum(nreconstruction_vertices);
            
            for ij=1:length(nreconstruction_vertices)
                super_scheme{ij} = MRT_Library.gen_scheme(nreconstruction_vertices(ij),4); % the reconstruction scheme. Change 300 to any number
                [phi{ij}, theta{ij}] = cart2sph(super_scheme{ij}.vert(:,1),super_scheme{ij}.vert(:,2),super_scheme{ij}.vert(:,3)); % polar decomposition
                lr_scheme{ij} = MRT_Library.gen_scheme(min(length(data.bvals),lr_nreconstruction_vertices(ij)),4);
                [phi_LR{ij}, theta_LR{ij}] = cart2sph(lr_scheme{ij}.vert(:,1),lr_scheme{ij}.vert(:,2),lr_scheme{ij}.vert(:,3));
                
                nlr_vert = nlr_vert + size(lr_scheme{ij}.vert,1);
            end
            
            HRKernel = zeros(sum(ndirections),nhr_vert+length(isoDs));
            LRKernel = zeros(sum(ndirections),nlr_vert+length(isoDs));
            % S = cell(length(shells),1);
            % Ssim = zeros(sum(ndirections),1); % Just a simulated signal for internal testing
            
            % noddi_values = [1 1.7E-9 3.5 0 3E-9 1];% x is the list of model parameters in SI units:
            % % x(1) is the volume fraction of the intracellular space.
            % % x(2) is the free diffusivity of the material inside and outside the cylinders.
            % % x(3) is the concentration parameter of the Watson's distribution.
            % % x(4) is the volume fraction of the isotropic compartment.
            % % x(5) is the diffusivity of the isotropic compartment.
            % % x(6) is the measurement at b=0.;
            
            if(shell_data > 0)
                
                bvals = zeros(sum(ndirections),1);
                
                index = 1;
                
                for ij=1:length(shells)
                    bmat{ij} = zeros(ndirections(ij),4);
                    bmat{ij}(:,4) = shells(ij);
                    bmat{ij}(:,1:3) = data.bvecs(index:index+ndirections(ij)-1,:);
                    
                    % Here the deconvolution dictionary is actually built
                    
                    % ANISOTROPIC PART
                    hr_index_columns = 0;
                    lr_index_columns = 0;
                    
                    Kernel{ij} = zeros(ndirections(ij),nhr_vert);
                    Kernel_LR{ij} = zeros(ndirections(ij),nlr_vert);
                    for aniso_comp = 1:length(nreconstruction_vertices)
                        % HR
                        for i=1:length(phi{aniso_comp})
                            fibredir = super_scheme{aniso_comp}.vert(i,:)';
                            E = SynthMeasWatsonSHStickTortIsoV_B0(noddi_values{aniso_comp}, NODDI_protocol, fibredir);
                            Kernel{ij}(:,i+hr_index_columns) = E;
                        end
                        
                        % LR
                        for i=1:length(phi_LR{aniso_comp})
                            fibredir = lr_scheme{aniso_comp}.vert(i,:)';
                            E = SynthMeasWatsonSHStickTortIsoV_B0(noddi_values{aniso_comp}, NODDI_protocol, fibredir);
                            Kernel_LR{ij}(:,i+lr_index_columns) = E;
                        end
                        
                        hr_index_columns = hr_index_columns + size(super_scheme{aniso_comp}.vert,1);
                        lr_index_columns = hr_index_columns + size(lr_scheme{aniso_comp}.vert,1);
                    end
                    
                    % ISOTROPIC PART
                    % HR
                    for l=1:length(isoDs)
                        Kernel{ij}(:,end+1) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0);
                    end
                    
                    % LR
                    for l=1:length(isoDs)
                        Kernel_LR{ij}(:,end+1) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                            bmat{ij}(:,4), bmat{ij}(:,1:3), 1, 0, 0);
                    end
                    
                    % Build a linear dictionary with the subparts
                    bvals(index:index+ndirections(ij)-1) = bmat{ij}(:,4);
                    HRKernel(index:index+ndirections(ij)-1,:) = Kernel{ij};
                    LRKernel(index:index+ndirections(ij)-1,:) = Kernel_LR{ij};
                    
                    index = index+ndirections(ij);
                end
                
            else
                N = length(data.bvals);
                bmat{1} = zeros(N,4);
                bmat{1}(:,1:3) = data.bvecs;
                bmat{1}(:,4) = data.bvals;
                
                % ANISOTROPIC PART
                hr_index_columns = 0;
                lr_index_columns = 0;
                for aniso_comp = 1:length(nreconstruction_vertices)
                    
                    % HR
                    for i=1:length(phi{aniso_comp})
                        fibredir = super_scheme{aniso_comp}.vert(i,:)';
                        E = SynthMeasWatsonSHStickTortIsoV_B0(noddi_values{aniso_comp}, NODDI_protocol, fibredir);
                        HRKernel(:,i+hr_index_columns) = E;
                    end
                    %LR
                    for i=1:length(phi_LR{aniso_comp})
                        fibredir = lr_scheme{aniso_comp}.vert(i,:)';
                        E = SynthMeasWatsonSHStickTortIsoV_B0(noddi_values{aniso_comp}, NODDI_protocol, fibredir);
                        LRKernel(:,i+lr_index_columns) = E;
                    end
                    
                    hr_index_columns = hr_index_columns + size(super_scheme{aniso_comp}.vert,1);
                    lr_index_columns = lr_index_columns + size(lr_scheme{aniso_comp}.vert,1);
                end
                % ISOTROPIC PART
                % HR
                for l=1:length(isoDs)
                    HRKernel(:,hr_index_columns+l) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0);
                end
                % LR
                for l=1:length(isoDs)
                    LRKernel(:,lr_index_columns+l) = MRT_Library.create_signal_multi_tensor([0 0], 1, [isoDs(l) isoDs(l) isoDs(l)], ...
                        bmat{1}(:,4), bmat{1}(:,1:3), 1, 0, 0);
                end
            end
            
        end
        
        % The following functions have been included from "hardi_tools", which is
        % available as follows:
        % Original authors:
        % Project:   High Angular Resolution Diffusion Imaging Tools
        % Available at: https://www.neuroimagen.es/webs/hardi_tools/
        % Function to create a simulated signal from the multi-tensor diffusion model.
        % Rician noise can be added.
        %
        %   Language:  MATLAB(R)
        %   Author:  Erick Canales-Rodríguez, Lester Melie-García, Yasser Iturria-Medina, Yasser Alemán-Gómez
        %   Date: 2013, Version: 1.2
        %
        % See also test_DSI_example, test_DOT_example, test_QBI_example,
        % test_DOT_R1_example, test_DOT_R2_vs_CSA_QBI_example.
        
        % Modifications have been performed where needed for compatibility (from
        % A. De Luca)
        function [S, D] = create_signal_multi_tensor (ang, f, Eigenvalues, b, grad, S0, SNR, add_noise)
            % -Normalizing the gradient vector and then transforming the b-value.
            % -This part is only for non-unitary gradient vectors
            % Transform_b_value_and_grad = repmat(sqrt(diag(grad*grad')+eps), [1 3]);
            % grad = grad./Transform_b_value_and_grad;
            % b = b.*(Transform_b_value_and_grad(:,1)).^2;
            
            A = diag(Eigenvalues);
            
            S = 0;
            Nfibers = length(f);
            f = f/sum(f);
            for i = 1:Nfibers
                phi(i) = ang(i, 1);
                theta(i) = ang(i, 2);
                R = MRT_Library.RotMatrix(phi(i),theta(i));
                D = R*A*R';
                S = S + f(i)*exp(-b.*diag(grad*D*grad'));
            end
            S = S0*S;
            
            sigma = S0/SNR;
            
            standar_deviation = sigma.*(ones(length(grad),1));
            med = zeros(length(grad),1);
            
            er1 = normrnd(med, standar_deviation);
            er2 = normrnd(med, standar_deviation);
            
            if add_noise == 1
                S = sqrt((S + er1).^2 + er2.^2);
            end
            
            return
        end
        
        % Extension to DKI - A. De Luca
        function [S, D] = create_signal_multi_tensor_dki (ang, f, Eigenvalues, b, grad, S0, SNR, add_noise, K, offset)
            % -Normalizing the gradient vector and then transforming the b-value.
            % -This part is only for non-unitary gradient vectors
            % Transform_b_value_and_grad = repmat(sqrt(diag(grad*grad')+eps), [1 3]);
            % grad = grad./Transform_b_value_and_grad;
            % b = b.*(Transform_b_value_and_grad(:,1)).^2;
            % grad = grad(:,[2 1 3]);
            % S = 0;
            % Nfibers = length(f);
            % for i = 1:Nfibers
            %     S = S + f(i)*EDTI_Library.SimulateSignalDTIIsotropicK(b,grad,Eigenvalues,K,flip([pi/2 0]+ang(i,:)));
            % end
            % D = 0;
            % return
            A = diag(Eigenvalues);
            if(exist('offset','var') < 1)
                offset = 0;
            end

            S = 0;
            Nfibers = length(f);
            f = f/sum(f);
            b2D2K = 1/6*b.^2.*mean(Eigenvalues.^2)*K;
            for i = 1:Nfibers
                phi(i) = ang(i, 1);
                theta(i) = ang(i, 2);
                R = MRT_Library.RotMatrix(phi(i),theta(i));
                D = R*A*R';
                S = S + f(i)*(exp(-b.*diag(grad*D*grad')+b2D2K)+offset);
            end
            S = S0*S;
            
            sigma = S0/SNR;
            
            standar_deviation = sigma.*(ones(length(grad),1));
            med = zeros(length(grad),1);
            
            er1 = normrnd(med, standar_deviation);
            er2 = normrnd(med, standar_deviation);
            
            if add_noise == 1
                S = sqrt((S + er1).^2 + er2.^2);
            end
        end
        
        function noisy_signal = AddRicianNoise(S,sigma)
            
            standar_deviation = sigma.*(ones(length(S),1));
            med = zeros(length(S),1);
            
            er1 = normrnd(med, standar_deviation);
            er2 = normrnd(med, standar_deviation);
            noisy_signal = sqrt((S + er1).^2 + er2.^2);
        end
        
        % --- private funtions -----------
        function R = RotMatrix(phi,theta)
            
            c = pi/180;
            phi = phi*c;
            theta = theta*c;
            
            Rz = [ cos(phi)  -sin(phi)  0
                sin(phi)   cos(phi)  0
                0         0      1];
            
            
            Ry = [cos(theta)   0   sin(theta)
                0        1         0
                -sin(theta)   0   cos(theta)];
            
            R =  Rz*Ry;
            return
        end
        
        function scheme = gen_scheme(N, lmax)
            
            % function scheme = gen_scheme(N, lmax)
            %
            % Generate a set of orientations in the required format, along
            % with the corresponding SH transform information up to
            % harmonic order 'lmax'.
            %
            % If N is a string, it will attempt to load the specified
            % file.
            %
            % If N is a number, a scheme with the specified number of
            % directions will be generated using the equidistribute.m
            % script (note that these are not perfectly uniformly
            % distributed).
            %
            % If N is a nx3 matrix, it will assume that each row provides
            % an [ x y z ] vector pointing along the desired direction.
            %
            
            if ischar(N)
                N = load(N);
            end
            
            if(N == 300)
%                 disp('Temp modification of gen_scheme');
                scheme.vert = load('dir300.txt');
                return
            end
            
            if size(N,1) == 1 & size(N,2) == 1
                P = c2s(MRT_Library.equidistribute(N));
            elseif size(N,2) >= 3
                n = sqrt(sum(N(:,1:3).^2,2));
                k = find(n);
                X = N(k,1:3)./repmat(n(k),1,3);
                P = c2s(X);
            else
                P = N;
            end
            
            scheme.el = P(:,1);
            scheme.az = P(:,2);
            
            scheme.sh = [];
            scheme.lmax = lmax;
            
            for l = 0:2:lmax
                scheme.sh = [ scheme.sh MRT_Library.eval_SH(l, scheme.el, scheme.az)' ];
            end
            
            scheme.vert= s2c([ scheme.el scheme.az 1+0*scheme.az]);
            scheme.mesh = convhulln(scheme.vert);

            mult = sign(scheme.vert(:,3));
            scheme.vert = scheme.vert .* mult;
        end
        
        function s = eval_ALP(l, el)
            
            % syntax: s = eval_ALP(l, el)
            %
            % evaluates the Associated Legendre Polynomial at elevations 'el'
            % for harmonic order l.
            
            s = legendre(l, cos(el'));
            for m = 0:l
                s(m+1,:) = s(m+1,:).*sqrt((2*l+1)*factorial(l-m) / ((4*pi)*factorial(l+m)));
            end
            
            if l
                s = [ s(end:-1:2,:); s ];
            end
        end
        
        function s = eval_SH(l, el, az)
            
            % syntax: s = eval_SH(l, el, az)
            %
            % Evaluates the lth order spherical harmonic coefficients at
            % positions [ el az ].
            
            s = ones(size(az,1),1);
            
            if l > 0
                s = [ sqrt(2)*sin(az*(l:-1:1)) s sqrt(2)*cos(az*(1:l)) ];
            end
            
            s = MRT_Library.eval_ALP(l, el).*s';
        end
        
        function X = equidistribute(N)
            % X = equidistribute(N)
            % uses the formula in [saff:dmp:1997] to generate equidistributed
            % points on the sphere.
            % INPUT: N is the number of points, default=12
            %
            % OUTPUT: X is the set of points as a Nxd matrix, one point per row
            %         if no output is specified, the points are plotted using scatter3.
            % REFERENCE
            % @Article{saff:dmp:1997,
            %  author =          {Saff, E. B. and Kuijlaars, A. B. J.},
            %  title =          {Distributing Many Points on a Sphere},
            %  journal =          {Math. Intell.},
            %  year =          {1997},
            %  volume =          {19},
            %  number =          {1},
            %  pages =          {5--11},
            %}
            
            
            X = zeros(N,3);
            
            for k=1:N
                h = -1 + 2*(k-1)/(N-1);
                theta(k) = acos(h);
                if k==1 | k==N
                    phi(k) = 0;
                else
                    phi(k) = mod(phi(k-1) + 3.6/sqrt(N*(1-h^2)),2*pi);
                end;
                X(k,:) = [ cos(phi(k))*sin(theta(k)), ...
                    sin(phi(k))*sin(theta(k)), ...
                    cos(theta(k)) ];
            end;
            
            %if nargout == 0
            %Z = zeros(size(X));
            %[SX,SY,SZ] = sphere;
            %scatter3(X(:,1),X(:,2),X(:,3),'filled')
            %hold on
            %sph2 = surf(SX,SY,SZ);
            %set(sph2, 'FaceColor', [ 1 1 0 ]);
            %axis vis3d
            %end
        end
        
        % Taken from "hardi tools" of Erick Canales-Rodriguez
        function fODF = ADT_deconv_RLdamp_1D_noEP(Signal, Kernel, Niter,nu)
            % fODF: purely anisotropic part
            
            fODF0 = ones(size(Kernel,2),1);
            
            fODF = fODF0/sum(fODF0);
            KernelT = Kernel'; % only one time
            
            fzero = 1e-06;
            KernelS = KernelT*Signal;
            V = 8;
            
            mu = max(0, 1 - 4*std(Signal) );
            nuV = nu^V;
            last_odf = fODF;
            my_eps = 1e-4*max(fODF);%max(Signal);
            for i = 1:Niter
                % --- approach: Flavio Dell’Acqua
                Dem = KernelT*(Kernel*fODF);
                fODFV = fODF.^V;
                Rk = 1 - (fODFV)./(fODFV + nuV);
                Uk = 1 - mu*Rk;
                RL_factor = 1 + Uk.*( (KernelS-Dem)./(Dem + eps) );
                fODF = max(fzero, fODF.*RL_factor); % positivity
                if(sum(abs(fODF-last_odf)) <= my_eps)
                    break
                end
                last_odf = fODF;
            end
            
            
        end
        
        % My implementation of the classic Richardson Lucy, inspired by the above.
        % Thanks to Flavio Dell'Acqua for help in drafting these methods.
        function fODF = RichardsonLucy(Signal, Kernel, Niter)
            
            fODF0 = ones(size(Kernel,2),1);
            
            fODF = fODF0/sum(fODF0);
            KernelT = Kernel'; % only one time
            
            KernelS = KernelT*Signal;
            
            last_odf = fODF;
            my_eps = 1e-4*max(Signal);
            for i = 1:Niter
                Dem = KernelT*Kernel*fODF;
                fODF = fODF.*(KernelS./(Dem+eps));
                if(sum(abs(fODF-last_odf)) <= my_eps)
                    break
                end
                last_odf = fODF;
            end
            
            
        end
        
        % Calculate the dampening factor for Richardson Lucy, inspired by
        % discussion with Flavio Dell'Acqua (thanks!)
        function nn_val = get_drl_nn_heuristic(bh,bvalue,tgt_diffusivity)
            if(nargin < 3)
                tgt_diffusivity = 0.7e-3;
            end
            S = exp(-bvalue*tgt_diffusivity)*ones(size(bh,1),1);
            K = MRT_Library.RichardsonLucy(S,bh,200);
            nn_val = max(K)*2;
        end
        
        % Function to convert from MAT 2 VTK. Original implementation in
        % ExploreDTI, adapted and fixed from A. De Luca
        function [mx,my,mz] = E_DTI_Convert_tracts_mat_2_vtk_lines(filename, filename_out)
            
            try
                warning off all
                load(filename,'Tracts','TractMask')
                warning on all
            catch
                return;
            end
            
            if ~exist('Tracts','var') || ~iscell(Tracts)
                return;
            end
            
            Tract_dir = E_DTI_Get_tract_dir(Tracts);
            
            for i=1:length(Tract_dir)
                Tract_dir{i} = abs(Tract_dir{i});
            end
            
            num_tracts = length(Tracts);
            TL = zeros(num_tracts,1);
            
            for i=1:num_tracts
                TL(i)=size(Tracts{i},1);
            end
            
            CTL = [0; cumsum(TL)];
            CTL_c = [0; cumsum(TL+1)];
            
            Total_P = sum(TL);
            Points = repmat(single(0),[Total_P 3]);
            % Colors = repmat(single(1),[Total_P 4]);
            Colors = repmat(single(1),[Total_P 3]);
            
            for i=1:num_tracts
                Points(CTL(i)+1:CTL(i+1),:) = single(Tracts{i});
                Points(CTL(i)+1:CTL(i+1),[2 1 3]) = single(Tracts{i}); % mod ADL
                Points(CTL(i)+1:CTL(i+1),1) = size(TractMask,2) - Points(CTL(i)+1:CTL(i+1),1); % mod ADL
                Points(CTL(i)+1:CTL(i+1),2) = size(TractMask,1) - Points(CTL(i)+1:CTL(i+1),2); % mod ADL
                
                Colors(CTL(i)+1:CTL(i+1),[2 1 3]) = single(Tract_dir{i});
            end
            
            mx = mean(Points(:,1));
            my = mean(Points(:,2))+40;
            mz = mean(Points(:,3))-10;
            
            Points(:,1) = Points(:,1) - mx;
            Points(:,2) = Points(:,2) - my;
            Points(:,3) = Points(:,3) - mz;
            
            conn = repmat(single(0),[1 num_tracts + Total_P]);
            
            for i=1:num_tracts
                conn(CTL_c(i)+1) = TL(i);
                conn(CTL_c(i)+2:CTL_c(i+1)) = (CTL(i):CTL(i+1)-1);
            end
            
            if nargin==1
                [PATHSTR,NAME,EXT] = fileparts(filename);
                save_name = [PATHSTR filesep NAME '.vtk'];
            else
                save_name = filename_out;
            end
            
            try
                
                fid = fopen(save_name,'w+t');
                
                fprintf(fid, '%s\n','# vtk DataFile Version 3.0');
                fprintf(fid, '%s\n','vtk output');
                fprintf(fid, '%s\n','ASCII');
                fprintf(fid, '%s\n','DATASET POLYDATA');
                fprintf(fid, ['POINTS ' '%d' ' float' '\n'], Total_P);
                fprintf(fid,'%f %f %f\n',Points');
                
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                fprintf(fid, '\n');
                fprintf(fid, ['LINES ' '%d %d\n'], [num_tracts num_tracts + Total_P]);
                fprintf(fid,'%d ',conn);
                fprintf(fid, '\n\n');
                fprintf(fid, ['POINT_DATA ' '%d' '\n'], Total_P);
                % fprintf(fid, '%s\n','COLOR_SCALARS Vertex_colors 4');
                % fprintf(fid,'%f %f %f %f\n',Colors');
                fprintf(fid, '%s\n','COLOR_SCALARS rgb_colors 3');
                fprintf(fid,'%f %f %f\n',Colors');
                fclose(fid);
                
            catch
                disp('Problems writing data... check permissions...')
                return;
            end
            
        end
        
        % Helper function from EDTI
        function Tract_dir = E_DTI_Get_tract_dir(Tracts)
            
            if length(Tracts)==0
                Tract_dir = cell(1,0);
            end
            
            for i=1:length(Tracts)
                
                Tract_dir{i} = Tracts{i};
                
                if size(Tracts{i},1)>2
                    dummy = Tract_dir{i}(2:end,:)-Tract_dir{i}(1:end-1,:);
                    Tract_dir{i}(2:end-1,:) = (dummy(1:end-1,:)+dummy(2:end,:))/2;
                    Tract_dir{i}(1,:) = dummy(1,:);
                    Tract_dir{i}(end,:) = dummy(end,:);
                else
                    dummy = Tract_dir{i}(2,:)-Tract_dir{i}(1,:);
                    Tract_dir{i}(1,:) = dummy;
                    Tract_dir{i}(2,:) = dummy;
                end
                
                
                NT = sqrt(sum(Tract_dir{i}.^2,2));
                
                Tract_dir{i} = Tract_dir{i}./[NT NT NT];
                
            end
        end
        
        % A simple VTK read function to read VTK 4.2 and 5.1 pointsets produced by WMA
        function [points_list,lines] = VTKImport_test(file_in)
            
            fid = fopen(file_in,'rb');
            str = fgets(fid);
            parts = strsplit(strrep(str,newline,''),' ');
            version = str2double(parts{end});
            while(feof(fid) == false && contains(str,'POINTS') == false)
                str = fgets(fid);
            end
            nvert = sscanf(str,'%*s %d %*s', 1);
            sp = ftell(fid);
            % read vertices
            A = single(fread(fid,nvert*3,'float','b'));
            mp = ftell(fid);
            while(feof(fid) == false && contains(str,'LINES') == false)
                str = fgets(fid);
            end
            % read lines
            nlines = sscanf(str,'%*s %d %d');
            if(version > 5)
                str = fgets(fid);
                LINES_INFO = fread(fid,nlines(1),'*int64','b');
                LINES_INFO = LINES_INFO;
                while(feof(fid) == false && contains(str,'CONNECTIVITY') == false)
                    str = fgets(fid); % read datatype
                end
                lines = cell(nlines(1)-1,1);
                for line_id=1:length(lines)
                    lines(line_id) = {(1+(LINES_INFO(line_id)):LINES_INFO(line_id+1)-1)}; % UPDATED
                end
                
                % Unused for now
                if(1 == 0)
                    CONNECTIVITY_INFO = fread(fid,nlines(2),'*int64','b');
                    while(feof(fid) == false && contains(str,'CELL_DATA') == false)
                        str = fgets(fid); % read datatype
                    end
                    ncell = sscanf(str,'%*s %d');
                    str = fgets(fid); % read FIELD
                    str = fgets(fid); % read ClusterNumber
                    nclusters = sscanf(str,'%*s %d %d %*s');
                    cluster_type = char(sscanf(str,'%*s %*d %*d %s')');
                    CLUSTER_INFO = fread(fid,nclusters(2),['*' cluster_type],'b');
                    str = fgets(fid); % read empty line
                    str = fgets(fid); % read EmbeddingColor
                    ncolors = sscanf(str,'%*s %d %d %*s');
                    COLORS_INFO = fread(fid,ncolors(1)*ncolors(2),'*uint8','b');
                    str = fgets(fid); % read empty line
                    str = fgets(fid); % read EmbeddingCoordinate
                    ncoordinates = sscanf(str,'%*s %d %d %*s');
                    COORD_INFO = fread(fid,ncoordinates(1)*ncoordinates(2),'*float','b');
                    CELL_INFO = fread(fid,ncell,'*int64','b');
                end
            else
                lines = cell(1,1);
                cnt = 1;
                while(cnt <= nlines)
                    K = fread(fid,1,'int','b');
                    if(K == 0)
                        continue
                    end
                    lines(cnt) = {fread(fid,K,'*int','b')};
                    cnt = cnt+1;
                end
            end
            
            fclose(fid);
            
            A = reshape(A,3,nvert);
            points_list = A';
        end
        
        % Ensure a vector is in column format
        function col = ascolumn(in_vector)
            if(~ismatrix(in_vector))
                warning('ascolumn works only with vectors - no nd matrices');
                col = [];
                return
            end
            if(size(in_vector,2) > size(in_vector,1))
                col = in_vector';
            else
                col = in_vector;
            end
        end
        
        % Tensor 2 Symmetric Tensor
        function Dtensor = D2Dtensor(D)
            Dtensor = [D(1) D(2)/2 D(3)/2
                D(2)/2 D(4) D(5)/2
                D(3)/2 D(5)/2 D(6)];
        end
        
        % Utility function to derive DTI metrics
        function [MD,FA,DEC,AD,RD,LAMBDAS,L1] = DW_ComputeTensorMetrics(p,tensor_indexes)
            sizes = size(p);
            ndims = length(sizes);
            
            rows = 1;
            for j=1:ndims-1
                rows = rows*sizes(j);
            end
            
            newp = reshape(p,rows,sizes(end));
            newp = newp(:,tensor_indexes);
            
            MD = zeros(rows,1);
            FA = zeros(rows,1);
            if(nargout > 2)
                DEC = zeros(rows,3);
            end
            
            if(nargout > 3)
                AD = zeros(rows,1);
                RD = zeros(rows,1);
                LAMBDAS = zeros(rows,3);
                L1 = zeros(rows,3);
            end
            
            for j=1:size(newp,1)
                D = [newp(j,1) newp(j,2)/2 newp(j,3)/2
                    newp(j,2)/2 newp(j,4) newp(j,5)/2
                    newp(j,3)/2 newp(j,5)/2 newp(j,6)];
                %         D = [newp(j,1) newp(j,2) newp(j,3)
                %         newp(j,2) newp(j,4) newp(j,5)
                %         newp(j,3) newp(j,5) newp(j,6)];
                if(sum(~isfinite(D(:))) > 0 || sum(D(:)) == 0)
                    continue
                end
                [autovett,autoval] = eig(D);
                autoval = diag(autoval);
                if(sum(autoval<0) == length(autoval))
                    autoval = -autoval;
                    autovett = -autovett;
                end
                autoval(autoval<0)=0;
                MD(j) = mean(autoval);
                FA(j) = sqrt(1.5*((autoval(1)-MD(j))^2+(autoval(2)-MD(j))^2+(autoval(3)-MD(j))^2)/(sum(autoval.^2)));
                %         FA(j) = sqrt(0.5*((autoval(1)-autoval(2))^2+(autoval(2)-autoval(3))^2+(autoval(1)-autoval(3))^2)/(sum(autoval.^2)));
                if(nargout > 2)
                    [~,IX] = sort(autoval,'descend');
                    DEC(j,:) = autovett(:,IX(1))*FA(j);
                    if(nargout > 3)
                        AD(j) = autoval(IX(1));
                        RD(j) = 0.5*sum(autoval(IX(2:3)));
                        LAMBDAS(j,:) = autoval(IX);
                        L1(j,:) = autovett(IX(1),:);
                    end
                end
            end
            
            MD = reshape(MD,sizes(1:end-1));
            FA = reshape(FA,sizes(1:end-1));
            if(nargout > 2)
                DEC = reshape(DEC,[sizes(1:end-1) 3]);
                if(nargout > 3)
                    AD = reshape(AD,sizes(1:end-1));
                    RD = reshape(RD,sizes(1:end-1));
                    LAMBDAS = reshape(LAMBDAS,[sizes(1:end-1) 3]);
                    L1 = reshape(L1,[sizes(1:end-1) 3]);
                end
            end
        end
        
        % An L2 regularized NNLS function
        function [Deconv_1,Deconv_1_clean] = DW_RegularizedDeconv(Dictionary_1,OneBigVoxelFull_1,options,lambda,x0)
            if(nargin < 3)
                options = optimset('TolX',1e-12,'TolFun',1e-12);
            end
            
            % base_deconv = lsqnonneg(Dictionary_1,OneBigVoxelFull_1,options);
            % Amp = sum(base_deconv);
            Amp = 1;
            
            C = Amp*lambda*eye(size(Dictionary_1,2),size(Dictionary_1,2));
            C = C(1:size(Dictionary_1,2),1:size(Dictionary_1,2));
            Dictionary_1_padded = [Dictionary_1; C];
            OneBigVoxelFull_1_tmp = zeros(size(Dictionary_1_padded,1),1);
            OneBigVoxelFull_1_tmp(1:length(OneBigVoxelFull_1)) = OneBigVoxelFull_1;
            if(exist('x0','var') > 0)
                OneBigVoxelFull_1_tmp(length(OneBigVoxelFull_1)+1:end) = x0;
            end
            
            Deconv_1 = lsqnonneg(Dictionary_1_padded,double(OneBigVoxelFull_1_tmp),options);
            
            if(nargout > 1)
                Deconv_1_clean = zeros(size(Deconv_1));
                idx = Deconv_1>0;
                Deconv_1_clean(idx) = lsqnonneg(Dictionary_1(:,idx),OneBigVoxelFull_1,options);
            end
            
        end

        % Remove known extensions from a filename to only retain its prefix
        function [prefix,extension] = FilenameNoExtension(filename)
            known_extensions = {'.nii','.gz','.vtk','.trk'};
            extension = [];
            prefix = filename;
            for ext=1:length(known_extensions)
                if(contains(filename,known_extensions{ext}))
                    extensions = cat(2,extensions,known_extensions{ext});
                    prefix = strrep(prefix,known_extensions{ext},'');
                end
            end
        end
        
        % Compute a density weighted map from a set of streamlines
        function E_DTI_DensityMaps(base_file,tract_file,out_file)
            % filt_type 0: pass once in params.mask1
            % filt_type 1: pass at least twice in params.mask1
            % filt_type 2: start in params.mask1 and end in params.mask2
            
            load(tract_file,'Tracts');
            load(base_file,'FA','VDims');
            
            [sx,sy,sz] = size(FA);
            DensityMap = zeros([sx sy sz]);
            
            try
                
                for tid=1:length(Tracts)
                    tract = Tracts{tid};
                    for l=1:size(tract,1)
                        point = round(tract(l,:)./VDims);
                        DensityMap(point(1),point(2),point(3)) = DensityMap(point(1),point(2),point(3)) + 1;
                    end
                end
                
                DensityMap = DensityMap/max(DensityMap(:));
                DM.img = DensityMap;
                DM.VD = VDims;
                MRTQuant.WriteNifti(DM,out_file);
                
            catch err
                disp(err.message);
            end
            
        end
        
        % An own version of constrained (non-negative) least squares 
        function dec = ConstrainedDeconvolution(X,S,lambda)
            iters = 30;
            cost = NaN(iters,1);

            Xp = X;
            Sp = S;

            REG = 0.001*lambda*ones(size(Xp,2),1);
            XT = Xp';
            XX = XT*Xp;
            XS = XT*Sp;
            for iter=1:iters   
               p = inv(XX + diag(REG))*XS;   
               cost(iter) = sum((S-Xp*p).^2);
%                disp(cost(iter))

               neg = p < eps;
               REG(neg) = lambda;
               REG(~neg) = 0.001*lambda;
               
               if(iter > 10 && cost(iter) == cost(iter-1))
                   break
               end
            end
            dec = p;
            dec(dec<eps) = 0;
        end
        
        % Perform fiber tractography of 2 SH-based FODs (mFOD)
        function WholeBrain_mFOD_Tractography(reference_mat,fod_1,fod_2,p,f_out)
            tic
            
            f_in = reference_mat;
            
            load(f_in,'VDims')
            
            if(ischar(fod_1))
                CSD_FOD = EDTI_Library.E_DTI_read_nifti_file(fod_1);
            else
                CSD_FOD = fod_1;
                clear fod_1;
            end

            if(ischar(fod_2))
                CSD_FOD2 = EDTI_Library.E_DTI_read_nifti_file(fod_2);
            else
                CSD_FOD2 = fod_2;
                clear fod_2;
            end
            
            SR = p.SeedPointRes;
            mask_s = ~isnan(CSD_FOD(:,:,:,1)) | ~isnan(CSD_FOD(:,:,:,2));
            
            disp('Calculating seed points...')
            if(isfield(p,'SeedMask') && ~isempty(p.SeedMask))
                if(ischar(p.SeedMask))
                    seed_mask = EDTI_Library.E_DTI_read_nifti_file(p.SeedMask);
                    p.SeedMask = seed_mask;
                end
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(p.SeedMask > 0, SR, VDims, p);
            else
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(mask_s, SR, VDims, p);
            end
            
            if isempty(seedPoint)
                disp('No seed points found - processing stopped.')
            else
                disp('Seed point calculation done.')
            end
            
            disp('Calculating trajectories...')
            
            stepSize = p.StepSize;
            threshold = p.blob_T;
            maxAngle = p.AngleThresh;
            lengthRange = [p.FiberLengthRange(1) p.FiberLengthRange(2)];
            v2w = diag(VDims); v2w(4,4) = 1;
            
            t = MultiFieldSHTracker(v2w);

            t.setData(CSD_FOD,CSD_FOD2);
            t.setParameters(stepSize, threshold, maxAngle, lengthRange); t.setProgressbar(false);
            [Tracts, TractsFOD] = t.track(seedPoint);
            
            num_tracts = size(Tracts,2);
            TractL = cell(1,num_tracts);
            for i = 1:num_tracts
                TractL{i} = single(size(Tracts{i},1));
            end
            
            TL = cell2mat(TractL(:))*stepSize;
            IND = and(TL>=lengthRange(1),TL<=lengthRange(2));
            Tracts = Tracts(IND);
            TractsFOD = TractsFOD(IND);
            
            num_tracts = size(Tracts,2);
            TractL = cell(1,num_tracts);
            for i = 1:num_tracts
                TractL{i} = single(size(Tracts{i},1));
            end
            
            disp('Trajectory calculations done.')
            
            disp('Processing diffusion info along the tracts...');
            
            load(f_in,'DT','MDims');
            
            [TractFA, TractFE, TractAng, TractGEO, TractLambdas, TractMD] =...
                EDTI_Library.E_DTI_diff_measures_vectorized(Tracts, VDims, DT);
            
            % TractL = cellfun(@length, Tracts, 'UniformOutput', 0);
            
            FList = (1:length(Tracts))';
            
            TractMask = repmat(0,MDims);
            
            for i = 1:length(FList)
                IND = unique(sub2ind(MDims,...
                    round(double(Tracts{i}(:,1))./VDims(1)),...
                    round(double(Tracts{i}(:,2))./VDims(2)),...
                    round(double(Tracts{i}(:,3))./VDims(3))));
                TractMask(IND) = TractMask(IND) + 1;
            end
            
            disp('Processing diffusion info along the tracts done.');
            
            Parameters.Step_size = stepSize;
            Parameters.FOD_threshold = threshold;
            Parameters.Angle_threshold = maxAngle;
            Parameters.Length_range = lengthRange;
            Parameters.Seed_resolution = SR;
            
            
            disp('Saving trajectories...')
            save(f_out,'FList','Tracts','TractL','TractFE',...
                'TractFA','TractAng','TractGEO','TractMD',...
                'TractLambdas','TractMask','VDims','TractsFOD','Parameters','-v7.3');
            disp('Saving trajectories done.')
            
            ti = toc;
            
            m=ti/60;
            disp(['Tracking (CSD - FOD interpolation) computation time was ' num2str(m) ' min.'])
            
        end

        % Originally from ExploreDTI: Perform fiber tractography of any FOD in SH - Adapted
        % and parallelized. Supports multiple trackers
        function [tracker_type,tracker_parameters] = FiberTrackerSettings()
            % Returns the fiber tracker selected by the user with
            % MRIToolkit.fibertracker.type ('' for the default
            % deterministic SHTracker) and the tracker properties to set,
            % from MRIToolkit.fibertracker.parameters (a struct, or []).
            global MRIToolkit
            tracker_type = '';
            tracker_parameters = [];
            if(isfield(MRIToolkit,'fibertracker'))
                if(isfield(MRIToolkit.fibertracker,'type') && ~isempty(MRIToolkit.fibertracker.type))
                    tracker_type = char(MRIToolkit.fibertracker.type);
                end
                if(isfield(MRIToolkit.fibertracker,'parameters'))
                    tracker_parameters = MRIToolkit.fibertracker.parameters;
                end
            end
        end

        function t = CreateFiberTracker(v2w,tracker_type,tracker_parameters)
            % Creates the fiber tracker used by whole brain FOD
            % tractography, in serial and parallel mode alike.
            % v2w: voxel to world matrix
            % tracker_type: tracker class name, '' for SHTracker (default,
            %   deterministic). DistProbSHTracker starts from 10 iterations,
            %   step size and angle standard deviations 0.3 and 10 and
            %   uniform peak sampling (weight_mode 0).
            % tracker_parameters: struct of tracker properties to set
            %   (e.g. number_of_iterations), or [].
            % See MRT_Library.FiberTrackerSettings.
            if(isempty(tracker_type))
                t = SHTracker(v2w);
            else
                if(exist(tracker_type,'class') ~= 8)
                    error('MRIToolkit:UnknownTracker','Unknown fiber tracker "%s" (MRIToolkit.fibertracker.type).',tracker_type);
                end
                t = feval(tracker_type,v2w);
                if(strcmp(tracker_type,'DistProbSHTracker'))
                    t.number_of_iterations = 10;
                    t.stepSize_sd = 0.3;
                    t.maxAngle_sd = 10;
                    t.weight_mode = 0;
                end
            end
            if(isstruct(tracker_parameters))
                fields = fieldnames(tracker_parameters);
                for field_id=1:length(fields)
                    t.(fields{field_id}) = tracker_parameters.(fields{field_id});
                end
            end
        end

        function WholeBrainFODTractography_par(reference_mat,CSD_FOD_or_file,p,f_out,store_tractometry,output_format)
            global MRIToolkit
            
            tic
            
            f_in = reference_mat;
            
            load(f_in,'VDims')
            
            if(ischar(CSD_FOD_or_file))
                CSD_FOD = EDTI_Library.E_DTI_read_nifti_file(CSD_FOD_or_file);
            else
                CSD_FOD = CSD_FOD_or_file;
                clear CSD_FOD_or_file;
            end
            
            SR = p.SeedPointRes;
            mask_s = ~isnan(CSD_FOD(:,:,:,1));
            
            disp('Calculating seed points...')
            if(isfield(p,'SeedMask') && ~isempty(p.SeedMask))
                if(ischar(p.SeedMask))
                    seed_mask = EDTI_Library.E_DTI_read_nifti_file(p.SeedMask);
                    p.SeedMask = seed_mask;
                end
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(p.SeedMask > 0, SR, VDims, p);
            else
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(mask_s, SR, VDims, p);
            end
            
            if isempty(seedPoint)
                disp('No seed points found - processing stopped.')
            else
                disp('Seed point calculation done.')
            end
            
            disp('Calculating trajectories...')
            
            stepSize = p.StepSize;
            threshold = p.blob_T;
            maxAngle = p.AngleThresh;
            lengthRange = [p.FiberLengthRange(1) p.FiberLengthRange(2)];
            v2w = diag(VDims); v2w(4,4) = 1;
            
            pool = gcp;
            if(isempty(pool))
                % Could not create parallel pool, resorting to original
                % implementation
                EDTI_Library.WholeBrainFODTractography_par(reference_mat,CSD_FOD_or_file,p,f_out);
                return
            else
                % Divide seeds accordingly
                Step = ceil(size(seedPoint,2)/pool.NumWorkers);
                seedPointsSplit = cell(pool.NumWorkers,1);
                for ij=1:pool.NumWorkers
                    seedPointsSplit(ij) = {seedPoint(:,(ij-1)*Step+1:min(ij*Step,size(seedPoint,2)))};
                end

                Tracts = cell(pool.NumWorkers,1);
                TractsFOD = cell(pool.NumWorkers,1);
                [tracker_type,tracker_parameters] = MRT_Library.FiberTrackerSettings();
                parfor block = 1:pool.NumWorkers
                    t = MRT_Library.CreateFiberTracker(v2w,tracker_type,tracker_parameters);
                    t.setData(CSD_FOD);
                    t.setParameters(stepSize, threshold, maxAngle, lengthRange); t.setProgressbar(false);
                    [LTracts, LTractsFOD] = t.track(seedPointsSplit{block});
                    Tracts(block) = {LTracts};
                    TractsFOD(block) = {LTractsFOD};
                end

                for ix=2:length(Tracts)
                    Tracts(1) = {cat(2,Tracts{1},Tracts{ix})};
                    TractsFOD(1) = {cat(2,TractsFOD{1},TractsFOD{ix})};
                end

                Tracts = Tracts{1};
                TractsFOD = TractsFOD{1};

                num_tracts = size(Tracts,2);
                TractL = cell(1,num_tracts);
                for i = 1:num_tracts
                    TractL{i} = single(size(Tracts{i},1));
                end
                
                TL = cell2mat(TractL(:))*stepSize;
                IND = and(TL>=lengthRange(1),TL<=lengthRange(2));
                Tracts = Tracts(IND);
                TractsFOD = TractsFOD(IND);
                
                num_tracts = size(Tracts,2);
                TractL = cell(1,num_tracts);
                for i = 1:num_tracts
                    TractL{i} = single(size(Tracts{i},1));
                end
            end

            disp('Trajectory calculations done.')
            
            disp('Processing diffusion info along the tracts...');
            
            load(f_in,'DT','MDims');
            
            if(store_tractometry == 1)
                [TractFA, TractFE, TractAng, TractGEO, TractLambdas, TractMD] =...
                    EDTI_Library.E_DTI_diff_measures_vectorized(Tracts, VDims, DT);
            else
                TractFA = []; TractFE = []; TractAng = []; TractGEO = []; TractLambdas = []; TractMD = [];
            end
            % TractL = cellfun(@length, Tracts, 'UniformOutput', 0);
            
            FList = (1:length(Tracts))';
            
            TractMask = repmat(0,MDims);
            
            for i = 1:length(FList)
                IND = unique(sub2ind(MDims,...
                    round(double(Tracts{i}(:,1))./VDims(1)),...
                    round(double(Tracts{i}(:,2))./VDims(2)),...
                    round(double(Tracts{i}(:,3))./VDims(3))));
                TractMask(IND) = TractMask(IND) + 1;
            end
            
            disp('Processing diffusion info along the tracts done.');
            
            Parameters.Step_size = stepSize;
            Parameters.FOD_threshold = threshold;
            Parameters.Angle_threshold = maxAngle;
            Parameters.Length_range = lengthRange;
            Parameters.Seed_resolution = SR;
            
            
            disp('Saving trajectories...')
            if(output_format == 0)
                save(f_out,'FList','Tracts','TractL','TractFE',...
                    'TractFA','TractAng','TractGEO','TractMD',...
                    'TractLambdas','TractMask','VDims','TractsFOD','Parameters','-v7.3');
            elseif(output_format == 1)
                % TRK
                info = load(reference_mat,'orig_hdr');
                if(isfield(info,'orig_hdr'))
                    % R = MRT_Library.RotationMatrixFromNiftiHeader(info.orig_hdr);
                    R = [info.orig_hdr.hist.srow_x;info.orig_hdr.hist.srow_y;info.orig_hdr.hist.srow_z;0 0 0 1];
                else
                    R = eye(4,4);
                end
                Tracts = MRT_Library.ConvertTracts2TRK(Tracts,TractMask,R,f_out);

            elseif(output_format == 2)
                % TCK
                info = load(reference_mat,'orig_hdr');
                if(isfield(info,'orig_hdr'))
                    % R = MRT_Library.RotationMatrixFromNiftiHeader(info.orig_hdr);
                    RF = [info.orig_hdr.hist.srow_x; info.orig_hdr.hist.srow_y; info.orig_hdr.hist.srow_z;0 0 0 1];
                else
                    RF = [];
                end
                Tracts = MRT_Library.ConvertTracts2TCK(Tracts,TractMask,RF,f_out);
            end

            disp('Saving trajectories done.')
            
            ti = toc;
            
            m=ti/60;
            disp(['Tracking (CSD - FOD interpolation) computation time was ' num2str(m) ' min.'])
            
        end
        
        % Originally from ExploreDTI: Perform fiber tractography of any FOD in SH - Adapted
        % and parallelized. Supports multiple trackers
        function WholeBrainFODProbTractography_par(reference_mat,CSD_FOD_or_file,p,f_out)
            global MRIToolkit
            
            tic
            
            f_in = reference_mat;
            
            load(f_in,'VDims')
            
            if(ischar(CSD_FOD_or_file))
                CSD_FOD = EDTI_Library.E_DTI_read_nifti_file(CSD_FOD_or_file);
            else
                CSD_FOD = CSD_FOD_or_file;
                clear CSD_FOD_or_file;
            end
            
            SR = p.SeedPointRes;
            mask_s = ~isnan(CSD_FOD(:,:,:,1));
            
            disp('Calculating seed points...')
            if(isfield(p,'SeedMask') && ~isempty(p.SeedMask))
                if(ischar(p.SeedMask))
                    seed_mask = EDTI_Library.E_DTI_read_nifti_file(p.SeedMask);
                    p.SeedMask = seed_mask;
                end
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(p.SeedMask > 0, SR, VDims, p);
            else
                seedPoint = EDTI_Library.E_DTI_Get_Seeds_WBT(mask_s, SR, VDims, p);
            end
            
            if isempty(seedPoint)
                disp('No seed points found - processing stopped.')
            else
                disp('Seed point calculation done.')
            end
            
            disp('Calculating trajectories...')
            
            iterations = 10;
            stepSize = p.StepSize;
            threshold = p.blob_T;
            maxAngle = p.AngleThresh;
            lengthRange = [p.FiberLengthRange(1) p.FiberLengthRange(2)];
            v2w = diag(VDims); v2w(4,4) = 1;
            
            pool = gcp;
            if(isempty(pool))
                % Could not create parallel pool, resorting to original
                % implementation
                EDTI_Library.WholeBrainFODTractography_par(reference_mat,CSD_FOD_or_file,p,f_out);
                return
            else
                % Divide seeds accordingly
                Step = ceil(size(seedPoint,2)/pool.NumWorkers);
                seedPointsSplit = cell(pool.NumWorkers,1);
                for ij=1:pool.NumWorkers
                    seedPointsSplit(ij) = {seedPoint(:,(ij-1)*Step+1:min(ij*Step,size(seedPoint,2)))};
                end

                [tracker_type,~] = MRT_Library.FiberTrackerSettings();
                if(~isempty(tracker_type) && ~strcmp(tracker_type,'DistProbSHTracker'))
                    warning('MRIToolkit:TrackerIgnored',['Probabilistic tractography always uses DistProbSHTracker: ' ...
                        'MRIToolkit.fibertracker.type = ''%s'' is ignored.'],tracker_type);
                end
                mat_files_to_join = {};
                for iters=1:iterations
                    disp(['Iteration ' num2str(iters)]);
                    Tracts = cell(pool.NumWorkers,1);
                    TractsFOD = cell(pool.NumWorkers,1);
                    parfor block = 1:pool.NumWorkers
                        t = DistProbSHTracker(v2w);
                        t.setData(CSD_FOD);
                        t.setParameters(stepSize, threshold, maxAngle, lengthRange); t.setProgressbar(false);
                        t.setNumberOfIterations(1);
    %                     t.setParametersSD(stepSize/10,maxAngle/5);
                        t.setParametersSD(stepSize/5,maxAngle/10);
                        [LTracts, LTractsFOD] = t.track(seedPointsSplit{block});
                        Tracts(block) = {LTracts};
                        TractsFOD(block) = {LTractsFOD};
                    end
    
                    for ix=2:length(Tracts)
                        Tracts(1) = {cat(2,Tracts{1},Tracts{ix})};
                        TractsFOD(1) = {cat(2,TractsFOD{1},TractsFOD{ix})};
                    end
    
                    Tracts = Tracts{1};
                    TractsFOD = TractsFOD{1};
    
                    num_tracts = size(Tracts,2);
                    TractL = cell(1,num_tracts);
                    for i = 1:num_tracts
                        TractL{i} = single(size(Tracts{i},1));
                    end
                    
                    TL = cell2mat(TractL(:))*stepSize;
                    IND = and(TL>=lengthRange(1),TL<=lengthRange(2));
                    Tracts = Tracts(IND);
                    TractsFOD = TractsFOD(IND);
                    
                    num_tracts = size(Tracts,2);
                    TractL = cell(1,num_tracts);
                    for i = 1:num_tracts
                        TractL{i} = single(size(Tracts{i},1));
                    end
    
                    disp('Trajectory calculations done.')
                    
                    disp('Processing diffusion info along the tracts...');
                    
                    load(f_in,'DT','MDims');
                    
                    [TractFA, TractFE, TractAng, TractGEO, TractLambdas, TractMD] =...
                        EDTI_Library.E_DTI_diff_measures_vectorized(Tracts, VDims, DT);
                    
                    % TractL = cellfun(@length, Tracts, 'UniformOutput', 0);
                    
                    FList = (1:length(Tracts))';
                    
                    TractMask = repmat(0,MDims);
                    
                    for i = 1:length(FList)
                        IND = unique(sub2ind(MDims,...
                            round(double(Tracts{i}(:,1))./VDims(1)),...
                            round(double(Tracts{i}(:,2))./VDims(2)),...
                            round(double(Tracts{i}(:,3))./VDims(3))));
                        TractMask(IND) = TractMask(IND) + 1;
                    end
                    
                    disp('Processing diffusion info along the tracts done.');
                    
                    Parameters.Step_size = stepSize;
                    Parameters.FOD_threshold = threshold;
                    Parameters.Angle_threshold = maxAngle;
                    Parameters.Length_range = lengthRange;
                    Parameters.Seed_resolution = SR;
                    
                    
                    disp('Saving trajectories...')
                    mat_files_to_join = cat(2,mat_files_to_join,['mat_file' num2str(iters)]);
                    mat_files_to_join = cat(2,mat_files_to_join,strrep(f_out,'.mat',sprintf('_block%03d.mat',iters)));
                    save(strrep(f_out,'.mat',sprintf('_block%03d.mat',iters)),'FList','Tracts','TractL','TractFE',...
                        'TractFA','TractAng','TractGEO','TractMD',...
                        'TractLambdas','TractMask','VDims','TractsFOD','Parameters','-v7.3');
                    disp('Saving trajectories done.')
                    disp('End iteration');
                end
                ti = toc;
                
                m=ti/60;
                disp(['Tracking (CSD - FOD interpolation) computation time was ' num2str(m) ' min.'])
            
                disp('Now joining all tracts in a single file')
                mat_files_to_join = cat(2,mat_files_to_join,'output');
                mat_files_to_join = cat(2,mat_files_to_join,f_out);
                MRTTrack.ConcatenateMATTractographies(mat_files_to_join{:})
            end
        end        

        % Crop data given a specific bounding box
        function cropped_data = CropDataWithBoundingBox(Vol,extrapad)
           if(nargin < 2)
               extrapad = 0;
           end
            
           ref = Vol(:,:,:,1);
           thr = 0.01*prctile(ref(:),99);
           p1 = sum(sum(ref,2),3);
           p2 = squeeze(sum(sum(ref,1),3));
           p3 = squeeze(sum(sum(ref,1),2));
           
           mx = find(p1 > thr);
           my = find(p2 > thr);
           mz = find(p3 > thr);
           
           rx = max(1,mx(1)-extrapad):min(size(Vol,1),mx(end)+extrapad);
           ry = max(1,my(1)-extrapad):min(size(Vol,2),my(end)+extrapad);
           rz = max(1,mz(1)-extrapad):min(size(Vol,3),mz(end)+extrapad);
           
           cropped_data = Vol(rx,ry,rz,:);
           
        end

        % Adapted from ExploreDTI: helper function for Motion/Eddy/EPI correction
        % Performs the b-matrix rotation. Generalized to multiple rotations
        function [b, g, R] = Reorient_grad_and_b_matrix_rigid_rotation(b,g,Rot)
            R = eye(3);
            for x=1:length(Rot)
                M = zeros(4,3);
                M(1,:) = [Rot{x}{1} Rot{x}{2} Rot{x}{3}]*(180/pi);
                M(3,:) = 1;
                World_Trafo = EDTI_Library.E_DTI_Convert_aff_par_2_aff_transf_matrix(M);
                R = World_Trafo(1:3,1:3)*R;
            end

            b_old = b;
            g_old = g;
            
            for i=1:size(b,1)
                
                B = [b_old(i,1) b_old(i,2)/2 b_old(i,3)/2;...
                    b_old(i,2)/2 b_old(i,4) b_old(i,5)/2;...
                    b_old(i,3)/2 b_old(i,5)/2 b_old(i,6)];
                B_rot = R*B*(R');
                
                b(i,:) = [B_rot(1,1) 2*B_rot(1,2) 2*B_rot(1,3)...
                    B_rot(2,2) 2*B_rot(2,3) B_rot(3,3)];
                
            end
            
            
            for i=1:size(g,1)
                
                g(i,:) = g_old(i,:)*R';
                
            end
        end

        % Helper function for Motion/Eddy/EPI correction
        % Performs the b-matrix rotation using a given rotation matrix
        function [b, g] = Reorient_grad_and_b_matrix_rigid_rotation_generic(b,g,R)

            b_old = b;
            g_old = g;
            
            for i=1:size(b,1)
                
                B = [b_old(i,1) b_old(i,2)/2 b_old(i,3)/2;...
                    b_old(i,2)/2 b_old(i,4) b_old(i,5)/2;...
                    b_old(i,3)/2 b_old(i,5)/2 b_old(i,6)];
                B_rot = R*B*(R');
                
                b(i,:) = [B_rot(1,1) 2*B_rot(1,2) 2*B_rot(1,3)...
                    B_rot(2,2) 2*B_rot(2,3) B_rot(3,3)];
                
            end            
            
            for i=1:size(g,1)
                
                g(i,:) = g_old(i,:)*R';
                
            end
        end        

        % From ExploreDTI: helper function for Motion/Eddy/EPI correction
        % This actually performs the EPI correction
        function tmp_dir = CreateTemporaryDir()
            done = false;
            while(done == false)
                par.temp_folder = fullfile(tempdir,['MRT_' num2str(randi(150)) '_' num2str(randi(150)) '_' num2str(randi(150))]);
                if(exist(par.temp_folder,'dir') < 1)
                    done= true;
                end
            end
            tmp_dir = par.temp_folder;
            mkdir(tmp_dir);
        end
        
        % To be completed
        function data = TransformDataWithElastixParams(mat_file,out_name,trafo_final_params)
            f_in = mat_file;
            
            [FOLD,FFO] = fileparts(f_in);
            
            par.temp_folder = fullfile(tempdir,['MRT_' num2str(randi(150)) '_' num2str(randi(150)) '_' num2str(randi(150))]);
            if(strcmp(par.temp_folder(end),'/'))
                par.temp_folder = par.temp_folder(1:end-1);
            end
            [FOL_FI,F] = fileparts(f_in);
            dir_temp = [par.temp_folder filesep 'Temp_' F];
            mkdir(dir_temp)

            par.dir_temp = dir_temp;
%             par.R2D.FN = ref_file;
            par.R2D.type = 1;
%             [suc, FN_nii] = EDTI_Library.E_DTI_SMECEPI_check_data_stuff(f_in,par);
            for_trafo = par;

%             if suc==0
%                 return;
%             end
            
%             fn_fixed = [for_trafo.dir_temp filesep 'Trafo_fixed.nii'];
%             fn_fixed_mask = [for_trafo.dir_temp filesep 'Trafo_fixed_mask.nii'];
%             [Fixed,VDims] = EDTI_Library.E_DTI_read_nifti_file(FN_nii);
%             VDims_E = VDims;
%             Fixed = single(Fixed);
%             Fixed = 10000*(Fixed/max(Fixed(:)));
%             EDTI_Library.E_DTI_write_nifti_file(Fixed,VDims,fn_fixed);
            
%             mask = single(Fixed>0);
%             EDTI_Library.E_DTI_write_nifti_file(mask,VDims,fn_fixed_mask);
            
            fn_moving = [for_trafo.dir_temp filesep 'Trafo_moving.nii'];
            
            LoadF = mat_file;
            
            [~,linked_files] = MRT_Library.ElastixParametersTree(trafo_final_params,1);

            Trafo_rig_result = {};
            for tpid=1:length(linked_files)
                params = MRT_Library.ReadElastixParameters(linked_files{tpid});
                ttype = MRT_Library.GetElastixParameter(params,'Transform');
                % if(contains(ttype,'EulerTransform') || contains(ttype,'AffineTransform') || contains(ttype,'AffineDTITransform'))
                if(contains(ttype,'AffineDTITransform'))
                    Trafo_rig_result(end+1) = linked_files(tpid);
                end
            end
            
            Rig = cell(length(Trafo_rig_result));
            for ix=1:length(Rig)
                % Q = textread(Trafo_rig_result{ix},'%s');
                Transformation = MRT_Library.ReadElastixParameters(Trafo_rig_result{ix});
                Q = strsplit(MRT_Library.GetElastixParameter(Transformation,'TransformParameters'));
                Rig{ix}{1} = str2num(Q{7});
                Rig{ix}{2} = str2num(Q{6});
                Rig{ix}{3} = str2num(Q{8});
            end

            hdr = [];
            load(LoadF,'b','bval','info','g','NrB0','DWI','VDims','hdr','par','Mask_par')
        
%             if(~isempty(hdr))
%                 out.hdr = hdr;
%             end

            [b, g] = MRT_Library.Reorient_grad_and_b_matrix_rigid_rotation(b,g,Rig);

            out=[];
            for ix=1:length(DWI)
                out.VD = VDims;
                out.img = DWI{ix};
                f2s = [dir_temp filesep 'Vol_' sprintf('%05d.nii',ix)];
                f2s_t = [dir_temp filesep 'Vol_' sprintf('%05d_trafo.nii',ix)];
                f2s_tp = [dir_temp filesep 'Vol_' sprintf('%05d_trafo_FP.nii',ix)]; 
                MRTQuant.WriteNifti(out,f2s);
                DW_Elastix_Transform(f2s,f2s_t,trafo_final_params);
                MRTQuant.ConformSpatialDimensions('nii_file',f2s_t,'output',f2s_tp)
                I = MRTQuant.LoadNifti(f2s_tp);
                VDims_E = I.VD;
                DWI(ix) = {I.img};
            end
            
            if isnan(bval)
                diff_model=2;
            else
                diff_model=1;
            end
            
            [dummy, g] =  EDTI_Library.E_DTI_Get_Gradients_and_Bvalue(b, NrB0, diff_model);
            
            for i=1:length(DWI)
                if isempty(DWI{i})
                    disp('Errors encountered...')
                    EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                    suc = 0;
                    return;
                end
            end
            
            for i=1:length(DWI)
                DWI{i} = single(DWI{i});
                DWI{i}(DWI{i}==-1000)=nan;
            end
            
            
            dummy = false(size(DWI{1}));
            for i=1:length(DWI)
                dummy = or(dummy,isnan(DWI{i}));
                DWI{i}(isnan(DWI{i}))=0;
                DWI{i}(DWI{i}<0)=0;
            end

            par.cust_mask.NS = '';
            par.cust_mask.TS = '';
            par.mask_P = Mask_par;
            par.mask_P.NS.mfs = 5;
            par.mask_P.NS.NDWI = 0.7;
            par.mask_P.NS.DWI = 0.7;
            par.mask_P.TS.mfs = 5;
            par.mask_P.TS.NDWI = 0.7;
            par.mask_P.TS.DWI = 0.7;

            if isempty(par.cust_mask.TS)
                mask = EDTI_Library.E_DTI_Create_Mask_From_DWI_enhanced(DWI,NrB0,par.mask_P.TS.NDWI,par.mask_P.TS.DWI,par.mask_P.TS.mfs);
            else
                fn_cm = [FOLD filesep FFO par.cust_mask.TS];
                [mask, VDims, suc] = EDTI_Library.E_DTI_read_nifti_file(fn_cm);
                if suc==0
                    EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                    return;
                end
                mask = mask>0;
            end
            
            mask(dummy)=0;
            
            par_temp = par;
            %par_temp.TE = par.TE.TS;
            
            if diff_model==1
                [DT, DWIB0, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_from_DWI_b_mask(DWI,b,mask,par_temp,NrB0);
            elseif diff_model==2
                [DT, DWIB0, KT, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_KT_from_DWI_b_mask_with_constraints(DWI,b,mask,g,par_temp,NrB0,VDims);
            end
            
            [FEFA, FA, FE, SE, eigval] = EDTI_Library.E_DTI_eigensystem_analytic(DT);
            
            g = g(NrB0+1:end,:);
            
            if ~isreal(FA)
                FA = real(FA);
            end
            if ~isreal(FEFA)
                FEFA = real(FEFA);
            end
            if ~isreal(FE)
                FE = real(FE);
            end
            if ~isreal(SE)
                SE = real(SE);
            end
            if ~isreal(eigval)
                eigval = real(eigval);
            end
            MDims = size(mask);
            VDims = VDims_E;
            
            f_out = out_name;
            par.Rig = Rig;
            
            max_DWI = 0;
            for i=1:length(DWI)
                max_DWI = max(max_DWI,max(DWI{i}(:)));
            end
            
            if max_DWI<=intmax('int16')
                for i=1:length(DWI)
                    DWI{i} = round(DWI{i});
                    DWI{i} = int16(DWI{i});
                end
            elseif max_DWI<=intmax('uint16')
                for i=1:length(DWI)
                    DWI{i} = round(DWI{i});
                    DWI{i}(DWI{i}<0)=0;
                    DWI{i} = uint16(DWI{i});
                end
            end
            
            
            try
                save(f_out,'DWI','VDims','b','bval','g','info','FEFA','NrB0','MDims',...
                    'FA','FE','SE','eigval','DT','outlier','DWIB0','chi_sq','chi_sq_iqr','par','hdr','Mask_par')
            catch me
                EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                disp(me.message)
                return;
            end
            
            if diff_model==2
                save(f_out,'KT','-append')
            end
            
            EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
            if(nargout > 0)
                data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',f_out,'do_preproc',0);
            end
        end

        % To be completed
        function data = TransformDataWithFSLParams(mat_file,out_name,ref_img,flirt_rigid_params)
            global MRIToolkit;
            if(isempty(MRIToolkit.FSL))
                error('This function requires FSL. Please configure the environment variable accordingly.')
            end
            setenv('FSLDIR',MRIToolkit.FSL);
            [a,b] = system('flirt');
            if(a > 1)
                setenv('PATH',[getenv('PATH') ':' fullfile(MRIToolkit.FSL,'bin')]);
            end
            setenv('FSLOUTPUTTYPE','NIFTI_GZ');

            f_in = mat_file;
            
            [FOLD,FFO] = fileparts(f_in);
            
            par.temp_folder = fullfile(tempdir,['MRT_' num2str(randi(150)) '_' num2str(randi(150)) '_' num2str(randi(150))]);
            if(strcmp(par.temp_folder(end),'/'))
                par.temp_folder = par.temp_folder(1:end-1);
            end
            [FOL_FI,F] = fileparts(f_in);
            dir_temp = [par.temp_folder filesep 'Temp_' F];
            mkdir(dir_temp)

            par.dir_temp = dir_temp;
%             par.R2D.FN = ref_file;
            par.R2D.type = 1;
%             [suc, FN_nii] = EDTI_Library.E_DTI_SMECEPI_check_data_stuff(f_in,par);
            for_trafo = par;

%             if suc==0
%                 return;
%             end
            
%             fn_fixed = [for_trafo.dir_temp filesep 'Trafo_fixed.nii'];
%             fn_fixed_mask = [for_trafo.dir_temp filesep 'Trafo_fixed_mask.nii'];
%             [Fixed,VDims] = EDTI_Library.E_DTI_read_nifti_file(FN_nii);
%             VDims_E = VDims;
%             Fixed = single(Fixed);
%             Fixed = 10000*(Fixed/max(Fixed(:)));
%             EDTI_Library.E_DTI_write_nifti_file(Fixed,VDims,fn_fixed);
            
%             mask = single(Fixed>0);
%             EDTI_Library.E_DTI_write_nifti_file(mask,VDims,fn_fixed_mask);
            
            fn_moving = [for_trafo.dir_temp filesep 'Trafo_moving.nii'];
            
            LoadF = mat_file;
            
            RotMat = load(flirt_rigid_params,'-ascii');           
            RotMat = RotMat(1:3,1:3);

            hdr = [];
            load(LoadF,'b','bval','info','g','NrB0','DWI','VDims','hdr','par','Mask_par')
        
%             if(~isempty(hdr))
%                 out.hdr = hdr;
%             end
            out=[];

            for ix=1:length(DWI)
                out.VD = VDims;
                out.img = DWI{ix};
                f2s = [dir_temp filesep 'Vol_' sprintf('%05d.nii',ix)];
                f2s_t = [dir_temp filesep 'Vol_' sprintf('%05d_trafo.nii',ix)];
                f2s_tp = [dir_temp filesep 'Vol_' sprintf('%05d_trafo_FP.nii',ix)]; 
                MRTQuant.WriteNifti(out,f2s);
                cmd = ['flirt -in ' f2s ' -out ' f2s_t ' -ref ' ref_img  ' -init ' flirt_rigid_params ,...
                    ' -applyxfm -interp trilinear'];
                system(cmd);                
                MRTQuant.ConformSpatialDimensions('nii_file',f2s_t,'output',f2s_tp)
                I = MRTQuant.LoadNifti(f2s_tp);
                VDims_E = I.VD;
                DWI(ix) = {I.img};
            end

            [b, g] = MRT_Library.Reorient_grad_and_b_matrix_rigid_rotation_generic(b,g,RotMat);
            
            if isnan(bval)
                diff_model=2;
            else
                diff_model=1;
            end
            
            [dummy, g] =  EDTI_Library.E_DTI_Get_Gradients_and_Bvalue(b, NrB0, diff_model);
            
            for i=1:length(DWI)
                if isempty(DWI{i})
                    disp('Errors encountered...')
                    EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                    suc = 0;
                    return;
                end
            end
            
            for i=1:length(DWI)
                DWI{i} = single(DWI{i});
                DWI{i}(DWI{i}==-1000)=nan;
            end
            
            
            dummy = false(size(DWI{1}));
            for i=1:length(DWI)
                dummy = or(dummy,isnan(DWI{i}));
                DWI{i}(isnan(DWI{i}))=0;
                DWI{i}(DWI{i}<0)=0;
            end

            par.cust_mask.NS = '';
            par.cust_mask.TS = '';
            par.mask_P = Mask_par;
            par.mask_P.NS.mfs = 5;
            par.mask_P.NS.NDWI = 0.7;
            par.mask_P.NS.DWI = 0.7;
            par.mask_P.TS.mfs = 5;
            par.mask_P.TS.NDWI = 0.7;
            par.mask_P.TS.DWI = 0.7;

            if isempty(par.cust_mask.TS)
                mask = EDTI_Library.E_DTI_Create_Mask_From_DWI_enhanced(DWI,NrB0,par.mask_P.TS.NDWI,par.mask_P.TS.DWI,par.mask_P.TS.mfs);
            else
                fn_cm = [FOLD filesep FFO par.cust_mask.TS];
                [mask, VDims, suc] = EDTI_Library.E_DTI_read_nifti_file(fn_cm);
                if suc==0
                    EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                    return;
                end
                mask = mask>0;
            end
            
            mask(dummy)=0;
            
            par_temp = par;
            %par_temp.TE = par.TE.TS;
            
            if diff_model==1
                [DT, DWIB0, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_from_DWI_b_mask(DWI,b,mask,par_temp,NrB0);
            elseif diff_model==2
                [DT, DWIB0, KT, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_KT_from_DWI_b_mask_with_constraints(DWI,b,mask,g,par_temp,NrB0,VDims);
            end
            
            [FEFA, FA, FE, SE, eigval] = EDTI_Library.E_DTI_eigensystem_analytic(DT);
            
            g = g(NrB0+1:end,:);
            
            if ~isreal(FA)
                FA = real(FA);
            end
            if ~isreal(FEFA)
                FEFA = real(FEFA);
            end
            if ~isreal(FE)
                FE = real(FE);
            end
            if ~isreal(SE)
                SE = real(SE);
            end
            if ~isreal(eigval)
                eigval = real(eigval);
            end
            MDims = size(mask);
            VDims = VDims_E;
            
            f_out = out_name;
            par.RotMat = RotMat;
            
            max_DWI = 0;
            for i=1:length(DWI)
                max_DWI = max(max_DWI,max(DWI{i}(:)));
            end
            
            if max_DWI<=intmax('int16')
                for i=1:length(DWI)
                    DWI{i} = round(DWI{i});
                    DWI{i} = int16(DWI{i});
                end
            elseif max_DWI<=intmax('uint16')
                for i=1:length(DWI)
                    DWI{i} = round(DWI{i});
                    DWI{i}(DWI{i}<0)=0;
                    DWI{i} = uint16(DWI{i});
                end
            end
            
            
            try
                save(f_out,'DWI','VDims','b','bval','g','info','FEFA','NrB0','MDims',...
                    'FA','FE','SE','eigval','DT','outlier','DWIB0','chi_sq','chi_sq_iqr','par','hdr','Mask_par')
            catch me
                EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
                disp(me.message)
                return;
            end
            
            if diff_model==2
                save(f_out,'KT','-append')
            end
            
            EDTI_Library.E_DTI_remove_temp_f(for_trafo.dir_temp);
            if(nargout > 0)
                data = MRTQuant.EDTI_Data_2_MRIToolkit('mat_file',f_out,'do_preproc',0);
            end
        end                

        % Concatenate multiple transformations of Elastix
        % Transformation_files should be in order: from first (initial step)
        % to last (final space)
        function start_index = ConcatenateElastixParams(transformation_files,output_folder,series_index,start_index)
            if(nargin < 3)
                start_index = 1;
                series_index = 1;
            end
            if(start_index == 1 && series_index == 1)
                % Create the output directory at the very beginning
                mkdir(output_folder);
            end
            if(iscell(transformation_files))
                % Recursively calls itself
                max_depth = zeros(length(transformation_files),1);
                for idx=1:length(transformation_files)
                    disp(['Recursion depth ' num2str(start_index) ' on ' transformation_files{idx}])
                    max_depth(idx) = MRT_Library.ConcatenateElastixParams(transformation_files{idx},output_folder,...
                        idx,1);
                end
                if(series_index == 1 && start_index == 1)
                    % Execute only once as the data has been copied
                    for idx=1:length(transformation_files)
                        for lev=1:max_depth(idx)
                            f2r = fullfile(output_folder,['Elastix_' num2str(idx) '_' num2str(lev) '.txt']);
                            pars = MRT_Library.ReadElastixParameters(f2r);
                            if(lev < max_depth(idx))
                                pars = MRT_Library.SetElastixParameter(pars,'InitialTransformParametersFileName',...
                                    fullfile(pwd,output_folder,['Elastix_' num2str(idx) '_' num2str(lev+1) '.txt']));
                                MRT_Library.WriteElastixParameters(f2r,pars);
                            else
                                if(idx < length(transformation_files))
                                    pars = MRT_Library.SetElastixParameter(pars,'InitialTransformParametersFileName',...
                                        fullfile(pwd,output_folder,['Elastix_' num2str(idx+1) '_' num2str('1') '.txt']));
                                    MRT_Library.WriteElastixParameters(f2r,pars);
                                end
                            end
                        end
                    end
                end
            else
                % Atomic operation
                [start_index,linked_files] = MRT_Library.ElastixParametersTree(transformation_files,start_index);
                for idx=1:length(linked_files)
                    copyfile(linked_files{idx},...
                        fullfile(output_folder,['Elastix_' num2str(series_index) '_' num2str(idx) '.txt']));
                end
            end
            if(start_index == 1 && series_index == 1)
                % At the end, make sure to propagate the right frame of
                % reference
                [~,linked_files] = MRT_Library.ElastixParametersTree(fullfile(output_folder,'Elastix_1_1.txt'),start_index);
                options2copy = {'Size','Index','Spacing','Origin','Direction'};
                first_par_file = linked_files{1};
                last_par_file = linked_files{end};
                first_par = MRT_Library.ReadElastixParameters(first_par_file);
                last_par = MRT_Library.ReadElastixParameters(last_par_file);
                for opt=1:length(options2copy)
                    val2copy = MRT_Library.GetElastixParameter(last_par,options2copy{opt});
                    first_par = MRT_Library.SetElastixParameter(first_par,options2copy{opt},val2copy);
                end
                MRT_Library.WriteElastixParameters(first_par_file,first_par);
            end
            
        end

        % helpers for Elastix transformation files
        function [start_index,linked_files] = ElastixParametersTree(transformation_files,start_index)
            lp = MRT_Library.ReadElastixParameters(transformation_files);
            linked_files = {transformation_files};
            linked_file = MRT_Library.GetElastixParameter(lp,'InitialTransformParametersFileName');
            linked_file = strrep(linked_file,'"','');
            linked_file = strrep(linked_file,' ','');
            if(strcmpi(linked_file,'NoInitialTransform') == false && exist(linked_file,'file') < 1)
                % Try copying the filepath of the previous file
                [fp,~] = fileparts(transformation_files);
                linked_file = fullfile(fp,linked_file);
                if(exist(linked_file,'file') < 1)
                    disp('Cannot locate at least one of the linked files');
                end
            end
            disp(['Recursion depth ' num2str(start_index) ' on ' linked_file])

%             linked_files(end+1) = {linked_file};
            if(strcmpi(linked_file,'NoInitialTransform') == false)
                % There is a linked parameter to copy
                [start_index,linked_file] = MRT_Library.ElastixParametersTree(linked_file,start_index+1);
                for id=1:length(linked_file)
                    linked_files(end+1) = linked_file(id);
                end
            else
                % This is the last one
            end
        end
        function WriteElastixParameters(fout,pars)
            f = fopen(fout,'wt');
            for ix=1:length(pars)
                fprintf(f,'%s%s',pars{ix},newline);
            end
            fclose(f);
        end
        function params = ReadElastixParameters(fin)
            params = {};
            f = fopen(fin,'rt');
            while(feof(f) == false)
                params(end+1) = {fgetl(f)};
            end
            fclose(f);
        end
        function [parval,ix] = GetElastixParameter(params,parameter_name)
            parval = NaN;
            for ix=1:length(params)
                sp = strfind(params{ix},'(');
                ep = strfind(params{ix},')');
                if(isempty(sp))
                    continue
                end
                line = params{ix}(sp+1:ep-1);
                parts = strsplit(line);
                if(strcmp(parts{1},parameter_name))
                    parval = line(length(parameter_name)+1:end);
                    return
                end
            end
        end
        function params = SetElastixParameter(params,parameter_name,newvalue)
            [~,ix] = MRT_Library.GetElastixParameter(params,parameter_name);
            sp = strfind(params{ix},' ');
            ep = strfind(params{ix},')');
            nv = params{ix};
            nv = [nv(1:sp-1) ' ' newvalue nv(ep:end)];
            params(ix) = {nv};
        end  
        
        % Vectorize a 3D/4D NIFTI dataset to 1D/2D
        function data = Vectorize(data_in)
           data = data_in;
           sx = data_in.hdr.dime.dim(2);
           sy = data_in.hdr.dime.dim(3);
           sz = data_in.hdr.dime.dim(4);
           st = data_in.hdr.dime.dim(5);
           data.img = reshape(data.img,sx*sy*sz,st);
        end
        
        % Unvectorize a 3D/4D NIFTI dataset to 1D/2D
        function data = Unvectorize(data_in)
           data = data_in;
           sx = data_in.hdr.dime.dim(2);
           sy = data_in.hdr.dime.dim(3);
           sz = data_in.hdr.dime.dim(4);
           st = data_in.hdr.dime.dim(5);
           data.img = reshape(data.img,sx,sy,sz,st);
        end

        % From ExploreDTI: Helper function for the resampling of 3D volumes
        function im = Resample_nii_file(im, res, VDims,method)
            
            
            if ndims(im)==3
                
                try
                    im = MRT_Library.Resample_nii_file_3D(im, res, VDims,method);
                catch
                    im = [];
                    return;
                end
                
            elseif ndims(im)==4
                
                try
                    im1 = MRT_Library.Resample_nii_file_3D(im(:,:,:,1), res, VDims,method);
                catch
                    im = [];
                    return;
                end
                
                try
                    
                    im1 = repmat(im1,[1 1 1 size(im,4)]);
                    
                    for i=2:size(im,4)
                        
                        im1(:,:,:,i) = MRT_Library.Resample_nii_file_3D(im(:,:,:,i), res, VDims,method);
                        
                    end
                    
                    clear im;
                    im = im1;
                    clear im1;
                    
                catch
                    im = [];
                    return;
                end
            end
        end
        
        % From ExploreDTI: Helper function for the resampling of 3D volumes
        function im = Resample_nii_file_3D(im, res, VDims,res_method)
            
            if isa(im,'single')
                fl = 1;
            elseif isa(im,'int16')
                fl = 2;
            elseif isa(im,'uint16')
                fl = 3;
            elseif isa(im,'double')
                fl = 4;
            elseif isa(im,'int8')
                fl = 5;
            elseif isa(im,'uint8')
                fl = 6;
            else
                fl = 7;
            end
            
            im = single(im);
                        
            recon_res = VDims;
            recon_mat = size(im);
            recon_dims = recon_mat.*recon_res;
            
            [xi,yi,zi] = ndgrid(recon_res(1):recon_res(1):recon_dims(1),...
                recon_res(2):recon_res(2):recon_dims(2),recon_res(3):recon_res(3):recon_dims(3));
            
            xi = single(xi);
            yi = single(yi);
            zi = single(zi);
            
            x_min = min(xi(:));
            x_max = max(xi(:));
            y_min = min(yi(:));
            y_max = max(yi(:));
            z_min = min(zi(:));
            z_max = max(zi(:));
            
            [xj,yj,zj] = ndgrid(x_min:res(1):x_max,...
                y_min:res(2):y_max,z_min:res(3):z_max);
            
            xj = single(xj);
            yj = single(yj);
            zj = single(zj);
            
            im = interpn(xi,yi,zi,im,xj,yj,zj,res_method);
            
            if fl==1
                im = single(im);
            elseif fl==2
                im = round(im);
                im(im>intmax('int16')) = intmax('int16');
                im = int16(im);
            elseif fl==3
                im = round(im);
                im(im>intmax('uint16')) = intmax('uint16');
                im = uint16(im);
            elseif fl==4
                im = double(im);
            elseif fl==5
                im = round(im);
                im(im>intmax('int8')) = intmax('int8');
                im = int8(im);
            elseif fl==6
                im = round(im);
                im(im>intmax('uint8')) = intmax('uint8');
                im = uint8(im);
            elseif fl==7
                im = single(im);
            end
        end
    
        % Make an atlas file EDTI compatible
        function AdaptAtlasEDTIStyle(parc_file,labels,ids,output)
            pf = MRTQuant.LoadNifti(parc_file);
            pf_new = pf;
            pf_new.img = zeros(size(pf_new.img));
            labels_txt = fopen([output '_labels.txt'],'wt');
            for ij=1:length(ids)
                pf_new.img(pf.img == ids(ij)) = ij;
                fprintf(labels_txt,'1 %s%s',strrep(labels{ij},' ','_'),newline);
            end
            fclose(labels_txt);
            MRTQuant.WriteNifti(pf_new,[output '_atlas.nii']);
        end

        % To be completed
        function fs_lut = FreeSurferLabelsInParcFile(parc_file)
            fs_lut = [];
            lines = {};
            regions = {};
            ids = [];
            fs_regions_file = which('FreeSurferColorLUT.txt');
            if(isempty(fs_regions_file))
                warning('Cannot find FreeSurferColorLUT.txt in path. Aborting.')
                return
            end
            f = fopen(fs_regions_file,'rt');
            while(~feof(f))
                lines = cat(1,lines,{fgetl(f)});
                parts = strsplit(lines{end});
                if(isempty(lines{end}) || strcmp(lines{end}(1),'#'))
                    continue
                end
                regions = cat(1,regions,parts(2));
                ids = cat(1,ids,str2double(parts{1}));
            end
            fclose(f);

            parcellation = MRTQuant.LoadNifti(parc_file);
            parc_ids = unique(parcellation.img(:));
            parc_found = true(length(ids),1);
            for parc_id=1:length(ids)
                if(isempty(find(parc_ids == ids(parc_id),1)))
                    parc_found(parc_id) = false;
                end
            end
            fs_lut.labels = regions(parc_found);
            fs_lut.ids = ids(parc_found);
        end

        % To be completed
        function parc = FreeSurferParcellationByIDs(parc_file,ids,output_file)
            all_parc = MRTQuant.LoadNifti(parc_file);
            parc = all_parc;
            parc.img = zeros(size(parc.img));

            for id=1:length(ids)
                parc.img = parc.img | all_parc.img == ids(id);
            end

            if(nargin > 2 && ~isempty(output_file))
                MRTQuant.WriteNifti(parc,output_file,true,true);
            end
        end

        % To be completed
        function parc = FreeSurferParcellationByNames(parc_file,Names,output_file)
            fs_lut = MRT_Library.FreeSurferLabelsInParcFile(parc_file);

            ids = [];
            for ij=1:length(Names)
                N = Names{ij};
                ids =  cat(1,ids,MRT_Library.FindStringInCellArray(fs_lut.labels,N));                
            end
            if(isempty(ids))
                warning('Region not found');
                parc = [];
                return;
            end
            fs_ids = fs_lut.ids(ids);
            parc = MRT_Library.FreeSurferParcellationByIDs(parc_file,fs_ids);

            if(nargin > 2 && ~isempty(output_file))
                MRTQuant.WriteNifti(parc,output_file,true,true);
            end
        end

        function idx = FindStringInCellArray(cell_array,string2find)
            idx = [];
            for ij=1:length(cell_array)
                if(strcmp(cell_array{ij},string2find))
                    idx = cat(1,idx,ij);
                end
            end
        end

        function out = my_help(fname)
            if(isdeployed)
                out = fname;
            else
                out = help(fname);
            end
        end

       
        % From ExploreDTI: creates an RF given some initial parameters
        function shcoef = E_DTI_create_initial_RF_RC(lmax,bval,FA,trD,basis)
            
            file=load('icosahedron5.mat');
            g=file.Expression1;
            b=repmat(bval,[length(g) 6]).*[g(:,1).^2 2*g(:,1).*g(:,2) 2*g(:,1).*g(:,3) g(:,2).^2 2*g(:,2).*g(:,3) g(:,3).^2];
            [lambda1,lambda2,lambda3] = EDTI_Library.Calculate_lambdas(FA,trD,1);
            Drot=(EDTI_Library.Rezgamma(0)*EDTI_Library.Reybeta(0))*([lambda2 0 0;0 lambda2 0;0 0 lambda1])*((EDTI_Library.Rezgamma(0)*EDTI_Library.Reybeta(0))');
            s2=exp(-b*[Drot(1,1) Drot(1,2) Drot(1,3) Drot(2,2) Drot(2,3) Drot(3,3)]');
            
            sh = SH_v2(lmax,g,basis);
            shcoef = sh.coef(s2);
            j = 0;
            for l_ = 0:2:lmax
                for m = -l_:l_
                    j = j + 1;
                    if m ~= 0
                        shcoef(j,:) = 0;
                    end
                end
            end
            shcoef=shcoef/shcoef(1);
        end

        % Original: creates an RF given a single fiber signal
        function shcoef = E_DTI_create_initial_RF_RC_from_signal(lmax,s2,basis)

            file=load('icosahedron5.mat');
            g=file.Expression1;
                        
            sh = SH_v2(lmax,g,basis);
            shcoef = sh.coef(s2);
            j = 0;
            for l_ = 0:2:lmax
                for m = -l_:l_
                    j = j + 1;
                    if m ~= 0
                        shcoef(j,:) = 0;
                    end
                end
            end
            shcoef=shcoef/shcoef(1);
        end        

        % From ExploreDTI: CSD with tensor based response function -
        % extended with multi-basis support and preservation of the NIFTI header
        function D = Calculate_CSD_FOD_TensorBased(fin, sim_rf, Lmax, sim_adc, sim_fa, filename_out, save_sh, basis, preserve_header)
            
            if(exist('basis','var') < 1)
                basis = 0; % 0 = EDTI, 1 = DIPY, 2 = MRTRIX
            end
            if(exist('preserve_header','var') < 1)
                preserve_header = 0;
            end

            fn = [fin(1:end-4) '_CSD_FOD.nii'];
            
            disp('CSD (MRIToolkit) with tensor based RF calibration (not recommended!)...')
            
            warning off all
            load(fin,'DWI','NrB0','b','g','FA','bval','MDims','DT','VDims','orig_hdr');
            warning on all
            
            if ~exist('DWI','var') || ~exist('NrB0','var') || ~exist('b','var') || ...
                    ~exist('FA','var') || ~exist('g','var') || ~exist('bval','var') || ~exist('DT','var')
                disp(['Format of ''' fin ''' not correct, skipping data!'])
                D = [];
                return;
            end
            clear DT;
            
            mask = repmat(true,MDims);
            
            FA(~mask)=nan;
            
            bvals=round(sum(b(:,[1 4 6]),2)/100)*100;
            ubvals = unique(bvals);
            
            % bvals = repmat(bval,[length(DWI)-NrB0 1]);
            grad4 = [[zeros(NrB0,3);g] bvals];
            
            if length(ubvals)>2
                disp(['Selecting a subset of the data: ' num2str(ubvals(1)) 's/mm2 and ' num2str(ubvals(end)) 's/mm2']);
                IX = find(bvals <= ubvals(1) | bvals >= ubvals(end));
                DWI = DWI(IX);
                grad4 = grad4(IX,:);
                b = b(IX,:);
                bvals = bvals(IX);
            end
            
            DWI = EDTI_Library.E_DTI_DWI_mat2cell(DWI);
            
            B0s = EDTI_Library.E_DTI_Clean_up_B0s_2(DWI, ~isnan(FA), NrB0);
            DWI(1:NrB0)=B0s;
            clear B0s;
            
            if(sim_rf == 1)
                the_dirs = load('dir300.txt');
                s_grad4 = [the_dirs ...
                    repmat(bval,...
                    [size(the_dirs,1) 1])];
                s_grad4 = [0 0 0 0; s_grad4];
                
                dti = DTI(s_grad4);
                dwi = dti.sim_dwi(sim_fa,...
                    sim_adc,0,0,...
                    bval);
                r_sh = SD.response(dwi, s_grad4,...
                    bval, 0, Lmax);
            else
                
                dwi = EDTI_Library.E_DTI_get_dwi_4_resp_func_2(DWI,0.7,FA);
                dwi(dwi<=0)=1;
                
                if numel(dwi)==0
                    D = [];
                    disp('Error calculating response function (DWIs)..., skipping data!')
                    return;
                end
                
                r_sh = CSD_v2.response(dwi, grad4,...
                    bval, 0.7, Lmax, basis);
                
                if any(isnan(r_sh))
                    D = [];
                    disp('Error calculating response function..., skipping data!')
                    return;
                end
            end
            
            try
                sh = SH_v2(Lmax,grad4(bvals>=ubvals(end),1:3),basis);
                csd = CSD_v2(r_sh,Lmax,basis);
            catch
                D = [];
                disp('Error calculating CSD FOD..., skipping data!')
                return;
            end
            
            dwi = EDTI_Library.E_DTI_get_dwi_4_resp_func_2(DWI,0,FA);
            dwi = dwi(NrB0+1:end,:);
            dwi(dwi<=0)=1;
            
            dwi_sh = sh.coef(dwi);
            
            if(exist('save_sh','var') > 0 && save_sh == 1)
                tmp_dwi_sh = unvec(dwi_sh,mask);
                EDTI_Library.E_DTI_write_nifti_file(tmp_dwi_sh,VDims,[fin(1:end-4) '_SHcoeffs.nii']);
                clear tmp_dwi_sh;
            end
            
            try
                D = zeros(size(dwi_sh),'single');
                %     E_DTI_open_matlabpool;
                parfor i=1:size(D,2)
                    D(:,i) = csd.deconv(dwi_sh(:,i));
                end
                %     E_DTI_close_matlabpool;
            catch
                D = csd.deconv(dwi_sh);
            end
            
            clear dwi_sh;
            
            D = unvec(D,~isnan(FA));
            D = single(D);
            
            
            DD = single(D);
            DD(isnan(DD))=0;
            
            % fn = [fin(1:end-4) '_CSD_FOD.nii'];
            
            if(exist('filename_out','var') > 0 && ~isempty(filename_out))
                fn = filename_out;
            else
                fn = [fin(1:end-4) '_CSD_FOD.nii'];
            end
            
            if(preserve_header == 0 || exist('orig_hdr','var') < 1)
                EDTI_Library.E_DTI_write_nifti_file(DD,VDims,fn);
            else
                data_out.img = DD;
                data_out.VD = VDims;
                data_out.hdr = orig_hdr;
                MRTQuant.WriteNifti(data_out,fn,1,1);
            end
        end
        
        % From ExploreDTI: CSD with recursively calibrated response function (Tax
        % et al.) - adapted to multiple SH bases, and support for orig
        % NIFTI header
        function D = Calculate_CSD_FOD_RecursiveCalibration(fin,Lmax,rc_mask_file,file_out,save_sh,basis,preserve_header)
            
            if(exist('basis','var') < 1)
                basis = 0; % 0 = EDTI, 1 = DIPY, 2 = MRTRIX
            end
            if(exist('preserve_header','var') < 1)
                preserve_header = 0;
            end

            fn = file_out;%[fin(1:end-4) '_CSD_FOD.nii'];
            
            if exist(fn,'file')==2
                % [D, VDims] = EDTI_Library.E_DTI_read_nifti_file(fn);
                % D = single(D);
                % D(D==0)=nan;
                % return;
                warning('Output file already exists and will be overwritten');
            end
            
            disp('CSD with recursive RF calibration...')
            disp(['Using basis: ' num2str(basis) ' and initializing SHPrecomp_v2 accordingly']);
            SHPrecomp_v2.init(Lmax,512,basis);
            
            if(exist('rc_mask_file','var') && ~isempty(rc_mask_file))
                disp(['Constraining within ' rc_mask_file]);
                rc_mask = EDTI_Library.E_DTI_read_nifti_file(rc_mask_file);
            end
            
            try
                pctRunOnAll warning off all
            catch
                warning off all
            end
            
            t = 0.01;
            lmax = Lmax;
            it=10;
            
            suf = 5;
            
            load(fin,'DWI','VDims','NrB0','b','g','FA','bval','MDims','orig_hdr')

            if ~exist('DWI','var') || ~exist('NrB0','var') || ~exist('b','var') || ...
                    ~exist('FA','var') || ~exist('g','var') || ~exist('bval','var')
                disp(['Format of ''' fin ''' not correct, skipping data!'])
                D = [];
                return;
            end

            DWI = EDTI_Library.E_DTI_DWI_mat2cell(DWI);
            
            % B0s = EDTI_Library.E_DTI_Clean_up_B0s_2(DWI, ~isnan(FA), NrB0);
            % DWI(1:NrB0)=B0s;
            % B0m = mean(EDTI_Library.E_DTI_DWI_cell2mat(B0s),4);
            for ix=1:length(DWI)
                Ndata = DWI{ix};%./B0m;
                Ndata(~isfinite(Ndata)) = 0;
                DWI{ix} = Ndata;
            end
            clear B0s;
            
            mask = ~isnan(FA);
            bvals=round(sum(b(:,[1 4 6]),2)/100)*100;
            ubvals = unique(bvals);
            
            grad=[[zeros(NrB0,3);g],bvals];
            
            % if length(ubvals)>2
                disp(['Selecting a subset of the data: ' num2str(ubvals(1)) 's/mm2 and ' num2str(ubvals(end)) 's/mm2']);
                IX = find(bvals >= ubvals(end));
                % IX = find(bvals <= ubvals(1) | bvals >= ubvals(end));
                DWI = DWI(IX);
                grad = grad(IX,1:3);
                b = b(IX,:);
                bvals = bvals(IX);
            % end
            
            dwi=vec(EDTI_Library.E_DTI_DWI_cell2mat(DWI),mask); clear DWI;
            dwi = single(dwi);
            
            M=FA/sqrt(3);
            M=vec(M,mask);
            
            % l=true(size(b,1),1);
            % dwi = double(dwi(l,:));
            % grad = grad(l,:);
            
            % Select voxels
            sf_mask=(double(M)>0.01); clear M;
            
            fim = find(sf_mask==1);
            
            if suf>length(fim)/500
                suf = round(length(fim)/500);
                if suf==0
                    suf=1;
                end
            end
            
            fim = fim(1:suf:end);
            sf_mask(:)=0;
            sf_mask(fim)=1;
            
            if(exist('rc_mask_file','var') && ~isempty(rc_mask_file))
                fprintf('Before sf had %d candidates %s',length(find(sf_mask>0)),newline);
                sf_mask = sf_mask & vec(rc_mask>0,mask);
                fprintf('After sf has %d candidates %s',length(find(sf_mask>0)),newline);
            end
            
            dwi = dwi(:,sf_mask);
            
            % select single shell without b0
            % dwi = dwi(NrB0+1:end,:);
            % grad = grad(NrB0+1:end,1:3);
                        
            % dwi in SH
            sh = SH_v2(lmax,grad,basis);
            
            dwi_sh = sh.coef(dwi);
%             dwi_sh = sh.reg_coef(dwi,0.001);
            
            % axial symmetric RF in z direction for every voxel, FA tensor = 0.05,
            % werkt voor lmax = 6 en 8
            r_sh = zeros(SH.lmax2n(lmax),size(dwi,2));
            
            shcoef = MRT_Library.E_DTI_create_initial_RF_RC(lmax,bval,0.05,2.1*10^(-3),basis);
            
            for i=1:length(shcoef(:))
                
                r_sh(i,:) = shcoef(i,1);
                
            end
            
            % SHPrecomp.init(lmax); % always perform this initialization first
            
            I=cell(1);
            for i=1:it
                %     disp(num2str(i))
                % total RF
                I{i}.nvox=size(r_sh,2); %amount of voxels
                r_shtot = mean(r_sh,2);
                r_shtot_sd = std(r_sh,0,2);
                I{i}.r_shtot=r_shtot;
                I{i}.r_shtot_sd = r_shtot_sd;
                
                % create CSD object
                csd = CSD_v2(r_shtot,lmax,basis); clear r_shtot
                
                % perform constrained deconvolution on SH coefficients
                csd_fod_sh = csd.deconv(dwi_sh);
                
                % peak extraction
                [dirs_, vals_] = SHPrecomp_v2.all_peaks(csd_fod_sh, 0, 2);
                
                vals = zeros(2,length(vals_));
                
                for k=1:length(vals_)
                    if isempty(vals_{k})
                        vals_{k}(1) = nan;
                    end
                    vals(1,k) = vals_{k}(1);
                    if length(vals_{k})>1
                        vals(2,k) = vals_{k}(2);
                    else
                        vals(2,k) = nan;
                    end
                end
                
                dirs = zeros(3,length(vals_));
                
                for k=1:length(vals_)
                    if isempty(dirs_{k})
                        dirs_{k} = [nan nan nan]';
                    end
                    dirs(1,k) = dirs_{k}(1,1);
                    dirs(2,k) = dirs_{k}(2,1);
                    dirs(3,k) = dirs_{k}(3,1);
                end
                
                I{i}.vals=vals;
                peak_mask = ((vals(2,:)./vals(1,:)<t | isnan(vals(2,:))) & ~isnan(vals(1,:)));
                I{i}.peak_mask = peak_mask;
                dwi_sh = dwi_sh(:,peak_mask);
                r_sh=zeros(SH_v2.lmax2n(lmax),size(dwi_sh,2));
                dirs=dirs(:,peak_mask);
                dwi=dwi(:,peak_mask);
                
                for j = 1:size(dwi_sh,2)
                    fe=dirs(1:3,j);
                    nullsp=null(fe');
                    se=nullsp(:,1);
                    te=nullsp(:,2);
                    rot_grad = zeros(size(grad,1),3);
                    rot = [te se fe];
                    for k = 1:size(grad,1)
                        rot_grad(k,:) = grad(k,:)*rot;
                    end
                    r_sh(:,j) = (SH_v2.eval(lmax,c2s(rot_grad),basis)\dwi(:,j));
                end
                
                j = 0;
                for l_ = 0:2:lmax
                    for m = -l_:l_
                        j = j + 1;
                        if m ~= 0
                            r_sh(j,:) = 0;
                        end
                    end
                end
                
                if i>1
                    change=abs(I{i}.r_shtot-I{i-1}.r_shtot)./I{i-1}.r_shtot;
                    if  all(change(~isnan(change))<0.01)
                        break
                    end
                end
                
                
            end
            
            % Plot mean PR and nr of voxels over iteration
            % nvox=[];
            % ratiovals=[];
            r_shtot=[];
            r_shtot_sd = [];
            for i=1:size(I,2)
                %     nvox=[nvox,I{i}.nvox];
                %     ratiovals=[ratiovals,mean([I{i}.vals(2,~isnan(I{i}.vals(2,:)))/I{i}.vals(1,~isnan(I{i}.vals(2,:))),zeros(1,length(I{i}.vals(2,isnan(I{i}.vals(2,:)))))])];
                r_shtot=[r_shtot,I{i}.r_shtot];
                r_shtot_sd=[r_shtot_sd,I{i}.r_shtot_sd];
            end
            
            % Save the Response function per iteration (ADL)
            save([file_out(1:end-4) '_r_sh.mat'],'r_shtot','r_shtot_sd','-v7.3');
            
            load(fin,'DWI','VDims','NrB0','b','g','FA','bval','MDims','orig_hdr')
            bvals=round(sum(b(:,[1 4 6]),2)/10)*10;
            NrB0 = 0;

            % B0s = EDTI_Library.E_DTI_Clean_up_B0s_2(DWI, ~isnan(FA), NrB0);
            % DWI(1:NrB0)=B0s;
            % B0m = mean(EDTI_Library.E_DTI_DWI_cell2mat(B0s),4);
            for ix=1:length(DWI)
                Ndata = DWI{ix};%./B0m;
                Ndata(~isfinite(Ndata)) = 0;
                DWI{ix} = Ndata;
            end
            clear B0s;

            % if length(ubvals)>2
                disp(['Selecting a subset of the data: ' num2str(ubvals(1)) 's/mm2 and ' num2str(ubvals(end)) 's/mm2']);
                IX = find(bvals >= ubvals(end));
                % IX = find(bvals <= ubvals(1) | bvals >= ubvals(end));
                DWI = DWI(IX); % Select the single shell
                %     grad = grad(IX,:);
                b = b(IX,:);
                bvals = bvals(IX);
            % end
            %
            % % bvals=sum(b(:,[1 4 6]),2);
            % bvals=round(sum(b(:,[1 4 6]),2)/100)*100;
            % grad=[[zeros(NrB0,3);g],bvals];
            dwi=vec(EDTI_Library.E_DTI_DWI_cell2mat(DWI),mask); clear DWI;
            dwi = single(dwi);
            %
            % % Do CSD for iteration(s) iter, mostly last iteration
            iter=size(I,2);
            % % select single shell
            % dwi = dwi(NrB0+1:end,:);
            % b = b(NrB0+1:end,:);
            % grad = grad(NrB0+1:end,1:3);
            % % create SH object
            % %%sh = SH(grad, lmax);
            % sh = SH(lmax, grad);
            %
            % % estimate SH coefficients
            dwi_sh = sh.coef(dwi);
            
            if(exist('save_sh','var') > 0 && save_sh == 1)
                tmp_dwi_sh = unvec(dwi_sh,mask);
                EDTI_Library.E_DTI_write_nifti_file(tmp_dwi_sh,VDims,[fin(1:end-4) '_SHcoeffs.nii']);
                clear tmp_dwi_sh;
            end
            
            for i=iter
                %     disp(num2str(i))
                r_sh = r_shtot(:,i);
                r_sh_mrtrixformat = r_sh([1 4 11 22 37])';
                save([file_out(1:end-4) '_rf.txt'],'r_sh_mrtrixformat','-ascii');

                if any(isnan(r_sh))
                    D=[];
                    disp('Error during CSD. The estimated RF contains NaN values.');
                    return;
                end
                
                % create CSD object
                csd = CSD_v2(r_sh,lmax,basis);
                % perform constrained deconvolution on SH coefficients
                csd_fod_sh = csd.deconv(dwi_sh);
                D = unvec(csd_fod_sh,mask);
                %     save([directory,tag,'_CSD_it',num2str(i),'_fod.mat'],'csd_fod_sh');
                %     EDTI_Library.E_DTI_write_nifti_file(csd_fod_sh,VDims,[directory,tag,'_CSD_it',num2str(i),'_fod.nii'])
            end
            
            % For quality check, compute the residuals (ADL)
            residuals = mean(abs(sh.amp(csd.conv(csd_fod_sh))-dwi));
            residuals = unvec(residuals,mask);
            save([fin(1:end-4) '_csd_residuals.mat'],'residuals');
            
            DD = single(D);
            DD(isnan(DD))=0;
            
            if(exist('file_out','var') > 0 && ~isempty(file_out))
                fn = file_out;
            else
                if(exist('rc_mask_file','var') > 0 && ~isempty(rc_mask_file))
                    fn = [fin(1:end-4) '_' rc_mask_file];
                else
                    fn = [fin(1:end-4) '_CSD_FOD.nii'];
                end
            end
            
            if(preserve_header == 0 || exist('orig_hdr','var') < 1)
                EDTI_Library.E_DTI_write_nifti_file(DD,VDims,fn);
            else
                data_out.img = DD;
                data_out.VD = VDims;
                data_out.hdr = orig_hdr;
                MRTQuant.WriteNifti(data_out,fn,1,1);
            end
            
            try
                pctRunOnAll warning on all
            catch
                warning on all
            end
        end    

        % Try to retrieve the original header, either from the original
        % NIFTI or from the companion .json
        % Also returns the flip/permute executed for conforming the data
        function [header,cp,cs] = RetrieveOriginalNIFTIHeader(nii_file)
            hdr = load_untouch_header_only(MRTQuant.FindNii(nii_file));
            if(hdr.hist.qform_code == 0 && (contains(hdr.hist.descrip,'ExploreDTI') || ...
                    contains(hdr.hist.descrip,'MRIToolkit')))
                % This NIFTI has been conformed and does not contain the
                % original header info. Try to recover those from the
                % companion .json created from MRIToolkit (if available)
                try
                    desc = NiftiIO_basic.ReadJSONDescription('json_file',...
                        [MRTQuant.NiiBaseName(nii_file) '.json']);
                    if(isfield(desc,'original_header'))
                        header = desc.original_header;
                        cp = desc.permute_order;
                        cs = desc.sign_order;
                    else
                        disp('Could not retrieve the original header in the companion json. The result of this operation could be wrong.');
                        header = hdr;
                        cp = nan;
                        cs = nan;
                    end
                catch
                    disp('Could not find the companion json to retrieve the original header. The result of this operation could be wrong.');
                    header = hdr;
                    cp = nan;
                    cs = nan;
                end
            else
                header = hdr;
                cp = nan;
                cs = nan;
            end
        end

        % Permute, Flip, Rotate the bvecs/b-matrix to conformed space
        % Implementation not finished
        function conformed = ConformBvecBmat(bvec_or_bmat,nifti_header_or_file)

            g = load([bname '.bvec']);
            R = MRT_Library.RotationMatrixFromNiftiHeader([bname '.nii']);
            % R(:,2) = -R(:,2);
            % Now I should apply the same modifications I do on the imaging to the
            % bvecs
            [cp,cs] = MRTQuant.ConformSpatialDimensions('nii_file',[bname '.nii'],...
                'output',[bname '_FP.nii']);
            % cp = cp([2 1 3]);
            cs(2) = -cs(2);
            R = R(:,[2 1 3]);
            g_r = R'*g; % bvecs to "voxel space"
            g_r = g_r .* repmat(cs',1,size(g_r,2)); % invert flips done on imaging
        end

        % From ExploreDTI: DTI/DKI fit - creates the .mat file - Modified
        function E_DTI_model_fit(f_DWI_orig,f_BM,fnam,Mask_par,perm,flip,fit_mode, dki_fit, dki_constraints, rekindle_kappa)
            global MRIToolkit;
            
            f_DWI = f_DWI_orig;%strrep(f_DWI_orig,'.nii','_FPtemp.nii');
            if(flip == -1 || perm == -1 || flip == -2 || perm == -2)
                if(perm == -1)
                    disp('Testing header based rotation of gradients. This is still experimental.')
                    disp('The image will be automatically conformed if necessary');
                else
                    disp('Testing header conformation based on the header. This is still experimental.')
                    disp('The image will be automatically conformed if necessary');
                end
                % Try to recover the original header, either from the NIFTI
                % or from the companion .json
                [original_header,cp,cs] = MRT_Library.RetrieveOriginalNIFTIHeader(f_DWI_orig);
                if(isnan(cp))
                    % A conformation is likely needed
                    disp('Conforming the provided image');
                    f_DWI = [MRTQuant.NiiBaseName(f_DWI_orig) '_FPtemp' MRTQuant.NiiOutputExt(f_DWI_orig)];
                    [cp,cs] = MRTQuant.ConformSpatialDimensions('nii_file',f_DWI_orig,...
                        'output',f_DWI);       
                end
            end

            [DWI,VDims] = EDTI_Library.E_DTI_read_nifti_file(f_DWI);
            hdr = [];
            try
                hdr = load_untouch_header_only(MRTQuant.FindNii(f_DWI_orig));
            catch
            end
            
            b = textread(f_BM);
            
            bval = sum(b(:,[1 4 6]),2);
            
            % Sort the acquisition on the fly
            if(isfield(MRIToolkit,'mat_conversion_nosort') < 1 || MRIToolkit.mat_conversion_nosort == 0)
                bval = round(bval);            
                [bval,IX] = sort(bval,'ascend');
                b = b(IX,:);
                DWI = DWI(:,:,:,IX);
            end

            % The concept of non-weighted image can be acquisition dependent.
            if(isfield(MRIToolkit,'min_bval_as_b0'))
                b0_indices = (bval <= MRIToolkit.min_bval_as_b0);
            else
                b0_indices = (bval <= 1);
                if(sum(b0_indices)==0)
                    min_bval = min(bval);
                    if(min_bval < 55) % bval tolerance set to 55, if we do not have any b = 0s/mm2
                       b0_indices = (bval <= min_bval);
                    end
                end                
            end

            % This was the default in ExploreDTI, but it then forces all
            % b0s to the same value? 
            % NrB0 = length(b0_indices); 
            NrB0 = 0; % Changed on 5-02-2026 

            if(flip == -1 || perm == -1)
                % Transform the gradients according to the header
                % (including evt. a rotation)
                [bval, g] =  EDTI_Library.E_DTI_GetGradientsandBval_SC(b, 0);

                R = MRT_Library.RotationMatrixFromNiftiHeader(original_header);
                cs(2) = -cs(2);
                if(size(cs,1) > size(cs,2))
                    cs = cs';
                end
                R = R(:,[2 1 3]);
                g_r = R'*g'; % bvecs to "voxel space"
                g_r = g_r .* repmat(cs',1,size(g_r,2)); % invert flips done on imaging                    
                g_r = g_r';
                % g(:,1) = -g(:,1);
                b = MRTQuant.b_Matrix_from_bval_bvec('bval',bval,'bvec',g_r);
                % perm = 2;
                % flip = 2;
            elseif(flip == -2 || perm == -2)
                % Conform the gradients with the same flip/permute
                % determined and performed for the imaging data
                [bval, g] =  EDTI_Library.E_DTI_GetGradientsandBval_SC(b, 0);
                cp = cp([2 1 3]);
                g = g(:,cp);
                % cs(3) = -cs(3);
                % cs = -cs;
                % cs = cs(cp);
                % cs = cs([2 1 3]);
                cs(cp == 2) = -1;
                if(size(cs,1) > size(cs,2))
                    cs = cs';
                end
                g = g .* repmat(cs,size(g,1),1); % invert flips done on imaging          
                % g = g';
                b = MRTQuant.b_Matrix_from_bval_bvec('bval',bval,'bvec',g);
            else
                [bval, g] =  EDTI_Library.E_DTI_GetGradientsandBval_SC(b, NrB0);
                [g, b] = EDTI_Library.E_DTI_flip_g_b(g,b,perm,flip);
            end

            bval = max(bval);
            
            par.clean_up_PIS = 1;
            par.ROBUST_option = 1;
            par.RE.rel_convergence = 1e-3;
            par.RE.max_iter = 20;
            if(exist('rekindle_kappa','var') > 0)
                par.RE.kappa = rekindle_kappa;
            else
                par.RE.kappa = 6;
            end
            par.DKI_constraints.do_it = 1;
            if(exist('dki_constraints','var') > 0)
                par.DKI_constraints.constr1 = dki_constraints;
            else
                par.DKI_constraints.constr1 = [-Inf Inf];
            end
            par.DKI_constraints.constr2 = [-Inf Inf];
            
            % M = mean(DWI(:,:,:,NrB0+1:end),4);
            M = mean(DWI(:,:,:,~b0_indices),4);
            DWI = EDTI_Library.E_DTI_DWI_mat2cell(DWI);
            
            if(isstruct(Mask_par))
                mask1 = EDTI_Library.E_DTI_Create_Mask_From_DWI_enhanced_IND(DWI{find(b0_indices,1)},Mask_par.tune_NDWI,Mask_par.mfs);
                mask2 = EDTI_Library.E_DTI_Create_Mask_From_DWI_enhanced_IND(M,Mask_par.tune_DWI,Mask_par.mfs);
                
                mask = or(mask1,mask2);
            else
                mask = EDTI_Library.E_DTI_read_nifti_file(Mask_par);
                mask = mask > 0;
            end
            
            if(strcmpi(fit_mode,'ols'))
                par.TE = 1;
            elseif(strcmpi(fit_mode,'wls'))
                par.TE = 2;
            elseif(strcmpi(fit_mode,'rekindle'))
                par.TE = 4;
            elseif(strcmpi(fit_mode,'nls'))
                par.TE = 3;
            end
            
            g = [zeros(NrB0,3);g];
            
            tic;
            if dki_fit==0
                [DT, DWIB0, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_from_DWI_b_mask(DWI,b,mask,par,NrB0);
            elseif dki_fit==1
                [DT, DWIB0, KT, outlier, chi_sq, chi_sq_iqr] = EDTI_Library.E_DTI_Get_DT_KT_from_DWI_b_mask_with_constraints(DWI,b,mask,g,par,NrB0,VDims);
            end
            
            [FEFA, FA, FE, SE, eigval] = EDTI_Library.E_DTI_eigensystem_analytic(DT);
            
            % g = g(NrB0+1:end,:);            
            
            if ~isreal(FA)
                FA = real(FA);
            end
            if ~isreal(FEFA)
                FEFA = real(FEFA);
            end
            if ~isreal(FE)
                FE = real(FE);
            end
            if ~isreal(SE)
                SE = real(SE);
            end
            if ~isreal(eigval)
                eigval = real(eigval);
            end
            
            info = [];
            MDims = size(FA);
            
            try
                save(fnam,'DWI','VDims','b','bval','g','info','FEFA','NrB0','MDims',...
                    'FA','FE','SE','eigval','DT','outlier','DWIB0','chi_sq','chi_sq_iqr','par','Mask_par','hdr','-v7.3')
            catch
                save(fnam,'DWI','VDims','b','bval','g','info','FEFA','NrB0','MDims',...
                    'FA','FE','SE','eigval','DT','outlier','DWIB0','chi_sq','chi_sq_iqr','par','Mask_par','hdr')
            end
            
            if exist('KT','var') > 0
                save(fnam,'KT','-append')
            end
            
            toc;
        end

        % Conforms an image to our internal reference system (EDTI-like)
        function [out_data,permute_order,sign_order] = ConformImageAndHeaderOrientation(nii)
            smat = [nii.hdr.hist.srow_x(1:3);
                nii.hdr.hist.srow_y(1:3);
                nii.hdr.hist.srow_z(1:3)];

            b = nii.hdr.hist.quatern_b;
            c = nii.hdr.hist.quatern_c;
            d = nii.hdr.hist.quatern_d;
            a = (1.0-(b*b+c*c+d*d));
            if(a < 1e-7)
                a = 1.0 / sqrt(b*b+c*c+d*d) ;
                b = b*a;
                c = c*a;
                d = d*a;
                a = 0;
            else
                a = sqrt(a);
            end
            qfac = nii.hdr.dime.pixdim(1);
            dx = abs(nii.hdr.dime.pixdim(2));
            dy = abs(nii.hdr.dime.pixdim(3));
            dz = abs(nii.hdr.dime.pixdim(4));
            if(qfac < 1)
                dz = -dz;
            end
            qmat = [(a*a+b*b-c*c-d*d)*dx (2*b*c-2*a*d)*dy (2*b*d+2*a*c)*dz;
                (2*b*c+2*a*d)*dx (a*a+c*c-b*b-d*d)*dy (2*c*d-2*a*b)*dz;
                (2*b*d-2*a*c)*dx (2*c*d+2*a*b)*dy (a*a+d*d-c*c-b*b)*dz];
            if(nii.hdr.hist.sform_code > 0)
                if(nii.hdr.hist.sform_code > 0)
                    disp('Using the s-form' );
                    qmat = smat;
                end
            else
                if(nii.hdr.hist.sform_code == 0)
                    disp('No s-form');
                    if(nii.hdr.hist.qform_code > 0)
                        disp('Using q-form');
                        smat = qmat;
                    else
                        disp('Using identity orientation')
                        smat = eye(3);
                    end
                end
            end

            permute_order = [1 2 3];
            sign_order = [1 1 1];
            for ij=1:size(smat,2)
%                 [~,IX] = max(abs(smat(:,ij)));
                [~,IX] = max(abs(smat(ij,:)));
                permute_order(ij) = IX;
                if(smat(ij,IX) < 0)
                    sign_order(ij) = -1;
                end
            end
            
            if(length(unique(permute_order)) < length(permute_order))
                disp('Please visually check the resulting image.');
                % temp workaround
                permute_order = [1 2 3];
                sign_order = [1 1 1];
                for ij=1:size(smat,2)
                    [~,IX] = max(abs(smat(:,ij)));
                    permute_order(ij) = IX;
                    if(smat(ij,IX) < 0)
                        sign_order(ij) = -1;
                    end
                end                
            end

            out_data.img = single(nii.img);
            out_data.img = permute(out_data.img,[permute_order 4]);
            for ij=1:length(sign_order)
                if(sign_order(ij) == -1)
                    out_data.img = flip(out_data.img,ij);
                end
            end

            out_data.VD = nii.hdr.dime.pixdim(2:4);
            out_data.VD = out_data.VD(permute_order(1:3));
            out_data.VD = out_data.VD([2 1 3]);
            out_data.img = permute(out_data.img,[2 1 3 4]);
            out_data.img = flip(out_data.img,1);
            out_data.img = flip(out_data.img,2);
        end

        % Restores a conformed image to the original header and orientation
        function out_data = RestoreImageHeaderOrientation(conf_nii,original_header,permute_order,sign_order)
            out_data.img = single(conf_nii.img);
            % if permute order and sign order are not given, try to infer
            % them
            if(nargin < 3)
                dummy_nii = conf_nii;
                dummy_nii.hdr = original_header;
                [~,permute_order,sign_order] = MRT_Library.ConformImageAndHeaderOrientation(dummy_nii);
            end
            
            out_data.img = flip(out_data.img,1);
            out_data.img = flip(out_data.img,2);
            out_data.img = permute(out_data.img,[2 1 3 4]);
            for ij=1:length(sign_order)
                if(sign_order(ij) == -1)
                    out_data.img = flip(out_data.img,ij);
                end
            end

            if(size(permute_order,2) > size(permute_order,1))
                permute_order = permute_order';
            end

            out_data.img = permute(out_data.img,[permute_order; 4]);
            out_data.hdr = original_header;
            out_data.hdr.dime.scl_inter = 0;
            out_data.hdr.dime.scl_slope = 1; % These should be the original values. Generally, this should be harmless. To be fixed at some point.
            out_data.hdr.dime.datatype = 16;
            out_data.hdr.dime.bitpix = 32;
            out_data.hdr.dime.dim(1) = length(size(out_data.img));
            out_data.hdr.dime.dim(5) = size(out_data.img,4);
            out_data.untouch = 1;
        end

        % Returns a rotation matrix from q-form or s-form
        function RotMat = RotationMatrixFromNiftiHeader(file_or_header)
            if(ischar(file_or_header))
                try
                    hdr = load_untouch_nii(file_or_header);
                catch
                    file_or_header = [file_or_header '.gz'];
                    hdr = load_untouch_nii(file_or_header);
                end
            else
                hdr.hdr = file_or_header;
            end
            smat = [hdr.hdr.hist.srow_x(1:3);
                hdr.hdr.hist.srow_y(1:3);
                hdr.hdr.hist.srow_z(1:3)];

            b = hdr.hdr.hist.quatern_b;
            c = hdr.hdr.hist.quatern_c;
            d = hdr.hdr.hist.quatern_d;
            a = (1.0-(b*b+c*c+d*d));
            if(a < 1e-7)
                a = 1.0 / sqrt(b*b+c*c+d*d) ;
                b = b*a;
                c = c*a;
                d = d*a;
                a = 0;
            else
                a = sqrt(a);
            end
            qfac = hdr.hdr.dime.pixdim(1);
            dx = abs(hdr.hdr.dime.pixdim(2));
            dy = abs(hdr.hdr.dime.pixdim(3));
            dz = abs(hdr.hdr.dime.pixdim(4));
            if(qfac < 1)
                dz = -dz;
            end
            qmat = [(a*a+b*b-c*c-d*d)*dx (2*b*c-2*a*d)*dy (2*b*d+2*a*c)*dz;
                (2*b*c+2*a*d)*dx (a*a+c*c-b*b-d*d)*dy (2*c*d-2*a*b)*dz;
                (2*b*d-2*a*c)*dx (2*c*d+2*a*b)*dy (a*a+d*d-c*c-b*b)*dz];
            if(hdr.hdr.hist.sform_code > 0)
                disp('Using the s-form' );
                RotMat = smat;
            else
                if(hdr.hdr.hist.sform_code == 0)
                    disp('No s-form');
                    if(hdr.hdr.hist.qform_code > 0)
                        disp('Using q-form');
                        RotMat = qmat;
                    else
                        disp('Using identity orientation')
                        RotMat = eye(3);
                    end
                end
            end
            for ix=1:size(RotMat,2)
                V = RotMat(:,ix);
                V = V/norm(V,2);
                RotMat(:,ix) = V;
            end
        end

        function seedPoint = CalculateSeedPointsInMask(seed_mask,VDims,SeedPointRes)
            disp('Calculating seed points...');
            
            S = size(seed_mask);
            x = single(VDims(1):VDims(1):VDims(1)*S(1));
            lx = length(x);
            y = single(VDims(2):VDims(2):VDims(2)*S(2));
            ly = length(y);
            z = single(VDims(3):VDims(3):VDims(3)*S(3));
            lz = length(z);
            
            X = repmat(x',[1 ly lz]);
            Y = repmat(y,[lx 1 lz]);
            p = zeros(1,1,lz);
            p(:,:,:) = z;
            Z = repmat(p,[lx ly 1]);
            clear x y z p lx ly lz;
            
            x_min = min(X(seed_mask));
            x_max = max(X(seed_mask));
            y_min = min(Y(seed_mask));
            y_max = max(Y(seed_mask));
            z_min = min(Z(seed_mask));
            z_max = max(Z(seed_mask));
            clear X Y Z
            
            xrange = x_min:SeedPointRes(1):x_max;
            yrange = y_min:SeedPointRes(2):y_max;
            zrange = z_min:SeedPointRes(3):z_max;
            
            seedPoint = zeros(3,size(xrange,2)*size(yrange,2)*size(zrange,2), 'single');
            i = 0;
            for x = xrange
                for y = yrange
                    for z = zrange
                        v = floor([x y z]./VDims);
                        if(seed_mask(v(1),v(2),v(3)))
                            i = i + 1;
                            seedPoint(:,i) = [x y z];
                        end
                    end
                end
            end
            seedPoint = seedPoint(:,1:i);
            disp('Calculating seed points...DONE!');
            clear seed_mask;
        end

        % Convert MRIToolkit/ExploreDTI streamlines to TRK
        function Tracts = ConvertTracts2TRK(Tracts,TractMask,affine,filename_out)
            header.id_string                 = ['TRACK' char(0)];
            header.dim                       = size(TractMask);
            VDims = diag(affine(1:3,1:3));
            header.voxel_size                = VDims;
            header.origin                    = [0 0 0];
            header.n_scalars                 = 0;
            header.scalar_name               = repmat(char(0),10,20);
            header.n_properties              = 0;
            header.property_name             = repmat(char(0),10,20);
            header.vox_to_ras                = affine;
            header.reserved                  = repmat(char(0),444,1);
            header.voxel_order               = ['RAS' char(0)];
            header.pad2                      = repmat(char(0),1,4);
            header.image_orientation_patient = zeros(1,6);
            header.pad1                      = repmat(char(0),1,2);
            header.invert_x                  = 0;
            header.invert_y                  = 0;
            header.invert_z                  = 0;
            header.swap_xy                   = 0;
            header.swap_yz                   = 0;
            header.swap_zx                   = 0;
            header.n_count                   = length(Tracts);
            header.version                   = 2;
            header.hdr_size                  = 1000;

            for t=1:length(Tracts)
                tracks(t).nPoints = size(Tracts{t},1);
                T = Tracts{t}(:,[2 1 3]);
                T(:,1) = header.dim(2)*VDims(2) - T(:,1);
                T(:,2) = header.dim(1)*VDims(1) - T(:,2);
                tracks(t).matrix = T;
            end

            if(exist('filename_out','var') > 0)
                trk_write(header,tracks,filename_out);
            end
            Tracts = tracks;
        end

        function Tracts = ConvertTracts2TCK(Tracts,TractMask,affine,filename_out)
            tracks.max_num_tracks = num2str(length(Tracts));
            tracks.unidirectional = 0;
            tracks.data = cell(1,length(Tracts));
            VDims = diag(affine(1:3,1:3));
            shift = (size(TractMask).*VDims)/2;
            if(isempty(affine))
                use_R = false;
            else
                use_R = true;
            end
            for ij=1:length(Tracts)
                % Replace with RestoreSpatialDimensions?
                if(use_R == false)
                    TR = Tracts{ij}(:,[2 1 3]);
                    TR(:,1) = -TR(:,1) + shift(2);
                    TR(:,2) = -TR(:,2) + shift(1);
                    TR(:,3) = TR(:,3) - shift(3);
                else
                    TR = Tracts{ij}(:,[1 2 3]);
                    TR = TR./VDims;
                    TR = TR(:,[2 1 3]);
                    TR(:,2) = -TR(:,2) + shift(1);

                    TR = TR - 0.5; % Voxel center correction?
                    TR = TR';
                    TR = [TR;ones(1,size(TR,2))];
                    TR = affine*TR(:,:);
                    TR = TR';
                end
                tracks.data(ij) = {TR(:,1:3)+[0 0 0]};
            end
            if(exist('filename_out','var') > 0)
                write_mrtrix_tracks(tracks,filename_out);
            end
            Tracts = tracks.data;
        end

        % From ExploreDTI: DTI based fiber tractography - Adapted
        function Tracts = DTIBasedFiberTractography_FACT(filename_in, filename_out, parameters, store_tractometry, output_format)
            
            % parameters:
            %  SeedPointRes: [3 3 3]
            %             StepSize: 1
            %             FAThresh: 0.2000
            %          AngleThresh: 45
            %     FiberLengthRange: [50 500]
            % store_tractometry: 0
            % output_format = 0 % mat, 1 = trk, 2 = tck

            if(exist('store_tractometry','var') < 1)
                store_tractometry = 0;
            end
            if(exist('output_format','var') < 1)
                % output_format = 0;
                % Look at filename_out
                if(contains(filename_out,'.mat'))
                    output_format = 0;
                    disp('Will store tractography in an EDTI-like mat file');
                elseif(contains(filename_out,'.trk'))
                    output_format = 1;
                    disp('Will store tractography in a TRK file');
                elseif(contains(filename_out,'.tck'))
                    output_format = 2;
                    disp('Will store tractography in a TCK file');
                end
            end
            
            try
                disp(['Loading ' filename_in '...']);
                warning off all
                load(filename_in,'VDims','FA','DT');
                warning on all
                disp(['Loading ' filename_in '... DONE!']);
                
                if ~exist('DT','var') || ~exist('FA','var') || ~exist('VDims','var')
                    disp('Error: incorrect or corrupted input file...');
                    return;
                end
                
            catch %ME
                disp('Error: incorrect or corrupted input file...');
                %     disp(['Error: ' ME.message]);
                return;
            end
            tic;
            
            DT = EDTI_Library.E_DTI_DT_cell2mat(DT);
            
            mask = ~isnan(FA); clear FA;
            seedPoint = MRT_Library.CalculateSeedPointsInMask(mask,VDims,parameters.SeedPointRes);

            % Tractography parameters
            param.VDims = single(VDims); % in mm
            param.stepSize = single(parameters.StepSize); % in mm
            param.maxAngle = single(parameters.AngleThresh); % in degrees
            param.threshold = single(parameters.FAThresh); % min FA value
            param.minLength = single(parameters.FiberLengthRange(1)); % min fiber length
            param.maxLength = single(parameters.FiberLengthRange(2)); % min fiber length
            param.pb = true;
            
            % Calculate trajectories
            disp('Calculating trajectories...');
            Tracts = EDTI_Library.DTI_Tractography(param, DT, seedPoint);
            disp('Calculating trajectories...DONE!');
            
            disp('Processing trajectories...');
            num_tracts = size(Tracts,2);
            FList = 1:num_tracts;
            
            if(store_tractometry == 1)
                [TractFA, TractFE, TractAng, TractGEO, TractLambdas, TractMD] =...
                    EDTI_Library.E_DTI_diff_measures_vectorized(Tracts, param.VDims, DT);
            else
                TractFA = []; TractFE = []; TractAng = []; TractGEO = []; TractLambdas = []; TractMD = [];
            end

            TractL = cell(1,num_tracts);
            
            for i = 1:num_tracts
                TractL{i} = single(size(Tracts{i},1));
            end
            
            S = size(mask);
            TractMask = repmat(uint16(0),S);
            
            for i = FList
                IND = unique(sub2ind(S,...
                    round(double(Tracts{i}(:,1))./VDims(1)),...
                    round(double(Tracts{i}(:,2))./VDims(2)),...
                    round(double(Tracts{i}(:,3))./VDims(3))));
                TractMask(IND) = uint16(double(TractMask(IND)) + 1);
            end
            
            clear DT;
            disp('Processing trajectories...DONE!');
            
            % Save everything
            disp('Saving trajectories...')
            if(output_format == 0)
                % Writing tracts in EDTI-like format
                save(filename_out,'FList'); clear FList;
                save(filename_out,'Tracts','-append'); clear Tracts;
                save(filename_out,'TractL','-append'); clear TractL;
                save(filename_out,'TractFE','-append'); clear TractFE;
                save(filename_out,'TractFA','-append'); clear TractFA;
                save(filename_out,'TractAng','-append'); clear TractAng;
                save(filename_out,'TractGEO','-append'); clear TractGEO;
                save(filename_out,'TractMD','-append'); clear TractMD;
                save(filename_out,'TractLambdas','-append'); clear TractLambdas;
                save(filename_out,'TractMask','VDims','-append'); clear TractMask;
            elseif(output_format == 1)
                % TRK
                info = load(filename_in,'orig_hdr');
                if(isfield(info,'orig_hdr'))
                    % R = MRT_Library.RotationMatrixFromNiftiHeader(info.orig_hdr);
                    R = [info.orig_hdr.hist.srow_x;info.orig_hdr.hist.srow_y;info.orig_hdr.hist.srow_z;0 0 0 1];
                else
                    R = eye(4,4);
                end
                Tracts = MRT_Library.ConvertTracts2TRK(Tracts,TractMask,R,filename_out);

            elseif(output_format == 2)
                % TCK
                info = load(filename_in,'orig_hdr');
                if(isfield(info,'orig_hdr'))
                    % R = MRT_Library.RotationMatrixFromNiftiHeader(info.orig_hdr);
                    RF = [info.orig_hdr.hist.srow_x; info.orig_hdr.hist.srow_y; info.orig_hdr.hist.srow_z;0 0 0 1];
                else
                    RF = [];
                end
                Tracts = MRT_Library.ConvertTracts2TCK(Tracts,TractMask,RF,filename_out);
            end
            disp('Saving trajectories...DONE!')
            t=toc;
            
            m=t/60;
            
            disp(['Total computation time was ' num2str(m) ' min.'])
            
        end      

        % Find the closest match in a dictionary
        function [idx,min_cost,fit] = FindBestFittingAtom(Dictionary,Signal)
            cost = inf(size(Dictionary,2),1);
            for x=1:size(Dictionary,2)
                X = Dictionary(:,x);
                p = X\Signal;
                cost(x) = mean((Signal-X*p).^2);
            end    
            [min_cost,idx] = min(cost);
            p = Dictionary(:,idx)\Signal;
            fit = Dictionary(:,idx)*p;
        end

        function [idx,min_cost,fit] = FindBestFittingAtomBIC(Dictionary,Signal,ImplicitParameters)
            cost = inf(size(Dictionary,2),1);
            for x=1:size(Dictionary,2)
                X = Dictionary(:,x);
                p = X\Signal;
                cost(x) = log(mean((Signal-X*p).^2))+0.1*ImplicitParameters(x);
            end    
            [min_cost,idx] = min(cost);
            p = Dictionary(:,idx)\Signal;
            fit = Dictionary(:,idx)*p;
        end

        % Find the closest match in a dictionary
        function [sorted_idx,sorted_cost] = FindBestFittingAtoms(Dictionary,Signal)
            cost = zeros(size(Dictionary,2),1);
            p = lsqnonneg(double(Dictionary),double(Signal));
            %p = MRT_Library.DW_RegularizedDeconv(double(Dictionary),double(Signal),optimset('TolX',1e-2),0.1);
            % p = lasso(Dictionary,Signal,'Alpha',0.5,'Lambda',0.008);
            % if(any(~isfinite(p)) || sum(p ~= 0) == 0)
                % p = lasso(Dictionary,Signal,'Alpha',0.5,'Lambda',0.001);
            % end
            % p = pinv(Dictionary)*Signal;
            sig_r = Dictionary*p;
            for x=1:size(Dictionary,2)
                if(p(x) == 0)
                    continue 
                end
                pcopy = p;
                pcopy(x) = 0;
                cost(x) = mean((sig_r-Dictionary*pcopy).^2);
            end    
            [sorted_cost,sorted_idx] = sort(cost,'descend');
        end
    end
    
end

