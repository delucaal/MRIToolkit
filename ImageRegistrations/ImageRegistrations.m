% Utilities to call Elastix / Transformix and to manage their installation.
% Elastix is configured through MRIToolkit.Elastix (see
% init/TemplateMRIToolkitDefineLocalVars.m) or installed automatically
% with ImageRegistrations.DownloadElastix().

%%%$ Included in MRIToolkit (https://github.com/delucaal/MRIToolkit) %%%
%%% Alberto De Luca - alberto@isi.uu.nl $%%%
%%% Distributed under the terms of LGPLv3  %%%

classdef ImageRegistrations < handle
    methods(Static)
        function elastix_cmd = BasicElastixCall()
            % Returns the shell command prefix to run Elastix, including
            % the library path and, on macOS/Linux, the number of threads
            % (OMP_NUM_THREADS, from the default parallel profile).
            % Requires MRIToolkit.Elastix to be configured.
            global MRIToolkit;
            if(isfield(MRIToolkit,'Elastix'))
                elastix_path = MRIToolkit.Elastix.Location;
                elastix_cmd = MRIToolkit.Elastix.ElastixCMD;
                if(~ispc)
                    N_THREADS = 8;
                    try
                        defaultProfile = parallel.defaultProfile();
                        myCluster = parcluster(defaultProfile);
                        N_THREADS = myCluster.numWorkers;
                    catch
                    end

                    if(~ismac)
                        elastix_cmd = ['LD_LIBRARY_PATH=' elastix_path ' ' elastix_cmd];
                    else
                        elastix_cmd = ['DYLD_LIBRARY_PATH=' elastix_path ' ' elastix_cmd];
                    end
                    elastix_cmd = ['OMP_NUM_THREADS=' num2str(N_THREADS) ' '  elastix_cmd];
                end
            end
        end

        function transformix_cmd = BasicTransformixCall()
            % Returns the shell command prefix to run Transformix, as
            % BasicElastixCall does for Elastix.
            global MRIToolkit;
            if(isfield(MRIToolkit,'Elastix'))
                elastix_path = MRIToolkit.Elastix.Location;
                transformix_cmd = MRIToolkit.Elastix.TransformixCMD;
                if(~ispc)
                    N_THREADS = 8;
                    try
                        defaultProfile = parallel.defaultProfile();
                        myCluster = parcluster(defaultProfile);
                        N_THREADS = myCluster.numWorkers;
                    catch
                    end

                    if(~ismac)
                        transformix_cmd = ['LD_LIBRARY_PATH=' elastix_path ' ' transformix_cmd];
                    else
                        transformix_cmd = ['DYLD_LIBRARY_PATH=' elastix_path ' ' transformix_cmd];
                    end
                    transformix_cmd = ['OMP_NUM_THREADS=' num2str(N_THREADS) ' '  transformix_cmd];
                end
            end
        end

        function TransfPar = ElastixRotationMatrix(elastix_transform_file)
            % Reads the parameters of an Elastix AffineDTI transform file
            % (e.g. TransformParameters.0.txt) and returns them as a 4x3
            % matrix, with the first two axes swapped to match the
            % MRIToolkit convention:
            %   row 1: rotations (degrees)
            %   row 2: translations
            %   row 3: scaling
            %   row 4: shear
            % Returns [] if the file does not exist; missing values are 0.
            TransfPar = [];
            
            if(exist(elastix_transform_file,"file") < 1)
                disp('Cannot find the specified file')
                return
            end

            f = fopen(elastix_transform_file,'rt');
            
            parameters = {};
            while(feof(f) == false)
                l = fgetl(f);
                if(contains(l,'(TransformParameters'))
                    l = strrep(l,'(','');
                    l = strrep(l,')','');
                    parameters = strsplit(l);
                    parameters = parameters(2:end);
                    break
                end
            end
            
            fclose(f);
            
            TransfPar = [
                str2double(parameters{2})*(180/pi) str2double(parameters{1})*(180/pi) str2double(parameters{3})*(180/pi);
                str2double(parameters{11}) str2double(parameters{10}) str2double(parameters{12});
                str2double(parameters{8}) str2double(parameters{7}) str2double(parameters{9});
                str2double(parameters{5})  str2double(parameters{4}) str2double(parameters{6})
            ];
            TransfPar(isnan(TransfPar)) = 0;
        end

        function DownloadElastix()
            % Downloads Elastix 5.1.0 for the current platform from the
            % official GitHub release, extracts it to ThirdParty/Elastix
            % and saves its location in the local MRIToolkit settings, so
            % that no manual configuration is needed.
            global MRIToolkit;
            download_url = '';
            if(ispc)
                download_url = 'https://github.com/SuperElastix/elastix/releases/download/5.1.0/elastix-5.1.0-win64.zip';
            elseif(ismac)
                download_url = 'https://github.com/SuperElastix/elastix/releases/download/5.1.0/elastix-5.1.0-mac.zip';
            elseif(isunix)
                download_url = 'https://github.com/SuperElastix/elastix/releases/download/5.1.0/elastix-5.1.0-linux.zip';
            end
            dest_folder = [];
            if(isempty(dest_folder))
                dest_folder = fullfile(MRIToolkit.RootFolder,'ThirdParty');
            end
            urlwrite (download_url, fullfile(dest_folder,'Elastix.zip'));
            unzip(fullfile(dest_folder,'Elastix.zip'),fullfile(dest_folder,'Elastix'));
            delete(fullfile(dest_folder,'Elastix.zip'));
            if(ismac || isunix)
                system(['mv ' fullfile(dest_folder,'Elastix','bin','*') ' ' fullfile(dest_folder,'Elastix')]);
                system(['mv ' fullfile(dest_folder,'Elastix','lib','*') ' ' fullfile(dest_folder,'Elastix')]);
                system(['chmod +x ' fullfile(dest_folder,'Elastix','elastix')]);
                system(['chmod +x ' fullfile(dest_folder,'Elastix','transformix')]);
            end

            MRIToolkitGetSetVars('MRIToolkit.Elastix.Location',fullfile(dest_folder,'Elastix'));
            MRIToolkit.Elastix.Location = fullfile(dest_folder,'Elastix');
            MRIToolkit.Elastix.ElastixCMD = fullfile(MRIToolkit.Elastix.Location,'elastix');
            MRIToolkit.Elastix.TransformixCMD = fullfile(MRIToolkit.Elastix.Location,'transformix');            
        end

    end
end