function coptions = mrtd_parse_options(tool_name, args, known_options)
%MRTD_PARSE_OPTIONS Normalize and validate the arguments of a command line tool.
%
%   coptions = mrtd_parse_options(tool_name, args, known_options)
%
%   args is the varargin of the calling tool. Tools can be called either
%   with separate arguments (tool('-nii','file.nii',...)) or with a single
%   cell array of arguments, as done by the pi1c dispatcher. Both forms are
%   returned as a flat cell array of '-name', value pairs.
%
%   known_options is a cell array of accepted option names (e.g. {'-nii',
%   '-out'}). A warning is issued for any option not in this list, so that
%   misspelled or unsupported options are not silently ignored.

%%%$ Included in MRIToolkit (https://github.com/delucaal/MRIToolkit) %%%
%%% Alberto De Luca - alberto@isi.uu.nl $%%%
%%% Distributed under the terms of LGPLv3  %%%

coptions = args;
if(isscalar(args) && iscell(args{1}))
    coptions = args{1};
end

if(nargin < 3 || isempty(coptions) || isempty(coptions{1}))
    return
end

for ij=1:2:numel(coptions)
    name = coptions{ij};
    if(ischar(name) && strcmpi(name,'-help'))
        continue
    end
    if(~ischar(name) || ~any(strcmpi(name,known_options)))
        if(ischar(name))
            name_str = name;
        else
            name_str = '(non-text argument)';
        end
        warning('MRIToolkit:UnknownOption','%s: unknown option "%s" will be ignored. Run "%s -help" for the list of options.',...
            tool_name, name_str, tool_name);
    end
end

if(mod(numel(coptions),2) ~= 0 && ~(isscalar(coptions) && strcmpi(coptions{1},'-help')))
    warning('MRIToolkit:MissingValue','%s: the last option "%s" has no value.',...
        tool_name, char(string(coptions{end})));
end

end
