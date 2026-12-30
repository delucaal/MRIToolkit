function mrtd_print_help(tool_name)
%MRTD_PRINT_HELP Print the usage of an MRIToolkit command line tool.
%
%   mrtd_print_help(tool_name) prints the help block at the top of
%   tool_name.m. The help block is the single source of documentation for
%   each tool: it is shown by "help tool_name", by "tool_name -help" and
%   is used by mrtd_make_readme to generate CommandLine/Readme.md.
%
%   Compiled (deployed) applications do not include comments, so in that
%   case the online documentation is referenced instead.

%%%$ Included in MRIToolkit (https://github.com/delucaal/MRIToolkit) %%%
%%% Alberto De Luca - alberto@isi.uu.nl $%%%
%%% Distributed under the terms of LGPLv3  %%%

if(isdeployed)
    fprintf('%s\nSee https://github.com/delucaal/MRIToolkit/blob/master/CommandLine/Readme.md#%s for usage.\n',...
        tool_name, tool_name);
else
    fprintf('%s', help(tool_name));
end

end
