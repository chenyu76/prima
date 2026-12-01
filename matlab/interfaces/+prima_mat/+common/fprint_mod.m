%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef fprint_mod
    %--------------------------------------------------------------------------------------------------%
    % This module provides a subroutine that prints a string to STDOUT, STDERR, or a normal file.
    %
    % N.B.: When interfacing the code with MATLAB, this module needs to be revised to use the MATLAB
    % MEX function mexPrintf instead of WRITE. This is because the Fortran WRITE cannot write to the
    % STDOUT when the code is interfaced with MATLAB, since the STDOUT is hijacked by MEX. See
    % https://stackoverflow.com/questions/26271154/how-can-i-make-a-mex-function-printf-while-its-running
    % https://www.mathworks.com/matlabcentral/answers/132527-in-mex-files-where-does-output-to-stdout-and-stderr-go
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net) based on Powell's code and papers.
    %
    % Started: July 2020
    %
    % Last Modified: Sunday, May 21, 2023 AM01:29:25
    %--------------------------------------------------------------------------------------------------%

    methods


        function fprint(~, string_custom, varargin)
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            string_obj = prima_mat.common.string_mod();

            % Inputs

            % Local variables
            newline_custom = newline;
            srname = "FPRINT";
            fexist = false;

            % Preconditions
            ipObj = inputParser();
            addParameter(ipObj, 'funit', NaN);
            addParameter(ipObj, 'fname', "");
            addParameter(ipObj, 'faction', "");
            parse(ipObj, varargin{:});
            funit = ipObj.Results.funit;
            fname = ipObj.Results.fname;
            faction = ipObj.Results.faction;
            if consts_obj.DEBUGGING
                if ~ismember('funit', ipObj.UsingDefaults)
                    debug_obj.assert(funit ~= consts_obj.STDIN, "The file unit is not STDIN", ...
                                     srname);
                    if ~ismember('fname', ipObj.UsingDefaults)
                        debug_obj.assert((strlength(fname) == 0) ...
                                         == (funit == consts_obj.STDOUT ...
                                             || funit == consts_obj.STDERR), ...
                                         "The file name is empty if and only if the file unit is either STDOUT or STDERR", ...
                                         srname);
                    end
                end
                if ~ismember('faction', ipObj.UsingDefaults)
                    debug_obj.assert(faction == "write" || faction == "w" || faction == "append" ...
                                     || faction == "a", ...
                                     "FACTION is either ""write (w)"" or ""append (a)""", srname);
                end
            end

            %====================%
            % Calculation starts %
            %====================%

            % Decide the file storage unit.
            if ismember('funit', ipObj.UsingDefaults)
                if ismember('fname', ipObj.UsingDefaults)
                    funit_loc = consts_obj.STDOUT; % Print the message to the standard out.
                else
                    funit_loc = -1; % This value will not be used.
                end
            else
                funit_loc = funit;
            end

            % Decide the file name.
            if ~ismember('fname', ipObj.UsingDefaults)
                fname_loc = fname;
            elseif funit_loc ~= consts_obj.STDOUT && funit_loc ~= consts_obj.STDERR
                fname_loc = "fort." + string_obj.int2str(funit_loc);
            else
                fname_loc = "";
            end

            if consts_obj.DEBUGGING
                debug_obj.assert((strlength(fname_loc) == 0) ...
                                 == (funit_loc == consts_obj.STDOUT ...
                                     || funit_loc == consts_obj.STDERR), ...
                                 "The file name is empty if and only if the file unit is either STDOUT or STDERR", ...
                                 srname);
            end

            % Open the file if necessary.
            iostat = 0;
            if strlength(fname_loc) > 0
                % Decide the position for OPEN. This is the only place where FACTION is used.
                if ~ismember('faction', ipObj.UsingDefaults)
                    switch faction
                    case {"write", "w"}
                    case {"append", "a"}
                    otherwise
                        debug_obj.warning(srname, "Unknown file action """ + faction + """");
                    end
                end
                % Check whether the file is already existing.
                inquire('file', fname_loc, 'exist', fexist);
                fortran.merge('tsource', "old", 'fsource', "new", 'mask', fexist);
                % Open the file.
                funit_loc = fopen(fname_loc, 'w');
                if iostat ~= 0
                    debug_obj.warning(srname, "Failed to open file " + fname_loc);
                    return
                end
            end

            % Print the string.
            % N.B.: `WRITE (FUNIT_LOC, '(A)') STRING` would do what we want, but it causes "Buffer overflow on
            % output" if string is long. This did occur with NAG Fortran Compiler R7.1(Hanzomon) Build 7122.
            % To avoid this problem, we print the string line by line, separated by newlines.
            i = 1;
            j = ...
                fortran.index(string_custom, ...
                              newline_custom); % Index of the first newline in the string.
            slen = strlength(string_custom);
            while j >= i % J < I: No more newline in the string.
                format_value = extractBetween(string_custom, i, j - 1);
                fortran.format('write', '(A)', {format_value}, ...
                               reshape({'character'; 1; strlength(format_value)}, 1, 3), ...
                               funit_loc); % Print the string before the current newline.
                i = j + 1; % Index of the character after the current newline.
                j = ...
                    i + fortran.index(extractBetween(string_custom, i, slen), newline_custom) ...
                    - 1; % Index of the next newline.
            end
            if extractBetween(string_custom, i, slen) ...
               ~= "" % Print the string after the last newline.
                format_value = extractBetween(string_custom, i, slen);
                fortran.format('write', '(A)', {format_value}, ...
                               reshape({'character'; 1; strlength(format_value)}, 1, 3), funit_loc);
            end

            % Close the file if necessary.
            if strlength(fname_loc) > 0 && iostat == 0
                fclose(funit_loc);
            end

            %====================%
            %  Calculation ends  %
            %====================%
        end


    end
end
