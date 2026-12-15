%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef ratio_mod
    %--------------------------------------------------------------------------------------------------%
    % This module calculates the reduction ratio for trust-region methods.
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net).
    %
    % Started: September 2021
    %
    % Last Modified: Sunday, December 11, 2022 AM01:29:35
    %--------------------------------------------------------------------------------------------------%

    methods


        function ratio = redrat(~, ared, pred, rshrink)
            %--------------------------------------------------------------------------------------------------%
            % This function evaluates the reduction ratio of a trust-region step, handling Inf/NaN properly.
            %--------------------------------------------------------------------------------------------------%
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();

            % When RATIO <= RSHRINK, DELTA will be shrunk.


            srname = "REDRAT";

            if consts_obj.DEBUGGING
                debug_obj.assert(rshrink >= 0, "RSHRINK >= 0", srname);
            end

            if isnan(ared)
                % This should not happen in unconstrained problems due to the moderated extreme barrier.
                ratio = -realmax;
            elseif isnan(pred) || pred <= 0
                % The trust-region subproblem solver fails in this rare case. Instead of terminating as Powell's
                % original code does, we set RATIO as follows so that the solver may continue to progress.
                if ared > 0
                    % The trial point will be accepted, but the trust-region radius will be shrunk if RSHRINK>0.
                    ratio = 0.5 * rshrink;
                else
                    % Set ratio to a large negative number to signify a bad trust-region step, so that the
                    % solver will check whether to take a geometry step or reduce RHO.
                    ratio = -realmax;
                end
            elseif pred == Inf && ared == Inf
                ratio = 1.0; % ARED/PRED = NaN if calculated directly.
            elseif pred == Inf && ared == -Inf
                ratio = -realmax; % ARED/PRED = NaN if calculated directly.
            else
                ratio = ared / pred;
            end

            if consts_obj.DEBUGGING
                debug_obj.assert(~isnan(ratio), "RATIO is not NaN", srname);
            end

        end


    end
end
