%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef redrho_mod
    %--------------------------------------------------------------------------------------------------%
    % This module provides a function that calculates RHO when it needs to be reduced.
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net).
    %
    % Started: September 2021
    %
    % Last Modified: Monday, November 06, 2023 PM07:45:58
    %--------------------------------------------------------------------------------------------------%

    methods


        function rho = redrho(~, rho_in, rhoend)
            %--------------------------------------------------------------------------------------------------%
            % This function calculates RHO when it needs to be reduced.
            % The scheme is shared by UOBYQA, NEWUOA, BOBYQA, LINCOA. For COBYLA, Powell's code reduces RHO by
            % `RHO = HALF * RHO; IF (RHO <= 1.5_RP * RHOEND) RHO = RHOEND`, as specified in (11) of the COBYLA
            % paper. However, this scheme seems to work better, especially after we introduce DELTA.
            %--------------------------------------------------------------------------------------------------%
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();

            % Inputs

            % Outputs

            srname = "REDRHO";

            % Preconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(rho_in > rhoend && rhoend > 0, "RHO_IN > RHOEND > 0", srname);
            end

            %====================%
            % Calculation starts %
            %====================%

            rho_ratio = rho_in / rhoend;

            if rho_ratio > 250.0
                rho = consts_obj.TENTH * rho_in;
            elseif rho_ratio <= 16.0
                rho = rhoend;
            else
                rho = fortran.sqrt(rho_ratio) * rhoend; %rho = sqrt(rho_in * rhoend)
            end

            %====================%
            %  Calculation ends  %
            %====================%

            % Postconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(rho_in > rho && rho >= rhoend, "RHO_IN > RHO >= RHOEND", srname);
            end
        end


    end
end
