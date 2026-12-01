%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef huge_mod
    %--------------------------------------------------------------------------------------------------%
    % This module provides a function that returns HUGE(X). See infnan.f90 for more comments.
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net).
    %
    % Started: July 2020.
    %
    % Last Modified: Tuesday, February 27, 2024 PM11:02:29
    %--------------------------------------------------------------------------------------------------%

    methods
        function varargout = huge_value(obj, varargin)
            if numel(varargin) == 1
                [varargout{1:nargout}] = obj.huge_value_sp();
            elseif numel(varargin) == 1
                [varargout{1:nargout}] = obj.huge_value_dp();
            else
                [varargout{1:nargout}] = obj.huge_value_qp();
            end
        end


        function y = huge_value_sp(~)
            y = realmax;
        end

        function y = huge_value_dp(~)
            y = realmax;
        end


        function y = huge_value_qp(~)
            y = realmax;
        end

    end
end
