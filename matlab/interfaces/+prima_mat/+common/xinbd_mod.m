%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef xinbd_mod

    methods


        function x = xinbd(~, xbase, step, xl, xu, sl, su)
            %--------------------------------------------------------------------------------------------------%
            % This function sets X to XBASE + STEP, paying careful attention to the following bounds.
            % 1. XBASE is a point between XL and XU (guaranteed);
            % 2. STEP is a step between SL and SU (may be with rounding errors);
            % 3. SL = XL - XBASE, SU = XU - XBASE;
            % 4. X should be between XL and XU.
            %--------------------------------------------------------------------------------------------------%
            % Common modules
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            linalg_obj = prima_mat.common.linalg_mod();
            infnan_obj = prima_mat.common.infnan_mod();


            % Inputs

            % Outputs

            % Local variables
            srname = "XINBD";

            % Sizes
            n = numel(xbase);

            % Preconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(all(infnan_obj.is_finite_sp(xbase), 'all'), ...
                                 "SIZE(XBASE) == N, XBASE is finite", srname);
                debug_obj.assert(numel(xl) == n && numel(xu) == n, "SIZE(XL) == N == SIZE(XU)", ...
                                 srname);
                debug_obj.assert(all(xbase >= xl & xbase <= xu, 'all'), "XL <= XBASE <= XU", ...
                                 srname);
                debug_obj.assert(numel(sl) == n && numel(su) == n, "SIZE(SL) == N == SIZE(SU)", ...
                                 srname);
                debug_obj.assert(all(step ...
                                     + 100.0 * consts_obj.EPS * max(consts_obj.ONE, abs(step)) ...
                                     >= sl ...
                                     & step ...
                                       - 100.0 * consts_obj.EPS * max(consts_obj.ONE, abs(step)) ...
                                       <= su, 'all'), "SL <= STEP <= SU", srname);
            end

            %====================%
            % Calculation starts %
            %====================%

            s = max(sl, min(su, step));
            x = max(xl, min(xu, xbase + s));
            x(linalg_obj.trueloc(s <= sl)) = xl(linalg_obj.trueloc(s <= sl));
            x(linalg_obj.trueloc(s >= su)) = xu(linalg_obj.trueloc(s >= su));

            %====================%
            %  Calculation ends  %
            %====================%

            if consts_obj.DEBUGGING
                debug_obj.assert(numel(x) == n && all(x >= xl & x <= xu, 'all'), ...
                                 "SIZE(X) == N, XL <= X <= XU", srname);
                debug_obj.assert(all(x <= xl | step > sl, 'all'), "X == XL if STEP <= SL", srname);
                debug_obj.assert(all(x >= xu | step < su, 'all'), "X == XU if STEP >= SU", srname);
            end

        end


    end
end
