%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef update_lincoa_mod
    %--------------------------------------------------------------------------------------------------%
    % This module provides subroutines concerning the updates when XPT(:, KNEW) becomes XNEW = XOPT + D.
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net) based on Powell's LINCOA code.
    %
    % Dedicated to the late Professor M. J. D. Powell FRS (1936--2015).
    %
    % Started: February 2022
    %
    % Last Modified: Friday, March 15, 2024 PM03:35:14
    %--------------------------------------------------------------------------------------------------%

    methods


        function [kopt, fval, xpt] = updatexf(~, knew, ximproved, f, xnew, kopt, fval, xpt)
            %--------------------------------------------------------------------------------------------------%
            % This subroutine updates [XPT, FVAL, KOPT] so that XPT(:, KNEW) is updated to XNEW.
            %--------------------------------------------------------------------------------------------------%

            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();




            srname = "UPDATEXF";

            n = size(xpt, 1);
            npt = size(xpt, 2);

            if consts_obj.DEBUGGING
                debug_obj.assert(n >= 1 && npt >= n + 2, "N >= 1, NPT >= N + 2", srname);
                debug_obj.assert(knew >= 0 && knew <= npt, "0 <= KNEW <= NPT", srname);
                debug_obj.assert(kopt >= 1 && kopt <= npt, "1 <= KOPT <= NPT", srname);
                debug_obj.assert(knew >= 1 || ~ximproved, "KNEW >= 1 unless X is not improved", ...
                                 srname);
                debug_obj.assert(knew ~= kopt || ximproved, "KNEW /= KOPT unless X is improved", ...
                                 srname);
                debug_obj.assert(numel(xnew) == n && all(isfinite(xnew), 'all'), ...
                                 "SIZE(XNEW) == N, XNEW is finite", srname);
                debug_obj.assert(~(isnan(f) || f == Inf), "F is not NaN or +Inf", srname);
                debug_obj.assert(all(isfinite(xpt), 'all'), "XPT is finite", srname);
                debug_obj.assert(numel(fval) == npt && ~any(isnan(fval) | fval == Inf, 'all'), ...
                                 "SIZE(FVAL) == NPT and FVAL is not NaN or +Inf", srname);
            end

            % Do essentially nothing when KNEW is 0. This can only happen after a trust-region step.
            if knew <= 0 % KNEW < 0 is impossible if the input is correct.
                return
            end

            xpt(:, knew) = xnew;
            fval(knew) = f;

            if ximproved
                kopt = knew;
            end

            if consts_obj.DEBUGGING
                debug_obj.assert(size(xpt, 1) == n && size(xpt, 2) == npt ...
                                 && all(isfinite(xpt), 'all'), ...
                                 "SIZE(XPT) == [N, NPT], XPT is finite", srname);
                debug_obj.assert(kopt >= 1 && kopt <= npt, "1 <= KOPT <= NPT", srname);
            end

        end


        function [gopt, hq, pq] = ...
                updateq(~, idz, knew, ximproved, bmat, d, moderr, xdrop, xosav, xpt, zmat, gopt, ...
                        hq, pq)
            %--------------------------------------------------------------------------------------------------%
            % This subroutine updates GOPT, HQ, and PQ when XPT(:, KNEW) changes from XDROP to XNEW = XOSAV + D,
            % where XOSAV is the unupdated XOPT, namely the XOPT before UPDATEXF is called.
            % See Section 4 of the NEWUOA paper and that of the BOBYQA paper (there is no LINCOA paper).
            % N.B.:
            % XNEW is encoded in [BMAT, ZMAT, IDZ] after UPDATEH being called, and it also equals XPT(:, KNEW)
            % after UPDATEXF being called. Indeed, we only need BMAT(:, KNEW) instead of the entire matrix.
            %--------------------------------------------------------------------------------------------------%

            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            linalg_obj = prima_mat.common.linalg_mod();
            powalg_obj = prima_mat.common.powalg_mod();




            srname = "UPDATEQ";
            pqinc = NaN(size(pq));

            n = numel(gopt);
            npt = numel(pq);

            if consts_obj.DEBUGGING
                debug_obj.assert(n >= 1 && npt >= n + 2, "N >= 1, NPT >= N + 2", srname);
                debug_obj.assert(idz >= 1 && idz <= size(zmat, 2) + 1, ...
                                 "1 <= IDZ <= SIZE(ZMAT, 2) + 1", srname);
                debug_obj.assert(knew >= 0 && knew <= npt, "0 <= KNEW <= NPT", srname);
                debug_obj.assert(knew >= 1 || ~ximproved, "KNEW >= 1 unless X is not improved", ...
                                 srname);
                debug_obj.assert(numel(xdrop) == n && all(isfinite(xdrop), 'all'), ...
                                 "SIZE(XDROP) == N, XDROP is finite", srname);
                debug_obj.assert(numel(xosav) == n && all(isfinite(xosav), 'all'), ...
                                 "SIZE(XOSAV) == N, XOSAV is finite", srname);
                debug_obj.assert(size(bmat, 1) == n && size(bmat, 2) == npt + n, ...
                                 "SIZE(BMAT)==[N, NPT+N]", srname);
                debug_obj.assert(linalg_obj.issymmetric(bmat(:, npt + 1:npt + n)), ...
                                 "BMAT(:, NPT+1:NPT+N) is symmetric", srname);
                debug_obj.assert(size(zmat, 1) == npt && size(zmat, 2) == npt - n - 1, ...
                                 "SIZE(ZMAT) == [NPT, NPT - N - 1]", srname);
                debug_obj.assert(all(isfinite(xpt), 'all'), "XPT is finite", srname);
                debug_obj.assert(size(hq, 1) == n && linalg_obj.issymmetric(hq), ...
                                 "HQ is an NxN symmetric matrix", srname);
            end

            % Do nothing when KNEW is 0. This can only happen after a trust-region step.
            if knew <= 0 % KNEW < 0 is impossible if the input is correct.
                return
            end

            % The unupdated model corresponding to [GOPT, HQ, PQ] interpolates F at all points in XPT except for
            % XNEW. The error is MODERR = [F(XNEW)-F(XOPT)] - [Q(XNEW)-Q(XOPT)].

            % Absorb PQ(KNEW)*XDROP*XDROP^T into the explicit part of the Hessian.
            % Implement R1UPDATE properly so that it ensures that HQ is symmetric.
            hq = linalg_obj.r1_sym(hq, pq(knew), xdrop);
            pq(knew) = 0.0;

            % Update the implicit part of the Hessian.
            pqinc(:) = moderr * powalg_obj.omega_col(idz, zmat, knew);
            pq = pq + pqinc;

            % Update the gradient, which needs the updated XPT.
            gopt = gopt + moderr * bmat(:, knew) + powalg_obj.hess_mul(xosav, xpt, pqinc);

            % Further update GOPT if XIMPROVED is TRUE, as XOPT changes from XOSAV to XNEW = XOSAV + D.
            if ximproved
                gopt = gopt + powalg_obj.hess_mul(d, xpt, pq, 'hq', hq);
            end

            if consts_obj.DEBUGGING
                debug_obj.assert(numel(gopt) == n, "SIZE(GOPT) = N", srname);
                debug_obj.assert(size(hq, 1) == n && linalg_obj.issymmetric(hq), ...
                                 "HQ is an NxN symmetric matrix", srname);
                debug_obj.assert(numel(pq) == npt, "SIZE(PQ) = NPT", srname);
            end

        end


        function [qalt_better, gopt, pq, hq, galt, pqalt] = ...
                tryqalt(~, idz, bmat, fval, xopt, xpt, zmat, qalt_better, gopt, pq, hq, galt, pqalt)
            %--------------------------------------------------------------------------------------------------%
            % This subroutine tests whether to replace Q by the alternative model, namely the model that
            % minimizes the F-norm of the Hessian subject to the interpolation conditions. It first calculates
            % the alternative model represented by [GALT, PQALT], and sets [GOPT, PQ, HQ] = [GALT, PQALT, 0]
            % if the recent few (three) alternative models are more accurate in predicting the function value of
            % XOPT + D, i.e., if ALL(QALT_BETTER) = TRUE.
            %--------------------------------------------------------------------------------------------------%
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            linalg_obj = prima_mat.common.linalg_mod();
            powalg_obj = prima_mat.common.powalg_mod();



            % In-outptuts


            srname = "TRYQALT";

            n = size(xpt, 1);
            npt = size(xpt, 2);

            if consts_obj.DEBUGGING
                debug_obj.assert(n >= 1 && npt >= n + 2, "N >= 1, NPT >= N + 2", srname);
                debug_obj.assert(idz >= 1 && idz <= size(zmat, 2) + 1, ...
                                 "1 <= IDZ <= SIZE(ZMAT, 2) + 1", srname);
                debug_obj.assert(numel(xopt) == n && all(isfinite(xopt), 'all'), ...
                                 "SIZE(XOPT) == N, XOPT is finite", srname);
                debug_obj.assert(all(isfinite(xpt), 'all'), "XPT is finite", srname);
                debug_obj.assert(numel(fval) == npt && ~any(isnan(fval) | fval == Inf, 'all'), ...
                                 "SIZE(FVAL) == NPT and FVAL is not NaN or +Inf", srname);
                debug_obj.assert(size(bmat, 1) == n && size(bmat, 2) == npt + n, ...
                                 "SIZE(BMAT)==[N, NPT+N]", srname);
                debug_obj.assert(linalg_obj.issymmetric(bmat(:, npt + 1:npt + n)), ...
                                 "BMAT(:, NPT+1:NPT+N) is symmetric", srname);
                debug_obj.assert(size(zmat, 1) == npt && size(zmat, 2) == npt - n - 1, ...
                                 "SIZE(ZMAT) == [NPT, NPT - N - 1]", srname);
                debug_obj.assert(numel(gopt) == n, "SIZE(GOPT) = N", srname);
                debug_obj.assert(size(hq, 1) == n && linalg_obj.issymmetric(hq), ...
                                 "HQ is an NxN symmetric matrix", srname);
                debug_obj.assert(numel(pq) == npt, "SIZE(PQ) = NPT", srname);
                debug_obj.assert(numel(galt) == n, "SIZE(GALT) = N", srname);
                debug_obj.assert(numel(pqalt) == npt, "SIZE(PQALT) = NPT", srname);
            end

            % Establish the alternative model, which is the least Frobenius norm interpolant.
            pqalt = powalg_obj.omega_mul(idz, zmat, fval);
            galt = ...
                linalg_obj.matprod21(bmat(:, 1:npt), fval) + powalg_obj.hess_mul(xopt, xpt, pqalt);

            % Replace the current model with the alternative model if ALL(QALT_BETTER) = TRUE, i.e., the
            % recent few alternative models are more accurate in predicting the function value of XOPT + D.
            if all(qalt_better, 'all')
                pq = pqalt;
                hq(:) = 0.0;
                gopt = galt;
                qalt_better(:) = false;
            end

            if consts_obj.DEBUGGING
                debug_obj.assert(numel(gopt) == n, "SIZE(GOPT) = N", srname);
                debug_obj.assert(size(hq, 1) == n && linalg_obj.issymmetric(hq), ...
                                 "HQ is an NxN symmetric matrix", srname);
                debug_obj.assert(numel(pq) == npt, "SIZE(PQ) = NPT", srname);
                debug_obj.assert(numel(galt) == n, "SIZE(GALT) = N", srname);
                debug_obj.assert(numel(pqalt) == npt, "SIZE(PQALT) = NPT", srname);
            end

        end


        function rescon = updateres(~, ximproved, amat, b, delta, dnorm, xopt, rescon)
            %--------------------------------------------------------------------------------------------------%
            % This subroutine updates RESCON when XOPT has been updated by a step D.
            % RESCON holds information about the constraint residuals at the current trust region center XOPT.
            % 1. If if B(J) - AMAT(:, J)^T*XOPT <= DELTA, then RESCON(J) = B(J) - AMAT(:, J)^T*XOPT. Note that
            % RESCON >= 0 in this case, because the algorithm keeps XOPT to be feasible.
            % 2. Otherwise, RESCON(J) is a negative value that B(J) - AMAT(:, J)^T*XOPT >= |RESCON(J)| >= DELTA.
            % RESCON can be updated without calculating the constraints that are far from being active, so that
            % we only need to evaluate the constraints that are nearly active.
            %--------------------------------------------------------------------------------------------------%

            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            linalg_obj = prima_mat.common.linalg_mod();


            % Norm of D
            % XOPT(N); the updated value of XOPT


            srname = "UPDATERES";
            ax = NaN(size(b));

            m = numel(b);
            n = numel(xopt);

            if consts_obj.DEBUGGING
                debug_obj.assert(size(amat, 1) == n && size(amat, 2) == m, ...
                                 "SIZE(AMAT) == [N, M]", srname);
                debug_obj.assert(delta > 0, "DELTA > 0", srname);
                debug_obj.assert(dnorm > 0, "DNORM > 0", srname);
                debug_obj.assert(all(isfinite(xopt), 'all'), "XOPT is finite", srname);
                debug_obj.assert(numel(rescon) == m, "SIZE(RESCON) == M", srname);
                % Zaikun 20221115: The following cannot pass?! Is it due to the update of DELTA? Did we
                % misunderstand Powell's definition of RESCON?
                %call assert(all((rescon >= 0 .and. rescon <= delta) .or. rescon <= -delta), &
                %    & '0 <= RESCON <= DELTA or RESCON <= -DELTA', srname)
            end

            % Zaikun 20221115: Currently, UPDATERES does not update RESCON unless XIMPROVED is TRUE. Shouldn't
            % we do it whenever DELTA is updated? Have we MISUNDERSTOOD RESCON?
            if ~ximproved
                return
            end

            mask = abs(rescon) < dnorm + delta;
            ax(linalg_obj.trueloc(mask)) = ...
                linalg_obj.matprod12(xopt, amat(:, linalg_obj.trueloc(mask)));
            mask00 = mask;
            mask01 = ~mask00;
            rescon(mask00) = max(b(mask00) - ax(mask00), 0.0);
            rescon(mask01) = min(-abs(rescon(mask01)) + dnorm, -delta);
            rescon(linalg_obj.trueloc(rescon >= delta)) = ...
                -rescon(linalg_obj.trueloc(rescon >= delta));

            if consts_obj.DEBUGGING
                debug_obj.assert(numel(rescon) == m, "SIZE(RESCON) == M", srname);
                %call assert(all((rescon >= 0 .and. rescon <= delta) .or. rescon <= -delta), &
                %    & '0 <= RESCON <= DELTA or RESCON <= -DELTA', srname)
            end
        end


    end
end
