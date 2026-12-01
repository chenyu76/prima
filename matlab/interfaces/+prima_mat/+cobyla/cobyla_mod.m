%------------------------------------------------------------------------------------------------%
% This file is part of the PRIMA package translated from Fortran by UNTITLED on 2026-12. The     %
% translation is based on the Fortran version at https://libprima.net with git commit 1d76fb88.  %
% The translated code is supposed to be human readable. However, note that the comments are      %
% copied directly from the Fortran code and may not correspond to the translated code precisely. %
%                                                                                                %
% UNTITLED is a Fortran-to-Matlab translator by CHEN Yu and ZHANG Zaikun. Check                  %
% https://github.com/chenyu76/UNTITLED for more information about the translator.                %
%------------------------------------------------------------------------------------------------%
classdef cobyla_mod
    %--------------------------------------------------------------------------------------------------%
    % COBYLA_MOD is a module providing the reference implementation of of Powell's COBYLA algorithm in
    %
    % M. J. D. Powell, A direct search optimization method that models the objective and constraint
    % functions by linear interpolation, In Advances in Optimization and Numerical Analysis, eds. S.
    % Gomez and J. P. Hennart, pages 51--67, Springer Verlag, Dordrecht, Netherlands, 1994
    %
    % COBYLA approximately solves
    %
    %   min F(X) subject to NLCONSTR(X) <= 0, Aineq*X <= Bineq, Aeq*x = Beq, XL <= X <= XU,
    %
    % where X is a vector of variables that has N components, F is a real-valued objective function, and
    % NLCONSTR(X) is an M_NLCON-dimensional vector-valued mapping representing the nonlinear constraints,
    % Aineq is an Mineq-by-N matrix, Bineq is an Mineq-dimensional real vector, Aeq is an Meq-by-N
    % matrix, Beq is an Meq-dimensional real vector, XL is an N-dimensional real vector, and XU is an
    % N-dimensional real vector.
    %
    % The algorithm employs linear approximations to the objective and nonlinear constraint functions,
    % the approximations being formed by linear interpolation at N + 1 points in the space of the
    % variables. We regard these interpolation points as vertices of a simplex. The parameter RHO
    % controls the size of the simplex and it is reduced automatically from RHOBEG to RHOEND. For each
    % RHO the subroutine tries to achieve a good vector of variables for the current size, and then RHO
    % is reduced until the value RHOEND is reached. Therefore RHOBEG and RHOEND should be set to
    % reasonable initial changes to and the required accuracy in the variables respectively, but this
    % accuracy should be viewed as a subject for experimentation because it is not guaranteed. The
    % subroutine has an advantage over many of its competitors, however, which is that it treats each
    % constraint individually when calculating a change to the variables, instead of lumping the
    % constraints together into a single penalty function. The name of the subroutine is derived from
    % the phrase Constrained Optimization BY Linear Approximations.
    %
    % N.B.:
    % 1. In Powell's implementation, the constraints are in the form of CONSTR(X) >= 0, whereas we
    % consider CONSTR(X) <= 0, where CONSTR is a vector-valued function that wraps all constraints.
    % 2. Powell's implementation does not deal with bound and linear constraints explicitly, but we do.
    % 3. Our formulation of constraints is consistent with FMINCON of MATLAB.
    %
    % Coded by Zaikun ZHANG (www.zhangzk.net) based on the COBYLA paper and Powell's code, with
    % modernization, bug fixes, and improvements.
    %
    % Dedicated to the late Professor M. J. D. Powell FRS (1936--2015).
    %
    % Started: July 2021
    %
    % Last Modified: Tue 16 Sep 2025 12:35:02 PM CST
    %--------------------------------------------------------------------------------------------------%

    methods


        function [x, f_loc, cstrv_loc, nlconstr, nf_loc, xhist, fhist, chist, nlchist, ...
                  info_loc] = ...
                cobyla(obj, calcfc, m_nlcon, x, varargin)
            %--------------------------------------------------------------------------------------------------%
            % Among all the arguments, only CALCFC, M_NLCON, and X are obligatory. The others are OPTIONAL and
            % you can neglect them unless you are familiar with the algorithm. Any unspecified optional input
            % will take the default value detailed below. For instance, we may invoke the solver as follows.
            %
            % % First define CALCFC, M_NLCON, and X, and then do the following.
            % call cobyla(calcfc, m_nlcon, x, f, cstrv)
            %
            % or
            %
            % % First define CALCFC, M_NLCON, X, Aineq, and Bineq, and then do the following.
            % call cobyla(calcfc, m_nlcon, x, f, cstrv, Aineq = Aineq, bineq = bineq, rhobeg = 1.0D0, rhoend = 1.0D-6)
            %
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % % IMPORTANT NOTICE: The user must set M_NLCON correctly to the number of nonlinear constraints,
            % % namely the size of NLCONSTR introduced below. Set it to 0 if there is no nonlinear constraint.
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %
            % See examples/cobyla_exmp.f90 for a concrete example.
            %
            % A detailed introduction to the arguments is as follows.
            % N.B.: RP and IK are defined in the module CONSTS_MOD. See consts.F90 under the directory named
            % "common". By default, RP = kind(0.0D0) and IK = kind(0), with REAL(RP) being the double-precision
            % real, and INTEGER(IK) being the default integer. For ADVANCED USERS, RP and IK can be defined by
            % setting PRIMA_REAL_PRECISION and PRIMA_INTEGER_KIND in common/ppf.h. Use the default if unsure.
            %
            % CALCFC
            %   Input, subroutine.
            %   CALCFC(X, F, NLCONSTR) should evaluate the objective function and nonlinear constraints at the
            %   given REAL(RP) vector X; it should set the objective function value to the REAL(RP) scalar F
            %   and the nonlinear constraint value to the REAL(RP) vector NLCONSTR. It must be provided by the
            %   user, and its definition must conform to the following interface:
            %   %-------------------------------------------------------------------------%
            %    subroutine calcfc(x, f, nlconstr)
            %    real(RP), intent(in) :: x(:)
            %    real(RP), intent(out) :: f
            %    real(RP), intent(out) :: nlconstr(:)
            %    end subroutine calcfc
            %   %-------------------------------------------------------------------------%
            %   Besides, the subroutine should NOT access NLCONSTR beyond NLCONSTR(1:M_NLCON), where M_NLCON
            %   is the second compulsory argument (see below), signifying the number of nonlinear constraints.
            %
            % M_NLCON
            %   Input, INTEGER(IK) scalar.
            %   M_NLCON must be set to the number of nonlinear constraints, namely the size of NLCONSTR(X).
            %   N.B.:
            %   1. M_NLCON must be specified correctly, or the program will crash!!!
            %   2. Why don't we define M_NLCON as optional and default it to 0 when it is absent? This is
            %   because we need to allocate memory for CONSTR_LOC using M_NLCON. To ensure that the size of
            %   CONSTR_LOC is correct, we require the user to specify M_NLCON explicitly.
            %
            % X
            %   Input and output, REAL(RP) vector.
            %   As an input, X should be an N-dimensional vector that contains the starting point, N being the
            %   dimension of the problem. As an output, X will be set to an approximate minimizer.
            %
            % F
            %   Output, REAL(RP) scalar.
            %   F will be set to the objective function value of X at exit.
            %
            % CSTRV
            %   Output, REAL(RP) scalar.
            %   CSTRV will be set to the constraint violation of X at exit, i.e.,
            %   MAXVAL([0, XL - X, X - XU, Aineq*X - Bineq, ABS(Aeq*X -Beq), NLCONSTR(X)]).
            %
            % NLCONSTR
            %   Output, REAL(RP) vector.
            %   NLCONSTR should be an M_NLCON-dimensional vector and will be set to the nonlinear constraint
            %   value of X at exit.
            %
            % Aineq, Bineq
            %   Input, REAL(RP) matrix of size [Mineq, N] and REAL vector of size Mineq unless they are both
            %   empty, default: [] and [].
            %   Aineq and Bineq represent the linear inequality constraints: Aineq*X <= Bineq.
            %
            % Aeq, Beq
            %   Input, REAL(RP) matrix of size [Meq, N] and REAL vector of size Meq unless they are both
            %   empty, default: [] and [].
            %   Aeq and Beq represent the linear equality constraints: Aeq*X = Beq.
            %
            % XL, XU
            %   Input, REAL(RP) vectors of size N unless they are both empty, default: [] and [].
            %   XL is the lower bound for X. Its size is either N or 0, the latter signifying that X has no
            %   lower bound. Any entry of XL that is NaN or below -BOUNDMAX will be taken as -BOUNDMAX, which
            %   effectively means there is no lower bound for the corresponding entry of X. The value of
            %   BOUNDMAX is 0.25*HUGE(X), which is about 8.6E37 for single precision and 4.5E307 for double
            %   precision. XU is similar.
            %
            % F0
            %   Input, REAL(RP) scalar.
            %   F0, if present, should be set to the objective function value of the starting X.
            %
            % NLCONSTR0
            %   Input, REAL(RP) vector.
            %   NLCONSTR0, if present, should be set to the nonlinear constraint value at the starting X; in
            %   addition, SIZE(NLCONSTR0) must be M_NLCON, or the solver will abort.
            %
            % NF
            %   Output, INTEGER(IK) scalar.
            %   NF will be set to the number of calls of CALCFC at exit.
            %
            % RHOBEG, RHOEND
            %   Inputs, REAL(RP) scalars, default: RHOBEG = 1, RHOEND = 10^-6. RHOBEG and RHOEND must be set to
            %   the initial and final values of a trust-region radius, both being positive and RHOEND <= RHOBEG.
            %   Typically RHOBEG should be about one tenth of the greatest expected change to a variable, and
            %   RHOEND should indicate the accuracy that is required in the final values of the variables.
            %
            % FTARGET
            %   Input, REAL(RP) scalar, default: -Inf.
            %   FTARGET is the target function value. The algorithm will terminate when a feasible point with a
            %   function value <= FTARGET is found.
            %
            % CTOL
            %   Input, REAL(RP) scalar, default: machine epsilon.
            %   CTOL is the tolerance of constraint violation. X is considered feasible if CSTRV(X) <= CTOL.
            %   N.B.: 1. CTOL is absolute, not relative. 2. CTOL is used only when selecting the returned X.
            %   It does not affect the iterations of the algorithm.
            %
            % CWEIGHT
            %   Input, REAL(RP) scalar, default: CWEIGHT_DFT defined in the module CONSTS_MOD in common/consts.F90.
            %   CWEIGHT is the weight that the constraint violation takes in the selection of the returned X.
            %
            % MAXFUN
            %   Input, INTEGER(IK) scalar, default: MAXFUN_DIM_DFT*N with MAXFUN_DIM_DFT defined in the module
            %   CONSTS_MOD (see common/consts.F90). MAXFUN is the maximal number of calls of CALCFC.
            %
            % IPRINT
            %   Input, INTEGER(IK) scalar, default: 0.
            %   The value of IPRINT should be set to 0, 1, -1, 2, -2, 3, or -3, which controls how much
            %   information will be printed during the computation:
            %   0: there will be no printing;
            %   1: a message will be printed to the screen at the return, showing the best vector of variables
            %      found and its objective function value;
            %   2: in addition to 1, each new value of RHO is printed to the screen, with the best vector of
            %      variables so far and its objective function value; each new value of CPEN is also printed;
            %   3: in addition to 2, each function evaluation with its variables will be printed to the screen;
            %   -1, -2, -3: the same information as 1, 2, 3 will be printed, not to the screen but to a file
            %      named COBYLA_output.txt; the file will be created if it does not exist; the new output will
            %      be appended to the end of this file if it already exists.
            %   Note that IPRINT = +/-3 can be costly in terms of time and/or space.
            %
            % ETA1, ETA2, GAMMA1, GAMMA2
            %   Input, REAL(RP) scalars, default: ETA1 = 0.1, ETA2 = 0.7, GAMMA1 = 0.5, and GAMMA2 = 2.
            %   ETA1, ETA2, GAMMA1, and GAMMA2 are parameters in the updating scheme of the trust-region radius
            %   detailed in the subroutine TRRAD in trustregion.f90. Roughly speaking, the trust-region radius
            %   is contracted by a factor of GAMMA1 when the reduction ratio is below ETA1, and enlarged by a
            %   factor of GAMMA2 when the reduction ratio is above ETA2. It is required that 0 < ETA1 <= ETA2
            %   < 1 and 0 < GAMMA1 < 1 < GAMMA2. Normally, ETA1 <= 0.25. It is NOT advised to set ETA1 >= 0.5.
            %
            % XHIST, FHIST, CHIST, NLCHIST, MAXHIST
            %   XHIST: Output, ALLOCATABLE rank 2 REAL(RP) array;
            %   FHIST: Output, ALLOCATABLE rank 1 REAL(RP) array;
            %   CHIST: Output, ALLOCATABLE rank 1 REAL(RP) array;
            %   NLCHIST: Output, ALLOCATABLE rank 2 REAL(RP) array;
            %   MAXHIST: Input, INTEGER(IK) scalar, default: MAXFUN
            %   XHIST, if present, will output the history of iterates; FHIST, if present, will output the
            %   history function values; CHIST, if present, will output the history of constraint violations;
            %   NLCHIST, if present, will output the history of nonlinear constraint values; MAXHIST should be
            %   a nonnegative integer, and XHIST/FHIST/CHIST/NLCHIST will output only the history of the last
            %   MAXHIST iterations. Therefore, MAXHIST= 0 means XHIST/FHIST/NLCHIST/CHIST will output nothing,
            %   while setting MAXHIST = MAXFUN requests XHIST/FHIST/CHIST/NLCHIST to output all the history.
            %   If XHIST is present, its size at exit will be (N, min(NF, MAXHIST)); if FHIST is present, its
            %   size at exit will be min(NF, MAXHIST); if CHIST is present, its size at exit will be
            %   min(NF, MAXHIST); if NLCHIST is present, its size at exit will be (M_NLCON, min(NF, MAXHIST)).
            %
            %   IMPORTANT NOTICE:
            %   Setting MAXHIST to a large value can be costly in terms of memory for large problems.
            %   MAXHIST will be reset to a smaller value if the memory needed exceeds MAXHISTMEM defined in
            %   CONSTS_MOD (see consts.F90 under the directory named "common").
            %   Use *HIST with caution!!! (N.B.: the algorithm is NOT designed for large problems).
            %
            % MAXFILT
            %   Input, INTEGER(IK) scalar.
            %   MAXFILT is a nonnegative integer indicating the maximal length of the filter used for selecting
            %   the returned solution; default: MAXFILT_DFT (a value lower than MIN_MAXFILT is not recommended);
            %   see common/consts.F90 for the definitions of MAXFILT_DFT and MIN_MAXFILT.
            %
            % CALLBACK_FCN
            %   Input, function to report progress and optionally request termination.
            %
            % INFO
            %   Output, INTEGER(IK) scalar.
            %   INFO is the exit flag. It will be set to one of the following values defined in the module
            %   INFOS_MOD (see common/infos.f90):
            %   SMALL_TR_RADIUS: the lower bound for the trust region radius is reached;
            %   FTARGET_ACHIEVED: the target function value is reached;
            %   MAXFUN_REACHED: the objective function has been evaluated MAXFUN times;
            %   MAXTR_REACHED: the trust region iteration has been performed MAXTR times (MAXTR = 2*MAXFUN);
            %   NAN_INF_X: NaN or Inf occurs in X;
            %   DAMAGING_ROUNDING: rounding errors are becoming damaging.
            %   %--------------------------------------------------------------------------%
            %   The following case(s) should NEVER occur unless there is a bug.
            %   NAN_INF_F: the objective function returns NaN or +Inf;
            %   NAN_INF_MODEL: NaN or Inf occurs in the model;
            %   TRSUBP_FAILED: a trust region step failed to reduce the model
            %   %--------------------------------------------------------------------------%
            %--------------------------------------------------------------------------------------------------%

            % Common modules
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            evaluate_obj = prima_mat.common.evaluate_mod();
            history_obj = prima_mat.common.history_mod();
            infnan_obj = prima_mat.common.infnan_mod();
            infos_obj = prima_mat.common.infos_mod();
            linalg_obj = prima_mat.common.linalg_mod();
            memory_obj = prima_mat.common.memory_mod();
            selectx_obj = prima_mat.common.selectx_mod();
            preproc_obj = prima_mat.common.preproc_mod();
            string_obj = prima_mat.common.string_mod();

            % Solver-specific modules
            cobylb_obj = prima_mat.cobyla.cobylb_mod();


            % Compulsory arguments
            % N.B.: INTENT cannot be specified if a dummy procedure is not a POINTER
            % X(N)
            % Number of constraints defined in CALCFC

            % Optional inputs
            % Aeq(Meq, N)
            % Aineq(Mineq, N)
            % Beq(Meq)
            % Bineq(Mineq)
            % NLCONSTR0(M_NLCON)
            % XL(N)
            % XU(N)

            % Optional outputs
            % NLCONSTR(M_NLCON)
            chist = []; % CHIST(MAXCHIST)
            fhist = []; % FHIST(MAXFHIST)
            nlchist = []; % NLCHIST(M_NLCON, MAXCONHIST)
            xhist = []; % XHIST(N, MAXXHIST)

            % Local variables
            solver = "COBYLA";
            srname = "COBYLA";
            info_loc = NaN;
            nf_loc = NaN;
            cstrv_loc = NaN;
            eta1_loc = NaN;
            f_loc = NaN;
            xl_loc = NaN(size(x));
            xu_loc = NaN(size(x));
            % Aeq_LOC(Meq, N)
            % Aineq_LOC(Mineq, N)
            % AMAT(N, M_LCON); each column corresponds to a linear constraint
            % Beq_LOC(Meq)
            % Bineq_LOC(Mineq)
            % BVEC(M_LCON)
            % CHIST_LOC(MAXCHIST)
            % CONHIST_LOC(M, MAXCONHIST)
            % CONSTR_LOC(M)
            % FHIST_LOC(MAXFHIST)
            % XHIST_LOC(N, MAXXHIST)

            % Sizes
            ipObj = inputParser();
            addParameter(ipObj, 'nlconstr', NaN);
            addParameter(ipObj, 'Aineq', NaN);
            addParameter(ipObj, 'bineq', NaN);
            addParameter(ipObj, 'Aeq', NaN);
            addParameter(ipObj, 'beq', NaN);
            addParameter(ipObj, 'xl', NaN);
            addParameter(ipObj, 'xu', NaN);
            addParameter(ipObj, 'f0', NaN);
            addParameter(ipObj, 'nlconstr0', NaN);
            addParameter(ipObj, 'rhobeg', NaN);
            addParameter(ipObj, 'rhoend', NaN);
            addParameter(ipObj, 'ftarget', NaN);
            addParameter(ipObj, 'ctol', NaN);
            addParameter(ipObj, 'cweight', NaN);
            addParameter(ipObj, 'maxfun', NaN);
            addParameter(ipObj, 'iprint', NaN);
            addParameter(ipObj, 'eta1', NaN);
            addParameter(ipObj, 'eta2', NaN);
            addParameter(ipObj, 'gamma1', NaN);
            addParameter(ipObj, 'gamma2', NaN);
            addParameter(ipObj, 'maxhist', NaN);
            addParameter(ipObj, 'maxfilt', NaN);
            addParameter(ipObj, 'callback_fcn', []);
            parse(ipObj, varargin{:});
            nlconstr = ipObj.Results.nlconstr;
            Aineq = ipObj.Results.Aineq;
            bineq = ipObj.Results.bineq;
            Aeq = ipObj.Results.Aeq;
            beq = ipObj.Results.beq;
            xl = ipObj.Results.xl;
            xu = ipObj.Results.xu;
            f0 = ipObj.Results.f0;
            nlconstr0 = ipObj.Results.nlconstr0;
            rhobeg = ipObj.Results.rhobeg;
            rhoend = ipObj.Results.rhoend;
            ftarget = ipObj.Results.ftarget;
            ctol = ipObj.Results.ctol;
            cweight = ipObj.Results.cweight;
            maxfun = ipObj.Results.maxfun;
            iprint = ipObj.Results.iprint;
            eta1 = ipObj.Results.eta1;
            eta2 = ipObj.Results.eta2;
            gamma1 = ipObj.Results.gamma1;
            gamma2 = ipObj.Results.gamma2;
            maxhist = ipObj.Results.maxhist;
            maxfilt = ipObj.Results.maxfilt;
            callback_fcn = ipObj.Results.callback_fcn;
            if ismember('bineq', ipObj.UsingDefaults)
                mineq = 0;
            else
                mineq = numel(bineq);
            end
            if ismember('beq', ipObj.UsingDefaults)
                meq = 0;
            else
                meq = numel(beq);
            end
            if ismember('xl', ipObj.UsingDefaults)
                mxl = 0;
            else
                mxl = nnz(xl > -consts_obj.BOUNDMAX);
            end
            if ismember('xu', ipObj.UsingDefaults)
                mxu = 0;
            else
                mxu = nnz(xu < consts_obj.BOUNDMAX);
            end
            m = mxu + mxl + 2 * meq + mineq + m_nlcon;
            n = numel(x);


            % Preconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(m_nlcon >= 0, "M_NLCON >= 0", srname);
                debug_obj.assert(n >= 1, "N >= 1", srname);
                if nargout >= 4 || ~ismember('nlconstr', ipObj.UsingDefaults)
                    debug_obj.assert(numel(nlconstr) == m_nlcon, "SIZE(NLCONSTR) == M_NLCON", ...
                                     srname);
                end
                debug_obj.assert(~ismember('Aineq', ipObj.UsingDefaults) ...
                                 == ~ismember('bineq', ipObj.UsingDefaults), ...
                                 "Aineq and Bineq are both present or both absent", srname);
                if ~ismember('Aineq', ipObj.UsingDefaults)
                    debug_obj.assert(size(Aineq, 1) == mineq && size(Aineq, 2) == n ...
                                     || size(Aineq, 1) == 0 && size(Aineq, 2) == 0 ...
                                        && mineq == 0, ...
                                     "SIZE(Aineq) == [Mineq, N] unless Aineq and Bineq are both empty", ...
                                     srname);
                end
                debug_obj.assert(~ismember('Aeq', ipObj.UsingDefaults) ...
                                 == ~ismember('beq', ipObj.UsingDefaults), ...
                                 "Aeq and Beq are both present or both absent", srname);
                if ~ismember('Aeq', ipObj.UsingDefaults)
                    debug_obj.assert(size(Aeq, 1) == meq && size(Aeq, 2) == n ...
                                     || size(Aeq, 1) == 0 && size(Aeq, 2) == 0 && meq == 0, ...
                                     "SIZE(Aeq) == [Meq, N] unless Aeq and Beq are both empty", ...
                                     srname);
                end
                if ~ismember('xl', ipObj.UsingDefaults)
                    debug_obj.assert(numel(xl) == n || numel(xl) == 0, ...
                                     "SIZE(XL) == N unless XL is empty", srname);
                end
                if ~ismember('xu', ipObj.UsingDefaults)
                    debug_obj.assert(numel(xu) == n || numel(xu) == 0, ...
                                     "SIZE(XU) == N unless XU is empty", srname);
                end

                % N.B.: If NLCONSTR0 is present, then F0 must be present, and we assume that F(X0) = F0 even if
                % F0 is NaN; if NLCONSTR0 is absent, then F0 must be either absent or NaN, both of which will
                % be interpreted as F(X0) is not provided.
                if ~ismember('nlconstr0', ipObj.UsingDefaults)
                    debug_obj.assert(~ismember('f0', ipObj.UsingDefaults), ...
                                     "If NLCONSTR0 is present, then F0 is present", srname);
                end
                if ~ismember('f0', ipObj.UsingDefaults)
                    debug_obj.assert(infnan_obj.is_nan_sp(f0) ...
                                     || ~ismember('nlconstr0', ipObj.UsingDefaults), ...
                                     "If F0 is present and not NaN, then NLCONSTR0 is present", ...
                                     srname);
                end
            end

            % Exit if the size of NLCONSTR0 is inconsistent with M_NLCON.
            if ~ismember('nlconstr0', ipObj.UsingDefaults)
                if numel(nlconstr0) ~= m_nlcon
                    if consts_obj.DEBUGGING
                        debug_obj.errstop(srname, "SIZE(NLCONSTR0) /= M_NLCON. Exiting", ...
                                          'code', infos_obj.INVALID_INPUT);
                    else
                        debug_obj.warning(srname, "SIZE(NLCONSTR0) /= M_NLCON. Exiting");
                        return % This may be problematic, as outputs like F are undefined.
                    end
                end
            end


            % Read the inputs.

            Aineq_loc = ...
                memory_obj.alloc_rmatrix_sp(mineq, ...
                                            n); % NOT removable even in F2003, as Aineq may be absent or of size 0-by-0.
            if ~ismember('Aineq', ipObj.UsingDefaults) && mineq > 0
                % We must check Mineq > 0. Otherwise, the size of Aineq_LOC may be changed to 0-by-0 due to
                % automatic (re)allocation if that is the size of Aineq; we allow Aineq to be 0-by-0, but
                % Aineq_LOC should be n-by-0.
                Aineq_loc = Aineq;
            end

            bineq_loc = ...
                memory_obj.alloc_rvector_sp(mineq); % NOT removable even in F2003, as Bineq may be absent.
            if ~ismember('bineq', ipObj.UsingDefaults)
                bineq_loc = bineq;
            end

            Aeq_loc = ...
                memory_obj.alloc_rmatrix_sp(meq, ...
                                            n); % NOT removable even in F2003, as Aeq may be absent or of size 0-by-0.
            if ~ismember('Aeq', ipObj.UsingDefaults) && meq > 0
                % We must check Meq > 0. Otherwise, the size of Aeq_LOC may be changed to 0-by-0 due to
                % automatic (re)allocation if that is the size of Aeq; we allow Aeq to be 0-by-0, but
                % Aeq_LOC should be n-by-0.
                Aeq_loc = Aeq;
            end

            beq_loc = ...
                memory_obj.alloc_rvector_sp(meq); % NOT removable even in F2003, as Beq may be absent.
            if ~ismember('beq', ipObj.UsingDefaults)
                beq_loc = beq;
            end

            xl_loc(:) = -consts_obj.BOUNDMAX;
            if ~ismember('xl', ipObj.UsingDefaults)
                if numel(xl) > 0
                    xl_loc = xl;
                end
            end
            xl_loc(linalg_obj.trueloc(infnan_obj.is_nan_sp(xl_loc) ...
                                      | xl_loc < -consts_obj.BOUNDMAX)) = ...
                -consts_obj.BOUNDMAX;
            memory_obj.alloc_ivector(mxl);
            linalg_obj.trueloc(xl_loc > -consts_obj.BOUNDMAX);

            xu_loc(:) = consts_obj.BOUNDMAX;
            if ~ismember('xu', ipObj.UsingDefaults)
                if numel(xu) > 0
                    xu_loc = xu;
                end
            end
            xu_loc(linalg_obj.trueloc(infnan_obj.is_nan_sp(xu_loc) ...
                                      | xu_loc > consts_obj.BOUNDMAX)) = ...
                consts_obj.BOUNDMAX;
            memory_obj.alloc_ivector(mxu);
            linalg_obj.trueloc(xu_loc < consts_obj.BOUNDMAX);

            % Wrap the linear and bound constraints into a single constraint: AMAT^T*X <= BVEC.
            [amat, bvec] = obj.get_lincon(Aeq_loc, Aineq_loc, beq_loc, bineq_loc, xl_loc, xu_loc);

            % Allocate memory for CONSTR_LOC.
            constr_loc = memory_obj.alloc_rvector_sp(m); % NOT removable even in F2003!

            % Set [F_LOC, CONSTR_LOC] to [F(X0), CONSTR(X0)] after evaluating the latter if needed. In this way,
            % COBYLB only needs one interface.
            % N.B.: Due to the preconditions above, there are two possibilities for F0 and NLCONSTR0.
            % If NLCONSTR0 is present, then F0 must be present, and we assume that F(X0) = F0 even if F0 is NaN.
            % If NLCONSTR0 is absent, then F0 must be either absent or NaN, both of which will be interpreted as
            % F(X0) is not provided and we have to evaluate F(X0) and NLCONSTR(X0) now.
            constr_loc(1:m - m_nlcon) = ...
                evaluate_obj.moderatec(linalg_obj.matprod12(x, amat) ...
                                       - bvec); % Linear and bound constraints
            % Note that EVALUATE moderates the nonlinear constraint values. Thus we also moderate the
            % bound/linear constraint values here to make CSTRV consistent.
            if ~ismember('f0', ipObj.UsingDefaults) ...
               && ~ismember('nlconstr0', ipObj.UsingDefaults) ...
               && all(infnan_obj.is_finite_sp(x), 'all')
                f_loc = evaluate_obj.moderatef(f0);
                constr_loc(m - m_nlcon + 1:m) = evaluate_obj.moderatec(nlconstr0);
            else
                x = evaluate_obj.moderatex(x);
                [f_loc, constr_loc(m - m_nlcon + 1:m)] = ...
                    evaluate_obj.evaluatefc(calcfc, x, ...
                                            constr_loc(m - m_nlcon + 1:m)); % Nonlinear constraints
                % N.B.: Do NOT call FMSG, SAVEHIST, or SAVEFILT for the function/constraint evaluation at X0.
                % They will be called during the initialization, which will read the function/constraint at X0.
            end
            linalg_obj.maximum([consts_obj.ZERO; constr_loc]);

            % If RHOBEG is present, then RHOBEG_LOC is a copy of RHOBEG; otherwise, RHOBEG_LOC takes the default
            % value for RHOBEG, taking the value of RHOEND into account. Note that RHOEND is considered only if
            % it is present and it is VALID (i.e., finite and positive). The other inputs are read similarly.
            if ~ismember('rhobeg', ipObj.UsingDefaults)
                rhobeg_loc = rhobeg;
            elseif ~ismember('rhoend', ipObj.UsingDefaults)
                % Fortran does not take short-circuit evaluation of logic expressions. Thus it is WRONG to
                % combine the evaluation of PRESENT(RHOEND) and the evaluation of IS_FINITE(RHOEND) as
                % "IF (PRESENT(RHOEND) .AND. IS_FINITE(RHOEND))". The compiler may choose to evaluate the
                % IS_FINITE(RHOEND) even if PRESENT(RHOEND) is false!
                if infnan_obj.is_finite_sp(rhoend) && rhoend > 0
                    rhobeg_loc = max(consts_obj.TEN * rhoend, consts_obj.RHOBEG_DFT);
                else
                    rhobeg_loc = consts_obj.RHOBEG_DFT;
                end
            else
                rhobeg_loc = consts_obj.RHOBEG_DFT;
            end

            if ~ismember('rhoend', ipObj.UsingDefaults)
                rhoend_loc = rhoend;
            elseif rhobeg_loc > 0
                rhoend_loc = ...
                    max(consts_obj.EPS, ...
                        min(consts_obj.RHOEND_DFT / consts_obj.RHOBEG_DFT * rhobeg_loc, ...
                            consts_obj.RHOEND_DFT));
            else
                rhoend_loc = consts_obj.RHOEND_DFT;
            end

            if ismember('ctol', ipObj.UsingDefaults)
                ctol_loc = consts_obj.CTOL_DFT;
            else
                ctol_loc = ctol;
            end

            if ismember('cweight', ipObj.UsingDefaults)
                cweight_loc = consts_obj.CWEIGHT_DFT;
            else
                cweight_loc = cweight;
            end

            if ismember('ftarget', ipObj.UsingDefaults)
                ftarget_loc = consts_obj.FTARGET_DFT;
            else
                ftarget_loc = ftarget;
            end

            if ismember('maxfun', ipObj.UsingDefaults)
                maxfun_loc = consts_obj.MAXFUN_DIM_DFT * n;
            else
                maxfun_loc = maxfun;
            end

            if ismember('iprint', ipObj.UsingDefaults)
                iprint_loc = consts_obj.IPRINT_DFT;
            else
                iprint_loc = iprint;
            end

            if ~ismember('eta1', ipObj.UsingDefaults)
                eta1_loc = eta1;
            elseif ~ismember('eta2', ipObj.UsingDefaults)
                if eta2 > 0 && eta2 < 1
                    eta1_loc = max(consts_obj.EPS, eta2 / 7.0);
                end
            else
                eta1_loc = consts_obj.TENTH;
            end

            if ~ismember('eta2', ipObj.UsingDefaults)
                eta2_loc = eta2;
            elseif eta1_loc > 0 && eta1_loc < 1
                eta2_loc = (eta1_loc + consts_obj.TWO) / 3.0;
            else
                eta2_loc = 0.7;
            end

            if ismember('gamma1', ipObj.UsingDefaults)
                gamma1_loc = consts_obj.HALF;
            else
                gamma1_loc = gamma1;
            end

            if ismember('gamma2', ipObj.UsingDefaults)
                gamma2_loc = consts_obj.TWO;
            else
                gamma2_loc = gamma2;
            end

            if ismember('maxhist', ipObj.UsingDefaults)
                maxhist_loc = max([maxfun_loc, n + 2, consts_obj.MAXFUN_DIM_DFT * n]);
            else
                maxhist_loc = maxhist;
            end

            if ismember('maxfilt', ipObj.UsingDefaults)
                maxfilt_loc = consts_obj.MAXFILT_DFT;
            else
                maxfilt_loc = maxfilt;
            end

            % Preprocess the inputs in case some of them are invalid. It does nothing if all inputs are valid.
            [iprint_loc, maxfun_loc, maxhist_loc, ftarget_loc, rhobeg_loc, rhoend_loc, ~, ...
             maxfilt_loc, ctol_loc, cweight_loc, eta1_loc, eta2_loc, gamma1_loc, gamma2_loc] = ...
                preproc_obj.preproc(solver, n, iprint_loc, maxfun_loc, maxhist_loc, ftarget_loc, ...
                                    rhobeg_loc, rhoend_loc, 'm', m, 'is_constrained', m > 0, ...
                                    'ctol', ctol_loc, 'cweight', cweight_loc, 'eta1', eta1_loc, ...
                                    'eta2', eta2_loc, 'gamma1', gamma1_loc, ...
                                    'gamma2', gamma2_loc, 'maxfilt', maxfilt_loc);

            % Further revise MAXHIST_LOC according to MAXHISTMEM, and allocate memory for the history.
            % In MATLAB/Python/Julia/R implementation, we should simply set MAXHIST = MAXFUN and initialize
            % CHIST = NaN(1, MAXFUN), NLCHIST = NaN(M_NLCON, MAXFUN), FHIST = NaN(1, MAXFUN), XHIST =
            % NaN(N, MAXFUN) if they are requested; replace MAXFUN with 0 for the history not requested.
            [maxhist_loc, xhist_loc, fhist_loc, chist_loc, conhist_loc] = ...
                history_obj.prehist(maxhist_loc, n, nargout >= 6, nargout >= 7, ...
                                    'output_chist', nargout >= 8, 'm', m, ...
                                    'output_conhist', nargout >= 9);


            %-------------------- Call COBYLB, which performs the real calculations. --------------------------%
            if ismember('callback_fcn', ipObj.UsingDefaults)
                [constr_loc, f_loc, x, nf_loc, chist_loc, conhist_loc, cstrv_loc, fhist_loc, ...
                 xhist_loc, info_loc] = ...
                    cobylb_obj.cobylb(calcfc, iprint_loc, maxfilt_loc, maxfun_loc, amat, bvec, ...
                                      ctol_loc, cweight_loc, eta1_loc, eta2_loc, ftarget_loc, ...
                                      gamma1_loc, gamma2_loc, rhobeg_loc, rhoend_loc, ...
                                      constr_loc, f_loc, x, chist_loc, conhist_loc, fhist_loc, ...
                                      xhist_loc);
            else
                [constr_loc, f_loc, x, nf_loc, chist_loc, conhist_loc, cstrv_loc, fhist_loc, ...
                 xhist_loc, info_loc] = ...
                    cobylb_obj.cobylb(calcfc, iprint_loc, maxfilt_loc, maxfun_loc, amat, bvec, ...
                                      ctol_loc, cweight_loc, eta1_loc, eta2_loc, ftarget_loc, ...
                                      gamma1_loc, gamma2_loc, rhobeg_loc, rhoend_loc, ...
                                      constr_loc, f_loc, x, chist_loc, conhist_loc, fhist_loc, ...
                                      xhist_loc, 'callback_fcn', callback_fcn);
            end
            %--------------------------------------------------------------------------------------------------%

            % Deallocate variables not needed any more. We prefer explicit deallocation to the automatic one.


            % Write the outputs.



            if nargout >= 4 || ~ismember('nlconstr', ipObj.UsingDefaults)
                nlconstr = constr_loc(m - m_nlcon + 1:m);
            end



            % Copy XHIST_LOC to XHIST if needed.
            if nargout >= 6
                nhist = min(nf_loc, size(xhist_loc, 2));
                %----------------------------------------------------%
                memory_obj.alloc_rmatrix_sp(n, nhist); % Removable in F2003.
                %----------------------------------------------------%
                xhist = xhist_loc(:, 1:nhist);
                % N.B.:
                % 0. Allocate XHIST as long as it is present, even if the size is 0; otherwise, it will be
                % illegal to enquire XHIST after exit.
                % 1. Even though Fortran 2003 supports automatic (re)allocation of allocatable arrays upon
                % intrinsic assignment, we keep the line of SAFEALLOC, because some very new compilers (Absoft
                % Fortran 21.0) are still not standard-compliant in this respect.
                % 2. NF may not be present. Hence we should NOT use NF but NF_LOC.
                % 3. When SIZE(XHIST_LOC, 2) > NF_LOC, which is the normal case in practice, XHIST_LOC contains
                % GARBAGE in XHIST_LOC(:, NF_LOC + 1 : END). Therefore, we MUST cap XHIST at NF_LOC so that
                % XHIST contains only valid history. For this reason, there is no way to avoid allocating
                % two copies of memory for XHIST unless we declare it to be a POINTER instead of ALLOCATABLE.
            end
            % F2003 automatically deallocate local ALLOCATABLE variables at exit, yet we prefer to deallocate
            % them immediately when they finish their jobs.

            % Copy FHIST_LOC to FHIST if needed.
            if nargout >= 7
                nhist = min(nf_loc, numel(fhist_loc));
                %--------------------------------------------------%
                memory_obj.alloc_rvector_sp(nhist); % Removable in F2003.
                %--------------------------------------------------%
                fhist = fhist_loc(1:nhist); % The same as XHIST, we must cap FHIST at NF_LOC.
            end

            % Copy CHIST_LOC to CHIST if needed.
            if nargout >= 8
                nhist = min(nf_loc, numel(chist_loc));
                %--------------------------------------------------%
                memory_obj.alloc_rvector_sp(nhist); % Removable in F2003.
                %--------------------------------------------------%
                chist = chist_loc(1:nhist); % The same as XHIST, we must cap CHIST at NF_LOC.
            end

            % Copy CONHIST_LOC to NLCHIST if needed.
            % N.B.: We need only the nonlinear part of the history. Therefore, one may modify COBYLB so that it
            % records only the history of nonlinear constraints rather than that of all constraints, which is
            % what CONHIST_LOC records in the current implementation. This will save memory and time, but will
            % complicate a bit the code of COBYLB. We prefer to keep the code simple, assuming that such a
            % difference in memory and time is not a problem in the context of derivative-free optimization.
            % A similar comment can be made on CONSTR_LOC and NLCONSTR, which are related to CONFILT in COBYLB.
            if nargout >= 9
                nhist = min(nf_loc, size(conhist_loc, 2));
                %---------------------------------------------------------------%
                memory_obj.alloc_rmatrix_sp(m_nlcon, nhist); % Removable in F2003.
                %---------------------------------------------------------------%
                nlchist = ...
                    conhist_loc(m - m_nlcon + 1:m, ...
                                1:nhist); % The same as XHIST, we must cap NLCHIST at NF_LOC.
            end

            % If NF_LOC > MAXHIST_LOC, warn that not all history is recorded.
            if nargout >= 6 && maxhist_loc < nf_loc
                debug_obj.warning(solver, ...
                                  "Only the history of the last " ...
                                  + string_obj.int2str(maxhist_loc) ...
                                  + " function evaluation(s) is recorded");
            end

            % Postconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(nf_loc <= maxfun_loc, "NF <= MAXFUN", srname);
                debug_obj.assert(numel(x) == n && ~any(infnan_obj.is_nan_sp(x), 'all'), ...
                                 "SIZE(X) == N, X does not contain NaN", srname);
                nhist = min(nf_loc, maxhist_loc);
                if nargout >= 6
                    debug_obj.assert(size(xhist, 1) == n && size(xhist, 2) == nhist, ...
                                     "SIZE(XHIST) == [N, NHIST]", srname);
                    debug_obj.assert(~any(infnan_obj.is_nan_sp(xhist), 'all'), ...
                                     "XHIST does not contain NaN", srname);
                end
                if nargout >= 7
                    debug_obj.assert(numel(fhist) == nhist, "SIZE(FHIST) == NHIST", srname);
                    debug_obj.assert(~any(infnan_obj.is_nan_sp(fhist) ...
                                          | infnan_obj.is_posinf_sp(fhist), 'all'), ...
                                     "FHIST does not contain NaN/+Inf", srname);
                end
                if nargout >= 8
                    debug_obj.assert(numel(chist) == nhist, "SIZE(CHIST) == NHIST", srname);
                    debug_obj.assert(~any(chist < 0 | infnan_obj.is_nan_sp(chist) ...
                                          | infnan_obj.is_posinf_sp(chist), 'all'), ...
                                     "CHIST does not contain nonnegative values or NaN/+Inf", ...
                                     srname);
                end
                if nargout >= 9
                    debug_obj.assert(size(nlchist, 1) == m_nlcon && size(nlchist, 2) == nhist, ...
                                     "SIZE(NLCHIST) == [M_NLCON, NHIST]", srname);
                    debug_obj.assert(~any(infnan_obj.is_nan_sp(nlchist) ...
                                          | infnan_obj.is_posinf_sp(nlchist), 'all'), ...
                                     "NLCHIST does not contain NaN/+Inf", srname);
                end
                if nargout >= 7 && nargout >= 8
                    debug_obj.assert(~any(selectx_obj.isbetter10(fhist(1:nhist), chist(1:nhist), ...
                                                                 f_loc, cstrv_loc, ctol_loc), ...
                                          'all'), "No point in the history is better than X", ...
                                     srname);
                end
            end

        end


        function [amat, bvec] = get_lincon(~, Aeq, Aineq, beq, bineq, xl, xu)
            %--------------------------------------------------------------------------------------------------%
            % This subroutine wraps the linear and bound constraints into a single constraint: AMAT^T*X <= BVEC.
            % N.B.:
            % 1. The linear inequality constraints received by COBYLA is AMAT^T * X <= BVEC. Note that Each
            % column of AMAT corresponds to a constraint. This is different from Aineq and Aeq, whose rows
            % correspond to constraints. AMAT is defined in this way because it is accessed in columns during
            % the computation, and because Fortran saves arrays in the column-major order. In Python/C
            % implementations, AMAT should be transposed.
            % 2. LINCOA normalizes the linear constraints so that each constraint has a gradient of norm 1.
            % However, COBYLA does not do this.
            %--------------------------------------------------------------------------------------------------%

            % Common modules
            consts_obj = prima_mat.common.consts_mod();
            debug_obj = prima_mat.common.debug_mod();
            linalg_obj = prima_mat.common.linalg_mod();
            memory_obj = prima_mat.common.memory_mod();


            % Inputs

            % Outputs

            % Local variables
            srname = "GET_LINCON";
            idmat = NaN(numel(xl));

            % Sizes
            n = numel(xl);

            % Preconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(size(Aineq, 1) == numel(bineq) && size(Aineq, 2) == n, ...
                                 "SIZE(AINEQ) == [SIZE(BINEQ), N]", srname);
                debug_obj.assert(size(Aeq, 1) == numel(beq) && size(Aeq, 2) == n, ...
                                 "SIZE(AEQ) == [SIZE(BEQ), N]", srname);
                debug_obj.assert(numel(xl) == n && numel(xu) == n, "SIZE(XL) == SIZE(XU) == N", ...
                                 srname);
            end

            %====================%
            % Calculation starts %
            %====================%

            % Decide the number of nontrivial constraints.
            mxl = nnz(xl > -consts_obj.BOUNDMAX);
            mxu = nnz(xu < consts_obj.BOUNDMAX);
            meq = numel(beq);
            mineq = numel(bineq);
            m_lcon = ...
                mxl + mxu + 2 * meq + mineq; % The final number of linear inequality constraints.

            % Allocate memory. Removable in F2003.
            memory_obj.alloc_ivector(mxl);
            memory_obj.alloc_ivector(mxu);
            amat = memory_obj.alloc_rmatrix_sp(n, m_lcon);
            memory_obj.alloc_rvector_sp(m_lcon);

            % Define the indices of the nontrivial bound constraints.
            ixl = linalg_obj.trueloc(xl > -consts_obj.BOUNDMAX);
            ixu = linalg_obj.trueloc(xu < consts_obj.BOUNDMAX);

            % Wrap the linear constraints.
            % The bound constraint XL <= X <= XU is handled as two constraints -X <= -XL, X <= XU.
            % The equality constraint Aeq*X = Beq is handled as two constraints -Aeq*X <= -Beq, Aeq*X <= Beq.
            % N.B.:
            % 1. The treatment of the equality constraints is naive. One may choose to eliminate them instead.
            % 2. The code below is quite inefficient in terms of memory, but we prefer readability.
            idmat(:) = linalg_obj.eye2(n, n);
            amat = ...
                reshape([reshape(-idmat(:, ixl), 1, []), reshape(idmat(:, ixu), 1, []), ...
                         reshape(-Aeq.', 1, []), reshape(Aeq.', 1, []), ...
                         reshape(Aineq.', 1, [])], size(amat));
            bvec = [-xl(ixl); xu(ixu); -beq; beq; bineq];
            %%MATLAB code:
            %%amat = [-idmat(:, ixl), idmat(:, ixu), -Aeq', Aeq', Aineq'];
            %%bvec = [-xl(ixl); xu(ixu); -beq; beq; bineq];

            % Deallocate memory.

            %====================%
            %  Calculation ends  %
            %====================%

            % Postconditions
            if consts_obj.DEBUGGING
                debug_obj.assert(size(amat, 1) == numel(xl) && size(amat, 2) == numel(bvec), ...
                                 "SIZE(AMAT) == [SIZE(X), SIZE(BVEC)]", srname);
            end
        end


    end
end
