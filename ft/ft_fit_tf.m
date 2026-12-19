function [b, a, err, output] = ft_fit_tf(X, w, N_b, N_a, mode, options)
% Least squares fit of transfer function numerator / denominator coefficients
% to frequency response matrix X:

% min_{b, a} \sum_n wt(w_n) * | X_n - H_b(w_n) / H_a(w_n) |^2
%          = \sum_n wt(w_n) * | H_a(w_n) * X_n - H_b(w_n) |^2 / |H_a(w_n)|^2

% Iterative re-weighted least squares (Sanathanan-Koerner iterations):
% (b^{k}, a^{k})      = argmin_{b, a} \sum_n wt(w_n) / max(wt^{k}(w_n), epsilon) 
%                     * | H_a(w_n) * X_n - H_b(w_n) |^2

% H_b(z) = \sum_{m=0}^{N_b-1} b_n * z^{-m}
% H_a(z) = \sum_{m=0}^{N_a-1} a_n * z^{-m}, a_0 = 1,
% z = exp(1i * w)

% b:        Numerator coefficients
% a:        Denominator coefficients
% wt:       Frequency weighting
% alpha:    Step-size between [0, 1]
% epsilon:  Regularization parameter

% Step-size weight controller: Update rule options.alpha between [0, 1] for wt_func
% wt^{k}(w_n)        = wt_func( H_a^{k-1}(w_n), wt^{k-1}(w_n), alpha )^2

% Transfer function types are specified in the mode input argument: 
% * Default is unconstrained coefficients b, a
% * If system is underdetermined, find the minimum norm ||[b, a]|| solution
% * minphase replaces target X with minimum phase reconstruction of real cepstrum
%   computed from interpolated |X|. Ignore stabilization constraints during iterations 
%   until final minimum phase allpass decomposition. 
% * allpass treats exp(1i * angle(x)) as target, constrains b = fliplr(a)

% Options
% * Weight function specification: See options.wt_mode
% * Stable denominator coefficients a: See options.stab_mode

% Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%X:         [N x 1] N frequency responses
%w:         [N x 1] Angular frequency (radians / sample) [0 to 2 * pi]
%N_b:       Number of numerator coefficients        \sum_{n=0)^N_b b_n * exp(-1i * w * n)
%N_a:       Number of denominator coefficients  1 + \sum_{n=1)^N_a a_n * exp(-1i * w * n)
%mode:      String, transfer function constraints {'unconstr', 'minphase', 'allpass'}
%                   'unconstr':     Unconstrained
%                   'minphase':     Poles-zeros within complex unit circle
%                   'allpass':      Conjugate symmetric poles-zeros

% options:              struct

% options.max_iter:     Maximum number of iterations
% options.wt_mode:      String, weight update mode { 'AM', 'GM', 'HM', 'BM'}
%                           'AM'    Arithmetic mean: wt_func(x,y) =  x * alpha + y * (1 - alpha) 
%                           'GM'    Geometric mean:  wt_func(x,y) =  x^alpha * y^(1 - alpha)
%                            HM'    Harmonic mean:   wt_func(x,y) =  1 / (alpha / x + (1 - alpha) / y)
%                           'BM'    Barycentric mean (inverse CDF interpolation)

% options.wt:           [N x 1]: Frequency weighting, [] for unity
% options.alpha:        Scalar, weight update rate between [0, 1]
% options.epsilon:      Scalar, minimum denominator weighting

% options.stab_mode:    String, stabilize poles  {'none', 'reflect', 'realz', 'LMI', 'sosbnd'}
%                               'none':     Allow unstable poles
%                               'reflect':  Reflect poles into complex unit circle per iteration
%                               'realz':    Enforce linear constrained real(H_b(w)) > 0 for grid of w in [0, pi]
%                                           Reference: A. Chottera and G. Jullien, "A linear programming approach to recursive digital filter design with linear phase," in IEEE Transactions on Circuits and Systems, vol. 29, no. 3, pp. 139-149, March 1982, doi: 10.1109/TCS.1982.1085123
%                               'LMI':      Linear matrix inequality for constrained positive-definite matrix P and companion matrix C where P - C'*P*C \succ 0 via Schur complement (cvx required)
%                                           Modified Reference: Antoniou, A., & Lu, W. S. (2007). Practical optimization: algorithms and engineering applications. Boston, MA: Springer US.
%                               'sosbnd':   Jury/Schur - Cohn bounds on second-order-section cascade.
%                                           Note: For mode = 'allpass', even-order N_a SOS does not subsume odd-order N_a SOS.
%                                           Full coverage requires all combinations of sample delays <= N_a, and lower-order numbe of coeffs <= N_a.

% options.stabilize_M_w:     Number of uniform angular frequencies betwen [0, pi] for stabilization in 'stab_mode' = 'realz'
% options.stabilize_tol0:    Margin around unit disk in 'stab_mode' = {'realz', 'LMI'}, unity-bound tolerance in 'stab_mode' = {'sosbnd'}

% options.enable_disp:  Logical, if true, plot fit
% options.Fs:           Sample rate for display
% options.disp_dB_lim:  [1 x 2] dB [min, max]
% options.disp_deg_lim: [1 x 2] degree [min, max]
% options.disp_output:  Logical, if true, include outputs in title display

% options.sosbnd_solver:              String, solver type for 'stab_mode' = {'sosbnd'}      {'fmincon', 'lsqnonlin'}
% options.options_sosbnd_fmincon:     Options struct for sosbnd options.sosbnd_solver = 'fmincon'
% options.options_sosbnd_lsqnonlin:   Options struct for sosbnd options.sosbnd_solver = 'lsqnonlin'

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%b:         [1 x N_b]     Numerator coefficients
%a:         [1 x N_a]     Denominator coefficients
%err:       Scalar, wt' * abs((Fb * b(:) ./ (Fa * a(:))) - X).^2;

%output:    struct
%output.err_iters:  [options.max_iter x 1] Errors per iteration
%output.stable:     Logical, true if [b, a] is stable


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Fit to randomized transfer function

% rng(51213);
% Fs = 48000;
% N_b_ref = 10;
% N_a_ref = 12;
% b_ref = randn(1, N_b_ref);
% a_ref = randn(1, N_a_ref);
% %a_ref = polystab(a_ref);
% 
% freq = logspace(log10(20), log10(Fs/2), 512)';
% w = freq / Fs * (2 * pi);
% X = freqz(b_ref, a_ref, w);
% 
% N_b = 8;
% N_a = 10;
% [b_AM, a_AM] = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'AM', 'enable_disp', true);
% [b_GM, a_GM] = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'GM', 'enable_disp', true);
% [b_HM, a_HM] = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'HM', 'enable_disp', true);
% [b_BM, a_BM] = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'BM', 'enable_disp', true);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Fit to randomized minphase transfer function

% rng(5113);
% Fs = 48000;
% N_b_ref = 10;
% N_a_ref = 12;
% b_ref = randn(1, N_b_ref);
% a_ref = randn(1, N_a_ref);
% [b_ref, a_ref] = ft_tf_minphase(b_ref, a_ref);
% 
% freq = logspace(log10(20), log10(Fs/2), 512)';
% w = freq / Fs * (2 * pi);
% X = freqz(b_ref, a_ref, w);
% 
% N_b = 6;
% N_a = 8;
% [b_AM, a_AM] = ft_fit_tf(X, w, N_b, N_a, 'minphase', 'wt_mode', 'AM', 'enable_disp', true);
% [b_GM, a_GM] = ft_fit_tf(X, w, N_b, N_a, 'minphase', 'wt_mode', 'GM', 'enable_disp', true);
% [b_HM, a_HM] = ft_fit_tf(X, w, N_b, N_a, 'minphase', 'wt_mode', 'HM', 'enable_disp', true);
% [b_BM, a_BM] = ft_fit_tf(X, w, N_b, N_a, 'minphase', 'wt_mode', 'BM', 'enable_disp', true);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Fit to randomized allpass transfer function

% rng(51213);
% Fs = 48000;
% N_a_ref = 12;
% a_ref = randn(1, N_a_ref);
% a_ref = polystab(a_ref);
% b_ref = fliplr(a_ref);
% 
% freq = logspace(log10(20), log10(Fs/2), 512)';
% w = freq / Fs * (2 * pi);
% X = freqz(b_ref, a_ref, w);

% N_a = 10;
% [b_AM, a_AM] = ft_fit_tf(X, w, N_a, N_a, 'allpass', 'wt_mode', 'AM', 'enable_disp', true);
% [b_GM, a_GM] = ft_fit_tf(X, w, N_a, N_a, 'allpass', 'wt_mode', 'GM', 'enable_disp', true);
% [b_HM, a_HM] = ft_fit_tf(X, w, N_a, N_a, 'allpass', 'wt_mode', 'HM', 'enable_disp', true);
% [b_BM, a_BM] = ft_fit_tf(X, w, N_a, N_a, 'allpass', 'wt_mode', 'BM', 'enable_disp', true);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sample usage: Fit to randomized transfer function across different stabilization modes 
% rng(7657);
% Fs = 48000;
% N_b_ref = 10;
% N_a_ref = 12;
% b_ref = randn(1, N_b_ref);
% a_ref = randn(1, N_a_ref);
% %a_ref = polystab(a_ref);
% 
% freq = logspace(log10(20), log10(Fs/2), 512)';
% w = freq / Fs * (2 * pi);
% X = freqz(b_ref, a_ref, w);
% 
% N_b = 8;
% N_a = 10;
% [b_none, a_none]      = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'AM', 'stab_mode', 'none', 'enable_disp', true);
% [b_refl, a_refl]      = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'AM', 'stab_mode', 'reflect', 'enable_disp', true);
% [b_realz, a_realz]    = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'AM', 'stab_mode', 'realz', 'enable_disp', true);
% [b_LMI, a_LMI]        = ft_fit_tf(X, w, N_b, N_a, 'unconstr', 'wt_mode', 'AM', 'stab_mode', 'LMI', 'enable_disp', true);


arguments
    X (:,1) double = 1;
    w (:,1) double = 0;

    N_b (1,1) double {mustBePositive, mustBeInteger} = 1;
    N_a (1,1) double {mustBePositive, mustBeInteger} = 1;

    mode (1,:) char {mustBeMember(mode, {'unconstr', 'minphase', 'allpass'} )} = 'unconstr';

    options.max_iter (1,1) double {mustBePositive, mustBeInteger} = 40;

    options.wt_mode  (1,:) char {mustBeMember(options.wt_mode, { 'AM', 'GM', 'HM', 'BM'})} = 'AM';
    options.wt (:,1) double {mustBePositive} = [];
    options.alpha (1,1) double {mustBeNonnegative} = 0.5;
    options.epsilon (1,1) double {mustBeNonnegative} = 1e-8;
    options.stab_mode (1,:) char {mustBeMember(options.stab_mode, {'none', 'reflect', 'realz', 'LMI', 'sosbnd'})} = 'none';
    options.stabilize_M_w (1,1) double {mustBePositive, mustBeInteger} = 256;
    options.stabilize_tol0 (1,1) double {mustBeNonnegative} = 1e-8; 

    options.enable_disp (1,1) logical = false;
    options.Fs (1,1) double {mustBePositive} = 48000;
    options.disp_dB_lim (1,2) double = [-inf, inf];
    options.disp_deg_lim (1,2) double = [-180, 180];
    options.disp_output (1,1) logical = true;

    options.sosbnd_solver (1,:) char {mustBeMember(options.sosbnd_solver, {'fmincon', 'lsqnonlin'})} = 'lsqnonlin';

    options.options_sosbnd_fmincon = optimoptions("fmincon", ...
            Algorithm="sqp", EnableFeasibilityMode=false, ...
            SpecifyObjectiveGradient=true, SpecifyConstraintGradient=true, CheckGradient=false, ...
            Display="off", ScaleProblem=true, ...
            FunctionTolerance=1e-8, ConstraintTolerance=1e-8, OptimalityTolerance=1e-10, StepTolerance=1e-8, ...
            MaxIterations=1000, MaxFunctionEvaluations = 10000);

    options.options_sosbnd_lsqnonlin = optimoptions("lsqnonlin", ...
            Algorithm="trust-region-reflective", ...
            SpecifyObjectiveGradient=true, SpecifyConstraintGradient=true, CheckGradient=false, ...
            Display="off", ...
            FunctionTolerance=1e-8, ConstraintTolerance=1e-8, OptimalityTolerance=1e-10, StepTolerance=1e-8, ...
            MaxIterations=1000, MaxFunctionEvaluations = 10000);
end

N = numel(X);
assert(N == numel(w), 'X, w size mismatch');

if isempty(options.wt)
    wt = ones(N, 1);
else
    wt = options.wt;
end
assert(N == numel(wt), 'X, options.wt size mismatch');
wt_sqrt = sqrt(wt);
epsilon_sqrt = sqrt(options.epsilon);

assert(options.alpha <= 1, 'options.alpha must between [0, 1]');

% Denominator weight function
if strcmp(options.wt_mode, 'AM')

    wt_func = @(x, y)  (x .* options.alpha) + (y .* (1 - options.alpha));

elseif strcmp(options.wt_mode, 'GM')

    wt_func = @(x, y)  (x.^options.alpha) .* (y.^(1 - options.alpha));

elseif strcmp(options.wt_mode, 'HM')

    wt_func = @(x, y) 1 ./ ( (options.alpha ./ x) + (1 - options.alpha) ./ y);

elseif strcmp(options.wt_mode, 'BM')
    
    wt_func = @(x, y) cdf_bm(x, y, options.alpha);

else
    error('Unsupported options.wt_mode');
end

% Pre-compute DFT matrices
Fb = exp(-1i * w * (0:(N_b-1)) );  
Fa = exp(-1i * w * (0:(N_a-1)) );

% Initial values and states
H_a_mag_prev = ones(N, 1);
wt_func_prev = ones(N, 1); 
b = [1, zeros(1, N_b-1)];
a = [1, zeros(1, N_a-1)];
err = wt' * abs((Fb * b(:) ./ (Fa * a(:))) - X).^2;
err_iters = zeros(options.max_iter, 1);

if strcmp(mode, 'unconstr') 

    % Pre-compute stabilization constraints
    if strcmp(options.stab_mode, 'realz')
    
        Fa_stab = real(exp(-1i * linspace(0, pi, options.stabilize_M_w)' * (0:(N_a-1)) ));
        A_stab_ineq = -[Fa_stab(:, 2:end), zeros(options.stabilize_M_w, N_b)];
        b_stab_ineq = (1 - options.stabilize_tol0) * Fa_stab(:, 1);
        
        options_quadprog = optimoptions('quadprog', 'Display', 'none');

    end

    for k = 1:options.max_iter

        wt_func_curr    = wt_func(H_a_mag_prev, wt_func_prev);
        wt_func_prev    = wt_func_curr;        
        wt_sqrt_k       = wt_sqrt ./ max(wt_func_curr, epsilon_sqrt);
        
        %figure; semilogx(w/(2*pi)*options.Fs, wt_func_curr, w/(2*pi)*options.Fs, H_a_mag_prev, 'linewidth', 2); grid on; axis tight; legend('curr', 'H', 'location', 'best');

        F = bsxfun(@times, [bsxfun(@times, Fa(:, 2:end), X), -Fb], wt_sqrt_k);
        Y = -(wt_sqrt_k .* X);

        if strcmp(options.stab_mode, 'none')

            x = lsqminnorm([real(F); imag(F)], [real(Y); imag(Y)]);
            b_k = x(N_a:end).';
            a_k = [1; x(1:(N_a - 1))].';

        elseif strcmp(options.stab_mode, 'reflect')

            x = lsqminnorm([real(F); imag(F)], [real(Y); imag(Y)]);
            b_k = x(N_a:end).';
            a_k = [1; x(1:(N_a - 1))].';
            a_k = polystab(a_k); 

        elseif strcmp(options.stab_mode, 'realz')

            F_re_im = [real(F); imag(F)];
            Y_re_im = [real(Y); imag(Y)];

            if size(F_re_im, 1) >= size(F_re_im, 2) % Exact or overdetermined 
                
                [x, fval, exitflag] = quadprog(F_re_im' * F_re_im, -F_re_im' * Y_re_im, A_stab_ineq, b_stab_ineq, ...
                    [], [], [], [], [], options_quadprog);

            else % Underdetermined

                % Try to find minimum norm solution
                 [x, fval, exitflag] = quadprog(eye(N_b + N_a - 1), zeros(N_b + N_a - 1, 1), A_stab_ineq, b_stab_ineq, ...
                     [real(F); imag(F)], [real(Y); imag(Y)], [], [], [], options_quadprog);
                 if exitflag ~= 1 % Revert to exact or overdetermined case
                    [x, fval, exitflag] = quadprog(F_re_im' * F_re_im, -F_re_im' * Y_re_im, A_stab_ineq, b_stab_ineq, ...
                        [], [], [], [], [], options_quadprog);
                 end
            end

            b_k = x(N_a:end).';
            a_k = [1; x(1:(N_a - 1))].';

            assert(isstable(b_k, a_k), 'unstable poles, increase options.stabilize_M_w');

        elseif strcmp(options.stab_mode, 'LMI')
            
            cvx_clear
            cvx_begin sdp
             
                variable a_k(N_a - 1, 1)
                variable b_k(N_b, 1)
                variable P(N_a-1, N_a-1) semidefinite

                % Companion matrix of coefficients a_k, V1
                C_coef = [zeros(N_a-2, 1); -1]; % Last row fills in coefficients a_k
                C_zero = [zeros(N_a-2, 1), eye(N_a-2); zeros(1, N_a-1)];

                % linear matrix inequality for Lyapunov stability:
                % P \succ 0
                % P - C'*P*C = P - (P * C)' * inv(P) * (P * C) \succ 0
                % Schur's complement: [[P, P*C]; [(P*C)', P]] \succ 0
                P >= options.stabilize_tol0 * eye(N_a-1);

                % Constrain P s.t. last row and column are e_{N_a-1} s.t. Schur matrix is LMI w.r.t. P and a_k 
                for n = 1:N_a-2
                    P(n, N_a-1) == 0;
                    P(N_a-1, n) == 0;
                end
                P(N_a - 1, N_a - 1) == 1;

                % P * C_coef * a_k' = C_coef * a_k'
                [[P, P * C_zero + C_coef * a_k']; ...
                [(P * C_zero + C_coef * a_k')', P]] >= options.stabilize_tol0 * eye(2 * (N_a-1) );

                % Objective
                f = wt_sqrt_k .* ((Fa * flipud([a_k; 1])) .* X - Fb * b_k);

                minimize(norm(f, 2))
                %minimize(sum(f' * f))
                
            cvx_end

            b_k = double(b_k)';
            a_k = double(flipud([a_k(:); 1]))';
            
            %eig(P)
            %roots(a_k)
            assert(isstable(b_k, a_k), 'unstable poles');

        elseif strcmp(options.stab_mode, 'sosbnd')

            % Constrained optimization of cascaded second-order-sections coefficients
            % Even N_b:
            % H_b(z) = (1 + c_{01} * z^{-1}) * \prod_{m=1}^{N_b/2 - 1} (c_{m0} + c_{m1} * z^{-1} + c_{m2} * z^{-2})
            % Odd N_b:
            % H_b(z) = \prod_{m=1}^{(N_b-1)/2} (c_{m0} + c_{m1} * z^{-1} + c_{m2} * z^{-2})
            
            % Even N_a:
            % H_a(z) = (1 + d_{01} * z^{-1}) * \prod_{m=1}^{N_a/2 - 1} (1 + d_{m1} * z^{-1} + d_{m2} * z^{-2})
            % Odd N_a:
            % H_a(z) = \prod_{m=1}^{(N_a-1)/2} (1 + d_{m1} * z^{-1} + d_{m2} * z^{-2})
            
            % Jury/Schur - Cohn inequalities for stability triangle:
            % [-1 -1; 1 -1; 0 1] *  [d_{m1}; d_{m2}] <= ones(3,1) - tau
        
            M_sos = floor(max(N_a/2, N_b/2));
    
            lb_sos = -inf(M_sos, 6);
            ub_sos = inf(M_sos, 6);
    
            % Stability inequalities
            A_stab_ineq = [];
            b_stab_ineq = [];
            zero_sos = zeros([M_sos, 6]);
            unity_bnd = 1 - options.stabilize_tol0;
            for m = 1:M_sos
    
                A_stab_ineq_mat_m = zero_sos;
                A_stab_ineq_mat_m(m, [5, 6]) = [-1, -1];
                A_stab_ineq = [A_stab_ineq; A_stab_ineq_mat_m(:)'];
                b_stab_ineq = [b_stab_ineq; unity_bnd];

                A_stab_ineq_mat_m = zero_sos;
                A_stab_ineq_mat_m(m, [5, 6]) = [1, -1];
                A_stab_ineq = [A_stab_ineq; A_stab_ineq_mat_m(:)'];
                b_stab_ineq = [b_stab_ineq; unity_bnd];

                ub_sos(m, 6) = unity_bnd;
            end
    
            % Equality a0 = 1
            for m = 1:M_sos
                lb_sos(m, 4) = 1;
                ub_sos(m, 4) = 1;
            end

            %Even N_b
            if rem(N_b, 2) == 0

                lb_sos(1,1) = 1; 
                ub_sos(1,1) = 1;

                lb_sos(1,3) = 0; 
                ub_sos(1,3) = 0;

                for m = (N_b/2 + 1):M_sos % Set to unity
                    lb_sos(m, 1:3) = [1 0 0];
                    ub_sos(m, 1:3) = [1 0 0];
                end

            else % Odd N_b

                for m = ((N_b-1)/2 + 1):M_sos % Set to unity
                    lb_sos(m, 1:3) = [1 0 0];
                    ub_sos(m, 1:3) = [1 0 0];
                end
                
            end
         
            %Even N_a
            if rem(N_a, 2) == 0

                lb_sos(1,4) = 1; 
                ub_sos(1,4) = 1;

                lb_sos(1,6) = 0;
                ub_sos(1,6) = 0;
                   
                for m = (N_a/2 + 1):M_sos % Set to unity
                    lb_sos(m, 4:6) = [1 0 0];
                    ub_sos(m, 4:6) = [1 0 0];
                end

            else %Odd N_a

                for m = ((N_a-1)/2 + 1):M_sos % Set to unity
                    lb_sos(m, 4:6) = [1 0 0];
                    ub_sos(m, 4:6) = [1 0 0];
                end

            end            
            
            if k == 1
                x0_sos = repmat([0 0 1 1 0 0], [M_sos, 1]);
            else
                x0_sos = sos_k;
            end

            if strcmp(options.sosbnd_solver, 'fmincon')
                % [sos_vec_k, fval_k, exitflag_k] = fmincon(@(x) func_sosbnd_vec(x, X, wt_sqrt_k, w), x0_sos(:), A_stab_ineq, b_stab_ineq, [], [], lb_sos(:), ub_sos(:), [], options.options_sosbnd_fmincon);
                % sos_k = reshape(sos_vec_k, [M_sos, 6]);
                [sos_k, fval_k, exitflag_k] = fmincon(@(x) func_sosbnd_mat(x, X, wt_sqrt_k, w), x0_sos, A_stab_ineq, b_stab_ineq, [], [], lb_sos, ub_sos, [], options.options_sosbnd_fmincon);

            elseif strcmp(options.sosbnd_solver, 'lsqnonlin')

                [sos_k, fval_k, ~, exitflag_k] = lsqnonlin(@(x) func_sosbnd_unroll_mat(x, X, wt_sqrt_k, w), x0_sos, lb_sos, ub_sos, A_stab_ineq, b_stab_ineq, [], [], [], options.options_sosbnd_lsqnonlin);

            else
                error('Unknown options.sosbnd_solver');
            end
            [z_sos, p_sos, k_sos] = sos2zp(sos_k);
            [b_sos_k, a_sos_k] = zp2tf(z_sos, p_sos, k_sos);
            
            b_k = b_sos_k(1:N_b);
            a_k = a_sos_k(1:N_a);

            assert(isstable(b_k, a_k), 'unstable poles, increase options.stabilize_tol0');
            
        else
            error('Unsupported options.stab_mode');
        end

        H_a_k = Fa * a_k(:);
        H_a_mag_prev = abs(H_a_k);

        % Compute error
        H_b_k = Fb * b_k(:);
        H_k = H_b_k ./ H_a_k;
        err_iters(k) = wt' * abs(H_k - X).^2;
        if err_iters(k) < err
            err = err_iters(k);
            b = b_k;
            a = a_k;
        end
    
    end

elseif strcmp(mode, 'minphase') 

    [~, h_mp_rceps] = ft_fit_minphase(abs(X), w, 1);
    X = freqz(h_mp_rceps, 1, w);

    for k = 1:options.max_iter

        wt_func_curr    = wt_func(H_a_mag_prev, wt_func_prev);
        wt_func_prev    = wt_func_curr;        
        wt_sqrt_k       = wt_sqrt ./ max(wt_func_curr, epsilon_sqrt);
        
        %figure; semilogx(w/(2*pi)*options.Fs, wt_func_curr, w/(2*pi)*options.Fs, H_a_mag_prev, 'linewidth', 2); grid on; axis tight; legend('curr', 'H', 'location', 'best');

        F = bsxfun(@times, [bsxfun(@times, Fa(:, 2:end), X), -Fb], wt_sqrt_k);
        Y = -(wt_sqrt_k .* X);
        x = lsqminnorm([real(F); imag(F)], [real(Y); imag(Y)]);
        
        b_k = x(N_a:end).';
        a_k = [1; x(1:(N_a - 1))].';
                       
        H_a_k = Fa * a_k(:);
        H_a_mag_prev = abs(H_a_k);
     
        % Compute error
        H_b_k = Fb * b_k(:);
        H_k = H_b_k ./ H_a_k;
        err_iters(k) = wt' * abs(H_k - X).^2;
        if err_iters(k) < err
            err = err_iters(k);
            b = b_k;
            a = a_k;
        end
    
    end

    if ~isminphase(b, a)
        [b, a] = ft_tf_minphase(b, a);
        err = wt' * abs(freqz(b, a, w) - X).^2;
    end

elseif strcmp(mode, 'allpass')

    assert(N_b == N_a, 'N_b must equal N_a');
    X = X ./ abs(X);

    % Pre-compute stabilization constraints
    if strcmp(options.stab_mode, 'realz')
    
        Fa_stab = real(exp(-1i * linspace(0, pi, options.stabilize_M_w)' * (0:(N_a-1)) ));
        A_stab_ineq = -Fa_stab(:, 2:end);
        b_stab_ineq = (1 - options.stabilize_tol0) * Fa_stab(:, 1);

        options_quadprog = optimoptions('quadprog', 'Display', 'none');
        
    end

    for k = 1:options.max_iter

        wt_func_curr    = wt_func(H_a_mag_prev, wt_func_prev);
        wt_func_prev    = wt_func_curr;        
        wt_sqrt_k       = wt_sqrt ./ max(wt_func_curr, epsilon_sqrt);
        
        %figure; semilogx(w/(2*pi)*options.Fs, wt_func_curr, w/(2*pi)*options.Fs, H_a_mag_prev, 'linewidth', 2); grid on; axis tight; legend('curr', 'H', 'location', 'best');

        F = bsxfun(@times, bsxfun(@times, Fa(:, 2:end), X) - fliplr(Fa(:, 1:end-1)), wt_sqrt_k);
        Y = wt_sqrt_k .* (Fa(:, end) - X);
        if strcmp(options.stab_mode, 'none')

            x = lsqminnorm([real(F); imag(F)], [real(Y); imag(Y)]);
            a_k = [1; x(1:(N_a - 1))].';
            b_k = fliplr(a_k);

        elseif strcmp(options.stab_mode, 'reflect')

            x = lsqminnorm([real(F); imag(F)], [real(Y); imag(Y)]);
            a_k = [1; x(1:(N_a - 1))].';
            a_k = polystab(a_k);
            b_k = fliplr(a_k);

        elseif strcmp(options.stab_mode, 'realz')

            F_re_im = [real(F); imag(F)];
            Y_re_im = [real(Y); imag(Y)];

            if size(F_re_im, 1) >= size(F_re_im, 2) % Exact or overdetermined 
                
                [x, fval, exitflag] = quadprog(F_re_im' * F_re_im, -F_re_im' * Y_re_im, A_stab_ineq, b_stab_ineq, ...
                    [], [], [], [], [], options_quadprog);

            else % Underdetermined

                % Try to find minimum norm solution
                 [x, fval, exitflag] = quadprog(eye(N_a - 1), zeros(N_a - 1, 1), A_stab_ineq, b_stab_ineq, ...
                     [real(F); imag(F)], [real(Y); imag(Y)], [], [], [], options_quadprog);
                 if exitflag ~= 1 % Revert to exact or overdetermined case
                    [x, fval, exitflag] = quadprog(F_re_im' * F_re_im, -F_re_im' * Y_re_im, A_stab_ineq, b_stab_ineq, ...
                        [], [], [], [], [], options_quadprog);
                 end
            end

            a_k = [1; x(1:(N_a - 1))].';
            b_k = fliplr(a_k);

            assert(isstable(b_k, a_k), 'unstable poles, increase options.stabilize_M_w');

        elseif strcmp(options.stab_mode, 'LMI')
            
            cvx_clear
            cvx_begin sdp
             
                variable a_k(N_a - 1, 1)
                variable P(N_a - 1, N_a - 1) semidefinite

                % Companion matrix of coefficients a_k, V1
                C_coef = [zeros(N_a-2, 1); -1]; % Last row fills in coefficients a_k
                C_zero = [zeros(N_a-2, 1), eye(N_a-2); zeros(1, N_a-1)];

                % linear matrix inequality for Lyapunov stability:
                % P \succ 0
                % P - C'*P*C = P - (P * C)' * inv(P) * (P * C) \succ 0
                % Schur's complement: [[P, P*C]; [(P*C)', P]] \succ 0
                P >= options.stabilize_tol0 * eye(N_a-1);

                % Constrain P s.t. last row and column are e_{N_a-1} s.t. Schur matrix is LMI w.r.t. P and a_k 
                for n = 1:N_a-2
                    P(n, N_a-1) == 0;
                    P(N_a-1, n) == 0;
                end
                P(N_a - 1, N_a - 1) == 1;

                % P * C_coef * a_k' = C_coef * a_k'
                [[P, P * C_zero + C_coef * a_k']; ...
                [(P * C_zero + C_coef * a_k')', P]] >= options.stabilize_tol0 * eye(2 * (N_a-1) );                
                
                % Objective
                f = wt_sqrt_k .* ((Fa * flipud([a_k; 1])) .* X - fliplr(Fa) * flipud([a_k; 1]));

                minimize(norm(f, 2))
                %minimize(sum(f' * f))

            cvx_end

            a_k = double(flipud([a_k(:); 1]))';
            b_k = fliplr(a_k);

            assert(isstable(b_k, a_k), 'unstable poles');
            
        elseif strcmp(options.stab_mode, 'sosbnd')

            % Constrained optimization of cascaded second-order-sections coefficients
            % N_a = N_b
            % Numerator second-order-sections are flipped coeffs of denominator

            % Even N_a:
            % H_b(z) = (c_{01} * z^{-1} + z^{-2}) * \prod_{m=1}^{N_a/2 - 1} (c_{m2} + c_{m1} * z^{-1} + z^{-2})
            % H_a(z) = (1 + c_{01} * z^{-1}) * \prod_{m=1}^{N_a/2 - 1} (1 + c_{m1} * z^{-1} + c_{m2} * z^{-2})

            % Odd N_a:
            % H_b(z) = \prod_{m=1}^{(N_a-1)/2} (c_{m2} + c_{m1} * z^{-1} + z^{-2})
            % H_a(z) = \prod_{m=1}^{(N_a-1)/2} (1 + c_{m1} * z^{-1} + c_{m2} * z^{-2})
                        
            % Jury/Schur - Cohn inequalities for stability triangle:
            % [-1 -1; 1 -1; 0 1] *  [c_{m1}; c_{m2}] <= ones(3,1) - tau
        
            M_sos = floor(max(N_a/2, N_b/2));
    
            lb_sos = -inf(M_sos, 6);
            ub_sos = inf(M_sos, 6);
    
            % Stability inequalities
            A_stab_ineq = [];
            b_stab_ineq = [];
            zero_sos = zeros([M_sos, 6]);
            unity_bnd = 1 - options.stabilize_tol0;
            for m = 1:M_sos
    
                A_stab_ineq_mat_m = zero_sos;
                A_stab_ineq_mat_m(m, [5, 6]) = [-1, -1];
                A_stab_ineq = [A_stab_ineq; A_stab_ineq_mat_m(:)'];
                b_stab_ineq = [b_stab_ineq; unity_bnd];

                A_stab_ineq_mat_m = zero_sos;
                A_stab_ineq_mat_m(m, [5, 6]) = [1, -1];
                A_stab_ineq = [A_stab_ineq; A_stab_ineq_mat_m(:)'];
                b_stab_ineq = [b_stab_ineq; unity_bnd];

                ub_sos(m, 6) = unity_bnd;
            end
    
            % Equality a0 = 1
            for m = 1:M_sos
                lb_sos(m, 4) = 1;
                ub_sos(m, 4) = 1;

                lb_sos(m, 3) = 1;
                ub_sos(m, 3) = 1;
            end

            %Even N_a
            if rem(N_a, 2) == 0

                lb_sos(1,4) = 1; 
                ub_sos(1,4) = 1;

                lb_sos(1,6) = 0;
                ub_sos(1,6) = 0;

            end

            % Equality constraints b = flip(a)
            A_stab_eq = [];
            b_stab_eq = [];
            for m  = 1:M_sos
                % A_stab_eq_mat_m = zero_sos;
                % A_stab_eq_mat_m(m, [3, 4]) = [1, -1];
                % A_stab_eq = [A_stab_eq; A_stab_eq_mat_m(:)'];
                % b_stab_eq = [b_stab_eq; 0];

                A_stab_eq_mat_m = zero_sos;
                A_stab_eq_mat_m(m, [2, 5]) = [1, -1];
                A_stab_eq = [A_stab_eq; A_stab_eq_mat_m(:)'];
                b_stab_eq = [b_stab_eq; 0];

                A_stab_eq_mat_m = zero_sos;
                A_stab_eq_mat_m(m, [1, 6]) = [1, -1];
                A_stab_eq = [A_stab_eq; A_stab_eq_mat_m(:)'];
                b_stab_eq = [b_stab_eq; 0];
            end

            if k == 1
                x0_sos = repmat([0 0 1 1 0 0], [M_sos, 1]);
            else
                x0_sos = sos_k;
            end

            if strcmp(options.sosbnd_solver, 'fmincon')
            
                % [sos_vec_k, fval_k, exitflag_k] = fmincon(@(x) func_sosbnd_vec(x, X, wt_sqrt_k, w), x0_sos(:), A_stab_ineq, b_stab_ineq, A_stab_eq, b_stab_eq, lb_sos(:), ub_sos(:), [], options.options_sosbnd_fmincon);
                % sos_k = reshape(sos_vec_k, [M_sos, 6]);
                [sos_k, fval_k, exitflag_k] = fmincon(@(x) func_sosbnd_mat(x, X, wt_sqrt_k, w), x0_sos, A_stab_ineq, b_stab_ineq, A_stab_eq, b_stab_eq, lb_sos, ub_sos, [], options.options_sosbnd_fmincon);
           
            elseif strcmp(options.sosbnd_solver, 'lsqnonlin')

                [sos_k, fval_k, ~, exitflag_k] = lsqnonlin(@(x) func_sosbnd_unroll_mat(x, X, wt_sqrt_k, w), x0_sos, lb_sos, ub_sos, A_stab_ineq, b_stab_ineq, A_stab_eq, b_stab_eq, [], options.options_sosbnd_lsqnonlin);
           
            else
                error('Unknown options.sosbnd_solver');
            end

            [z_sos, p_sos, k_sos] = sos2zp(sos_k);
            [b_sos_k, a_sos_k] = zp2tf(z_sos, p_sos, k_sos);
            
            a_k = a_sos_k(1:N_a);
            b_k = fliplr(a_k);

            assert(isstable(b_k, a_k), 'unstable poles, increase options.stabilize_tol0');

        else
            error('Unsupported options.stab_mode');            
        end
                               
        H_a_k = Fa * a_k(:);
        H_a_mag_prev = abs(H_a_k);
     
        % Compute error
        H_b_k = Fb * b_k(:);
        H_k = H_b_k ./ H_a_k;
        err_iters(k) = wt' * abs(H_k - X).^2;
        if err_iters(k) < err
            err = err_iters(k);
            b = b_k;
            a = a_k;
        end
    
    end

else 

    error('Unsupported mode');

end

% Additional outputs
output = [];
output.err_iters = err_iters;
output.stable = isstable(b, a);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if options.enable_disp && coder.target("MATLAB")

    fontsize = 16;
    linewidth = 2;

    hz_disp = logspace(log10(20), log10(options.Fs/2), 512);
    H_disp = freqz(b, a, hz_disp, options.Fs);

    hz_in = w / (2*pi) * options.Fs;
    H_in = freqz(b, a, hz_in, options.Fs);

    h_fig = figure;
    h_fig.Position = [100, 100, 800, 600];
    h_t = tiledlayout(2, 1);

    title_str = {['Transfer Function Fit: Mode = ', mode, ', Num = ', num2str(N_b), ', Den = ', num2str(N_a), ', Update = ', options.wt_mode, ', Stab = ', options.stab_mode]};
    if options.disp_output
         title_str{end+1} = ['Error = ', num2str(err), ', Stable = ', num2str(output.stable)];
    end
    title(h_t, title_str, 'fontsize', fontsize + 2);

    % Magnitude
    nexttile;
    semilogx(hz_in, mag2db(abs(X)), 'ro-', 'markersize', 4, 'linewidth', linewidth); hold on;
    semilogx(hz_disp, mag2db(abs(H_disp)), 'b-', hz_in, mag2db(abs(H_in)) - mag2db(abs(X)), 'g-', 'linewidth', 1.5 * linewidth); hold on;

    yline(0, 'k:', 'linewidth', 0.8 * linewidth);
    h_lg =  legend('Target Response', 'Fitted Response', 'Residual', ...
        'location', 'best', 'Orientation', 'horizontal');  set(h_lg, 'fontsize', fontsize - 1);
    xlabel('Frequency (Hz)', 'fontsize', fontsize); 
    ylabel('Magnitude (dB)', 'fontsize', fontsize);
    title('Magnitude Response', 'fontsize', fontsize + 1);
    grid on; axis tight;
    set(gca, 'fontsize', fontsize - 1);
    ylim(options.disp_dB_lim);
    xlim([min(hz_disp), max(hz_disp)]);

    % Phase
    nexttile;
    semilogx(hz_in, rad2deg(angle(X)), 'ro-', 'markersize', 4, 'linewidth', linewidth); hold on;
    semilogx(hz_disp, rad2deg(angle(H_disp)), 'b-', hz_in, rad2deg(angle(H_in ./ X)), 'g-', 'linewidth', 1.5 * linewidth); hold on;

    yline(0, 'k:', 'linewidth', 0.8 * linewidth);
    h_lg =  legend('Target Response', 'Fitted Response', 'Residual', ...
        'location', 'best', 'Orientation', 'horizontal');  set(h_lg, 'fontsize', fontsize - 1);
    xlabel('Frequency (Hz)', 'fontsize', fontsize); 
    ylabel('Phase (Degrees)', 'fontsize', fontsize);
    title('Phase Response', 'fontsize', fontsize + 1);
    grid on; axis tight;
    set(gca, 'fontsize', fontsize - 1);
    ylim(options.disp_deg_lim);
    xlim([min(hz_disp), max(hz_disp)]);

    err_iters
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Barycentric weighted mean from 1D cumulative distributions of f, g
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%f:     [N x 1]
%g:     [N x 1]
%alpha: Scalar between [0, 1]

%options:   struct
%options.M: Number of CDF interpolation points for u

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%h:     [N x 1]

function h = cdf_bm(f, g, alpha, options)

arguments
    f (:,1) double {mustBePositive} = 1;
    g (:,1) double {mustBePositive} = 1;
    alpha (1,1) double {mustBeNonnegative} = 1;

    options.M (1,1) double {mustBePositive} = 4096;
end

N = numel(f);
assert(N == numel(g), 'f, g size mismatch');
assert(alpha <= 1, 'alpha must be between [0, 1]');

if alpha == 0

    h = y;

elseif alpha == 1

    h = x;

else

    sum_f = sum(f);
    F = [0; cumsum(f)] / sum_f;
    F(end) = 1;

    sum_g = sum(g);
    G = [0; cumsum(g)] / sum_g;
    G(end) = 1;

    w = linspace(0, pi, N + 1)';
    u = linspace(0, 1, options.M)'; % Sampling points along inverse CDF

    F_inv = interp1(F, w, u); 
    G_inv = interp1(G, w, u);
    H_inv = alpha * F_inv + (1 - alpha) * G_inv;

    H = interp1(H_inv, u, w);
    h = diff(H) * (sum_f * alpha + sum_g * (1 - alpha) );
 
    ;
    %figure;  yyaxis left; plot(w(1:end-1), f, 'r-', w(1:end-1), g, 'b-', w(1:end-1), h, 'k-', 'linewidth', 2);
    % yyaxis right; plot(w, F, 'r--', w, G, 'b--', w, H, 'k--', 'linewidth', 2); grid on; axis tight; legend('f', 'g', 'h', 'F', 'G', 'H', 'location', 'best');

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute sosbnd objective and gradient over vectorized second-order-section coefficient matrix

%Input
%sos:       [M*6 x 1] Second-order-section [b10 b11 b12 a10 a11 a12; b20 b21 b22 a20 a21 a22; ...]
%X:         [N x 1]
%wt_sqrt:   [N x 1]
%w:         [N x 1]

%Output
%f:         Scalar Objective
%g_sos:     [M*6 x 1]

function [f, g] = func_sosbnd_vec(sos_vec, X, wt_sqrt, w)

arguments
    sos_vec (:,1) double = 0;
    X (:,1) double = 1;
    wt_sqrt (:,1) double = 1;
    w (:,:) double = 1;
end

M_vec = numel(sos_vec);
M = M_vec / 6;
assert(M == floor(M), 'number of elements in sos_vec must be multiple of 6');

sos = reshape(sos_vec, [M, 6]);
[f, g_sos] = func_sosbnd_mat(sos, X, wt_sqrt, w);
g = g_sos(:);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [f, g_sos] = func_sosbnd_mat(sos, X, wt_sqrt, w)
% Compute sosbnd objective and gradient over second-order-section coefficient matrix

%Input
%sos:       [M x 6] Second-order-section [b10 b11 b12 a10 a11 a12; b20 b21 b22 a20 a21 a22; ...]
%X:         [N x 1]
%wt_sqrt:   [N x 1]
%w:         [N x 1]

%Output
%f:         Scalar Objective
%g_sos:     [M x 6]

arguments
    sos (:,6) double = 0;
    X (:,1) double = 1;
    wt_sqrt (:,1) double = 1;
    w (:,:) double = 1;
end

M = size(sos,1);
N = numel(X);
N_wt = numel(wt_sqrt);
N_w = numel(w);

assert(N == N_wt, 'N_wt mismatch N');
assert(N == N_w, 'N_w mismatch N');

z   = exp(-1i * w * 1);
zsq = exp(-1i * w * 2);

H_b_unroll = ones(N,1) * sos(:,1)' + z .* sos(:,2)' + zsq .* sos(:,3)';   %[N x M]
H_a_unroll = ones(N,1) * sos(:,4)' + z .* sos(:,5)' + zsq .* sos(:,6)';   %[N x M]

% H_b = prod(H_b_unroll, 2); % [N x 1]
% H_a = prod(H_a_unroll, 2); % [N x 1]
H_b = exp(sum(log(H_b_unroll), 2)); % [N x 1] % prod equivalent with less overflow/underflow
H_a = exp(sum(log(H_a_unroll), 2)); % [N x 1]

H_a_X = H_a .* X;          % [N x 1]

res = H_a_X - H_b;    % [N x 1]
res_wt = wt_sqrt .* res; % [N x 1]

f = res_wt' * res_wt;

% Compute gradient
if nargout > 1

    dres_dsos = zeros([N, M, 6]); % [N x M x 6]
    for m = 1:M
    
    %    dres_dsos(:, m, 1) = -H_b ./ H_b_unroll(:, m);
        dres_dsos(:, m, 1) = -exp(sum(log(H_b_unroll(:, [1:(m-1), (m+1):M] ) ), 2)); % prod equivalent with less overflow/underflow
        dres_dsos(:, m, 2) = dres_dsos(:, m, 1) .* z;
        dres_dsos(:, m, 3) = dres_dsos(:, m, 1) .* zsq;
    
    %    dres_dsos(:, m, 4) = H_a_X ./ H_a_unroll(:, m);
        dres_dsos(:, m, 4) = exp(sum(log(H_a_unroll(:, [1:(m-1), (m+1):M] ) ), 2)) .* X; % prod equivalent with less overflow/underflow
        dres_dsos(:, m, 5) = dres_dsos(:, m, 4) .* z;
        dres_dsos(:, m, 6) = dres_dsos(:, m, 4) .* zsq;
    
    end
    
    df_dres = 2 * bsxfun(@times, res_wt, wt_sqrt);  %[N x 1]
    
    g_sos = zeros([M, 6]);
    for n = 1:N
        g_sos = g_sos + conj(df_dres(n)) * reshape(dres_dsos(n,:,:), [M, 6]);
    end
    g_sos = real(g_sos);
    ;

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [F, J] = func_sosbnd_unroll_mat(sos, X, wt_sqrt, w)
% Compute sosbnd unrolleed objective and Jacobian over second-order-section coefficient matrix

%Input
%sos:       [M x 6] Second-order-section [b10 b11 b12 a10 a11 a12; b20 b21 b22 a20 a21 a22; ...]
%X:         [N x 1]
%wt_sqrt:   [N x 1]
%w:         [N x 1]

%Output
%F:         [2 * N x 1]
%J:         [2 * N x (M * 6)]

arguments
    sos (:,6) double = 0;
    X (:,1) double = 1;
    wt_sqrt (:,1) double = 1;
    w (:,:) double = 1;
end

M = size(sos,1);
N = numel(X);
N_wt = numel(wt_sqrt);
N_w = numel(w);

assert(N == N_wt, 'N_wt mismatch N');
assert(N == N_w, 'N_w mismatch N');

z   = exp(-1i * w * 1);
zsq = exp(-1i * w * 2);

H_b_unroll = ones(N,1) * sos(:,1)' + z .* sos(:,2)' + zsq .* sos(:,3)';   %[N x M]
H_a_unroll = ones(N,1) * sos(:,4)' + z .* sos(:,5)' + zsq .* sos(:,6)';   %[N x M]

% H_b = prod(H_b_unroll, 2); % [N x 1]
% H_a = prod(H_a_unroll, 2); % [N x 1]
H_b = exp(sum(log(H_b_unroll), 2)); % [N x 1] % prod equivalent with less overflow/underflow
H_a = exp(sum(log(H_a_unroll), 2)); % [N x 1]

H_a_X = H_a .* X;          % [N x 1]

res = H_a_X - H_b;    % [N x 1]
res_wt = wt_sqrt .* res; % [N x 1]

F = [real(res_wt)'; imag(res_wt)'];     % [2 x N]
F = F(:);                               % [2 * N x 1] Real/Imag interleaved rows

% Compute Jacobian
if nargout > 1

    dres_dsos = zeros([N, M, 6]); % [N x M x 6]
    for m = 1:M
    
    %    dres_dsos(:, m, 1) = -H_b ./ H_b_unroll(:, m);
        dres_dsos(:, m, 1) = -exp(sum(log(H_b_unroll(:, [1:(m-1), (m+1):M] ) ), 2)); % prod equivalent with less overflow/underflow
        dres_dsos(:, m, 2) = dres_dsos(:, m, 1) .* z;
        dres_dsos(:, m, 3) = dres_dsos(:, m, 1) .* zsq;
    
    %    dres_dsos(:, m, 4) = H_a_X ./ H_a_unroll(:, m);
        dres_dsos(:, m, 4) = exp(sum(log(H_a_unroll(:, [1:(m-1), (m+1):M] ) ), 2)) .* X; % prod equivalent with less overflow/underflow
        dres_dsos(:, m, 5) = dres_dsos(:, m, 4) .* z;
        dres_dsos(:, m, 6) = dres_dsos(:, m, 4) .* zsq;
    
    end
     
    J = zeros([2 * N, M, 6]); % Real/Imag interleaved rows
    for n = 1:N
        J_mat_n =  reshape(dres_dsos(n,:,:), [M, 6]);
        J(2*n-1, :, :) = wt_sqrt(n) * real(J_mat_n);
        J(2*n, :, :)   = wt_sqrt(n) * imag(J_mat_n);
    end
    J = reshape(J, [2 * N, M * 6]);
    ;

end