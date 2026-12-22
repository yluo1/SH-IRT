function [sos, parsos, err, output] = ft_fit_tf_pb(X, w, N_sos, options)
% Least squares fit of parallel bi-quadratic transfer function numerator / denominator coefficients
% to frequency response matrix X: Global optimization with stability constrained on parallel poles

% min sum_{n=1}^N wt(n) * |H(w_n) - X(n)|^2     s.t.

% Parallel bi-quadratic transfer function form:
% H(z) = \sum_{m=1}^{N_sos} (b_{m0} + b_{m1} * z^{-1} + b_{m2} * z^{-2}) 
%                         / (1      + a_{m1} * z^{-1} + a_{m2} * z^{-2})
% z = exp(1i * w)

% Jury/Schur - Cohn inequalities for stability triangle:
% [-1 -1; 1 -1; 0 1] *  [a_{m1}; a_{m2}] <= ones(3,1) - tau

% Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Input
% X:         [N x 1] N frequency responses
% w:         [N x 1] Angular frequency (radians / sample) [0 to 2 * pi]
% N_sos:     Number of parallel second-order sections

% options:              struct

% options.max_iter:     Maximum number of iterations
% options.wt:           [N x 1]: Frequency weighting, [] for unity
% options.tau:          Unity-bound tolerance for Jury/Schur - Cohn inequalities

% options.solver:       String, solver type {'fmincon', 'lsqnonlin'}

% options.x0_parsos:    [N_sos x 6] Initial guess
% options.num_rand0:    Number of random initial guesses

% options.enable_disp:  Logical, if true, plot fit
% options.Fs:           Sample rate for display
% options.disp_dB_lim:  [1 x 2] dB [min, max]
% options.disp_deg_lim: [1 x 2] degree [min, max]
% options.disp_output:  Logical, if true, include outputs in title display

% options.options_fmincon:      Options struct for options.solver = 'fmincon'
% options.options_lsqnonlin:    Options struct for options.solver = 'lsqnonlin'

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%sos:       [N_sos x 6]   Second-order section (cascade)
%parsos:    [N_sos x 6]   Second-order section (parallel)
%err:       Scalar, wt' * abs((Fb * b(:) ./ (Fa * a(:))) - X).^2;

%output:    struct

%output.stable:     Logical, true if sos is stable
%output.funcCount:          Function count per initial guess
%output.totalFuncCount:     Total function count
%output.meanFuncCount:      Mean function count
%output.stdFuncCount:       Standard deviation function count


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Compare ft_fit_tf_pb.m to ft_fit_tf.m 

% rng(76557);
% Fs = 48000;
% N_sos_ref = 6;
% N_ref = 2 * N_sos_ref + 1;
% b_ref = randn(1, N_ref);
% a_ref = randn(1, N_ref);
% a_ref = polystab(a_ref);
% 
% freq = logspace(log10(20), log10(Fs/2), 512)';
% w = freq / Fs * (2 * pi);
% X = freqz(b_ref, a_ref, w);
% 
% N_sos = 4;
% N_ba = 9;
% max_iter = 100;

% [b_none, a_none]  = ft_fit_tf(X, w, N_ba, N_ba, 'unconstr', 'wt_mode', 'AM', 'stab_mode', 'none', 'max_iter', max_iter, 'enable_disp', true);

% [sos_pb_fmincon, ~, ~, output_fmincon]        = ft_fit_tf_pb(X, w, N_sos,  'max_iter', max_iter, 'solver', 'fmincon', 'enable_disp', true);
% [sos_pb_lsqnonlin, ~, ~, output_lsqnonlin]    = ft_fit_tf_pb(X, w, N_sos,  'max_iter', max_iter, 'solver', 'lsqnonlin', 'enable_disp', true);

% rng(634);
% [sos_pb_fmincon_multi, ~, ~, output_fmincon_multi] = ft_fit_tf_pb(X, w, N_sos,  'max_iter', max_iter, 'solver', 'fmincon', 'num_rand0', 40, 'enable_disp', true);

% rng(634);
% [sos_pb_lsqnonlin_multi, ~, ~, output_lsqnonlin_multi] = ft_fit_tf_pb(X, w, N_sos,  'max_iter', max_iter, 'solver', 'lsqnonlin', 'num_rand0', 40, 'enable_disp', true);

arguments
    X (:,1) double = 1;
    w (:,1) double = 0;

    N_sos (1,1) double {mustBePositive, mustBeInteger} = 1;

    options.wt (:,1) double {mustBePositive} = [];
    options.max_iter (1,1) double {mustBePositive, mustBeInteger} = 40;
    options.tau (1,1) double {mustBeNonnegative} = 1e-6; 

    options.solver (1,:) char {mustBeMember(options.solver, {'fmincon', 'lsqnonlin'})} = 'lsqnonlin';

    options.x0_parsos (:,6) double = repmat([0 0 1 1 0 0], [N_sos, 1]);
    options.num_rand0 (1,1) double {mustBeNonnegative, mustBeInteger} = 0;

    options.enable_disp (1,1) logical = false;
    options.Fs (1,1) double {mustBePositive} = 48000;
    options.disp_dB_lim (1,2) double = [-inf, inf];
    options.disp_deg_lim (1,2) double = [-180, 180];
    options.disp_output (1,1) logical = true;

    options.options_fmincon = optimoptions("fmincon", ...
        Algorithm="sqp", EnableFeasibilityMode=false, ...
        SpecifyObjectiveGradient=true, SpecifyConstraintGradient=true, CheckGradient=false, ...
        Display="off", ScaleProblem=true, ...
        FunctionTolerance=1e-8, ConstraintTolerance=1e-8, OptimalityTolerance=1e-10, StepTolerance=1e-8, ...
        MaxIterations=1000, MaxFunctionEvaluations = 10000);

    options.options_lsqnonlin = optimoptions("lsqnonlin", ...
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

options_fmincon = options.options_fmincon;
options_fmincon.MaxIterations = options.max_iter;

options_lsqnonlin = options.options_lsqnonlin;
options_lsqnonlin.MaxIterations = options.max_iter;


% Set bounds    
lb_sos = -inf(N_sos, 6);
ub_sos = inf(N_sos, 6);

% Stability inequalities
A_stab_ineq = [];
b_stab_ineq = [];
zero_sos = zeros([N_sos, 6]);
unity_bnd = 1 - options.tau;
assert(unity_bnd > 0, 'options.tau must be between [0, 1)');

for m = 1:N_sos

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
for m = 1:N_sos
    lb_sos(m, 4) = 1;
    ub_sos(m, 4) = 1;
end

% Setup initial guess
assert(size(options.x0_parsos, 1) == N_sos, 'options.x0_parsos size mismatch N_sos');
x0_parsos = options.x0_parsos;

% Generate random initial guesses satisfying stability requirements
for k = 1:options.num_rand0
    
    u = rand(N_sos, 3);
    u = bsxfun(@rdivide, u, sum(u, 2));

    % Sample in convex null of stability triangle
    a_k = u * [2 * unity_bnd, unity_bnd; -2 * unity_bnd, unity_bnd; 0, -unity_bnd]; % [N_sos x 2]
    b_k = randn(N_sos, 3);
    x0_k = [b_k, ones(N_sos, 1), a_k];
    x0_parsos = cat(3, x0_parsos, x0_k);
end

K = size(x0_parsos, 3);
funcCount = zeros(K, 1);

parsos = repmat([1 0 0 1 0 0], [N_sos, 1]);
fval = inf;
for k = 1:K
    x0_parsos_k = x0_parsos(:,:,k);
    
    if strcmp(options.solver, 'fmincon')

%    [parsos_vec_k, fval_k, exitflag_k] = fmincon(@(x) func_parsos_vec(x, X, wt_sqrt, w), x0_parsos_k(:), A_stab_ineq, b_stab_ineq, [], [], lb_sos(:), ub_sos(:), [], options_fmincon);    
%    parsos_k = reshape(parsos_vec_k, [N_sos, 6]);

        [parsos_k, fval_k, exitflag_k, output_k] = fmincon(@(x) func_parsos_mat(x, X, wt_sqrt, w), x0_parsos_k, A_stab_ineq, b_stab_ineq, [], [], lb_sos, ub_sos, [], options_fmincon);    
        
    elseif strcmp(options.solver, 'lsqnonlin')

        [parsos_k, fval_k, ~, exitflag_k, output_k] = lsqnonlin(@(x) func_parsos_unroll_mat(x, X, wt_sqrt, w), x0_parsos_k, lb_sos, ub_sos, A_stab_ineq, b_stab_ineq, [], [], [], options_lsqnonlin);    

    else
        error('Unknown options.solver');
    end
    
    % Record statistics
    funcCount(k) = output_k.funcCount;
    
    if fval_k < fval
        fval = fval_k;
        parsos = parsos_k;
    end
end

% Compute zeros, poles, gain of each parallel section
z_parsos = complex(zeros(N_sos, 2));
p_parsos = complex(zeros(N_sos, 2));
k_parsos = zeros(N_sos, 1);
for m = 1:N_sos
    [z_parsos(m,:), p_parsos(m,:), k_parsos(m)] = tf2zpk(parsos(m, 1:3), parsos(m, 4:6));
end

% Convert numerator into polynomial coeffs
b = zeros(1, 2 * N_sos + 1);
for m = 1:N_sos
    p_parson_m = p_parsos([1:(m-1), (m+1):N_sos], :).';
    [b_m] = zp2tf([z_parsos(m,:).'; p_parson_m(:)], 0, k_parsos(m));
    b = b + b_m;
end
% Compute zeros, combine poles
[z_sos, ~, k_sos] = tf2zpk(b, 1);
p_sos = p_parsos(:).';    
sos = zp2sos(z_sos, p_sos, k_sos);

% Compute error
H = freqz([sos; 1 0 0 1 0 0], w);
err = wt' * abs(H - X).^2;

% Additional outputs
output = [];
output.stable = isstable([sos; 1 0 0 1 0 0]);
output.funcCount = funcCount;
output.totalFuncCount = sum(funcCount);
output.meanFuncCount = mean(funcCount);
output.stdFuncCount = std(funcCount);

assert(output.stable, 'unstable, increase options.tau')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plotting
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if options.enable_disp && coder.target("MATLAB")

    fontsize = 16;
    linewidth = 2;

    hz_disp = logspace(log10(20), log10(options.Fs/2), 512);
    H_disp = freqz([sos; 1 0 0 1 0 0], hz_disp, options.Fs);

    hz_in = w / (2*pi) * options.Fs;
    H_in = freqz([sos; 1 0 0 1 0 0], hz_in, options.Fs);

    h_fig = figure;
    h_fig.Position = [100, 100, 800, 600];
    h_t = tiledlayout(2, 1);

    title_str = {['Parallel Bi-quadratic Transfer Function Fit: Num SOS = ', num2str(N_sos)]};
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

end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute parallel sos objective and gradient over vectorized second-order-section coefficient matrix

%Input
%sos:       [M*6 x 1] Second-order-section [b10 b11 b12 a10 a11 a12; b20 b21 b22 a20 a21 a22; ...]
%X:         [N x 1]
%wt_sqrt:   [N x 1]
%w:         [N x 1]

%Output
%f:         Scalar Objective
%g_sos:     [M*6 x 1]

function [f, g] = func_parsos_vec(sos_vec, X, wt_sqrt, w)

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
[f, g_sos] = func_parsos_mat(sos, X, wt_sqrt, w);
g = g_sos(:);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [f, g_sos] = func_parsos_mat(sos, X, wt_sqrt, w)
% Compute parallel sos objective and gradient over second-order-section coefficient matrix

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
H_ba       = sum(H_b_unroll ./ H_a_unroll, 2); % [N x 1]

res = H_ba - X;    % [N x 1]
res_wt = wt_sqrt .* res; % [N x 1]

f = res_wt' * res_wt;

% Compute gradient
if nargout > 1
    
    dres_dsos = zeros([N, M, 6]); % [N x M x 6]
    for m = 1:M
    
        dres_dsos(:, m, 1) = 1 ./ H_a_unroll(:, m);
        dres_dsos(:, m, 2) = dres_dsos(:, m, 1) .* z;
        dres_dsos(:, m, 3) = dres_dsos(:, m, 1) .* zsq;
    
        dres_dsos(:, m, 4) = -H_b_unroll(:, m) ./ (H_a_unroll(:, m).^2);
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
function [F, J] = func_parsos_unroll_mat(sos, X, wt_sqrt, w)
% Compute parallel sos unrolled objective and Jacobian over second-order-section coefficient matrix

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
H_ba       = sum(H_b_unroll ./ H_a_unroll, 2); % [N x 1]

res = H_ba - X;    % [N x 1]
res_wt = wt_sqrt .* res; % [N x 1]

F = [real(res_wt)'; imag(res_wt)'];     % [2 x N]
F = F(:);                               % [2 * N x 1] Real/Imag interleaved rows

% Compute Jacobian
if nargout > 1

    dres_dsos = zeros([N, M, 6]); % [N x M x 6]
    for m = 1:M
    
        dres_dsos(:, m, 1) = 1 ./ H_a_unroll(:, m);
        dres_dsos(:, m, 2) = dres_dsos(:, m, 1) .* z;
        dres_dsos(:, m, 3) = dres_dsos(:, m, 1) .* zsq;
    
        dres_dsos(:, m, 4) = -H_b_unroll(:, m) ./ (H_a_unroll(:, m).^2);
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

