function [d, err, h_figs] = ft_fit_delay(ph, w, mode, options)
% Fit fractional sample delay to target phase responses

% Delay transfer function:  H(w, d)  = exp(-1i * w * d)
% Complex phase target:     H(w, ph) = exp(1i * w * ph)

% mode = 'radls':    Radian least-squares fits line to unwrapped phase. Requires small spacing between w(m+1), w(m+1)
%                    min_{a,d} sum_w wt_w *  | a - d * w - unwrap(ph)_w |^2

% mode = 'cpxls':    Complex least-squares searches grid in span of d_lim, brackets the limits over local candidates, then performs gradient descent
%                    min_d sum_w wt_w * |H(w, d) - H(w, ph)|^2,    s.t. d_lim(1) <= d <= d_lim(2)

% mode = 'match':    Matched filtering searches grid in span of d_lim, brackets the limits over local candidates, then performs gradient descent
%                    max_d sum_w wt_w * real(H(w, d) / H(w, ph)),  s.t. d_lim(1) <= d <= d_lim(2)

% where wt_w is frequency weighting at w specified in options.wt

% Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%ph:            [N x M] N phase responses (radians), M functions
%w:             [N x 1] Angular frequency (radians / sample) [0 to 2 * pi]
%mode:          String, fitting method {'radls', 'cpxls', 'match'} 

%options:               struct
%options.wt:            [N x 1] Frequency weighting, [] for unity

%options.enable_disp:   Logical, if true, plot fit and error
%options.d_lim:         [1 x 2]  Sample delay d limits [min, max]
%options.Fs:            Sample rate for display

%options.max_cands:     Maximum number of local candidates for gradient descent in mode = {'cpxls', 'match'}

%options.options_cpxls_lsqnonlin    Options struct for mode = 'cpxls', lsqnonlin
%options.options_match_fmincon:     Options struct for mode = 'match', fmincon

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%d:             [1 x M] Fractional sample delay
%err:           [1 x M] Sum of squared modulus complex residual errors:  sum_w wt_w * |H(w, d) - H(w, ph)|^2
%h_figs:        [1 x M] cell array of figure handles

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sample usage: Compare delay estimate methods

% rng(4234);
% N = 512;
% N_bins = 512;
% d_ref = 300.5;
% d_std = 20;
% W = exp( - ((0:N-1)' - d_ref).^2 / (2 * d_std.^2) );
% x = randn(N,1) .* W;
% figure; plot(x); grid on; axis tight;

% % Uniform frequency
% [X_uni, w_uni] = freqz(x, 1, N_bins);
% ph_uni = angle(X_uni);

% enable_disp = true;
% %wt = ft_freq_wt(w_uni / (2 * pi) * 48000, 'logQuad');
% wt = [];

% [d_radls, err_radls] = ft_fit_delay(ph_uni, w_uni, 'radls', 'wt', wt, 'enable_disp', enable_disp)
% [d_cpxls, err_cpxls] = ft_fit_delay(ph_uni, w_uni, 'cpxls', 'wt', wt, 'enable_disp', enable_disp, 'd_lim', [0, 800])
% [d_match, err_match] = ft_fit_delay(ph_uni, w_uni, 'match', 'wt', wt, 'enable_disp', enable_disp, 'd_lim', [0, 800])

% % log-space frequency
% w_log = logspace(log10(0.05), log10(pi), N_bins)';
% [X_log] = freqz(x, 1, w_log);
% ph_log = angle(X_log);
% wt = [];

% [d_radls, err_radls] = ft_fit_delay(ph_log, w_log, 'radls', 'wt', wt, 'enable_disp', enable_disp)
% [d_cpxls, err_cpxls] = ft_fit_delay(ph_log, w_log, 'cpxls', 'wt', wt, 'enable_disp', enable_disp, 'd_lim', [0, 800])
% [d_match, err_match] = ft_fit_delay(ph_log, w_log, 'match', 'wt', wt, 'enable_disp', enable_disp, 'd_lim', [0, 800])


arguments

    ph (:,:) double = 1;
    w (:,1) double = 0;
    mode (1,:) char {mustBeMember(mode, {'radls', 'cpxls', 'match'} )} = 'cpxls';

    options.wt (:,1) double {mustBePositive} = [];

    options.enable_disp (1,1) logical = false;
    options.d_lim (1,2) double {mustBeFinite(options.d_lim)} = [-8192, 8192];
    options.Fs (1,1) double {mustBeNonnegative} = 48000;

    options.max_cands (1,1) double {mustBePositive, mustBeInteger} = 10;

    options.options_cpxls_lsqnonlin = optimoptions("lsqnonlin", ...
            Algorithm="interior-point", ...
            SpecifyObjectiveGradient=true, SpecifyConstraintGradient=true, CheckGradient=false, ...
            Display="off", ...
            FunctionTolerance=1e-8, ConstraintTolerance=1e-8, OptimalityTolerance=1e-10, StepTolerance=1e-10, ...
            MaxIterations=1000, MaxFunctionEvaluations = 10000);

    options.options_match_fmincon = optimoptions("fmincon", ...
            Algorithm="interior-point", ...
            SpecifyObjectiveGradient=true, SpecifyConstraintGradient=true, CheckGradient=false, ...
            Display="off", ...
            FunctionTolerance=1e-8, ConstraintTolerance=1e-8, OptimalityTolerance=1e-10, StepTolerance=1e-10, ...
            MaxIterations=1000, MaxFunctionEvaluations = 10000);

end

assert(options.d_lim(1) <= options.d_lim(2), 'options.d_lim must be ascending or equal');
assert(issorted(w, 'strictascend'), 'w must be ascending');

[N, M] = size(ph);
assert(N == numel(w), 1, 'size w mismatch N');

if isempty(options.wt)
    wt = ones(N, 1);
else
    wt = options.wt;
end
assert(N == numel(wt), 'X, options.wt size mismatch');
wt_sqrt = sqrt(wt);

H_ph = exp(1i * ph);            %[N x M]

if strcmp(mode, 'radls') % Radian least-squares
    
    % min_{a,d} sum_w wt_w * | a - d * w - unwrap(ph)_w |^2
    % Variable format: x = [a; d];
    x = bsxfun(@times, [ones(N, 1), -w(:)], wt_sqrt) \ bsxfun(@times, unwrap(ph), wt_sqrt);
    d = x(2, :);

    ;
    %figure; plot(w, rad2deg(unwrap(ph)), 'rx', w, rad2deg([ones(N, 1), -w(:)] * x), 'b-', 'linewidth', 1.5); grid on; axis tight;

elseif strcmp(mode, 'cpxls') % Complex least-squares
    
    % min_d sum_w wt_w * |H(w, d) - H(w, ph)|^2,    s.t. d_lim(1) <= d <= d_lim(2)
    d = zeros(1, M);
    
    d_grid = options.d_lim(1):options.d_lim(2);
    N_grid = numel(d_grid);

    for m = 1:M
        
        err_grid = zeros(1, N_grid);
        for n = 1:N_grid

            H_grid_mn = exp(-1i * w * d_grid(n));
            err_grid(n) = sum( bsxfun(@times, abs(H_grid_mn - H_ph(:, m)).^2, wt), 1);
        end

        % Fine-tune over local candidates
        [~, idx] = sort(err_grid, 'ascend');
        idx = idx(1:min(N_grid, options.max_cands)); % Candidate indices

        d(m) = d_grid(idx(1));
        fval_m = err_grid(idx(1));

        for n = idx

            [d_mn, fval_mn, ~, exitflag_mn] = lsqnonlin(@(x) f_cpxls_lsqnonlin(x, H_ph(:, m), w, wt_sqrt ), d_grid(n), ... 
                max(d_grid(n)-1, options.d_lim(1)), min(d_grid(n)+1, options.d_lim(2)), [],[],[],[],[], options.options_cpxls_lsqnonlin);            

            if fval_mn < fval_m
                d(m) = d_mn;
                fval_m = fval_mn;
            end

        end

    end

elseif strcmp(mode, 'match')

    % max_d sum_w wt_w * real(H(w, d) ./ H(w, ph)),    s.t. d_lim(1) <= d <= d_lim(2)
    d = zeros(1, M);
    
    d_grid = options.d_lim(1):options.d_lim(2);
    N_grid = numel(d_grid);

    for m = 1:M
        
        corr_grid = zeros(1, N_grid);
        for n = 1:N_grid

            H_grid_mn = exp(-1i * w * d_grid(n));
            corr_grid(n) = sum( bsxfun(@times, real(H_grid_mn ./ H_ph(:, m)), wt), 1);
        end

        % Fine-tune over local candidates
        [~, idx] = sort(corr_grid, 'descend');
        idx = idx(1:min(N_grid, options.max_cands)); % Candidate indices

        d(m) = d_grid(idx(1));
        fval_m = corr_grid(idx(1));

        for n = idx

            [d_mn, fval_mn, exitflag_mn] = fmincon(@(x) f_match_fmincon(x, ph(:, m), w, wt ), d_grid(n), ... 
                [],[],[],[], max(d_grid(n)-1, options.d_lim(1)), min(d_grid(n)+1, options.d_lim(2)), [], options.options_match_fmincon);            
            fval_mn = -fval_mn; % Maximization

            if fval_mn > fval_m
                d(m) = d_mn;
                fval_m = fval_mn;
            end

        end

    end


else
    error('Unknown mode');
end

H_d  = exp(-1i * w * d);        %[N x M]
err = sum( bsxfun(@times, abs(H_d - H_ph).^2, wt), 1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot fitting errors
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
h_figs = [];
if options.enable_disp && coder.target("MATLAB")
    
    h_figs = cell(1,M);

    for m = 1:M

        H_m = [ H_ph(:,m), H_d(:,m), H_d(:,m) ./ H_ph(:,m) ];        
        hz = w / (2 * pi) * options.Fs;

        h_figs{m} = plot_cpx_resp(H_m, hz, 'title_name', ['Frequency Response Delay Fit: d = ', num2str(d(m)), ', err = ', num2str(err(m)), ', m = ', num2str(m), ', mode = ', mode], ...
            'show_mag', false,  'linewidth', 2, 'fontsize', 16, ...
             'resp_names', {'Target', 'Fitted', 'Error'});
        ylim([-180, 180]);

        colororder( ["red", "blue", "green"] );
    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [F_reim, J_reim] = f_cpxls_lsqnonlin(d, H_ph, w, wt_sqrt)
% Complex least-squares objective for lsqnonlin

%Input
%d:             Scalar delay
%H_ph:          [N x 1] N phase responses
%w:             [N x 1] Angular frequency (radians / sample) [0 to 2 * pi]
%wt_sqrt:       [N x 1] Weighting (sqrt)

%Output
%F:             [N x 1] Function values
%J:             [N x 1] Jacobian

arguments
    d (1,1) double = 0;
    H_ph (:,1) double = 0;
    w (:,1) double = 0;
    wt_sqrt (:,1) double = 1;
end

H_d = exp(-1i * w * d);
F = wt_sqrt .* (H_d - H_ph);
J = wt_sqrt .* H_d .* (-1i * w);

F_reim = [real(F); imag(F)];
J_reim = [real(J); imag(J)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [f, grad] = f_match_fmincon(d, ph, w, wt)
% Match filter objective for fmincon

%Input
%d:             Scalar delay
%ph:            [N x 1] N phase responses (radians)
%w:             [N x 1] Angular frequency (radians / sample) [0 to 2 * pi]
%wt:            [N x 1] Weighting

%Output
%f:             [N x 1] Objective
%grad:          [N x 1] Gradient

arguments
    d (1,1) double = 0;
    ph (:,1) double = 0;
    w (:,1) double = 0;
    wt (:,1) double = 1;
end

d_ph = -w * d - ph;

f_corr = cos(d_ph);
f = -wt' * f_corr;

grad = -wt' * (sin(d_ph) .* w);

%f_ref = sum( bsxfun(@times, real(exp(-1i * w * d) ./ exp(1i * ph)), wt), 1);
;
