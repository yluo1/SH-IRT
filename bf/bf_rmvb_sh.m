function [W, fval, h_figs] = bf_rmvb_sh(C_arr, is_real, freq, theta, phi, psi_cap, mode, options)
% Robust minimum variance beamformer design with optional null space,
% electrical gain, and channel gain constraints (bf_rmvb.sh)

% with steering vectors in direction (theta, phi) and 
% spatial covariances R computed from spherical harmonic expansions C_arr
% subject to ellipsoid ball with covariance A sampled locally near steering direction

% min_{W, lambda} W'*R*W   s.t. 
% Re(W'*v) - ||A' * W|| >= 1,

% Ellipsoid construction methods:
% options.mode_A = 'mve':       Minimum volume ellipsoid (requires cvx for SDP)
% options.mode_A = 'pca':       Principal component ellipsoid
% options.mode_A = 'custom':    Specify custom ellipsoid covariance in options.A_custom

% Optional constraints:
% options.steer_dtheta0:    If true, enforce smooth derivative of beamformer response w.r.t. theta at steering direction
% options.steer_dphi0:      If true, enforce smooth derivative of beamformer response w.r.t. phi at steering direction

% Reference: Lorenz, R. G., & Boyd, S. P. (2005). Robust minimum variance beamforming.
% IEEE transactions on signal processing, 53(5), 1684-1696.

% Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%C_arr:     [(L_C + 1)^2 X N x M]   SH expansion of array, L_C max-order, N channels, M frequencies
%is_real:   Logical, if true, evaluate real SH

%freq:      [1 x M]   Frequency in Hz

%theta:     Steering co-latitude (0, pi)
%phi:       Steering azimuth (0, 2 * pi)

%psi_cap:   Angular radius of cap (radians) for computing steering vector ellipsoid

%mode:      String, spatial covariance R compute method {'uniform', 'density', 'direction', 'custom'}

%options:   struct

%options.mode_A:        String, ellipsoid method {'mve', 'pca', 'custom'}
%options.A_custom:      [N x N x M] Custom ellipsoid covariance matrix over frequency for mode_A = 'custom'
%opitons.N_A:           Number of steering vectors to sample when computing ellipsoid

%options.R_pdf:         [(L_R + 1)^2 X 1] or [(L_R + 1)^2 X M]  SH density expansion of L_R max-order over M frequencies.
%                                                               If second dimension is 1, duplicate expansions over M frequencies
%options.R_theta_phi:   [N_theta_phi x 2]  Steering directions (theta, phi) to compute R for mode = 'direction'
%options.R_custom:      [N x N x M] Custom covariance matrix over frequency for mode = 'custom'

%options.steer_dtheta0: Logical, include 0-derivative constraint in steering direction w.r.t. theta
%options.steer_dphi0:   Logical, include 0-derivative constraint in steering direction w.r.t. phi
%options.steer_deriv_tol0:  Scalar, threshold for truncating steering-vector derivative

%options.center:    [] or [N x 3]   Center-of-expansion coordinates xyz per channel 
%options.wavnum:    [] or [1 x M]   Angular wavenumber kappa (e.g. kappa = 2 * pi * hz / c for propagation velocity c)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%W:         [N x M]     Beamformer weights (conjugated)
%fval       [1 x M]     Objective:           fval(m) = real(W(:,m)' * R(:,:,m) * W(:,m))
%h_figs:    [1 x *]     Cell array figure handles

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sample usage: Design RMVB beamformer over circular omni-directivity transducer array

% Fs = 16000;
% M = 32;
% N = 4;
% max_odr = 36;
% radius = 0.1;
% delay_dist = 1;
% mode = 'uni_circ';
% freq = logspace(log10(20), log10(Fs), M + 1); freq = freq(1:end-1);
% 
% theta = pi/2;
% phi = 0;
% psi_cap = deg2rad(20);
% mode_rmvb = 'uniform';
%
% [C_arr_noncenter, center] = sh_enc_arr(0, mode, N, radius, delay_dist, freq, 'noncentered', true, 'enable_disp', true, 'disp_dB_lim', [-3, 3]);

% Compute RMVB and compare with MVDR
% bf_rmvb_sh(C_arr_noncenter, false, freq, theta, phi, psi_cap, mode_rmvb, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14]);
% bf_mvdr_sh(C_arr_noncenter, false, freq, theta, phi, inf, mode_rmvb, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14]);

% %C_arr = sh_enc_arr(max_odr, mode, N, radius, delay_dist, freq, 'enable_disp', true, 'disp_dB_lim', [-3, 3]);

% Derivative constraints
% bf_rmvb_sh(C_arr_noncenter, false, freq, theta, phi, psi_cap, mode_rmvb, 'steer_dphi0', true, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14]);
% bf_rmvb_sh(C_arr, false, freq, theta, phi, psi_cap, mode_rmvb, 'steer_dphi0', true, 'enable_disp', true, 'disp_dB_lim', [-48, 14]);

% bf_rmvb_sh(C_arr_noncenter, false, freq, theta, phi, psi_cap, mode_rmvb, 'steer_dtheta0', true, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_mplane', true);
% bf_rmvb_sh(C_arr, false, freq, theta, phi, psi_cap, mode_rmvb, 'steer_dtheta0', true, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_mplane', true);

% Compare derivative w.r.t. theta
% bf_rmvb_sh(C_arr, false, freq, theta, phi, psi_cap, mode_rmvb, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_hplane_dtheta', true, 'disp_mplane_dtheta', true, 'disp_fplane_dtheta', true);
% bf_rmvb_sh(C_arr_noncenter, false, freq, theta, phi, psi_cap, mode_rmvb, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_hplane_dtheta', true, 'disp_mplane_dtheta', true, 'disp_fplane_dtheta', true);

% Compare derivative w.r.t. phi
% bf_rmvb_sh(C_arr, false, freq, theta, phi, psi_cap, mode_rmvb, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_hplane_dphi', true, 'disp_mplane_dphi', true, 'disp_fplane_dphi', true);
% bf_rmvb_sh(C_arr_noncenter, false, freq, theta, phi, psi_cap, mode_rmvb, 'center', center, 'wavnum', 2 * pi * freq / 343, 'enable_disp', true, 'disp_dB_lim', [-48, 14], 'disp_hplane_dphi', true, 'disp_mplane_dphi', true, 'disp_fplane_dphi', true);

arguments

    C_arr (:,:,:) double {coder.mustBeComplex} = complex(0)
    is_real (1,1) logical = false;
            
    freq (1,:) double {mustBeNonnegative} = 0;

    theta (1,1) double = pi/2;
    phi (1,1) double = 0;
    psi_cap (1,1) double = deg2rad(10);

    mode (1,:) char {mustBeMember(mode, {'uniform', 'density', 'direction', 'custom'} )} = 'uniform';

    options.mode_A (1,:) char {mustBeMember(options.mode_A, {'mve', 'pca', 'custom'} )} = 'pca';
    options.A_custom (:,:,:) double {coder.mustBeComplex} = [];
    options.N_A (1,1) double {mustBePositive, mustBeInteger} = 100;
    options.tol_origin (1,1) double {mustBeNonnegative} = 1e-3;
    
    options.R_pdf (:,:) double {coder.mustBeComplex} = sh_pdf_preset('FwdCenter', 'Uniform', 0);
    options.R_theta_phi (:,2) double = [];
    options.R_custom (:,:,:) double  {coder.mustBeComplex} = [];

    options.steer_dtheta0 (1,1) logical = false;
    options.steer_dphi0 (1,1) logical = false;
    options.steer_deriv_tol0 (1,1) double {mustBeNonnegative} = 1e-8;

    options.center (:,3) double = [];
    options.wavnum (1,:) double = [];

    options.options_coneprog = optimoptions("coneprog",Display="iter", ...
        MaxIterations=10000, ConstraintTolerance=1e-6, OptimalityTolerance=1e-6, ...
        LinearSolver="normal");

    options.enable_disp (1,1) logical = false;

    options.disp_hplane (1,1) logical = true;
    options.disp_mplane (1,1) logical = false;
    options.disp_fplane (1,1) logical = false;

    options.disp_hplane_dtheta (1,1) logical = false;
    options.disp_mplane_dtheta (1,1) logical = false;
    options.disp_fplane_dtheta (1,1) logical = false;

    options.disp_hplane_dphi (1,1) logical = false;
    options.disp_mplane_dphi (1,1) logical = false;
    options.disp_fplane_dphi (1,1) logical = false;

    options.disp_stats (1,1) logical = true;
    options.disp_spin (1,1) logical = false;
    options.disp_dB_lim (1,2) double = [-inf, inf];
    options.disp_freq (1,:) double {mustBeNonnegative} = [];

end

[N_C, N, M] = size(C_arr);
L_C = sqrt(N_C) - 1;
assert( floor(L_C) == L_C, 'Invalid size C');

if ~isempty(options.center)
    assert( size(options.center, 1) == N, 'Size options.center mismatch N channels');
    assert( ~isempty(options.wavnum), 'Requires non-empty options.wavnum' );
end
if ~isempty(options.wavnum)
    assert( numel(options.wavnum) == M, 'Size options.wavnum mismatch M frequencies');
end

% Compute spatial covariance matrix
if strcmp(mode, 'uniform')

    R = sh_cov(C_arr, sh_pdf_preset('FwdCenter', 'Uniform', 0), is_real, 'SHT_center', options.center, 'SHT_wavnum', options.wavnum, ...
        'SHT_oversample', 1, 'SHT_maxsample', 4096); % [N x N x M] Spatial covariance integrated over uniform density

elseif strcmp(mode, 'density')

    assert(~isempty(options.R_pdf), 'options.R_pdf must be non-empty');

    R = sh_cov(C_arr, options.R_pdf, is_real, 'SHT_center', options.center, 'SHT_wavnum', options.wavnum, ...
        'SHT_oversample', 1, 'SHT_maxsample', 4096); % [N x N x M] Spatial covariance integrated over density function R_pdf

elseif strcmp(mode, 'direction')

    assert(~isempty(options.R_theta_phi), 'options.R_theta_phi must be non-empty');
  
    R = sh_cov(C_arr, [], is_real, 'mode', 'discrete', 'D_theta_phi', options.R_theta_phi, ...
      'SHT_center', options.center, 'SHT_wavnum', options.wavnum, ...
      'SHT_oversample', 1, 'SHT_maxsample', 4096); % [N x N x M] Spatial covariance integrated over discrete directions R_theta_phi

elseif strcmp(mode, 'custom')

    assert(isequal(size(options.R_custom), [N, N, M]), 'options.R_custom size mismatch [N x N x M]');

    R = options.R_custom;

else
    error('Unknown mode');
end

if strcmp(options.mode_A, 'custom')
    assert(isequal(size(options.A_custom), [N, N, M]), 'options.A_custom size mismatch [N, N, M]');
end

% Compute steering vectors within ellipsoid
N_A = options.N_A;
[theta_A, phi_A] = sh_grd_fib_cap(N_A, theta, phi, psi_cap, 'inc_cap_pole', true);

if isempty(options.center)

    V_A = reshape(sh_dec(reshape(C_arr, [N_C, N * M]), theta_A, phi_A, is_real), [N_A, N, M]); % [N_A x N x M] 
    V_steer = reshape(sh_dec(reshape(C_arr, [N_C, N * M]), theta, phi, is_real), [N, M]); % [N x M]
    
else

    center_wavnum = zeros([N, M, 4]);
    for n = 1:N
        for m = 1:M
            center_wavnum(n, m, :) = [options.center(n, :), options.wavnum(m)];
        end
    end
    V_A = reshape(sh_dec(reshape(C_arr, [N_C, N * M]), theta_A, phi_A, is_real, 'eval', reshape(center_wavnum, [N * M, 4] )), [N_A, N, M]); % [N_A x N x M]                
    V_steer = reshape(sh_dec(reshape(C_arr, [N_C, N * M]), theta, phi, is_real, 'eval', reshape(center_wavnum, [N * M, 4] )), [N, M]); % [N x M]   

end

% Compute beamformer weights
W = complex(zeros(N, M));
fval = zeros(1,M);
exitflag = zeros(1,M);

for m = 1:M
   
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Generate ellipsoid constraints
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if strcmp(options.mode_A, 'mve') % Minimum volume ellipsoid
        
        if psi_cap == 0

            v_m = V_steer(:, m);  % [N x 1] Steering vector
            A_m = zeros(N,N);     % [N x N] Ellipsoid matrix

        else

            % Ellipsoid center g set set to steering vector
            cvx_clear
            cvx_begin
                variable F(N, N) hermitian semidefinite
                minimize( det_inv(F) )
                subject to
                    for n = 1:N_A
                        norm( F * (V_A(n, :, m).' - V_steer(:,m) ), 2) <= 1;
                    end
            cvx_end
    
            A_m = inv(double(F));
            v_m = V_steer(:, m);  % [N x 1] Steering vector


            % % Ellipsoid center g is unknown
            % cvx_clear
            % cvx_begin
            %     variable F(N, N) hermitian semidefinite
            %     variable g(N, 1) complex
            %     minimize( det_inv(F) )
            %     subject to
            %         for n = 1:N_A
            %             norm(F * V_A(n, :, m).' - g, 2) <= 1;
            %         end
            % cvx_end
            % 
            % A_m = inv(double(F));
            % c = F \ g;
            % % Check difference from steering vector c - V_steer(:, m)
            % v_m = c; % Updated steering vector
        end

    elseif strcmp(options.mode_A, 'pca') % Principal component ellipsoid
        
        v_m = mean(V_A(:, :, m).', 2); % [N x 1] Steering vector

        if psi_cap == 0

            A_m = zeros(N,N);        % [N x N] Ellipsoid matrix
            
        else
            V_A_cen = bsxfun(@minus, V_A(:, :, m).', v_m);
            cov_V = cov(V_A_cen.');
            [V, D] = eig(cov_V);
            A_m = V * diag( sqrt(diag(D)) ) * V';

            %A_m = (A_m + A_m') / 2 % Force Hermitian

        end

    elseif strcmp(options.mode_A, 'custom')
        
        A_m = options.A_custom(:,:,m);
        v_m = V_steer(:, m);  % [N x 1] Steering vector

    else
        error('Unknown options.mode_A');
    end

    % Ellipsoid must exclude origin
    % Requires: real(v_m' * (( A_m' * A_m ) \ v_m )) > 1 
    d_tst = norm( A_m \ v_m );
    if d_tst <= 1+options.tol_origin % Minimally shrink ellipsoid as to exclude origin
        A_m = A_m * d_tst / (1+options.tol_origin);
        norm( A_m \ v_m )
        ;
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    R_m = R(:,:,m);       % [N x N] Spatial covariance matrix
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Homogeneous constraints U
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    U_m = [];

    if options.steer_dtheta0 % 0-derivative w.r.t. theta at steering direction
        
        if isempty(options.center)
            center_wavnum = [];
        else
            center_wavnum = [options.center, options.wavnum(m) * ones(N,1)];
        end
        U_steer_dtheta0_m = sh_dec(C_arr(:, :, m), theta, phi, is_real, 'dtheta', center_wavnum).';  % [N x 1] Steering vector
        U_steer_dtheta0_m(abs(U_steer_dtheta0_m) < options.steer_deriv_tol0) = 0;
        U_m = [U_m, U_steer_dtheta0_m];

    end

    if options.steer_dphi0 % 0-derivative w.r.t. phi at steering direction
        
        if isempty(options.center)
            center_wavnum = [];
        else
            center_wavnum = [options.center, options.wavnum(m) * ones(N,1)];
        end
        U_steer_dphi0_m = sh_dec(C_arr(:, :, m), theta, phi, is_real, 'dphi', center_wavnum).';  % [N x 1] Steering vector
        U_steer_dphi0_m(abs(U_steer_dphi0_m) < options.steer_deriv_tol0) = 0;
        U_m = [U_m, U_steer_dphi0_m];

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Solve
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [W(:, m), fval(m), exitflag(m)] = bf_rmvb(v_m, R_m, A_m', ...
        'U', U_m, ...
        'options_coneprog', options.options_coneprog, 'check_constraints', false);

end

% Display
h_figs = [];
if options.enable_disp && coder.target("MATLAB")

    varargin_bf_plt_sh = {'center', options.center, 'wavnum', options.wavnum, 'dB_lim', options.disp_dB_lim, 'title_name', 'RMVB', ...
        'disp_freq', options.disp_freq, 'stats_DI_theta_phi', [theta, phi]};

    if options.disp_hplane
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'horizontal', varargin_bf_plt_sh{:});
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_hplane_dtheta
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'horizontal', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dtheta', 'title_name', 'RMVB df/d\theta');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_hplane_dphi
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'horizontal', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dphi', 'title_name', 'RMVB df/d\phi');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_mplane
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'median', varargin_bf_plt_sh{:});
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_mplane_dtheta
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'median', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dtheta', 'title_name', 'RMVB df/d\theta');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_mplane_dphi
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'median', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dphi', 'title_name', 'RMVB df/d\phi');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_fplane
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'frontal', varargin_bf_plt_sh{:});
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_fplane_dtheta
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'frontal', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dtheta', 'title_name', 'RMVB df/d\theta');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_fplane_dphi
        h_fig_bf = bf_plt_sh(C_arr, is_real, W, freq, 'frontal', varargin_bf_plt_sh{:}, 'mode_bp_eval', 'dphi', 'title_name', 'RMVB df/d\phi');
        h_figs{end+1} = h_fig_bf;
    end

    if options.disp_stats
        title_name = ['mode = ', mode, ', cap = (', options.mode_A, ', ', num2str(psi_cap), '), direction (\theta = ', num2str(rad2deg(theta)), ', \phi = ', num2str(rad2deg(phi)), ')'];
        h_fig_stats = bf_plt_sh(C_arr, is_real, W, freq, 'stats', varargin_bf_plt_sh{:}, 'title_name', title_name);
        h_figs{end+1} = h_fig_stats;
    end
    
    if options.disp_spin
        title_name = ['mode = ', mode, ', cap = (', options.mode_A, ', ', num2str(psi_cap), '), direction (\theta = ', num2str(rad2deg(theta)), ', \phi = ', num2str(rad2deg(phi)), ')'];
        h_fig_stats = bf_plt_sh(C_arr, is_real, W, freq, 'spinorama', varargin_bf_plt_sh{:}, 'title_name', title_name);
        h_figs{end+1} = h_fig_stats;
    end

end