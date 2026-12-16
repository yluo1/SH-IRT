function tst_ft_fit_tf(mode)
% Test function ft_fit_tf.m

% Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%mode:  String, test method {'unconstr-stabs', 'allpass-stabs'}

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage:
%tst_ft_fit_tf('unconstr-stabs');
%tst_ft_fit_tf('allpass-stabs');

arguments
    mode (1,:) char {mustBeMember(mode, {'unconstr-stabs', 'allpass-stabs'})} = 'unconstr-stabs';
end

if strcmp(mode, 'unconstr-stabs')

    rng(7657);
    Fs = 48000;
    N_b_ref = 10;
    N_a_ref = 12;
    b_ref = randn(1, N_b_ref);
    a_ref = randn(1, N_a_ref);
    
    a_ref = polystab(a_ref);
    
    freq = logspace(log10(20), log10(Fs/2), 512)';
    w = freq / Fs * (2 * pi);
    X = freqz(b_ref, a_ref, w);

    % N_b = N_b_ref;
    % N_a = N_a_ref - 1;

    % N_b = N_b_ref - 1;
    % N_a = N_a_ref - 1;

    N_b = 8;
    N_a = 10;

    % N_b = 4;
    % N_a = 5;

    enable_disp = true;

    varargin = { 'wt_mode', 'AM', 'enable_disp', enable_disp, 'max_iter', 10};

    mode_fit = 'unconstr';

    
    % [b_none, a_none]      = ft_fit_tf(X, w, N_b, N_a, mode_fit, varargin{:}, 'stab_mode', 'none');
    % [b_refl, a_refl]      = ft_fit_tf(X, w, N_b, N_a, mode_fit, varargin{:}, 'stab_mode', 'reflect');
    % [b_realz, a_realz]    = ft_fit_tf(X, w, N_b, N_a, mode_fit, varargin{:}, 'stab_mode', 'realz');
    % [b_LMI, a_LMI]        = ft_fit_tf(X, w, N_b, N_a, mode_fit, varargin{:}, 'stab_mode', 'LMI');
     [b_sosbnd, a_sosbnd]        = ft_fit_tf(X, w, N_b, N_a, mode_fit, varargin{:}, 'stab_mode', 'sosbnd', 'stabilize_tol0', 1e-3);


elseif strcmp(mode, 'allpass-stabs')

    rng(51213);
    Fs = 48000;
    N_a_ref = 12;
    a_ref = randn(1, N_a_ref);
    a_ref = polystab(a_ref);
    b_ref = fliplr(a_ref);
    
    freq = logspace(log10(20), log10(Fs/2), 512)';
    w = freq / Fs * (2 * pi);
    X = freqz(b_ref, a_ref, w);

    % N_a = 11;
    % N_a = 10;
     N_a = 9;
    % N_a = 8;
    % N_a = 7;
    % N_a = 6;
    % N_a = 5;
    % N_a = 4;
    
    enable_disp = true;

    varargin = { 'wt_mode', 'AM', 'enable_disp', enable_disp, 'max_iter', 50, 'alpha', 0.25};

    mode_fit = 'allpass';

    % [b_none, a_none]      = ft_fit_tf(X, w, N_a, N_a, mode_fit, varargin{:}, 'stab_mode', 'none');
    % [b_refl, a_refl]      = ft_fit_tf(X, w, N_a, N_a, mode_fit, varargin{:}, 'stab_mode', 'reflect');
    % [b_realz, a_realz]    = ft_fit_tf(X, w, N_a, N_a, mode_fit, varargin{:}, 'stab_mode', 'realz');
    % [b_LMI, a_LMI]        = ft_fit_tf(X, w, N_a, N_a, mode_fit, varargin{:}, 'stab_mode', 'LMI');
     [b_sosbnd, a_sosbnd]  = ft_fit_tf(X, w, N_a, N_a, mode_fit, varargin{:}, 'stab_mode', 'sosbnd', 'stabilize_tol0', 1e-3);


else
    error('Unknown mode');
end