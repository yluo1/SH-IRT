function tst_sh_pdf_sample(mode, max_odr, options)
%Test sh_pdf_sample.m

%Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%mode:                      String, sampling domain {'theta-phi'}

%options:                   struct
%options.enable_export:     Logical, if true, export figures

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Evaluate sampling over variable max-odr expansions

%tst_sh_pdf_sample('theta_phi', 6);
%tst_sh_pdf_sample('theta_phi', 12);
%tst_sh_pdf_sample('theta_phi', 18);

arguments
    mode (1,:) char {mustBeMember(mode, {'theta_phi'})} = 'theta_phi';
    max_odr (1,1) double {mustBeNonnegative, mustBeInteger} = 6;
    options.enable_export (1,1) logical = false;
end

is_real = false;
dB_lim = [-120, 0];
rseed = 2341;

% theta = pi/3;
% phi = 0;
% ell = 0.25;
% C_pdf = sh_nrm(sh_msq(sh_enc_rbf('SqExp', max_odr, theta, phi - pi/2, ell, is_real),  is_real), 'Sum') ...
%       + sh_nrm(sh_msq(sh_enc_rbf('SqExp', max_odr, theta + pi/2, phi + pi/4, ell, is_real), is_real), 'Sum');

rng(1277);
C_pdf = sh_msq(sh_rand(floor(max_odr / 2), 1, is_real, true), is_real);
C_pdf = sh_nrm(C_pdf, 'Sum');

num_samples = 500;

if strcmp(mode, 'theta_phi')
    rng(rseed);
    tic;
    [theta_acceptRejectUniform, phi_acceptRejectUniform] = sh_pdf_sample(C_pdf, num_samples, 'acceptRejectUniform', is_real);
    duration_acceptRejectUniform = toc
    
    rng(rseed);
    tic;
    [theta_inverseTransform, phi_inverseTransform] = sh_pdf_sample(C_pdf, num_samples, 'inverseTransform', is_real);
    duration_inverseTransform = toc

    h_ar = sh_plt(C_pdf, 'mercator', is_real, 'disp_theta_phi', [theta_acceptRejectUniform, phi_acceptRejectUniform], 'disp_phase', false, 'dB_lim', dB_lim);
    title( ['Accept / Reject Sampling Runtime: ', num2str(round(duration_acceptRejectUniform*1000)), ' ms' ], 'fontsize', 18);

    h_inv = sh_plt(C_pdf, 'mercator', is_real, 'disp_theta_phi', [theta_inverseTransform, phi_inverseTransform], 'disp_phase', false, 'dB_lim', dB_lim);
    title( ['Inverse Transform Sampling Runtime: ', num2str(round(duration_inverseTransform*1000)), ' ms'], 'fontsize', 18);

else

    error('Unknown mode');

end

% Export figures
if options.enable_export

    out_dir = 'figs_sh';
    if ~isfolder(out_dir)
        mkdir(out_dir);
    end
        
    exportgraphics(h_ar{1}, fullfile(out_dir, ['sampling_acceptreject_', mode, '_odr_', num2str(max_odr), '.png']));
    exportgraphics(h_inv{1}, fullfile(out_dir, ['sampling_invtrans_', mode, '_odr_', num2str(max_odr), '.png']));

end