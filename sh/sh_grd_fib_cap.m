function [theta, phi, v] = sh_grd_fib_cap(N, theta_steer, phi_steer, psi_cap, options)
%Generate Fibonacci points over spherical cap (~uniform spaced on unit sphere)

%Author: Yuancheng Luo, 2026

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Input
%N:             Number of points
%theta_steer:   Co-latitude [0, pi] steering direction   
%phi_steer:     Azimuth [0, 2 * pi) steering direction
%psi_cap:       Spherical cap's angular radius [0, pi]

%options:                   struct
%options.inc_cap_pole:      Logical, if true, shift cap to include pole at cap
%options.enable_disp:       Logical, if true, plot spherical coordinates

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Output
%theta:         [N x 1]  Co-latitude [0, pi]
%phi:           [N x 1]  Azimuth [0, 2 * pi)

%v:             [N x 3]  Cartesian coordinates, unit norm

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Sample usage: Generate and plot points

%[theta_30, phi_30] = sh_grd_fib_cap(200, 0, 0, deg2rad(30), 'enable_disp', true);
%[theta_60, phi_60] = sh_grd_fib_cap(200, 0, 0, deg2rad(60), 'enable_disp', true);
%[theta_90, phi_90] = sh_grd_fib_cap(200, 0, 0, deg2rad(90), 'enable_disp', true);
%[theta_120, phi_120] = sh_grd_fib_cap(200, 0, 0, deg2rad(90), 'enable_disp', true);

%[theta_60_steer, phi_60_steer] = sh_grd_fib_cap(200, deg2rad(60), deg2rad(-90), deg2rad(60), 'enable_disp', true);

arguments
    N (1,1) double {mustBePositive, mustBeInteger} = 100; 
    theta_steer (1,1) double = 0;
    phi_steer (1,1) double = 0;
    psi_cap (1,1) double {mustBeNonnegative} = deg2rad(30);

    options.inc_cap_pole (1,1) logical = false;
    options.enable_disp (1,1) logical = false;
end

assert(psi_cap <= pi, 'psi_cap must be between [0, pi]');

golden_ratio = (1 + sqrt(5)) / 2;   

% Include cap centers
if options.inc_cap_pole

    n = (0:(N - 1))';
    theta = acos(1 - (1 - cos(psi_cap)) * n / (N - 1) ); % Avoids concentration of points at poles
    phi = mod(2 * pi * n / golden_ratio, 2 * pi);

else

    n = (0:(N - 1))';
    theta = acos(1 - (1 - cos(psi_cap)) * (n + 0.5) / N); % Avoids concentration of points at poles
    phi = mod(2 * pi * n / golden_ratio, 2 * pi);

end

% Rotate 
R = rotz(rad2deg(phi_steer)) * roty(rad2deg(theta_steer));
[x, y, z] = sph2cart(phi, pi/2 - theta, ones(size(theta)));    
v = [x, y, z] * R';
[az, elev] = cart2sph(v(:, 1), v(:, 2), v(:, 3));
phi = az;
theta = pi/2 - elev;

% Plotting
if options.enable_disp && coder.target("MATLAB")
    sc_plt(theta, phi, ones(size(theta)), 'title_name', ...
        ['Spherical Grid (\theta = ', num2str(rad2deg(theta_steer)), ', \phi = ', num2str(rad2deg(phi_steer)), ', \psi cap = ', num2str(rad2deg(psi_cap)), ')' ]);
    xlim([-1.1 1.1]);
    ylim([-1.1 1.1]);
    zlim([-1.1 1.1]);
    view(45, 30);
    axis square;
end