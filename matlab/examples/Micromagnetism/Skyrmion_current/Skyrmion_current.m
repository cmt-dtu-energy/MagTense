function checks = Skyrmion_current(options)
%SKYRMION_CURRENT
% Skyrmion driven by a current: Zhang-Li spin-transfer torque and spin-orbit torque, against
% mumax3 and against the Thiele equation. This is the MATLAB counterpart of
% python/examples/micromagnetism/Skyrmion_current/skyrmion_current.py and uses the same problems
% and the same acceptance limits.
%
% This example relaxes a Neel skyrmion (interfacial DMI) in a film periodic in x and y, 64 x 64 nm
% of 1 nm tiles, without demagnetization (the shape anisotropy is folded into
% K_eff = Ku - mu0 Ms^2 / 2), with the energy minimizer, and then drives it along x for 0.4 ns with
% Gilbert damping alpha = 0.1. Its centre is the centroid of (1 - m_z)/2, and the velocity the
% slope of the centre over the last three quarters of the run.
%
%   mumax3         the same problem in mumax3 3.12 (started from the MagTense skyrmion; the input
%                  files and the skyrmion centre against time are in
%                  documentation/examples_mumag_validation/Validation_skyrmion_current): velocity
%                  within 2e-3 of |v|, for Zhang-Li with beta = 0, alpha, 2 alpha and for the
%                  damping-like spin-orbit torque
%   Thiele         for a rigid texture, projecting the Gilbert equation on its translations gives
%                      (G - alpha D) v = gamma0 F,   G_ij = int m . (d_i m x d_j m) dA,
%                      D_ij = int d_i m . d_j m dA,  F_i = int H_torque . d_i m dA,
%                  with the torque written as the field MagTense adds (Zhang-Li:
%                  H = -(m x g + beta g)/gamma0, g = (u . grad) m; spin-orbit: H = H_D m x sigma),
%                  all evaluated on the relaxed skyrmion. The skyrmion Hall angle agrees to 0.2 deg
%                  and the speed to 2 %; the rest is the finite-difference gradient on 1 nm tiles
%                  (mumax3 shows the same)
%   beta = alpha   the texture moves with the drift velocity u: no Hall angle, |v_y / v_x| < 1e-3
%   reversal       reversing the current reverses the velocity
%
% The figures show the relaxed skyrmion and the path of its centre for the four currents, MagTense
% against mumax3.
%
%Options:
%-------
%   ShowTheResult : Interpreted as a logical - Default is true
%       Determines if the results are plotted or not.
%
%   use_CUDA : Interpreted as a logical - Default is true
%       Determines if CUDA is used for the computation.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.
arguments
    options.ShowTheResult {mustBeNumericOrLogical} = true;
    options.use_CUDA {mustBeNumericOrLogical} = true;
end

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', 'MEX_files'));
addpath(genpath(fullfile(here, '..', '..', '..', 'util')));
validation_dir = fullfile(here, '..', '..', '..', '..', 'documentation', 'examples_mumag_validation', ...
                          'Validation_skyrmion_current');

p = struct();
p.mu0 = 4e-7 * pi;
p.G0 = 2.211e5;                             % gamma0 mu0 [m/(A s)]
p.Ms = 5.8e5;
p.A = 15e-12;
p.Keff = 0.8e6 - 0.5 * p.mu0 * p.Ms^2;
p.D = 3.0e-3;
p.nx = 64;
p.h = 1e-9;
p.use_CUDA = options.use_CUDA;
N = p.nx^2;
alpha = 0.1;
muB = 9.2740100783e-24;
qe = 1.602176634e-19;
hbar = 1.054571817e-34;
P = 0.5;
J_ZL = 4e11;                                % Zhang-Li: |u| = P muB J / (e Ms (1 + beta^2)) ~ 20 m/s
theta = 0.1;
tF = 1e-9;
J_SOT = 5e10;                               % spin-orbit: H_D = hbar theta J / (2 e mu0 Ms t_F) ~ 2.3 kA/m
T_run = 0.4e-9;
nt = 41;

% The four currents, in the order of the columns of mumax3_skyrmion_centre.txt
names = {'Zhang-Li, beta = 0', 'Zhang-Li, beta = alpha', 'Zhang-Li, beta = 2 alpha', 'spin-orbit torque'};

% mumax3 3.12: the skyrmion centre every 10 ps, columns t, then x, y for each current
data = load(fullfile(validation_dir, 'mumax3_skyrmion_centre.txt'));
mumax = struct('t', data(:, 1), 'paths', {cell(1, 4)}, 'v', zeros(4, 2));
for c = 1:4
    mumax.paths{c} = data(:, 2*c:2*c+1);
    mumax.v(c, :) = fit_velocity(mumax.t, mumax.paths{c});
end

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
ix = mod((0:N-1)', p.nx);
iy = floor((0:N-1)' / p.nx);
p.X = (ix + 0.5) * p.h;
p.Y = (iy + 0.5) * p.h;

%% Relaxed skyrmion (energy minimizer)
c0 = p.nx * p.h / 2;
r = hypot(p.X - c0, p.Y - c0);
th = pi * exp(-(r / 6e-9).^2);
ph = atan2(p.Y - c0, p.X - c0);
m0 = [sin(th) .* cos(ph), sin(th) .* sin(ph), cos(th)];
[~, M] = run(m0, 1.0, 'Explicit', 1e-9, 2, struct(), p);
m = squeeze(M(end, :, :));
[dx, dy] = gradients(m, p);
Q = sum(dot(m, cross(dx, dy, 2), 2)) * p.h^2 / (4 * pi);
radius = sqrt(nnz(m(:, 3) < 0) * p.h^2 / pi);
fprintf('  topological charge %.4f, radius (m_z < 0) %.2f nm\n', Q, radius * 1e9);
checks(end+1) = make_check('relaxed skyrmion: |1 - |Q||', abs(1 - abs(Q)), 0.05);

%% Currents
betas = [0, alpha, 2 * alpha];
vs = zeros(4, 2);
paths = cell(1, 4);
for c = 1:4
    if c <= 3
        beta = betas(c);
        u = [-P * muB * J_ZL / (qe * p.Ms * (1 + beta^2)), 0, 0];      % along the electron flow, -x
        g = u(1) * dx + u(2) * dy;
        Hfield = -(cross(m, g, 2) + beta * g) / p.G0;
        torque = struct('stt_J', [J_ZL, 0, 0], 'stt_P', P, 'stt_beta', beta);
    else
        HD = hbar * theta * J_SOT / (2 * qe * p.mu0 * p.Ms * tF);
        sigma = [0, 1, 0];                                             % n x J/|J|, n = z
        Hfield = HD * cross(m, repmat(sigma, N, 1), 2);
        torque = struct('sot_J', [J_SOT, 0, 0], 'sot_theta', theta, 'sot_tF', tF);
    end
    [t, M] = run(m, alpha, 'Dynamic', T_run, nt, torque, p);
    paths{c} = trajectory(M, p);
    v = fit_velocity(t, paths{c});
    vs(c, :) = v;
    vt = thiele(m, Hfield, alpha, p);
    vm = mumax.v(c, :);
    fprintf('%s: v = (%.4f, %.4f) m/s, mumax3 (%.4f, %.4f), Thiele (%.4f, %.4f); Hall angle %.3f deg, Thiele %.3f deg\n', ...
            names{c}, v, vm, vt, hall(v), hall(vt));
    checks(end+1) = make_check(sprintf('%s: |v - v(mumax3)| / |v(mumax3)|', names{c}), norm(v - vm) / norm(vm), 2e-3); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s: |v - v(Thiele)| / |v(Thiele)|', names{c}), norm(v - vt) / norm(vt), 2e-2); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s: |Hall angle - Thiele| [deg]', names{c}), ...
                               abs(mod(hall(v) - hall(vt) + 180, 360) - 180), 0.2); %#ok<AGROW>
    if c == 2
        checks(end+1) = make_check(sprintf('%s: no Hall angle, |v_y / v_x|', names{c}), abs(v(2) / v(1)), 1e-3); %#ok<AGROW>
        checks(end+1) = make_check(sprintf('%s: |v_x / u - 1|', names{c}), abs(v(1) / u(1) - 1), 2e-2); %#ok<AGROW>
    end
    if c == 1
        checks(end+1) = make_check(sprintf('%s: 0.05 - |v_y / v_x|, the Hall angle', names{c}), 0.05 - abs(v(2) / v(1)), 0); %#ok<AGROW>
    end
end
checks(end+1) = make_check('spin-orbit torque: 1 - |v_y / v_x|, the Hall angle against the current', ...
                           1 - abs(vs(4, 2) / vs(4, 1)), 0);

%% Reversed current
[t_rev, M] = run(m, alpha, 'Dynamic', T_run, nt, struct('stt_J', [-J_ZL, 0, 0], 'stt_P', P, 'stt_beta', 0), p);
v = fit_velocity(t_rev, trajectory(M, p));
checks(end+1) = make_check('Zhang-Li, beta = 0, reversed current: |v(-J) + v(J)| / |v(J)|', ...
                           norm(v + vs(1, :)) / norm(vs(1, :)), 1e-3);

%% Report
for i = 1:numel(checks)
    if checks(i).passed
        verdict = 'PASS';
    else
        verdict = 'FAIL';
    end
    fprintf('  [%s] %s: %.3e (limit %.0e)\n', verdict, checks(i).check, checks(i).value, checks(i).limit);
end
fprintf('\n%d/%d checks passed\n', sum([checks.passed]), numel(checks));

%% Plot
if options.ShowTheResult
    plot_results(m, Q, radius, t, paths, vs, mumax, p);
end

if nargout == 0
    if all([checks.passed])
        disp('Skyrmion_current PASSED')
    else
        disp('Skyrmion_current FAILED')
    end
    clear checks
end
end


function [t, M] = run(m0, alpha, solver, t_end, nt, torque, p)
% The periodic film with Gilbert damping alpha; torque holds the current inputs. Returns the time
% and M(time, tile, component).
N = p.nx^2;
problem = DefaultMicroMagProblem(p.nx, p.nx, 1);
problem.grid_L = [p.nx * p.h, p.nx * p.h, p.h];
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver(solver);
problem.gamma = p.G0 / (1 + alpha^2);
problem.alpha = alpha * p.G0 / (1 + alpha^2);
problem.tol = 1e-7;
problem.Ms = p.Ms * ones(N, 1);
problem.A0 = p.A * ones(N, 1);
problem.K0 = p.Keff * ones(N, 1);
problem.u_ea = repmat([0, 0, 1], N, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.exchPBC = int32([1, 1, 0]);
problem.dmi_D = p.D;
problem.dmi_n = [0, 0, 1];
names = fieldnames(torque);
for i = 1:numel(names)
    problem.(names{i}) = torque.(names{i});
end
problem = problem.setTime( linspace(0, t_end, nt) );
if strcmp(solver, 'Dynamic')
    problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, t_end, 2) );
else
    problem = problem.setHext( @(t) zeros(numel(t), 3), 0 );
end
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);
M = reshape(solution.M(:, :, end, :), size(solution.M, 1), N, 3);
end


function [dx, dy] = gradients(m, p)
% Central differences, periodic in x and y; tiles are numbered with x fastest.
M = reshape(m, p.nx, p.nx, 3);
dx = reshape((circshift(M, -1, 1) - circshift(M, 1, 1)) / (2 * p.h), [], 3);
dy = reshape((circshift(M, -1, 2) - circshift(M, 1, 2)) / (2 * p.h), [], 3);
end


function c = centre(m, c0, p)
% Centroid of (1 - m_z)/2 in the periodic window of one box length around c0.
w = (1 - m(:, 3)) / 2;
L = p.nx * p.h;
ddx = mod(p.X - c0(1) + L / 2, L) - L / 2;
ddy = mod(p.Y - c0(2) + L / 2, L) - L / 2;
c = c0 + [sum(w .* ddx), sum(w .* ddy)] / sum(w);
end


function cs = trajectory(M, p)
% The skyrmion centre in every snapshot, followed from the middle of the box.
c = [p.nx * p.h / 2, p.nx * p.h / 2];
cs = zeros(size(M, 1), 2);
for k = 1:size(M, 1)
    c = centre(squeeze(M(k, :, :)), c, p);
    cs(k, :) = c;
end
end


function v = fit_velocity(t, cs)
% Slope of a straight line through the centre over the last three quarters of the run.
k = t > t(end) / 4;
fx = polyfit(t(k), cs(k, 1), 1);
fy = polyfit(t(k), cs(k, 2), 1);
v = [fx(1), fy(1)];
end


function v = thiele(m, Hfield, alpha, p)
% (G - alpha D) v = gamma0 F on the texture m, see the header.
[dx, dy] = gradients(m, p);
dA = p.h^2;
Gxy = sum(dot(m, cross(dx, dy, 2), 2)) * dA;
D = [sum(dx .* dx, 'all'), sum(dx .* dy, 'all'); sum(dy .* dx, 'all'), sum(dy .* dy, 'all')] * dA;
F = [sum(Hfield .* dx, 'all'); sum(Hfield .* dy, 'all')] * dA;
v = (([0, Gxy; -Gxy, 0] - alpha * D) \ (p.G0 * F))';
end


function a = hall(v)
a = atan2(v(2), v(1)) * 180 / pi;
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', value < limit);
end


function plot_results(m, Q, radius, t, paths, vs, mumax, p)
% The relaxed skyrmion, and the path of its centre for each current, MagTense against mumax3.
x_nm = ((0:p.nx-1) + 0.5) * p.h * 1e9;

figure();
imagesc(x_nm, x_nm, reshape(m(:, 3), p.nx, p.nx)');
axis xy equal tight
hold on
s = 2:4:p.nx;
mx = reshape(m(:, 1), p.nx, p.nx)';
my = reshape(m(:, 2), p.nx, p.nx)';
quiver(x_nm(s), x_nm(s), mx(s, s), my(s, s), 0.6, 'k');
n = 128;
ramp = linspace(0, 1, n)';
colormap([[ramp, ramp, ones(n, 1)]; [ones(n, 1), flipud(ramp), flipud(ramp)]]);    % blue - white - red
clim([-1, 1]);
cb = colorbar;
cb.Label.String = 'm_z';
xlabel('x [nm]');
ylabel('y [nm]');
title({'Relaxed Neel skyrmion', sprintf('Q = %.3f, radius (m_z < 0) = %.2f nm', Q, radius * 1e9)});

labels = {'Zhang-Li, \beta = 0', 'Zhang-Li, \beta = \alpha', 'Zhang-Li, \beta = 2\alpha', 'spin-orbit torque'};
colours = lines(4);
figure('Position', [100, 100, 900, 600]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax = [nexttile(tl), nexttile(tl)];
h = gobjects(1, 6);
for k = 1:2
    hold(ax(k), 'on');
    grid(ax(k), 'on');
    box(ax(k), 'on');
    for c = 1:4
        cs = (paths{c} - paths{c}(1, :)) * 1e9;
        cm = (mumax.paths{c} - mumax.paths{c}(1, :)) * 1e9;
        angle = atan2(vs(c, 2), -vs(c, 1)) * 180 / pi;
        h(c) = plot(ax(k), t * 1e9, cs(:, k), '-', 'Color', colours(c, :), 'LineWidth', 1.5, ...
                    'DisplayName', sprintf('%s: %.2f deg', labels{c}, angle));
        plot(ax(k), mumax.t(1:2:end) * 1e9, cm(1:2:end, k), 'o', 'Color', colours(c, :), 'MarkerSize', 5, ...
             'HandleVisibility', 'off');
    end
end
h(5) = plot(ax(1), nan, nan, 'k-', 'DisplayName', 'MagTense');
h(6) = plot(ax(1), nan, nan, 'ko', 'DisplayName', 'mumax3');
ylabel(ax(1), 'x - x(0) [nm]');
ylabel(ax(2), 'y - y(0) [nm]');
xlabel(ax(2), 't [ns]');
linkaxes(ax, 'x');
title(ax(1), 'Skyrmion centre: MagTense (lines) and mumax3 (circles)');
lg = legend(ax(1), h);
lg.Layout.Tile = 'east';
title(lg, {'skyrmion Hall angle', '(motion from -x)'});
end
