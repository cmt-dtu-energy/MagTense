function checks = Slonczewski_nanopillar(options)
%SLONCZEWSKI_NANOPILLAR
% Nanopillar free layer under the Slonczewski spin-transfer torque, against mumax3. This is the
% MATLAB counterpart of python/examples/micromagnetism/Slonczewski_nanopillar/slonczewski_nanopillar.py
% and checks the same things with the same acceptance limits.
%
% A current flowing through the layers of a spin valve, from a fixed layer magnetized along p into
% the free layer, acts on the free layer through the field
%     H_SL = b_J [eps (m x p) + eps' p],   b_J = hbar J / (e mu0 Ms d),
%     eps = P L^2 / ((L^2 + 1) + (L^2 - 1) m . p),
% with L the asymmetry parameter Lambda; the torque of mumax3. gamma = gamma0 / (1 + alpha^2) and
% alpha_LL = alpha gamma0 / (1 + alpha^2) are passed for the Gilbert damping alpha.
%
% The free layer is 100 x 50 x 3 nm, 40 x 20 x 1 cells, Ms = 0.8 MA/m, A = 13 pJ/m, alpha = 0.01,
% with exchange and demagnetization. The fixed layer is magnetized in plane at 20 degrees to x
% (P = 0.5669, d = 3 nm), and m starts along (1, 0.1, 0). The current is negative, so the torque
% turns m away from p. Two runs of 2 ns:
%   run 0   J = -1e11 A/m^2, Lambda = 2, eps' = 0.05: a precession about x of growing amplitude
%   run 1   J = -3e11 A/m^2, Lambda = 1, eps' = 0: the free layer reverses, <m_x> crosses 0 near 1.1 ns
%
% The mean m is compared with mumax3 3.12 every 0.1 ns (both interpolated linearly to those times);
% for run 0 over the whole 2 ns, for run 1 before 0.8 ns and after 1.6 ns, as the time of the
% reversal is sensitive to small differences, and the time at which <m_x> crosses 0 to 0.5 %. The
% mumax3 scripts and tables (mumax3_nanopillar_0..1.txt, <m> every 10 ps) are in
% documentation/examples_mumag_validation/Validation_Slonczewski. The macrospin tests of the
% torque are in MagTense_tests/slonczewski_test.m.
%
% Options:
%   ShowTheResult : logical, default true - plot <m> against time for the two runs, MagTense
%                   against mumax3, and the final m of run 1
%   use_CUDA      : logical, default true - use CUDA for the calculations
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = true;
    options.use_CUDA {mustBeNumericOrLogical} = true;
end

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', 'MEX_files'));
addpath(genpath(fullfile(here, '..', '..', '..', 'util')));
mumax_dir = fullfile(here, '..', '..', '..', '..', 'documentation', 'examples_mumag_validation', 'Validation_Slonczewski');

cases = [-1.0e11, 2, 0.05; -3.0e11, 1, 0];  % J [A/m^2], Lambda, eps'
tg = linspace(0, 2e-9, 21)';
checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
runs = cell(1, 2);
mumax = cell(1, 2);
ts = NaN;
ts_mumax = NaN;
m_final = [];

fprintf('Nanopillar with exchange and demagnetization against mumax3\n');
for k = 1:2
    J = cases(k, 1);
    lam = cases(k, 2);
    epsp = cases(k, 3);
    [t, mean_m, m_end] = pillar(J, lam, epsp, options.use_CUDA);
    runs{k} = {t, mean_m};
    data = load(fullfile(mumax_dir, sprintf('mumax3_nanopillar_%d.txt', k - 1)));
    mumax{k} = {data(:, 1), data(:, 2:4)};
    mg = interp1(t, mean_m, tg);
    ref = interp1(data(:, 1), data(:, 2:4), tg);
    name = sprintf('pillar, J = %.2g A/m^2, Lambda = %g, eps'' = %g', J, lam, epsp);
    if k == 1
        fprintf('  %s: <m_y> at 2 ns %.4f (mumax3 %.4f)\n', name, mg(end, 2), ref(end, 2));
        checks(end+1) = make_check(sprintf('%s: max |<m> - <m>(mumax3)| over 2 ns', name), max(abs(mg - ref), [], 'all'), 1e-2); %#ok<AGROW>
        amp = max(abs(mean_m(t > 1.5e-9, 2)));
        checks(end+1) = make_check(sprintf('%s: amplitude of <m_y> after 1.5 ns, grows from 0.1', name), amp, 0.2, false); %#ok<AGROW>
    else
        m_final = m_end;
        ts = switch_time(t, mean_m);
        ts_mumax = switch_time(data(:, 1), data(:, 2:4));
        fprintf('  %s: <m_x> crosses 0 at %.4f ns (mumax3 %.4f ns)\n', name, ts * 1e9, ts_mumax * 1e9);
        checks(end+1) = make_check(sprintf('%s: |t_switch / t_switch(mumax3) - 1|', name), abs(ts / ts_mumax - 1), 5e-3); %#ok<AGROW>
        early = tg < 0.8e-9;
        late = tg > 1.6e-9;
        checks(end+1) = make_check(sprintf('%s: max |<m> - <m>(mumax3)| before 0.8 ns', name), ...
                                   max(abs(mg(early, :) - ref(early, :)), [], 'all'), 1e-2); %#ok<AGROW>
        checks(end+1) = make_check(sprintf('%s: max |<m> - <m>(mumax3)| after 1.6 ns', name), ...
                                   max(abs(mg(late, :) - ref(late, :)), [], 'all'), 1e-2); %#ok<AGROW>
    end
end

if options.ShowTheResult
    plot_results(runs, mumax, cases, ts, ts_mumax, m_final);
end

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

if nargout == 0
    if all([checks.passed])
        disp('Slonczewski_nanopillar PASSED')
    else
        disp('Slonczewski_nanopillar FAILED')
    end
    clear checks
end
end


function [t, mean_m, m_end] = pillar(J, lam, epsp, use_CUDA)
% The nanopillar run: time, mean m every 5 ps over 2 ns, and the final m of every cell.
G0 = 1.7595e11 * 4e-7 * pi;                 % gamma0 [m/(A s)], mumax3's GammaLL
alpha = 0.01;
ang = deg2rad(20);
problem = DefaultMicroMagProblem(40, 20, 1);
n = 800;
problem.grid_L = [100e-9, 50e-9, 3e-9];
problem = problem.setUseCuda(use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(true);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = G0 / (1 + alpha^2);
problem.alpha = alpha * G0 / (1 + alpha^2);
problem.tol = 1e-7;
problem.Ms = 8e5 * ones(n, 1);
problem.A0 = 1.3e-11 * ones(n, 1);
problem.K0 = zeros(n, 1);
problem.m0 = repmat([1, 0.1, 0] / hypot(1, 0.1), n, 1);
problem.slonc_J = J;
problem.slonc_fixed = [cos(ang), sin(ang), 0];
problem.slonc_P = 0.5669;
problem.slonc_lambda = lam;
problem.slonc_epsp = epsp;
problem.slonc_d = 3e-9;
problem = problem.setTime( linspace(0, 2e-9, 401) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 2e-9, 2) );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);
M = reshape(solution.M(:, :, end, :), size(solution.M, 1), n, 3);
mean_m = squeeze(mean(M, 2));
m_end = squeeze(M(end, :, :));
end


function ts = switch_time(t, m)
% The time at which <m_x> first crosses 0, interpolated linearly between the two samples.
i = find(m(:, 1) < 0, 1);
ts = t(i - 1) + (t(i) - t(i - 1)) * m(i - 1, 1) / (m(i - 1, 1) - m(i, 1));
end


function plot_results(runs, mumax, cases, ts, ts_mumax, m_final)
% <m> against time for the two runs, MagTense against mumax3, and the final m of run 1.
colours = lines(3);
comps = 'xyz';
figure('Name', 'Slonczewski nanopillar: <m> against time', 'Position', [100, 100, 1200, 450]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for k = 1:2
    nexttile(tl);
    hold on
    t = runs{k}{1};
    m = runs{k}{2};
    tm = mumax{k}{1};
    mm = mumax{k}{2};
    for i = 1:3
        plot(t * 1e9, m(:, i), '-', 'Color', colours(i, :), 'DisplayName', sprintf('<m_%s> MagTense', comps(i)));
        plot(tm(1:4:end) * 1e9, mm(1:4:end, i), 'o', 'Color', colours(i, :), 'MarkerSize', 4, ...
             'DisplayName', sprintf('<m_%s> mumax3', comps(i)));
    end
    if k == 2
        xline(ts * 1e9, 'k-', 'DisplayName', sprintf('switch, MagTense: %.4f ns', ts * 1e9));
        xline(ts_mumax * 1e9, 'k--', 'DisplayName', sprintf('switch, mumax3: %.4f ns', ts_mumax * 1e9));
        legend('Location', 'southwest', 'FontSize', 7);
    end
    xlabel('t [ns]');
    if k == 1
        ylabel('<m>');
    end
    title(sprintf('Run %d: J = %.0e A/m^2, \\Lambda = %g, \\epsilon'' = %g', k - 1, cases(k, 1), cases(k, 2), cases(k, 3)));
    ylim([-1.05, 1.05]);
    grid on
    box on
end

nx = 40;
ny = 20;
x = ((1:nx) - 0.5) * 2.5;
y = ((1:ny) - 0.5) * 2.5;
mx = reshape(m_final(:, 1), nx, ny)';
my = reshape(m_final(:, 2), nx, ny)';
figure('Name', 'Slonczewski nanopillar: final m of run 1', 'Position', [150, 150, 800, 450]);
imagesc(x, y, mx);
set(gca, 'YDir', 'normal');
axis equal tight
colormap(gca, redblue(256));
clim([-1, 1]);
cb = colorbar;
cb.Label.String = 'm_x';
hold on
s = 2:2:nx;
r = 2:2:ny;
quiver(x(s), y(r), mx(r, s), my(r, s), 0.4, 'k');
xlabel('x [nm]');
ylabel('y [nm]');
title('Run 1, m at t = 2 ns (fixed layer at 20 deg to x)');
end


function c = redblue(n)
% A blue-white-red colour map.
h = floor(n / 2);
up = linspace(0, 1, h)';
c = [[up; ones(n - h, 1)], [up; flipud(linspace(0, 1, n - h)')], [ones(h, 1); flipud(linspace(0, 1, n - h)')]];
end


function c = make_check(name, value, limit, below)
if nargin < 4
    below = true;
end
if below
    passed = value < limit;
else
    passed = value > limit;
end
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && passed);
end
