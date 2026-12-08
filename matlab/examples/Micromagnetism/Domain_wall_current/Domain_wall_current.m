function checks = Domain_wall_current(options)
%DOMAIN_WALL_CURRENT
% Domain wall in a perpendicular strip driven by a current: spin-orbit torque and Zhang-Li
% torque. This is the MATLAB counterpart of
% python/examples/micromagnetism/Domain_wall_current/domain_wall_current.py and uses the same
% problems, the same checks and the same acceptance limits.
%
% A current along the strip moves a domain wall between an up and a down domain, by one of two
% mechanisms that MagTense models:
%   spin-orbit torque  the damping-like torque of a current in a heavy-metal underlayer. It needs
%                      the interfacial DMI, which makes the wall a Neel wall of fixed chirality.
%   Zhang-Li torque    the spin-transfer torque of a current in the magnet itself, which moves
%                      the wall along the electron flow, with and without DMI.
%
% Strip 1200 x 8 x 1 nm, periodic along y, 2 nm cells; A = 15 pJ/m, Ku = 0.6 MJ/m^3 along z (wall
% width parameter Delta = 5 nm), Ms = 0.58 MA/m, D = 1.91 mJ/m^2 (half the critical value) where
% the DMI is on, Gilbert damping alpha = 0.3, no demagnetization. Spin-orbit torque: spin Hall
% angle 0.1, t_F = 1 nm, currents of H_SH = 0.2, 0.5, 1 and 2 times alpha H_DMI. Zhang-Li torque:
% polarization P = 0.5, beta = 0, 0.3 and 0.6, and the current along +x gives the drift velocity
% u = P mu_B J / (e Ms (1 + beta^2)) = 100 m/s along -x. The wall is relaxed without current and
% then driven for 1 ns; its position follows from the mean m_z, q = L (1 + <m_z>) / 2, and the
% velocity from a straight line through the second half of the run.
%
% References.
%   mumax3       the same problems in mumax3 3.12, whose tables are in
%                documentation/examples_mumag_validation/Validation_domain_wall_current (see the
%                README.txt there; the velocities are fitted from them in the same way). The
%                spin-orbit torque is mumax3's Slonczewski torque with Lambda = 1, Pol =
%                theta_SH, FixedLayer = sigma, the current along z and one cell of thickness t_F;
%                the Zhang-Li torque has Pol = P, xi = beta and the current along x. For the
%                Zhang-Li torque both codes are 2.7 % below the 1D model at 2 nm cells, the error
%                of the central difference across a wall of Delta = 5 nm.
%   1D model     rigid wall with position q and in-plane angle phi of its moment.
%                Spin-orbit torque (Thiaville et al., EPL 100, 57002 (2012)): without
%                demagnetization the steady state is
%                    tan(phi) = H_SH / (alpha H_DMI),
%                    v = (pi/2) gamma_0 Delta H_SH / sqrt(alpha^2 + (H_SH / H_DMI)^2),
%                H_SH = hbar theta_SH J / (2 e mu0 Ms t_F), H_DMI = D / (mu0 Ms Delta).
%                Zhang-Li torque (Thiaville et al., Europhys. Lett. 69, 990 (2005)): without DMI
%                the wall moves and turns at v = u (1 + alpha beta) / (1 + alpha^2),
%                dphi/dt = +-(beta - alpha) u / ((1 + alpha^2) Delta). With the DMI it is a Neel
%                wall, and v = (beta / alpha) u below the Walker breakdown, so that it does not
%                move for beta = 0.
%
% The solver integrates the Landau-Lifshitz form, so gamma = gamma_0 / (1 + alpha^2) and
% alpha_LL = alpha gamma_0 / (1 + alpha^2) are passed for the Gilbert damping alpha.
%
% Checks. Spin-orbit torque: the velocities on the uniform grid against mumax3 and the model, the
% angle of the wall moment, the direction of motion and its reversal with the current, and one
% current on unstructured prisms. Tetrahedra take minutes in the time integration, so they only
% run with Domain_wall_current('tetrahedra', true). Zhang-Li torque: the velocities on the
% uniform grid against mumax3 and the model, the turning rate of the wall moment without DMI, the
% pinned wall, the reversal with the current, 1 nm cells, unstructured prisms, and Kuhn
% tetrahedra on a shorter strip, also at a low damping of 0.02.
%
% Options: ShowTheResult (default true) plots the wall position against time and the velocity
% against the drive; use_CUDA (default true); tetrahedra (default false).
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = true;
    options.use_CUDA {mustBeNumericOrLogical} = true;
    options.tetrahedra {mustBeNumericOrLogical} = false;
end

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', 'MEX_files'));
addpath(genpath(fullfile(here, '..', '..', '..', 'util')));

p = struct();
p.dataDir = fullfile(here, '..', '..', '..', '..', 'documentation', 'examples_mumag_validation', ...
                     'Validation_domain_wall_current');
p.mu0 = 4e-7 * pi;
p.A = 1.5e-11;
p.K = 6.0e5;
p.Ms = 5.8e5;
p.D = 0.5 * 4 * sqrt(p.A * p.K) / pi;
p.alpha = 0.3;
p.gamma0 = 2.211e5;
p.theta = 0.1;                      % spin-orbit torque
p.tF = 1.0e-9;
p.P = 0.5;                          % Zhang-Li torque
p.u = 100.0;
p.delta = sqrt(p.A / p.K);
p.H_DMI = p.D / (p.mu0 * p.Ms * p.delta);
p.L = 1200e-9;
p.W = 8e-9;
p.t_end = 1e-9;
p.use_CUDA = options.use_CUDA;

[checks, sot_runs] = run_sot(p, options.tetrahedra);
[checks_stt, stt_runs] = run_stt(p);
checks = [checks, checks_stt];

%% Report
for i = 1:numel(checks)
    if checks(i).passed
        verdict = 'PASS';
    else
        verdict = 'FAIL';
    end
    fprintf('  [%s] %s: %.3e (limit %g)\n', verdict, checks(i).check, checks(i).value, checks(i).limit);
end
fprintf('\n%d/%d checks passed\n', sum([checks.passed]), numel(checks));

if options.ShowTheResult
    plot_results(sot_runs, stt_runs, p);
end

if nargout == 0
    if all([checks.passed])
        disp('Domain_wall_current PASSED')
    else
        disp('Domain_wall_current FAILED')
    end
    clear checks
end
end


function [checks, runs] = run_sot(p, tetrahedra)
% The wall driven by the spin-orbit torque.
drives = [0.2, 0.5, 1.0, 2.0];      % H_SH / (alpha H_DMI) of mumax3_sot_wall_0..3.txt
checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
runs = struct('dmi', {}, 'drive', {}, 't', {}, 'q', {}, 'v', {}, 't_ref', {}, 'q_ref', {}, 'v_ref', {});
fprintf('Spin-orbit torque: Delta = %.2f nm, H_DMI = %.4g A/m, saturation velocity %.0f m/s\n', ...
        p.delta * 1e9, p.H_DMI, pi / 2 * p.gamma0 * p.delta * p.H_DMI);

%% Uniform grid
fprintf('Uniform grid, 600 x 4 x 1 cells, wall starting at x = 1000 nm\n');
g = uniform_grid(600, 4, 1, p.L, p.W, 1e-9);
M0 = relaxed_wall(g, 1000e-9, true, p);
for i = 1:numel(drives)
    f = drives(i);
    [t, q, mx, my] = drive(g, M0, true, sot_current(f, p), p.alpha, p.L, p.t_end, p);
    v = wall_velocity(t, q, p.t_end);
    tanphi = my(end) / mx(end);
    [tr, qr] = mumax3_run('sot', i - 1, p);
    vr = wall_velocity(tr, qr, p.t_end);
    vm = sot_model_v(f, p);
    runs(end+1) = struct('dmi', true, 'drive', f, 't', t, 'q', q, 'v', v, 't_ref', tr, 'q_ref', qr, 'v_ref', vr); %#ok<*AGROW>
    fprintf('  H_SH = %g alpha H_DMI: v = %.2f m/s (mumax3 %.2f, model %.2f), m_y/m_x of the wall %.3f (model %g)\n', ...
            f, v, vr, vm, tanphi, f);
    name = sprintf('uniform, H_SH = %g alpha H_DMI', f);
    checks(end+1) = make_check([name ': |v / v(mumax3) - 1|'], abs(v / vr - 1), 2e-3);
    checks(end+1) = make_check([name ': |v / v(1D model) - 1|'], abs(v / vm - 1), 1.5e-2);
    % the angle of the rigid wall of the model; the wall deforms at the largest current (0.11)
    if f <= 1
        limit = 5e-2;
    else
        limit = 0.15;
    end
    checks(end+1) = make_check([name ': |tan(phi) / (H_SH / (alpha H_DMI)) - 1|'], abs(abs(tanphi) / f - 1), limit);
end
v_ref = runs(drives == 0.5).v_ref;

%% Reversed current
fprintf('Reversed current, wall starting at x = 200 nm\n');
[t, q] = drive(g, relaxed_wall(g, 200e-9, true, p), true, sot_current(-0.5, p), p.alpha, p.L, p.t_end, p);
checks(end+1) = make_check('uniform, current along -x: |v / (-v(mumax3)) - 1|', ...
                           abs(wall_velocity(t, q, p.t_end) / -v_ref - 1), 2e-3);

%% Unstructured prisms
fprintf('Unstructured prisms\n');
g = box_grid(600, 4, 1, p.L, p.W, 1e-9);
[t, q] = drive(g, relaxed_wall(g, 1000e-9, true, p), true, sot_current(0.5, p), p.alpha, p.L, p.t_end, p);
checks(end+1) = make_check('prisms, H_SH = 0.5 alpha H_DMI: |v / v(mumax3) - 1|', ...
                           abs(wall_velocity(t, q, p.t_end) / v_ref - 1), 2e-3);

if tetrahedra
    fprintf('Kuhn tetrahedra (slow)\n');
    g = kuhn_box(600, 4, 1, p.L, p.W, 1e-9);
    [t, q] = drive(g, relaxed_wall(g, 1000e-9, true, p), true, sot_current(1.0, p), p.alpha, p.L, p.t_end, p);
    checks(end+1) = make_check('tetrahedra, H_SH = alpha H_DMI: |v / v(1D model) - 1|', ...
                               abs(wall_velocity(t, q, p.t_end) / sot_model_v(1.0, p) - 1), 1.5e-2);
end
end


function [checks, runs] = run_stt(p)
% The wall driven by the Zhang-Li torque.
% (DMI, beta) of mumax3_stt_wall_0..4.txt
ref_runs = [0, 0.0; 0, 0.3; 0, 0.6; 1, 0.3; 1, 0.6];
checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
runs = struct('dmi', {}, 'drive', {}, 't', {}, 'q', {}, 'v', {}, 't_ref', {}, 'q_ref', {}, 'v_ref', {});
fprintf('Zhang-Li torque: Delta = %.2f nm, u = %g m/s, alpha = %g\n', p.delta * 1e9, p.u, p.alpha);

%% Uniform grid, without and with DMI
g = uniform_grid(600, 4, 1, p.L, p.W, 1e-9);
betas = [0, p.alpha, 2 * p.alpha];
dmi_names = {'no DMI', 'DMI'};
long_names = {'no DMI', 'interfacial DMI'};
for dmi = [false, true]
    fprintf('Uniform grid, 600 x 4 x 1 cells, %s, wall starting at x = 600 nm\n', long_names{dmi + 1});
    M0 = relaxed_wall(g, 600e-9, dmi, p);
    for b = 1:3
        beta = betas(b);
        [t, q, mx, my] = drive(g, M0, dmi, stt_current(p.u, beta, p), p.alpha, p.L, p.t_end, p);
        v = wall_velocity(t, q, p.t_end);
        dq = q(end) - q(1);
        late = t > 0.5 * p.t_end;
        phi = unwrap(atan2(my, mx));
        c = polyfit(t(late) * 1e9, phi(late), 1);
        w = c(1) * 1e9;
        vm = stt_model_v(dmi, beta, p.alpha, p);
        name = sprintf('uniform, %s, beta = %g', dmi_names{dmi + 1}, beta);
        if dmi && beta == 0
            runs(end+1) = struct('dmi', dmi, 'drive', beta, 't', t, 'q', q, 'v', v, 't_ref', [], 'q_ref', [], 'v_ref', []);
            fprintf('  beta = 0: v = %.3f m/s, displacement %.2f nm\n', v, dq * 1e9);
            checks(end+1) = make_check([name ': |v| of the pinned wall [m/s]'], abs(v), 0.1);
            checks(end+1) = make_check([name ': displacement of the pinned wall / Delta'], abs(dq) / p.delta, 1.0);
            continue
        end
        k = find(ref_runs(:, 1) == dmi & abs(ref_runs(:, 2) - beta) < 1e-9);
        [tr, qr] = mumax3_run('stt', k - 1, p);
        vr = wall_velocity(tr, qr, p.t_end);
        runs(end+1) = struct('dmi', dmi, 'drive', beta, 't', t, 'q', q, 'v', v, 't_ref', tr, 'q_ref', qr, 'v_ref', vr);
        fprintf('  beta = %g: v = %.3f m/s (mumax3 %.3f, model %.3f), dphi/dt = %.4g rad/s\n', beta, v, vr, vm, w);
        checks(end+1) = make_check([name ': |v / v(mumax3) - 1|'], abs(v / vr - 1), 2e-3);
        checks(end+1) = make_check([name ': |v / v(1D model) - 1|'], abs(v / vm - 1), 4e-2);
        if ~dmi && beta ~= p.alpha
            wm = (beta - p.alpha) * p.u / ((1 + p.alpha^2) * p.delta);
            checks(end+1) = make_check([name ': ||dphi/dt| / model - 1|'], abs(abs(w) / abs(wm) - 1), 4e-2);
        else
            checks(end+1) = make_check([name ': |dphi/dt| Delta / u, wall does not turn'], abs(w) * p.delta / p.u, 1e-3);
        end
    end
end
v_ref = runs(end).v_ref;            % DMI, beta = 2 alpha

%% Reversed current
fprintf('Reversed current, DMI, beta = 2 alpha\n');
M0 = relaxed_wall(g, 600e-9, true, p);
[t, q] = drive(g, M0, true, stt_current(-p.u, 2 * p.alpha, p), p.alpha, p.L, p.t_end, p);
checks(end+1) = make_check('uniform, DMI, current along -x: |v / (-v(mumax3)) - 1|', ...
                           abs(wall_velocity(t, q, p.t_end) / -v_ref - 1), 2e-3);

%% 1 nm cells
fprintf('Uniform grid with 1 nm cells, DMI, beta = 2 alpha\n');
g1 = uniform_grid(1200, 4, 1, p.L, p.W / 2, 1e-9);
[t, q] = drive(g1, relaxed_wall(g1, 600e-9, true, p), true, stt_current(p.u, 2 * p.alpha, p), p.alpha, p.L, p.t_end, p);
v = wall_velocity(t, q, p.t_end);
vm = stt_model_v(true, 2 * p.alpha, p.alpha, p);
fprintf('  v = %.3f m/s (model %.3f)\n', v, vm);
checks(end+1) = make_check('uniform, 1 nm cells, DMI, beta = 0.6: |v / v(1D model) - 1|', abs(v / vm - 1), 1e-2);

%% Unstructured prisms
fprintf('Unstructured prisms\n');
gb = box_grid(600, 4, 1, p.L, p.W, 1e-9);
[t, q] = drive(gb, relaxed_wall(gb, 600e-9, true, p), true, stt_current(p.u, 2 * p.alpha, p), p.alpha, p.L, p.t_end, p);
checks(end+1) = make_check('prisms, DMI, beta = 0.6: |v / v(mumax3) - 1|', ...
                           abs(wall_velocity(t, q, p.t_end) / v_ref - 1), 2e-3);

%% Kuhn tetrahedra, strip of 300 nm, no DMI
fprintf('Kuhn tetrahedra, strip of 300 nm, no DMI\n');
Lt = 300e-9;
te = 0.5e-9;
gt = kuhn_box(150, 4, 1, Lt, p.W, 2e-9);
M0 = relaxed_wall(gt, 200e-9, false, p);
for alpha = [p.alpha, 0.02]
    beta = 2 * alpha;
    [t, q] = drive(gt, M0, false, stt_current(p.u, beta, p), alpha, Lt, te, p);
    v = wall_velocity(t, q, te);
    vm = stt_model_v(false, beta, alpha, p);
    fprintf('  alpha = %g, beta = %g: v = %.3f m/s (model %.3f)\n', alpha, beta, v, vm);
    checks(end+1) = make_check(sprintf('tetrahedra, alpha = %g, beta = %g: |v / v(1D model) - 1|', alpha, beta), abs(v / vm - 1), 2e-2);
end
end


function plot_results(sot_runs, stt_runs, p)
% Wall position against time, and velocity against the drive, for MagTense (lines and filled
% markers), mumax3 (open markers) and the 1D model (curves).
colors = lines(7);
dmi_names = {'no DMI', 'DMI'};

figure('Color', 'w', 'Position', [100, 100, 1100, 420]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
all_runs = {sot_runs, stt_runs};
titles = {'Spin-orbit torque, DMI', 'Zhang-Li torque'};
for panel = 1:2
    nexttile;
    hold on;
    runs = all_runs{panel};
    h = gobjects(numel(runs), 1);
    labels = cell(numel(runs), 1);
    for k = 1:numel(runs)
        r = runs(k);
        h(k) = plot(r.t * 1e9, (r.q - r.q(1)) * 1e9, '-', 'Color', colors(k, :), 'LineWidth', 1.2);
        if panel == 1
            labels{k} = sprintf('H_{SH} = %g \\alpha H_{DMI}', r.drive);
        else
            labels{k} = sprintf('%s, \\beta = %g', dmi_names{r.dmi + 1}, r.drive);
        end
        if ~isempty(r.t_ref)
            s = 1:max(1, floor(numel(r.t_ref) / 20)):numel(r.t_ref);
            plot(r.t_ref(s) * 1e9, (r.q_ref(s) - r.q_ref(1)) * 1e9, 'o', 'Color', colors(k, :), 'MarkerSize', 5);
        end
    end
    h(end+1) = plot(nan, nan, 'k-');
    h(end+1) = plot(nan, nan, 'ko');
    labels(end+1:end+2) = {'MagTense', 'mumax3'};
    legend(h, labels, 'Location', 'best', 'FontSize', 8);
    xlabel('t [ns]');
    ylabel('wall displacement q(t) - q(0) [nm]');
    title(titles{panel});
    grid on;
    box on;
end

figure('Color', 'w', 'Position', [100, 560, 1100, 420]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
hold on;
f = linspace(0, 2.2, 200);
plot(f, abs(sot_model_v(f, p)), 'k-', 'DisplayName', '1D model');
plot([sot_runs.drive], abs([sot_runs.v]), 's', 'Color', colors(1, :), 'MarkerFaceColor', colors(1, :), 'DisplayName', 'MagTense');
plot([sot_runs.drive], abs([sot_runs.v_ref]), 'o', 'Color', colors(2, :), 'MarkerSize', 10, 'DisplayName', 'mumax3');
yline(pi / 2 * p.gamma0 * p.delta * p.H_DMI, 'k:', 'DisplayName', 'saturation');
xlabel('H_{SH} / (\alpha H_{DMI})');
ylabel('|v| [m/s]');
title('Spin-orbit torque, DMI');
legend('Location', 'best', 'FontSize', 8);
grid on;
box on;

nexttile;
hold on;
b = linspace(0, 0.66, 100);
for dmi = [false, true]
    c = colors(dmi + 1, :);
    runs = stt_runs([stt_runs.dmi] == dmi);
    ref = runs(~cellfun(@isempty, {runs.v_ref}));
    plot(b, stt_model_v(dmi, b, p.alpha, p), '-', 'Color', c, 'DisplayName', ['1D model, ' dmi_names{dmi + 1}]);
    plot([runs.drive], [runs.v], 's', 'Color', c, 'MarkerFaceColor', c, 'DisplayName', ['MagTense, ' dmi_names{dmi + 1}]);
    plot([ref.drive], [ref.v_ref], 'o', 'Color', c, 'MarkerSize', 10, 'DisplayName', ['mumax3, ' dmi_names{dmi + 1}]);
end
xlabel('\beta');
ylabel(sprintf('v [m/s], u = %g m/s along -x', p.u));
title('Zhang-Li torque');
legend('Location', 'best', 'FontSize', 8);
grid on;
box on;
end


function [t, q] = mumax3_run(torque, i, p)
% Times [s] and wall positions [m] of the mumax3 run mumax3_<torque>_wall_<i>.txt.
d = load(fullfile(p.dataDir, sprintf('mumax3_%s_wall_%d.txt', torque, i)));
t = d(:, 1);
q = p.L * (1 + d(:, 4)) / 2;
end


function v = wall_velocity(t, q, t_end)
% Slope [m/s] of a straight line through the second half of the run.
late = t > 0.5 * t_end;
c = polyfit(t(late) * 1e9, q(late) * 1e9, 1);      % nm and ns, so that the fit is well conditioned
v = c(1);
end


function v = sot_model_v(f, p)
% Velocity [m/s] of the 1D model for the current along +x that gives H_SH = f alpha H_DMI.
v = -pi / 2 * p.gamma0 * p.delta * f * p.alpha * p.H_DMI ./ sqrt(p.alpha^2 + (f * p.alpha).^2);
end


function v = stt_model_v(dmi, beta, alpha, p)
% Velocity [m/s] of the 1D model for the current along +x (electrons along -x).
if dmi
    v = -beta / alpha * p.u;
else
    v = -p.u * (1 + alpha * beta) / (1 + alpha^2);
end
end


function c = sot_current(f, p)
% Spin-orbit torque inputs for the current along +x that gives H_SH = f alpha H_DMI (f < 0: along -x).
hbar = 1.054571817e-34;
qe = 1.602176634e-19;
J = f * p.alpha * p.H_DMI * 2 * qe * p.mu0 * p.Ms * p.tF / (hbar * p.theta);
c = struct('sot_J', [J, 0, 0], 'sot_theta', p.theta, 'sot_tF', p.tF);
end


function c = stt_current(u, beta, p)
% Zhang-Li torque inputs for the current along +x that gives the drift velocity u along -x (u < 0:
% current along -x).
muB = 9.2740100783e-24;
qe = 1.602176634e-19;
J = u * qe * p.Ms * (1 + beta^2) / (p.P * muB);
c = struct('stt_J', [J, 0, 0], 'stt_P', p.P, 'stt_beta', beta);
end


function problem = make_problem(g, m0, solver, dmi, alpha, p)
n = size(g.cen, 1);
switch g.type
    case 'uni'
        problem = DefaultMicroMagProblem(g.res(1), g.res(2), g.res(3));
        problem.grid_L = g.L;
    case 'box'
        problem = DefaultMicroMagProblem(n, 1, 1);
        problem = problem.setMicroMagGridType('unstructuredPrisms');
        problem.grid_pts = g.cen;
        problem.grid_abc = g.abc;
        problem.grid_L = max(g.cen + g.abc / 2) - min(g.cen - g.abc / 2);
        problem = problem.setMicroMagExchMethod('Sushi');
    case 'tet'
        problem = DefaultMicroMagProblem(n, 1, 1);
        problem = problem.setMicroMagGridTetrahedron(g.nodes, g.elements);
        problem.grid_L = (max(g.nodes, [], 2) - min(g.nodes, [], 2))';
        problem = problem.setMicroMagExchMethod('Sushi');
end
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver(solver);
problem.alpha = alpha * p.gamma0 / (1 + alpha^2);
problem.gamma = p.gamma0 / (1 + alpha^2);
problem.tol = 1e-6;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = p.A * ones(n, 1);
problem.K0 = p.K * ones(n, 1);
problem.u_ea = repmat([0, 0, 1], n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.exchPBC = int32([0 1 0]);
problem.dmi_D = dmi * p.D;
problem.ReturnHall = int32(0);
end


function M0 = relaxed_wall(g, x0, dmi, p)
% Up domain at x < x0, down domain beyond, relaxed without current.
th = 2 * atan(exp((g.cen(:, 1) - x0) / p.delta));
problem = make_problem(g, [sin(th), 0 * th, cos(th)], 'Explicit', dmi, p.alpha, p);
problem = problem.setTime( linspace(0, 1e-9, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), 0 );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
M0 = reshape(solution.M(end, :, end, :), [], 3);
end


function [t, q, mx, my] = drive(g, M0, dmi, current, alpha, len, t_end, p)
% Drives the wall with the current (the inputs of sot_current or stt_current) and returns the
% times [s], the wall position [m] and the x and y components of the wall moment, the in-plane m
% of the cells in the wall (|m_z| < 0.5) summed over their volume.
problem = make_problem(g, M0, 'Dynamic', dmi, alpha, p);
fields = fieldnames(current);
for k = 1:numel(fields)
    problem.(fields{k}) = current.(fields{k});
end
problem = problem.setTime( linspace(0, t_end, 101) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, t_end, 2) );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);
M = reshape(solution.M(:, :, end, :), numel(t), [], 3);
q = (len + len * (M(:, :, 3) * g.vol) / sum(g.vol)) / 2;
wall = (abs(M(:, :, 3)) < 0.5) .* g.vol';
mx = sum(M(:, :, 1) .* wall, 2);
my = sum(M(:, :, 2) .* wall, 2);
end


function g = uniform_grid(nx, ny, nz, Lx, Ly, Lz)
% Uniform grid; the tile centres are in the order of the solver (x runs fastest).
h = [Lx / nx, Ly / ny, Lz / nz];
[X, Y, Z] = ndgrid(((1:nx) - 0.5) * h(1), ((1:ny) - 0.5) * h(2), ((1:nz) - 0.5) * h(3));
g = struct('type', 'uni', 'cen', [X(:), Y(:), Z(:)], 'res', [nx, ny, nz], 'L', [Lx, Ly, Lz]);
g.abc = repmat(h, size(g.cen, 1), 1);
g.vol = prod(g.abc, 2);
end


function g = box_grid(nx, ny, nz, Lx, Ly, Lz)
% The same boxes as unstructured prisms.
u = uniform_grid(nx, ny, nz, Lx, Ly, Lz);
g = struct('type', 'box', 'cen', u.cen, 'abc', u.abc, 'vol', u.vol);
end


function g = kuhn_box(nx, ny, nz, Lx, Ly, Lz)
% Boxes split into six tetrahedra. Nodes 3 x M, 1-based connectivity 4 x N.
res = [nx, ny, nz];
h = [Lx, Ly, Lz] ./ res;
[I, J, K] = ndgrid(0:nx, 0:ny, 0:nz);
nodes = [I(:) * h(1), J(:) * h(2), K(:) * h(3)]';
nid = reshape(1:size(nodes, 2), res + 1);
orders = perms(1:3);
[ci, cj, ck] = ndgrid(1:nx, 1:ny, 1:nz);
c0 = [ci(:), cj(:), ck(:)];
nb = size(c0, 1);
elements = zeros(4, 6 * nb);
for q = 1:6
    c = c0;
    t = zeros(4, nb);
    t(1, :) = nid(sub2ind(res + 1, c(:, 1), c(:, 2), c(:, 3)));
    for a = 1:3
        c(:, orders(q, a)) = c(:, orders(q, a)) + 1;
        t(a + 1, :) = nid(sub2ind(res + 1, c(:, 1), c(:, 2), c(:, 3)));
    end
    elements(:, (q - 1) * nb + (1:nb)) = t;
end
g = struct('type', 'tet', 'nodes', nodes, 'elements', elements);
P = reshape(nodes(:, elements), 3, 4, []);
g.cen = squeeze(mean(P, 2))';
v1 = squeeze(P(:, 2, :) - P(:, 1, :));
v2 = squeeze(P(:, 3, :) - P(:, 1, :));
v3 = squeeze(P(:, 4, :) - P(:, 1, :));
g.vol = abs(dot(v1, cross(v2, v3, 1), 1))' / 6;
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && value < limit);
end
