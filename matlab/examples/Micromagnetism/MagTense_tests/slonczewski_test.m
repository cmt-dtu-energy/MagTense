function checks = slonczewski_test(options)
%SLONCZEWSKI_TEST
% Slonczewski spin-transfer torque (slonc_J, slonc_fixed, slonc_P, slonc_lambda, slonc_epsp,
% slonc_d, slonc_prof). This is the MATLAB counterpart of
% python/examples/micromagnetism/MagTense_tests/slonczewski_test.py and uses the same problems
% and the same acceptance limits.
%
% A current flowing through the layers of a spin valve or tunnel junction, from a fixed layer
% magnetized along p into the free layer, acts on the free layer through the field
%     H_SL = b_J [eps (m x p) + eps' p],   b_J = hbar J / (e mu0 Ms d),
%     eps = P L^2 / ((L^2 + 1) + (L^2 - 1) m . p),
% with L the asymmetry parameter Lambda. In the Gilbert form of the equation of motion this is
% the damping-like torque gamma0 b_J eps m x (p x m), which turns m towards p for J > 0, and the
% field-like torque of a field b_J eps' p; the torque of mumax3 (J_z > 0 with the fixed layer on
% top). gamma = gamma0 / (1 + alpha^2) and alpha_LL = alpha gamma0 / (1 + alpha^2) are passed for
% the Gilbert damping alpha.
%
% Macrospins, p along z and no field, for which
%     dtheta/dt = -c (b_J eps(cos theta) + alpha b_J eps') sin theta,
%     dphi/dt   =  c (b_J eps' - alpha b_J eps(cos theta)),        c = gamma0 / (1 + alpha^2):
%   L = 1, eps' = 0   tan(theta/2) = tan(theta0/2) exp(-c b_J P t / 2),
%                     phi = phi0 + alpha ln(tan(theta/2) / tan(theta0/2))
%   L = 2, eps' = 0   (L^2 + 1) ln(tan(theta/2) / tan(theta0/2)) + (L^2 - 1) ln(sin theta / sin theta0)
%                     = -c b_J P L^2 t, the same phi(theta)
%   L = 1, eps' > 0   tan(theta/2) = tan(theta0/2) exp(-c b_J (P/2 + alpha eps') t),
%                     phi = phi0 + c b_J (eps' - alpha P/2) t
%   L = 2, eps' > 0   the equation integrated numerically
%   mumax3            the four cases in mumax3 3.12, m at 1 and 2 ns read from the tables
%                     mumax3_macrospin_0..3.txt in
%                     documentation/examples_mumag_validation/Validation_Slonczewski
% and further: the static tilt in a field along x with p along y (dynamic solver and ExplicitLL),
% the switching threshold J_c = 2 alpha H_K e mu0 Ms d / (hbar P L^2) of m = -p with a uniaxial
% anisotropy, J and p per tile, the time profile, and the refusals of the energy minimizer and of
% slonc_d = 0. The nanopillar with exchange and demagnetization against mumax3 is now the example
% Slonczewski_nanopillar (matlab/examples/Micromagnetism/Slonczewski_nanopillar). The mumax3
% scripts and tables are in documentation/examples_mumag_validation/Validation_Slonczewski.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false;
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.mu0 = 4e-7 * pi;
p.G0 = 1.7595e11 * p.mu0;                   % gamma0 [m/(A s)], mumax3's GammaLL
p.Ms = 8.0e5;
p.alpha = 0.1;
p.P = 0.4;
p.d = 2.0e-9;
p.hbar = 1.054571817e-34;
p.qe = 1.602176634e-19;
p.use_CUDA = options.use_CUDA;
J0 = 1.0e11;
TH0 = 2.5;
PH0 = 0.3;
H0 = 1.0e5;
b_j = @(J) p.hbar * J / (p.qe * p.mu0 * p.Ms * p.d);
epsf = @(mp, lam) p.P * lam.^2 ./ ((lam.^2 + 1) + (lam.^2 - 1) .* mp);

% rows: (Lambda, eps') = (1, 0), (2, 0), (1, 0.1), (2, 0.1); mumax3 3.12 in
% mumax3_macrospin_<index>.txt (t, m_x, m_y, m_z every 0.1 ns)
macro_cases = [1, 0; 2, 0; 1, 0.1; 2, 0.1];
macro_files = [3, 0, 1, 2];
here = fileparts(mfilename('fullpath'));
mumax_dir = fullfile(here, '..', '..', '..', '..', 'documentation', 'examples_mumag_validation', 'Validation_Slonczewski');

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
c = p.G0 / (1 + p.alpha^2);
b = b_j(J0);
m0 = [sin(TH0) * cos(PH0), sin(TH0) * sin(PH0), cos(TH0)];
T = 3e-9;
nt = 301;

%% Macrospins, p along z, no field
fprintf('Macrospins, p along z, no field: b_J = %.5g A/m\n', b);
for k = 1:size(macro_cases, 1)
    lam = macro_cases(k, 1);
    epsp = macro_cases(k, 2);
    [t, M] = run(m0, 'Dynamic', T, nt, [0, 0, 0], ...
                 struct('slonc_J', J0, 'slonc_fixed', [0, 0, 1], 'slonc_lambda', lam, 'slonc_epsp', epsp), p);
    [th, ph] = angles(squeeze(M(:, 1, :)));
    name = sprintf('Lambda = %g, eps'' = %g', lam, epsp);
    kind = 'analytical';
    if epsp == 0 && lam == 1
        th_ref = 2 * atan(tan(TH0 / 2) * exp(-c * b * p.P / 2 * t));
    elseif epsp == 0
        l2 = lam^2;
        th_ref = zeros(size(t));
        for i = 1:numel(t)
            if t(i) == 0
                th_ref(i) = TH0;
            else
                F = @(x) (l2 + 1) * log(tan(x / 2) / tan(TH0 / 2)) + (l2 - 1) * log(sin(x) / sin(TH0)) ...
                         + c * b * p.P * l2 * t(i);
                th_ref(i) = fzero(F, [1e-14, TH0], optimset('TolX', 1e-15));
            end
        end
    elseif lam == 1
        th_ref = 2 * atan(tan(TH0 / 2) * exp(-c * b * (p.P / 2 + p.alpha * epsp) * t));
    else
        [th_ref, ph_ode] = theta_ode(t, TH0, PH0, lam, epsp, 0, J0, p);
        kind = 'numerical';
    end
    if epsp == 0
        ph_ref = PH0 + p.alpha * log(tan(th_ref / 2) / tan(TH0 / 2));
    elseif lam == 1
        ph_ref = PH0 + c * b * (epsp - p.alpha * p.P / 2) * t;
    else
        ph_ref = ph_ode;
    end
    fprintf('  %s: theta %.3f -> %.4f (reference %.4f)\n', name, th(1), th(end), th_ref(end));
    checks(end+1) = make_check(sprintf('%s: max |theta - %s| [rad]', name, kind), max(abs(th - th_ref)), 1e-5); %#ok<AGROW>
    sel = sin(th) > 0.05;                   % the azimuth is not defined at the pole
    checks(end+1) = make_check(sprintf('%s: max |phi - %s| [rad], sin(theta) > 0.05', name, kind), ...
                               max(abs(ph(sel) - ph_ref(sel))), 1e-4); %#ok<AGROW>
    data = load(fullfile(mumax_dir, sprintf('mumax3_macrospin_%d.txt', macro_files(k))));
    [~, j1] = min(abs(data(:, 1) - 1e-9));  % the rows of the table nearest 1 and 2 ns
    [~, j2] = min(abs(data(:, 1) - 2e-9));
    ref = data([j1, j2], 2:4);
    [~, i1] = min(abs(t - 1e-9));
    [~, i2] = min(abs(t - 2e-9));
    dev = max(max(abs(squeeze(M([i1, i2], 1, :)) - ref)));
    checks(end+1) = make_check(sprintf('%s: max |m - m(mumax3)| at 1 and 2 ns', name), dev, 1e-4); %#ok<AGROW>
end

%% Static tilt
fprintf('Static tilt: H = %.3g A/m along x, p along y\n', H0);
Hx = [H0, 0, 0];
lam = 2;
ref_mz = b * epsf(0, lam) / H0;
sl = struct('slonc_J', J0, 'slonc_fixed', [0, 1, 0], 'slonc_lambda', lam);
solvers = {'dynamic', 'Dynamic'; 'explicit_ll', 'ExplicitLL'};
for s = 1:size(solvers, 1)
    [~, M] = run([1, 0, 0.1], solvers{s, 2}, 10e-9, 3, Hx, sl, p);
    m = squeeze(M(end, 1, :))';
    checks(end+1) = make_check(sprintf('static tilt, Lambda = 2, %s: |m_z / (b_J eps(0) / H) - 1|', solvers{s, 1}), ...
                               abs(m(3) / ref_mz - 1), 1e-5); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('static tilt, Lambda = 2, %s: |m_y|', solvers{s, 1}), abs(m(2)), 1e-5); %#ok<AGROW>
end
epsp = 0.5;
sl.slonc_epsp = epsp;
[~, M] = run([1, 0, 0.1], 'Dynamic', 10e-9, 3, Hx, sl, p);
ref = [1, 0, 0];
py = [0, 1, 0];
for it = 1:200                              % m parallel to the total field
    ref = Hx + b * (epsf(dot(ref, py), lam) * cross(ref, py) + epsp * py);
    ref = ref / norm(ref);
end
checks(end+1) = make_check('static tilt, Lambda = 2, eps'' = 0.5: max |m - equilibrium|', ...
                           max(abs(squeeze(M(end, 1, :))' - ref)), 1e-5);
checks(end+1) = make_check('static tilt, eps'' = 0.5: m_y of the equilibrium, not small', ref(2), 0.1, false);

%% J and p per tile
fprintf('J and p per tile\n');
[~, M] = run(repmat([1, 0, 0.1], 4, 1), 'Dynamic', 10e-9, 3, Hx, ...
             struct('slonc_J', [J0; 0; -J0; J0], 'slonc_fixed', [0, 1, 0; 0, 1, 0; 0, 1, 0; 0, -1, 0], ...
                    'slonc_lambda', lam), p);
checks(end+1) = make_check('per cell: max |m_z - (1, 0, -1, -1) b_J eps(0) / H| / (b_J eps(0) / H)', ...
                           max(abs(squeeze(M(end, :, 3)) - [1, 0, -1, -1] * ref_mz)) / ref_mz, 1e-5);

%% Switching threshold
fprintf('Switching threshold: anisotropy along z, m near -z, p along +z, Lambda = 2\n');
K = 2.0e5;
HK = 2 * K / (p.mu0 * p.Ms);
Jc = 2 * p.alpha * HK * p.qe * p.mu0 * p.Ms * p.d / (p.hbar * p.P * lam^2);
th0 = pi - 0.1;
ms = [sin(th0), 0, cos(th0)];
fprintf('  H_K = %.4g A/m, J_c = %.4g A/m^2\n', HK, Jc);
sl = struct('slonc_fixed', [0, 0, 1], 'slonc_lambda', lam, 'K0', K);
sl.slonc_J = 0.95 * Jc;
[~, M] = run(ms, 'Dynamic', 15e-9, 3, [0, 0, 0], sl, p);
fprintf('  J = 0.95 J_c: m_z = %.5f\n', M(end, 1, 3));
checks(end+1) = make_check('threshold: J = 0.95 J_c, m_z + 1 (stays at -p)', M(end, 1, 3) + 1, 1e-3);
sl.slonc_J = 1.05 * Jc;
[~, M] = run(ms, 'Dynamic', 15e-9, 3, [0, 0, 0], sl, p);
fprintf('  J = 1.05 J_c: m_z = %.5f\n', M(end, 1, 3));
checks(end+1) = make_check('threshold: J = 1.05 J_c, 1 - m_z (switched to +p)', 1 - M(end, 1, 3), 1e-3);
sl.slonc_J = 1.5 * Jc;
[t, M] = run(ms, 'Dynamic', 3e-9, 301, [0, 0, 0], sl, p);
th = angles(squeeze(M(:, 1, :)));
th_ref = theta_ode(t, th0, PH0, lam, 0, HK, 1.5 * Jc, p);
fprintf('  J = 1.5 J_c: theta %.3f -> %.4f (reference %.4f)\n', th(1), th(end), th_ref(end));
checks(end+1) = make_check('threshold: J = 1.5 J_c, max |theta - numerical| [rad]', max(abs(th - th_ref)), 1e-4);
checks(end+1) = make_check('threshold: J = 1.5 J_c switches within 3 ns, theta at the end [rad]', th(end), 0.1);

%% Time profile
fprintf('Time profile of the current\n');
T2 = 0.4e-9;
nt2 = 41;
half = evolve(m0, J0 / 2, [], T2, nt2, p);
checks(end+1) = make_check('profile: factor 1/2 against half the current, max |dm|', ...
                           max(abs(evolve(m0, J0, [0, 0.5; T2, 0.5], T2, nt2, p) - half), [], 'all'), 1e-8);
off = evolve(m0, 0, [], T2, nt2, p);
checks(end+1) = make_check('profile: factor 0 against no current, max |dm|', ...
                           max(abs(evolve(m0, J0, [0, 0; T2, 0], T2, nt2, p) - off), [], 'all'), 1e-8);

%% Refusals
fprintf('Refusals\n');
refused = false;
try
    run([0, 0, 1], 'Explicit', 1e-10, 2, [0, 0, 0], struct('slonc_J', J0, 'slonc_fixed', [1, 0, 0]), p);
catch err
    refused = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, 'Slonczewski torque');
end
checks(end+1) = make_check('refusal, minimizer: stopped with a message (0 = yes)', double(~refused), 0.5);
refused = false;
try
    run([0, 0, 1], 'Dynamic', 1e-10, 2, [0, 0, 0], struct('slonc_J', J0, 'slonc_fixed', [1, 0, 0], 'slonc_d', 0), p);
catch err
    refused = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, 'slonc_d');
end
checks(end+1) = make_check('refusal, thickness: stopped with a message (0 = yes)', double(~refused), 0.5);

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
        disp('slonczewski_test PASSED')
    else
        disp('slonczewski_test FAILED')
    end
    clear checks
end
end


function [t, M] = run(m0, solver, t_end, nt, H, sl, p)
% Tiles without exchange and demagnetization in the field H; sl holds the inputs that differ from
% the defaults (the Slonczewski inputs and K0, which sets a uniaxial anisotropy along z). Returns
% the time and M(time, tile, component).
n = size(m0, 1);
problem = DefaultMicroMagProblem(n, 1, 1);
problem.grid_L = [n * 5e-9, 5e-9, p.d];
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver(solver);
problem.gamma = p.G0 / (1 + p.alpha^2);
problem.alpha = p.alpha * p.G0 / (1 + p.alpha^2);
problem.tol = 1e-8;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = zeros(n, 1);
problem.K0 = zeros(n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.slonc_P = p.P;
problem.slonc_d = p.d;
names = fieldnames(sl);
for i = 1:numel(names)
    if strcmp(names{i}, 'K0')
        problem.K0 = sl.K0 * ones(n, 1);
        problem.u_ea = repmat([0, 0, 1], n, 1);
    else
        problem.(names{i}) = sl.(names{i});
    end
end
problem = problem.setTime( linspace(0, t_end, nt) );
if strcmp(solver, 'Dynamic')
    problem = problem.setHext( @(t) repmat(H, numel(t), 1), linspace(0, t_end, 2) );
else
    problem = problem.setHext( @(t) repmat(H, numel(t), 1), 0 );
end
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);
M = reshape(solution.M(:, :, end, :), size(solution.M, 1), n, 3);
end


function [th, ph] = angles(m)
th = atan2(hypot(m(:, 1), m(:, 2)), m(:, 3));
ph = unwrap(atan2(m(:, 2), m(:, 1)));
end


function [th, ph] = theta_ode(t, th0, ph0, lam, epsp, HK, J, p)
% theta(t), phi(t) of a macrospin with p along z and the field H_K cos(theta) along z.
c = p.G0 / (1 + p.alpha^2);
b = p.hbar * J / (p.qe * p.mu0 * p.Ms * p.d);
epsf = @(mp) p.P * lam^2 / ((lam^2 + 1) + (lam^2 - 1) * mp);
rhs = @(~, y) [-c * sin(y(1)) * (p.alpha * HK * cos(y(1)) + b * epsf(cos(y(1))) + p.alpha * b * epsp); ...
               c * (b * epsp - p.alpha * b * epsf(cos(y(1))))];
[~, y] = ode113(rhs, t, [th0; ph0], odeset('RelTol', 1e-12, 'AbsTol', 1e-13));
th = y(:, 1);
ph = y(:, 2);
end


function M = evolve(m0, J, profile, t_end, nt, p)
% m(t) of one tile with p along z, Lambda = 2 and an optional time profile.
sl = struct('slonc_J', J, 'slonc_fixed', [0, 0, 1], 'slonc_lambda', 2);
if ~isempty(profile)
    sl.slonc_prof = profile;
end
[~, M] = run(m0, 'Dynamic', t_end, nt, [0, 0, 0], sl, p);
M = squeeze(M(:, 1, :));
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
