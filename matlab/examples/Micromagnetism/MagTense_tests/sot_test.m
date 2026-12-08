function checks = sot_test(options)
%SOT_TEST
% Spin-orbit torque (sot_J, sot_theta, sot_xi, sot_tF, sot_n, sot_profile, sot_sigma). This is the
% MATLAB counterpart of python/examples/micromagnetism/MagTense_tests/sot_test.py and uses the same
% problems and the same acceptance limits.
%
% A charge current of density J in a heavy metal next to the ferromagnet acts on the
% magnetization through the field
%     H_SOT = H_D (m x sigma) + xi H_D sigma,   H_D = hbar theta_SH |J| / (2 e mu0 Ms t_F),
% with sigma = n x J / |J| and n the normal from the heavy metal into the ferromagnet. In the
% Landau-Lifshitz equation of the solver, dm/dt = -gamma m x H - alpha m x (m x H), the first term
% is the damping-like torque, which turns m towards sigma for theta_SH > 0, and the second the
% field-like one. The checks use tiles without exchange and demagnetization (macrospins), for
% which the equation has closed solutions:
%
%   static tilt    field H along x, sigma along y, xi = 0: the equilibrium is m_z = H_D / H; found
%                  with the dynamic solver and with the LL relaxation ('ExplicitLL')
%   field-like     the same with xi = 2: m parallel to H x + xi H_D y + H_D (m x y)
%   damping        field H along z, sigma along z: tan(theta/2) = tan(theta_0/2)
%                  exp(-(gamma H_D + alpha H) t), and the azimuth turns at gamma H - alpha H_D;
%                  with the current reversed and gamma H_D = alpha H the torque cancels the damping
%   J per tile     three tiles with J, 0 and -J: m_z = H_D / H, 0 and -H_D / H
%   sot_sigma      the polarisation given directly: sigma = y with a normal that alone would give
%                  no torque reproduces the default run; per tile, with J along x, y and -z, only
%                  |J| counts; a tile with a current and sigma = 0 is refused
%   time profile   a constant factor 1/2 on J equals half the current; a factor 0 equals no
%                  current; a step at half time equals the two halves run one after the other
%   minimizer      the torque is not the gradient of an energy, so the energy minimizer refuses it
%   surface helper setSOTSurfaceCurrent puts the current on the tiles of one surface, scaled so
%                  that the torque per area is the same on any mesh: the tiles it selects on a
%                  uniform grid, sum_i J_i V_i = J t_F (interface area) on tetrahedra, and a film
%                  two tiles thick with exchange, which tilts as one macrospin by half the H_D of
%                  its surface layer, on a uniform grid, prisms and tetrahedra
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false; %#ok<INUSA>
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.mu0 = 4e-7 * pi;
p.Ms = 1.0e6;
p.gamma = 2.21e5;
p.alpha = 0.1 * 2.21e5;
p.theta = 0.1;
p.tF = 1.0e-9;
p.use_CUDA = options.use_CUDA;
hbar = 1.054571817e-34;
qe = 1.602176634e-19;
h_d = @(J) hbar * p.theta * J / (2 * qe * p.mu0 * p.Ms * p.tF);
H0 = 1.0e5;                                 % applied field [A/m]

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
J = 1.0e12;
HD = h_d(J);
Hx = [H0, 0, 0];
t_relax = 10e-9;                            % 22 decay times of the damping at H0
none = struct();

%% Static tilt
solvers = {'dynamic', 'Dynamic'; 'explicit_ll', 'ExplicitLL'};
for s = 1:size(solvers, 1)
    [~, M] = run([1, 0, 0.1], solvers{s, 2}, t_relax, 3, Hx, setfield(none, 'sot_J', [J, 0, 0]), p); %#ok<SFLD>
    m = squeeze(M(end, 1, :))';
    checks(end+1) = make_check(sprintf('static tilt, %s: |m_z - H_D/H|', solvers{s, 1}), abs(m(3) - HD / H0), 1e-5); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('static tilt, %s: |m_y|', solvers{s, 1}), abs(m(2)), 1e-5); %#ok<AGROW>
end

%% Field-like torque
xi = 2;
[~, M] = run([1, 0, 0.1], 'Dynamic', t_relax, 3, Hx, struct('sot_J', [J, 0, 0], 'sot_xi', xi), p);
ref = [1, 0, 0];
for it = 1:200                              % m parallel to the total field
    ref = Hx + xi * HD * [0, 1, 0] + HD * cross(ref, [0, 1, 0]);
    ref = ref / norm(ref);
end
checks(end+1) = make_check('field-like: max |m - equilibrium|', max(abs(squeeze(M(end, 1, :))' - ref)), 1e-5);
checks(end+1) = make_check('field-like: 0.3 - m_y of the equilibrium', 0.3 - ref(2), 0);

%% Damping-like torque along the field
Hz = [0, 0, H0];
th0 = 2.0;
m0 = [sin(th0), 0, cos(th0)];
T = 1.0e-9;
nt = 201;
% sigma = n x J/|J| = z with n along x and J along y
cases = {'sigma along +z', J; 'sigma along -z', -J; 'torque cancels the damping', -p.alpha * H0 / p.gamma / h_d(1)};
for c = 1:size(cases, 1)
    Jc = cases{c, 2};
    hd = h_d(Jc);
    [t, M] = run(m0, 'Dynamic', T, nt, Hz, struct('sot_J', [0, Jc, 0], 'sot_n', [1, 0, 0]), p);
    th_ref = 2 * atan(tan(th0 / 2) * exp(-(p.gamma * hd + p.alpha * H0) * t));
    th = atan2(hypot(M(:, 1, 1), M(:, 1, 2)), M(:, 1, 3));
    checks(end+1) = make_check(sprintf('%s: max |theta - analytical| [rad]', cases{c, 1}), max(abs(th - th_ref)), 1e-4); %#ok<AGROW>
    phi = unwrap(atan2(M(:, 1, 2), M(:, 1, 1)));
    k = sin(th) > 0.05;                     % the azimuth is not defined at the pole
    w = polyfit(t(k), phi(k), 1);
    checks(end+1) = make_check(sprintf('%s: |omega / (gamma H - alpha H_D) - 1|', cases{c, 1}), ...
                               abs(w(1) / (p.gamma * H0 - p.alpha * hd) - 1), 1e-4); %#ok<AGROW>
end
checks(end+1) = make_check('torque cancels the damping: max |theta - theta_0| [rad]', max(abs(th - th0)), 1e-4);

%% J per tile
Jc = [J, 0, 0; 0, 0, 0; -J, 0, 0];
[~, M] = run(repmat([1, 0, 0.1], 3, 1), 'Dynamic', t_relax, 3, Hx, struct('sot_J', Jc), p);
checks(end+1) = make_check('J per cell: max |m_z - (H_D/H, 0, -H_D/H)|', ...
                           max(abs(squeeze(M(end, :, 3)) - [HD, 0, -HD] / H0)), 1e-5);

%% Polarisation given directly (sot_sigma)
% by default sigma = n x J/|J| = z x x = y; given as y, with a normal for which n x J = 0
T1 = 1e-9;
[~, M0] = run([1, 0, 0.1], 'Dynamic', T1, 11, Hx, struct('sot_J', [J, 0, 0]), p);
[~, M1] = run([1, 0, 0.1], 'Dynamic', T1, 11, Hx, struct('sot_J', [J, 0, 0], 'sot_n', [1, 0, 0], ...
                                                         'sot_sigma', [0, 2, 0]), p);
checks(end+1) = make_check('sot_sigma = y against the default sigma = n x J/|J| = y, max |dm|', ...
                           max(abs(M1 - M0), [], 'all'), 1e-12);
checks(end+1) = make_check('sot_sigma: 1e-3 - (m_z - 0.1), the torque turns m out of the plane', ...
                           1e-3 - (M1(end, 1, 3) - 0.1), 0);
[~, M] = run(repmat([1, 0, 0.1], 3, 1), 'Dynamic', t_relax, 3, Hx, ...
             struct('sot_J', [J, 0, 0; 0, J, 0; 0, 0, -J], 'sot_sigma', [0, 1, 0; 0, -1, 0; 0, 0.5, 0]), p);
checks(end+1) = make_check('sot_sigma per cell, J along x, y, -z: max |m_z - (H_D/H, -H_D/H, H_D/H)|', ...
                           max(abs(squeeze(M(end, :, 3)) - [HD, -HD, HD] / H0)), 1e-5);
refused = false;
try
    run([1, 0, 0.1; 1, 0, 0.1], 'Dynamic', 1e-11, 2, [0, 0, 0], ...
        struct('sot_J', [J, 0, 0], 'sot_sigma', [0, 1, 0; 0, 0, 0]), p);
catch err
    refused = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, 'sot_sigma is zero');
end
checks(end+1) = make_check('sot_sigma = 0 in a cell with a current: stopped with a message (0 = yes)', double(~refused), 0.5);

%% Time profile of the current
T2 = 0.4e-9;
nt2 = 41;
m0 = [1, 0, 0.1];
half = evolve(m0, J / 2, [], T2, nt2, Hx, p);
checks(end+1) = make_check('profile: factor 1/2 against half the current, max |dm|', ...
                           max(abs(evolve(m0, J, [0, 0.5; T2, 0.5], T2, nt2, Hx, p) - half), [], 'all'), 1e-8);
off = evolve(m0, 0, [], T2, nt2, Hx, p);
checks(end+1) = make_check('profile: factor 0 against no current, max |dm|', ...
                           max(abs(evolve(m0, J, [0, 0; T2, 0], T2, nt2, Hx, p) - off), [], 'all'), 1e-8);
% off in the first half, on in the second: the two halves run one after the other
step = [0, 0; T2 / 2 - 1e-15, 0; T2 / 2 + 1e-15, 1; T2, 1];
first = evolve(m0, 0, [], T2 / 2, 21, Hx, p);
second = evolve(first(end, :), J, [], T2 / 2, 21, Hx, p);
stepped = evolve(m0, J, step, T2, nt2, Hx, p);
checks(end+1) = make_check('profile: step at half time against two runs, |dm| at the end', ...
                           max(abs(stepped(end, :) - second(end, :))), 1e-4);
checks(end+1) = make_check('profile: 0.01 - |dm| the current makes at the end', ...
                           0.01 - max(abs(second(end, :) - off(end, :))), 0);

%% Surface current helper
Lf = 4e-9;
hf = 1e-9;
problem = film_problem(uniform_grid(4, 4, 3, Lf, Lf, 3 * hf), [1, 0, 0.1], p);
[problem, info] = problem.setSOTSurfaceCurrent([J, 0, 0]);
on = vecnorm(problem.sot_J, 2, 2) > 0;
checks(end+1) = make_check('helper, uniform grid: cells off the first layer along z that carry J, or on it that do not', ...
                           sum(on ~= ((1:48)' <= 16)), 0.5);
checks(end+1) = make_check('helper, uniform grid: max |J_i - J| / J in the layer', max(abs(problem.sot_J(on, 1) - J)) / J, 1e-12);
checks(end+1) = make_check('helper, uniform grid: |t_F - h| / h', abs(info.t_F - hf) / hf, 1e-12);
problem = problem.setSOTSurfaceCurrent([J, 0, 0], [0, 0, -1]);
on = vecnorm(problem.sot_J, 2, 2) > 0;
checks(end+1) = make_check('helper, uniform grid, n = -z: cells not in the last layer that carry J, or in it that do not', ...
                           sum(on ~= ((1:48)' > 32)), 0.5);

g = kuhn_box(4, 4, 2, Lf, Lf, 2 * hf);
problem = film_problem(g, [1, 0, 0.1], p);
[problem, info] = problem.setSOTSurfaceCurrent([J, 0, 0]);
checks(end+1) = make_check('helper, tetrahedra: |interface area / (Lx Ly) - 1|', abs(info.area / Lf^2 - 1), 1e-12);
checks(end+1) = make_check('helper, tetrahedra: |sum_i J_i V_i / (J t_F area) - 1|', ...
                           abs(sum(problem.sot_J(:, 1) .* g.vol) / (J * info.t_F * info.area) - 1), 1e-12);
checks(end+1) = make_check('helper, tetrahedra: |effective thickness / t_F - 1|', ...
                           abs(info.effective_thickness / info.t_F - 1), 1e-12);
checks(end+1) = make_check('helper, tetrahedra: interface cells - 32', abs(info.cells - 32), 0.5);

% the film is much thinner than the exchange length, so it tilts as one macrospin under the
% torque of its surface layer averaged over the two layers
films = {'uniform grid', uniform_grid(4, 4, 2, Lf, Lf, 2 * hf); ...
         'prisms', box_grid(4, 4, 2, Lf, Lf, 2 * hf); ...
         'tetrahedra', kuhn_box(4, 4, 2, Lf, Lf, 2 * hf)};
for c = 1:size(films, 1)
    g = films{c, 2};
    problem = film_problem(g, [1, 0, 0.1], p);
    problem = problem.setSOTSurfaceCurrent([J, 0, 0], [0, 0, 1], hf);
    problem = problem.setTime( linspace(0, 3e-9, 3) );      % 6.6 decay times, from m_z = 0.1 to 0.13
    problem = problem.setHext( @(t) repmat(Hx, numel(t), 1), linspace(0, 3e-9, 2) );
    solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
    mz_cells = reshape(solution.M(end, :, end, 3), [], 1);
    mz = sum(mz_cells .* g.vol) / sum(g.vol);
    checks(end+1) = make_check(sprintf('helper, film of two layers, %s: |<m_z> / (H_D(h) / 2H) - 1|', films{c, 1}), ...
                               abs(mz / (h_d(J) * p.tF / hf / (2 * H0)) - 1), 1e-2); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('helper, film of two layers, %s: spread of m_z over the cells / <m_z>', films{c, 1}), ...
                               (max(mz_cells) - min(mz_cells)) / mz, 2e-2); %#ok<AGROW>
end

%% The energy minimizer refuses the torque
refused = false;
try
    run([0, 0, 1], 'Explicit', 1e-9, 2, [0, 0, 0], struct('sot_J', [J, 0, 0]), p);
catch err
    refused = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, 'spin-orbit torque');
end
checks(end+1) = make_check('minimizer: stopped with a message (0 = yes)', double(~refused), 0.5);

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
        disp('sot_test PASSED')
    else
        disp('sot_test FAILED')
    end
    clear checks
end
end


function [t, M] = run(m0, solver, t_end, nt, H, sot, p)
% Tiles without exchange and demagnetization in the field H; sot holds the SOT inputs that
% differ from the defaults. Returns the time and M(time, tile, component).
n = size(m0, 1);
problem = DefaultMicroMagProblem(n, 1, 1);
problem.grid_L = [n * 5e-9, 5e-9, 5e-9];
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver(solver);
problem.gamma = p.gamma;
problem.alpha = p.alpha;
problem.tol = 1e-8;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = zeros(n, 1);
problem.K0 = zeros(n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.sot_theta = p.theta;
problem.sot_tF = p.tF;
names = fieldnames(sot);
for i = 1:numel(names)
    problem.(names{i}) = sot.(names{i});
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


function problem = film_problem(g, m0, p)
% Film with exchange, no demagnetization, dynamic solver; the spin-orbit torque, the time and the
% applied field are set by the caller.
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
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = p.gamma;
problem.alpha = p.alpha;
problem.tol = 1e-8;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = 1.5e-11 * ones(n, 1);
problem.K0 = zeros(n, 1);
m0 = repmat(m0, n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.sot_theta = p.theta;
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
u = uniform_grid(nx, ny, nz, Lx, Ly, Lz);
g = struct('type', 'box', 'cen', u.cen, 'abc', u.abc, 'vol', u.vol);
end


function g = kuhn_box(nx, ny, nz, Lx, Ly, Lz)
% Boxes split into six tetrahedra. Nodes 3 x M, 1-based connectivity 4 x N.
[I, J, K] = ndgrid(0:nx, 0:ny, 0:nz);
nodes = [I(:) * Lx / nx, J(:) * Ly / ny, K(:) * Lz / nz]';
nid = reshape(1:size(nodes, 2), [nx + 1, ny + 1, nz + 1]);
orders = perms(1:3);
elements = zeros(4, 6 * nx * ny * nz);
e = 0;
for i = 1:nx
    for j = 1:ny
        for k = 1:nz
            for q = 1:6
                c = [i, j, k];
                t = zeros(4, 1);
                t(1) = nid(c(1), c(2), c(3));
                for a = 1:3
                    c(orders(q, a)) = c(orders(q, a)) + 1;
                    t(a + 1) = nid(c(1), c(2), c(3));
                end
                e = e + 1;
                elements(:, e) = t;
            end
        end
    end
end
g = struct('type', 'tet', 'nodes', nodes, 'elements', elements);
P = reshape(nodes(:, elements), 3, 4, []);
g.cen = squeeze(mean(P, 2))';
v1 = squeeze(P(:, 2, :) - P(:, 1, :));
v2 = squeeze(P(:, 3, :) - P(:, 1, :));
v3 = squeeze(P(:, 4, :) - P(:, 1, :));
g.vol = abs(dot(v1, cross(v2, v3, 1), 1))' / 6;
end


function M = evolve(m0, Jx, profile, t_end, nt, H, p)
% m(t) of one tile with the current Jx along x and an optional time profile.
sot = struct('sot_J', [Jx, 0, 0]);
if ~isempty(profile)
    sot.sot_profile = profile;
end
[~, M] = run(m0, 'Dynamic', t_end, nt, H, sot, p);
M = squeeze(M(:, 1, :));
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', value < limit);
end
