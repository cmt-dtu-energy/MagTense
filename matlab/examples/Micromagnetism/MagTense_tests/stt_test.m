function checks = stt_test(options)
%STT_TEST
% Zhang-Li spin-transfer torque (stt_J, stt_P, stt_beta, stt_profile). This is the MATLAB
% counterpart of python/examples/micromagnetism/MagTense_tests/stt_test.py and uses the same
% problems and the same acceptance limits.
%
% A current of density J flowing in the ferromagnet acts on a non-uniform magnetization through
% the two terms of Zhang and Li, in the Gilbert form of the equation of motion
%     dm/dt = ... - (u . grad) m + beta m x (u . grad) m,   u = -P mu_B J / (e Ms (1 + beta^2)),
% with e > 0, so that the drift velocity u is along the electron flow. In the Landau-Lifshitz form
% that the solver integrates, with g = (u . grad) m,
%     dm/dt = ... - a g + b m x g,  a = (1 + alpha beta) / (1 + alpha^2), b = (beta - alpha) / (1 + alpha^2),
% for the Gilbert damping alpha. The checks use a spin helix without exchange, anisotropy and
% demagnetization, periodic along its axis, for which the equation has a closed solution:
%     m = (sin(theta) cos(k x - phi), sin(theta) sin(k x - phi), cos(theta)),
%     phi = a u k t,    tan(theta/2) = tan(theta_0/2) exp(-b u k t),
% i.e. the helix moves along u at the speed a u while its cone angle opens or closes. On a uniform
% grid the gradient is the central difference, so k is replaced by sin(k h) / h for tiles of size h.
%
%   uniform grid   beta = alpha, 0 and 0.5: m against the closed solution in every tile
%   direction      helix and current along y; current perpendicular to the helix axis: nothing
%                  moves; current reversed: the helix moves the other way
%   prisms         the same tiles as unstructured prisms give the same m
%   tetrahedra     Kuhn tetrahedra: speed and rate of the cone angle against the continuum
%                  solution over a short time (without exchange nothing damps the modes at the
%                  scale of the tiles, which the gradient of an irregular mesh lets grow)
%   J per tile     a current in one helix of two side by side: only that one moves
%   time profile   a factor 1/2 on J equals half the current; a linear ramp gives half the phase
%   refusals       the energy minimizer, and gamma = 0, stop with a message
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false; %#ok<INUSA>
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.Ms = 1.0e6;
p.gamma0 = 2.211e5;
p.alpha = 0.1;
p.P = 0.5;
p.nx = 32;
p.h = 2.0e-9;
p.k = 2 * pi / (p.nx * p.h);
p.th0 = 1.0;
p.u = 100.0;
p.t_end = 0.5e-9;
p.nt = 51;
p.use_CUDA = options.use_CUDA;

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
kd = sin(p.k * p.h) / p.h;
fprintf('Helix of period %.0f nm, u = %g m/s, k_eff / k = %.4f\n', p.nx * p.h * 1e9, p.u, kd / p.k);

%% Uniform grid, helix and current along x
g = uniform_grid(p.nx, 1, 1, p.nx * p.h, p.h, p.h);
m0 = helix(g.cen(:, 1), p.th0, 0, p);
betas = [p.alpha, 0, 0.5];
M_uni = cell(1, 3);
for b = 1:3
    beta = betas(b);
    [t, M] = run(g, m0, [1 0 0], struct('stt_J', [current(p.u, beta, p), 0, 0], 'stt_beta', beta), p);
    [phi, th] = closed(t, p.u, beta, kd, p);
    ref = helix_t(g.cen(:, 1), th, phi, p);
    checks(end+1) = make_check(sprintf('uniform, beta = %g: max |m - closed solution|', beta), max(abs(M - ref), [], 'all'), 1e-6); %#ok<*AGROW>
    M_uni{b} = M;
    if beta == p.alpha
        checks(end+1) = make_check('uniform, beta = alpha: phase at the end, not small [rad]', phi(end), 1.0, false);
    else
        checks(end+1) = make_check(sprintf('uniform, beta = %g: change of the cone angle, not small [rad]', beta), ...
                                   abs(th(end) - p.th0), 0.05, false);
    end
end

%% Direction of the current
beta = 0.5;
[t, M] = run(g, m0, [1 0 0], struct('stt_J', [-current(p.u, beta, p), 0, 0], 'stt_beta', beta), p);
[phi, th] = closed(t, -p.u, beta, kd, p);
checks(end+1) = make_check('current reversed: max |m - closed solution|', max(abs(M - helix_t(g.cen(:, 1), th, phi, p)), [], 'all'), 1e-6);
[~, M] = run(g, m0, [1 0 0], struct('stt_J', [0, current(p.u, beta, p), current(p.u, beta, p)], 'stt_beta', beta), p);
checks(end+1) = make_check('current perpendicular to the helix axis: max |m - m_0|', ...
                           max(abs(M - reshape(m0, [1, size(m0)])), [], 'all'), 1e-12);
gy = uniform_grid(1, p.nx, 1, p.h, p.nx * p.h, p.h);
[t, M] = run(gy, helix(gy.cen(:, 2), p.th0, 0, p), [0 1 0], struct('stt_J', [0, current(p.u, beta, p), 0], 'stt_beta', beta), p);
[phi, th] = closed(t, p.u, beta, kd, p);
checks(end+1) = make_check('helix and current along y: max |m - closed solution|', ...
                           max(abs(M - helix_t(gy.cen(:, 2), th, phi, p)), [], 'all'), 1e-6);

%% Unstructured prisms, the same tiles
gb = box_grid(p.nx, 1, 1, p.nx * p.h, p.h, p.h);
[~, M] = run(gb, m0, [1 0 0], struct('stt_J', [current(p.u, beta, p), 0, 0], 'stt_beta', beta), p);
checks(end+1) = make_check('prisms: max |m - m(uniform grid)|', max(abs(M - M_uni{3}), [], 'all'), 1e-9);

%% Kuhn tetrahedra
gt = kuhn_box(p.nx, 2, 2, p.nx * p.h, 2 * p.h, 2 * p.h);
[t, M] = run(gt, helix(gt.cen(:, 1), p.th0, 0, p), [1 0 0], ...
             struct('stt_J', [current(p.u, beta, p), 0, 0], 'stt_beta', beta), p, p.t_end / 10, 11);
[phi, th] = phase_and_cone(M, gt.cen(:, 1), gt.vol, p);
[phi_c, th_c] = closed(t, p.u, beta, p.k, p);
checks(end+1) = make_check('tetrahedra: |phase / continuum - 1| at the end', abs((phi(end) - phi(1)) / phi_c(end) - 1), 2e-2);
checks(end+1) = make_check('tetrahedra: |change of the cone angle / continuum - 1|', ...
                           abs((th(end) - th(1)) / (th_c(end) - p.th0) - 1), 2e-2);

%% J per tile: two helices side by side, current in the first
g2 = uniform_grid(p.nx, 4, 1, p.nx * p.h, 4 * p.h, p.h);
first = g2.cen(:, 2) < 2 * p.h;
J = zeros(size(g2.cen, 1), 3);
J(first, 1) = current(p.u, p.alpha, p);
m2 = helix(g2.cen(:, 1), p.th0, 0, p);
[t, M] = run(g2, m2, [1 0 0], struct('stt_J', J, 'stt_beta', p.alpha), p);
checks(end+1) = make_check('J per cell: max |m - m_0| in the cells without current', ...
                           max(abs(M(:, ~first, :) - reshape(m2(~first, :), [1, sum(~first), 3])), [], 'all'), 1e-12);
phi = closed(t, p.u, p.alpha, kd, p);
checks(end+1) = make_check('J per cell: max |m - closed solution| in the cells with current', ...
                           max(abs(M(:, first, :) - helix_t(g2.cen(first, 1), p.th0 + 0 * phi, phi, p)), [], 'all'), 1e-6);

%% Time profile of the current
Jx = current(p.u, beta, p);
evolve = @(Jc, profile) run(g, m0, [1 0 0], with_profile(struct('stt_J', [Jc, 0, 0], 'stt_beta', beta), profile), p);
[~, half] = evolve(Jx / 2, []);
[~, M] = evolve(Jx, [0, 0.5; p.t_end, 0.5]);
checks(end+1) = make_check('profile: factor 1/2 against half the current, max |dm|', max(abs(M - half), [], 'all'), 1e-8);
% a linear ramp from 0 to 1: the phase and the exponent are those of half the current
[~, M] = evolve(Jx, [0, 0; p.t_end, 1]);
checks(end+1) = make_check('profile: ramp from 0 to 1 against half the current, |dm| at the end', ...
                           max(abs(M(end, :, :) - half(end, :, :)), [], 'all'), 1e-6);
[~, M] = evolve(Jx, [0, 0; p.t_end, 0]);
checks(end+1) = make_check('profile: factor 0, max |m - m_0|', max(abs(M - reshape(m0, [1, size(m0)])), [], 'all'), 1e-12);

%% Refusals
cases = {'minimizer', 'energy minimizer'; 'gamma', 'gamma'};
for c = 1:2
    q = p;
    solver = 'Dynamic';
    if strcmp(cases{c, 1}, 'minimizer')
        solver = 'Explicit';
    else
        q.gamma0 = 0;
    end
    refused = false;
    try
        run(g, m0, [1 0 0], struct('stt_J', [1e12, 0, 0]), q, 1e-10, 2, solver);
    catch err
        refused = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, 'spin-transfer torque') ...
                  && contains(err.message, cases{c, 2});
    end
    checks(end+1) = make_check(sprintf('%s: stopped with a message (0 = yes)', cases{c, 1}), double(~refused), 0.5);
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
        disp('stt_test PASSED')
    else
        disp('stt_test FAILED')
    end
    clear checks
end
end


function J = current(u, beta, p)
% Current density [A/m^2] for the electron drift velocity u [m/s]: u = -c J.
muB = 9.2740100783e-24;
qe = 1.602176634e-19;
J = -u * qe * p.Ms * (1 + beta^2) / (p.P * muB);
end


function m = helix(x, theta, phi, p)
psi = p.k * x - phi;
m = [sin(theta) * cos(psi), sin(theta) * sin(psi), cos(theta) + 0 * psi];
end


function M = helix_t(x, theta, phi, p)
% M(time, tile, component) of the helix at the cone angles theta(t) and phases phi(t).
psi = p.k * x(:)' - phi(:);
th = repmat(theta(:), 1, numel(x));
M = cat(3, sin(th) .* cos(psi), sin(th) .* sin(psi), cos(th));
end


function [phi, theta] = closed(t, u, beta, k_eff, p)
a = (1 + p.alpha * beta) / (1 + p.alpha^2);
b = (beta - p.alpha) / (1 + p.alpha^2);
phi = a * u * k_eff * t;
theta = 2 * atan(tan(p.th0 / 2) * exp(-b * u * k_eff * t));
end


function [phi, theta] = phase_and_cone(M, x, vol, p)
% phi and theta of a helix along x from the tile values, volume weighted.
w = exp(-1i * p.k * x(:)') .* vol(:)';
z = sum((M(:, :, 1) + 1i * M(:, :, 2)) .* w, 2) / sum(vol);
mz = sum(M(:, :, 3) .* vol(:)', 2) / sum(vol);
phi = -unwrap(angle(z));
theta = atan2(abs(z), mz);
end


function s = with_profile(s, profile)
if ~isempty(profile)
    s.stt_profile = profile;
end
end


function [t, M] = run(g, m0, pbc, stt, p, t_end, nt, solver)
% Tiles without exchange, anisotropy and demagnetization; stt holds the inputs that differ from
% the defaults. Returns the time and M(time, tile, component).
if nargin < 6
    t_end = p.t_end;
    nt = p.nt;
end
if nargin < 8
    solver = 'Dynamic';
end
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
    case 'tet'
        problem = DefaultMicroMagProblem(n, 1, 1);
        problem = problem.setMicroMagGridTetrahedron(g.nodes, g.elements);
        problem.grid_L = (max(g.nodes, [], 2) - min(g.nodes, [], 2))';
end
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver(solver);
problem.alpha = p.alpha * p.gamma0 / (1 + p.alpha^2);
problem.gamma = p.gamma0 / (1 + p.alpha^2);
problem.tol = 1e-8;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = zeros(n, 1);
problem.K0 = zeros(n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.exchPBC = int32(pbc);
problem.stt_P = p.P;
problem.ReturnHall = int32(0);
names = fieldnames(stt);
for i = 1:numel(names)
    problem.(names{i}) = stt.(names{i});
end
problem = problem.setTime( linspace(0, t_end, nt) );
if strcmp(solver, 'Dynamic')
    problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, t_end, 2) );
else
    problem = problem.setHext( @(t) zeros(numel(t), 3), 0 );
end
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);
M = reshape(solution.M(:, :, end, :), numel(t), n, 3);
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


function c = make_check(name, value, limit, below)
if nargin < 4
    below = true;
end
if below
    ok = isfinite(value) && value < limit;
else
    ok = isfinite(value) && value > limit;
end
c = struct('check', name, 'value', value, 'limit', limit, 'passed', ok);
end
