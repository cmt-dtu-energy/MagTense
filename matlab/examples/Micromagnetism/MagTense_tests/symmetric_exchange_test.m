function checks = symmetric_exchange_test(options)
%SYMMETRIC_EXCHANGE_TEST
% Symmetric exchange operator of unstructured grids ('Sushi'): symmetry, energy, accuracy. This is
% the MATLAB counterpart of python/examples/micromagnetism/MagTense_tests/symmetric_exchange_test.py
% and uses the same problems and the same acceptance limits.
%
% The exchange field of 'Sushi' is derived from a discrete exchange energy E(m) = m^T K m with K
% symmetric positive semidefinite and K 1 = 0, and the matrix MagTense builds is L = -V^-1 K (V the
% tile volumes). Then V L is symmetric, the field is exactly -dE/dm, and the exchange energy is
% conserved by undamped and decreases under damped Landau-Lifshitz dynamics. The matrix is returned
% as COO (A0 uniform) and checked directly, on the meshes of unstructured_exchange_test (Kuhn,
% jittered (0.25 h) and Delaunay tetrahedra; uniform, graded and octree prisms; n = 5 and 10):
%
%   symmetry      ||V L - (V L)^T|| / ||V L|| at round-off
%   constants     L 1 = 0
%   definiteness  no positive eigenvalue of V^1/2 L V^-1/2 beyond round-off (n = 5)
%   accuracy      the solution of (k^2 V - V L) u = 2 k^2 V phi for an exact free-surface eigenfunction
%                 phi (so u = phi exactly) converges: error at n = 10 below the limit, and it falls
%                 from n = 5 to n = 10 (finite-volume operators are judged by the solution; the
%                 pointwise residual of L phi need not converge on irregular meshes)
%   regular grid  on uniform prisms the matrix is exactly the 7-point Laplacian with mirror Neumann
%                 boundaries, i.e. the standard finite-difference operator
%   periodic      exchPBC along x: symmetric, and the periodic field is reproduced
%   cylinder      curved free surface
%   energy        exchange-only LL dynamics (ode45, RelTol 1e-10) of a non-uniform state:
%                 alpha = 0 conserves E to the integrator tolerance, alpha > 0 decreases it at every
%                 output step; for contrast, the non-symmetric 'CellHessian' operator drifts.
%   A_int         interface exchange between two phases (the stiffness of the bond between two tiles
%                 of different phases): on uniform prisms the matrix is the finite-difference one with
%                 A_int on the interface bonds, for A_int below (split faces), at and above
%                 (extra bond) the harmonic coupling A_h and for A_int = 0 (decoupled); on jittered
%                 tetrahedra it stays symmetric with constants in the kernel and no growing mode,
%                 A_int = 0 leaves no entry between the phases, the coupling grows with A_int and is
%                 proportional to it for small A_int, and the operator is continuous at A_h; on
%                 uniform prisms A_int = A_h is the operator without a table
%
% The mesh helpers are those of unstructured_exchange_test.m, repeated here because local functions
% are private to their file. The random meshes use MATLAB's rng with the seeds of the Python test,
% so they differ in detail from the Python ones.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false;
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.Ms = 8.0e5;
p.A = 1.3e-11;
p.use_CUDA = options.use_CUDA;
A = p.A;

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
meshes = {'Kuhn tetrahedra', 'jittered tetrahedra', 'Delaunay tetrahedra', ...
          'uniform prisms', 'graded prisms', 'octree prisms'};
jitter = 0.25;
ns = [5, 10];
for c = 1:numel(meshes)
    name = meshes{c};
    err = zeros(size(ns));
    for i = 1:numel(ns)
        g = make_mesh(name, ns(i), jitter);
        M = exchange_matrix(g, 'Sushi', [0 0 0], p);
        err(i) = helmholtz(M, g.cen, g.vol, @f_box);
        if ns(i) == 5
            ev = max_eig(M, g.vol);
        else
            sym = asym(M, g.vol);
            const = full(max(abs(M * ones(size(g.cen, 1), 1))) / max(abs(diag(M))));
            if strcmp(name, 'uniform prisms')
                fd = fd_laplacian(g.cen, g.abc);
                dfd = maxabs(M - fd) / maxabs(fd);
            end
        end
    end
    fprintf('%s: solution error n=5 %.3e, n=10 %.3e\n', name, err(1), err(2));
    checks(end+1) = make_check(sprintf('%s, symmetric (V L)', name), sym, 1e-13); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, constant field annihilated', name), const, 1e-12); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, no growing mode (max eig / |min eig|, n=5)', name), ev, 1e-10); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, free surfaces, solution error at n=10', name), err(2), 0.05); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, 1.8 - error ratio n=5/n=10', name), 1.8 - err(1) / err(2), 0); %#ok<AGROW>
    if strcmp(name, 'uniform prisms')
        checks(end+1) = make_check('uniform prisms, identical to the 7-point Laplacian (mirror Neumann)', dfd, 1e-12); %#ok<AGROW>
    end
end

for name = {'Kuhn tetrahedra', 'octree prisms'}
    g = make_mesh(name{1}, 10, jitter);
    M = exchange_matrix(g, 'Sushi', [1 0 0], p);
    e = helmholtz(M, g.cen, g.vol, @f_per);
    fprintf('%s: periodic field with exchPBC, solution error %.3e\n', name{1}, e);
    checks(end+1) = make_check(sprintf('%s, exchPBC, symmetric', name{1}), asym(M, g.vol), 1e-13); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, exchPBC, periodic field solution error', name{1}), e, 0.05); %#ok<AGROW>
end

[nodes, ele] = delaunay_cylinder(5e-9);
g = tet_grid(nodes, ele);
M = exchange_matrix(g, 'Sushi', [0 0 0], p);
checks(end+1) = make_check('cylinder, curved free surface, symmetric', asym(M, g.vol), 1e-13);
checks(end+1) = make_check('cylinder, curved free surface, solution error at h=5 nm', helmholtz(M, g.cen, g.vol, @f_cyl), 0.05);

for name = {'jittered tetrahedra', 'octree prisms'}
    g = make_mesh(name{1}, 5, jitter);
    M = exchange_matrix(g, 'Sushi', [0 0 0], p);
    e0 = ll_energy(M, g.cen, g.vol, 0.0);
    e1 = ll_energy(M, g.cen, g.vol, 0.5);
    Mh = exchange_matrix(g, 'CellHessian', [0 0 0], p);
    eh = ll_energy(Mh, g.cen, g.vol, 0.0);
    fprintf('%s: undamped energy drift sushi %.2e, cellhessian %.2e\n', name{1}, max(abs(e0 - 1)), max(abs(eh - 1)));
    checks(end+1) = make_check(sprintf('%s, alpha=0: exchange energy conserved', name{1}), max(abs(e0 - 1)), 1e-6); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, alpha=0.5: largest energy increase per step', name{1}), max(diff(e1)), 1e-12); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, alpha=0.5: energy decays', name{1}), e1(end), 0.5); %#ok<AGROW>
end

disp('Interface exchange A_int between two phases')
g = make_mesh('uniform prisms', 6, jitter);
phase = 1 + double(g.cen(:, 1) >= 0);
for A2 = [A, 0.4 * A]
    A0 = A * (phase == 1) + A2 * (phase == 2);
    Ah = 2 * A * A2 / (A + A2);
    for f = [0.0, 0.3, 1.6]
        M = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, f * Ah);
        fd = fd_two_phases(g.cen, g.abc, A0, phase, f * Ah);
        checks(end+1) = make_check(sprintf('A_int, uniform prisms, A2/A1 = %g, A_int = %g A_h: max |M - FD| / max |FD|', A2 / A, f), ...
                                   maxabs(M - fd) / maxabs(fd), 1e-12); %#ok<AGROW>
    end
    M1 = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, Ah);
    M0 = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, []);
    checks(end+1) = make_check(sprintf('A_int, uniform prisms, A2/A1 = %g, A_int = A_h: |L - L(no table)| / max |L|', A2 / A), ...
                               maxabs(M1 - M0) / maxabs(M0), 1e-12); %#ok<AGROW>
end

g = make_mesh('jittered tetrahedra', 6, jitter);
phase = 1 + double(g.cen(:, 1) + 0.3 * g.cen(:, 2) >= 0);
cross_phase = phase ~= phase';
A0 = A * (phase == 1) + 0.4 * A * (phase == 2);
Ah = 2 * A * (0.4 * A) / (A + 0.4 * A);
fs = [0.0, 0.3, 1.6];
coupling = zeros(size(fs));
for i = 1:numel(fs)
    f = fs(i);
    M = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, f * Ah);
    tag = sprintf('A_int, jittered tetrahedra, A2/A1 = 0.4, A_int = %g A_h', f);
    checks(end+1) = make_check([tag ': symmetric (V L)'], asym(M, g.vol), 1e-13); %#ok<AGROW>
    checks(end+1) = make_check([tag ': constant field annihilated'], ...
                               full(max(abs(M * ones(size(g.vol))))) / full(max(abs(diag(M)))), 1e-12); %#ok<AGROW>
    checks(end+1) = make_check([tag ': no growing mode'], max_eig(M, g.vol), 1e-10); %#ok<AGROW>
    Md = full(M);
    coupling(i) = sum(abs(Md(cross_phase)));
    if f == 0.0
        checks(end+1) = make_check([tag ': largest entry between the phases / max |L|'], ...
                                   max(abs(Md(cross_phase))) / max(abs(Md(:))), 1e-15); %#ok<AGROW>
    end
end
checks(end+1) = make_check('A_int, jittered tetrahedra: coupling between the phases grows with A_int (0 = yes)', ...
                           double(~(coupling(1) < coupling(2) && coupling(2) < coupling(3))), 0.5);
% equal A on both sides, so that the threshold A_h = A does not depend on the face geometry:
% continuous through A_h (split faces below, a bond above), and proportional to A_int near 0
A0 = A * ones(size(g.vol));
M1 = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, A);
for f = [1 - 1e-6, 1 + 1e-6]
    M2 = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, f * A);
    checks(end+1) = make_check(sprintf('A_int, jittered tetrahedra, A_int = %.6f A_h: |L - L(A_h)| / max |L|', f), ...
                               maxabs(M2 - M1) / maxabs(M1), 1e-5); %#ok<AGROW>
end
M2 = exchange_matrix(g, 'Sushi', [0 0 0], p, A0, phase, 1e-6 * A);
Md = full(M2);
checks(end+1) = make_check('A_int, jittered tetrahedra, A_int = 1e-6 A_h: largest entry between the phases / max |L|', ...
                           max(abs(Md(cross_phase))) / max(abs(Md(:))), 1e-5);

%% Report
for i = 1:numel(checks)
    if checks(i).passed
        verdict = 'PASS';
    else
        verdict = 'FAIL';
    end
    fprintf('  [%s] %s: %.3e (limit < %g)\n', verdict, checks(i).check, checks(i).value, checks(i).limit);
end
fprintf('\n%d/%d checks passed\n', sum([checks.passed]), numel(checks));

if nargout == 0
    if all([checks.passed])
        disp('symmetric_exchange_test PASSED')
    else
        disp('symmetric_exchange_test FAILED')
    end
    clear checks
end
end


%% ------------------------------------------------------------------ MagTense
function M = exchange_matrix(g, method, pbc, p, A0, phase, aint)
% The exchange matrix MagTense builds for the grid g, as a sparse array. Without A0, A0 is uniform;
% with A0 (per tile), phase (1 or 2 per tile) and aint, the two phases are coupled by the interface
% exchange aint; aint = [] leaves the interface exchange table out.
N = size(g.cen, 1);
if nargin < 5
    A0 = p.A * ones(N, 1);
    aint = [];
end
problem = DefaultMicroMagProblem(N, 1, 1);
problem = problem.setReturnExchangeMatrix(true);   % the test reads GridInfo.ExchMat_*
if strcmp(g.type, 'tet')
    problem = problem.setMicroMagGridTetrahedron(g.nodes, g.ele);
    problem.grid_L = max(g.nodes, [], 1) - min(g.nodes, [], 1);
else
    problem = problem.setMicroMagGridType('unstructuredPrisms');
    problem.grid_pts = g.cen;
    problem.grid_abc = g.abc;
    problem.grid_L = max(g.cen + g.abc / 2, [], 1) - min(g.cen - g.abc / 2, [], 1);
end
problem = problem.setMicroMagExchMethod(method);
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = 0;
problem.alpha = 4000;
problem.Ms = p.Ms * ones(N, 1);
problem.A0 = A0(:);
problem.K0 = zeros(N, 1);
problem.m0 = repmat(1 / sqrt(3) * [1, 1, 1], N, 1);
problem.exchPBC = int32(pbc);
if ~isempty(aint)
    problem.n_phase = int32(2);
    problem.phase_id = double(phase(:));      % double: the loader rounds it
    problem.A_int = [-1, aint; aint, -1];
end
problem.window_ena = int32(0);
problem = problem.setTime( linspace(0, 1e-13, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-13, 2) );
[~, GridInfo] = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );

% COO triplets, exported at exactly nnz entries, with zero or one based indexing
rows = double(GridInfo.ExchMat_r);
cols = double(GridInfo.ExchMat_c);
vals = double(GridInfo.ExchMat_v);
if isempty(rows)
    error('symmetric_exchange_test:emptyExchangeMatrix', 'MagTense returned an empty exchange matrix');
end
if min(rows) >= 1 && min(cols) >= 1
    base = 0;
else
    base = 1;
end
M = sparse(rows(:) + base, cols(:) + base, vals(:), N, N);
end


function v = maxabs(S)
v = full(max(abs(S(:))));
end


function [rows, cols] = fd_neighbours(cen, abc)
% Face neighbours of a uniform prism grid: the pairs of tiles one edge apart along an axis.
h = abc(1, 1);
key = round(cen / h * 2);
rows = [];
cols = [];
for ax = 1:3
    for s = [-2, 2]
        k = key;
        k(:, ax) = k(:, ax) + s;
        [found, j] = ismember(k, key, 'rows');
        rows = [rows; find(found)]; %#ok<AGROW>
        cols = [cols; j(found)]; %#ok<AGROW>
    end
end
end


function F = fd_two_phases(cen, abc, A0, phase, aint)
% Finite-difference exchange matrix of a uniform prism grid: bond stiffness A_int between the
% phases, the harmonic mean elsewhere, normalised by max(A0) as the solver's matrix.
h = abc(1, 1);
N = size(cen, 1);
[rows, cols] = fd_neighbours(cen, abc);
Ab = 2 * A0(rows) .* A0(cols) ./ (A0(rows) + A0(cols));
Ab(phase(rows) ~= phase(cols)) = aint;
Off = sparse(rows, cols, Ab / max(A0) / h^2, N, N);
F = Off - spdiags(full(sum(Off, 2)), 0, N, N);
end


function F = fd_laplacian(cen, abc)
% 7-point Laplacian with mirror Neumann boundaries of a uniform prism grid.
h = abc(1, 1);
N = size(cen, 1);
[rows, cols] = fd_neighbours(cen, abc);
Off = sparse(rows, cols, 1 / h^2, N, N);
F = Off - spdiags(full(sum(Off, 2)), 0, N, N);
end


function a = asym(M, vol)
Am = spdiags(vol(:), 0, numel(vol), numel(vol)) * M;
a = norm(Am - Am', 'fro') / norm(Am, 'fro');
end


function r = max_eig(M, vol)
% Largest over |smallest| eigenvalue of the symmetrised V^1/2 L V^-1/2 (dense, as eigvalsh).
s = sqrt(vol(:));
B = full(M) .* (s ./ s');
ev = eig((B + B') / 2);
r = max(ev) / abs(min(ev));
end


function e = helmholtz(M, cen, vol, f)
[phi, lap] = f(cen);
k2 = -sum(vol .* phi .* lap) / sum(vol .* phi .* phi);
V = spdiags(vol(:), 0, numel(vol), numel(vol));
u = (k2 * V - V * M) \ (2 * k2 * vol .* phi);
e = sqrt(sum(vol .* (u - phi).^2) / sum(vol .* phi.^2));
end


function E = ll_energy(M, cen, vol, alpha)
% Exchange-only LL dynamics, h = L m (time in units of 1/(|L| h^2)); returns E(t)/E(0).
t_end = 20.0;
rng(7);
N = numel(vol);
x = (cen - mean(cen, 1)) / L * 2 * pi;
m = [cos(x(:, 1)) + 0.3 * sin(x(:, 3)), sin(x(:, 1)) .* cos(x(:, 2)), ...
     0.5 + 0.3 * cos(x(:, 2) + x(:, 3))] + 0.05 * randn(N, 3);
m = m ./ vecnorm(m, 2, 2);
Ls = M * nthroot(mean(vol), 3)^2;

    function dy = rhs(~, y)
        mm = reshape(y, N, 3);
        mxh = cross(mm, Ls * mm, 2);
        dy = reshape(-mxh - alpha * cross(mm, mxh, 2), [], 1);
    end

[~, Y] = ode45(@rhs, linspace(0, t_end, 101), m(:), odeset('RelTol', 1e-10, 'AbsTol', 1e-12));
E = zeros(size(Y, 1), 1);
for k = 1:size(Y, 1)
    mm = reshape(Y(k, :), N, 3);
    E(k) = -0.5 * sum(vol .* sum(mm .* (Ls * mm), 2));
end
E = E / E(1);
end


%% ------------------------------------------------------------------ meshes
function v = L()
% Edge of the cube [m].
v = 50e-9;
end


function g = make_mesh(name, n, jitter)
switch name
    case 'Kuhn tetrahedra'
        [nodes, ele] = kuhn(n, 0, 1);
        g = tet_grid(nodes, ele);
    case 'jittered tetrahedra'
        [nodes, ele] = kuhn(n, jitter, 1);
        g = tet_grid(nodes, ele);
    case 'Delaunay tetrahedra'
        [nodes, ele] = delaunay_box(n, 2);
        g = tet_grid(nodes, ele);
    case 'uniform prisms'
        [cen, abc] = prisms(n, 'uniform', 3);
        g = box_grid(cen, abc);
    case 'graded prisms'
        [cen, abc] = prisms(n, 'graded', 3);
        g = box_grid(cen, abc);
    case 'octree prisms'
        [cen, abc] = prisms(n, 'octree', 3);
        g = box_grid(cen, abc);
end
end


function g = tet_grid(nodes, ele)
% nodes M x 3, ele the 1-based N x 4 connectivity.
g = struct('type', 'tet', 'nodes', nodes, 'ele', ele);
g.cen = (nodes(ele(:, 1), :) + nodes(ele(:, 2), :) + nodes(ele(:, 3), :) + nodes(ele(:, 4), :)) / 4;
g.vol = tet_volumes(nodes, ele);
end


function g = box_grid(cen, abc)
g = struct('type', 'box', 'cen', cen, 'abc', abc, 'vol', prod(abc, 2));
end


function vol = tet_volumes(nodes, ele)
v0 = nodes(ele(:, 1), :);
vol = abs(dot(nodes(ele(:, 2), :) - v0, cross(nodes(ele(:, 3), :) - v0, nodes(ele(:, 4), :) - v0, 2), 2)) / 6;
end


function [nodes, ele] = kuhn(n, jitter, seed)
% Cubes of edge h = L/n split into six tetrahedra; with jitter > 0 the interior nodes are moved by
% up to jitter*h per coordinate.
h = L / n;
gr = (0:n) * h - L / 2;
[X, Y, Z] = ndgrid(gr, gr, gr);
nodes = [X(:), Y(:), Z(:)];
[I, J, K] = ndgrid(1:n, 1:n, 1:n);
base = [I(:), J(:), K(:)];
orders = [1 2 3; 1 3 2; 2 1 3; 2 3 1; 3 1 2; 3 2 1];
ele = zeros(6 * n^3, 4);
for q = 1:6
    c = base;
    t = zeros(n^3, 4);
    t(:, 1) = sub2ind([n + 1, n + 1, n + 1], c(:, 1), c(:, 2), c(:, 3));
    for a = 1:3
        c(:, orders(q, a)) = c(:, orders(q, a)) + 1;
        t(:, a + 1) = sub2ind([n + 1, n + 1, n + 1], c(:, 1), c(:, 2), c(:, 3));
    end
    ele((q - 1) * n^3 + (1:n^3), :) = t;
end
if jitter
    rng(seed);
    inner = all(abs(nodes) < L / 2 - 1e-3 * h, 2);
    nodes(inner, :) = nodes(inner, :) + jitter * h * (2 * rand(nnz(inner), 3) - 1);
end
end


function ele = drop_slivers(nodes, ele, h)
ele = ele(tet_volumes(nodes, ele) > 1e-9 * h^3, :);
end


function [nodes, ele] = delaunay_box(n, seed)
% Delaunay tetrahedra of random points in the cube, on its faces, on its edges and at its corners.
rng(seed);
a = L / 2;
pts = {(2 * rand(n^3, 3) - 1) * a};
for ax = 1:3
    for s = [-a, a]
        q = (2 * rand(n^2, 3) - 1) * a;
        q(:, ax) = s;
        pts{end+1} = q; %#ok<AGROW>
    end
end
for ax = 1:3
    o = setdiff(1:3, ax);
    for s1 = [-a, a]
        for s2 = [-a, a]
            q = zeros(n, 3);
            q(:, ax) = (2 * rand(n, 1) - 1) * a;
            q(:, o(1)) = s1;
            q(:, o(2)) = s2;
            pts{end+1} = q; %#ok<AGROW>
        end
    end
end
[X, Y, Z] = ndgrid([-a, a], [-a, a], [-a, a]);
pts{end+1} = [X(:), Y(:), Z(:)];
nodes = vertcat(pts{:});
ele = drop_slivers(nodes, delaunayn(nodes / L), L / n);   % Qhull fails on nm coordinates
end


function [nodes, ele] = delaunay_cylinder(h)
% Convex cylinder: rings of boundary points on the side and the caps, random interior points.
R = 25e-9;
H = 30e-9;
rng(5);
nz = max(2, round(H / h) + 1);
nth = max(8, round(2 * pi * R / h));
pts = {};
for z = linspace(-H / 2, H / 2, nz)
    th = (0:nth - 1)' * (2 * pi / nth) + 2 * pi * rand;
    pts{end+1} = [R * cos(th), R * sin(th), z * ones(nth, 1)]; %#ok<AGROW>
end
for z = [-H / 2, H / 2]
    k = fix(pi * R * R / h^2);
    r = R * sqrt(0.95 * rand(k, 1));
    th = 2 * pi * rand(k, 1);
    pts{end+1} = [r .* cos(th), r .* sin(th), z * ones(k, 1)]; %#ok<AGROW>
end
k = fix(pi * R * R * H / h^3);
r = R * sqrt(0.95 * rand(k, 1));
th = 2 * pi * rand(k, 1);
pts{end+1} = [r .* cos(th), r .* sin(th), 0.95 * (2 * rand(k, 1) - 1) * H / 2];
nodes = vertcat(pts{:});
ele = drop_slivers(nodes, delaunayn(nodes / L), h);       % Qhull fails on nm coordinates
end


function [C, W] = prisms(n, kind, seed)
% Prism centres C and side lengths W: uniform, graded (random widths 0.4-1.6 h per axis) or
% octree (uniform, then twice 40 % of the smallest prisms split into eight).
rng(seed);
if any(strcmp(kind, {'uniform', 'graded'}))
    e = cell(1, 3);
    for ax = 1:3
        if strcmp(kind, 'uniform')
            e{ax} = linspace(-L / 2, L / 2, n + 1);
        else
            w = 0.4 + 1.2 * rand(1, n);
            e{ax} = [0, cumsum(w / sum(w) * L)] - L / 2;
        end
    end
    cx = cellfun(@(x) 0.5 * (x(2:end) + x(1:end-1)), e, 'UniformOutput', false);
    wx = cellfun(@diff, e, 'UniformOutput', false);
    [C1, C2, C3] = ndgrid(cx{:});
    [W1, W2, W3] = ndgrid(wx{:});
    C = [C1(:), C2(:), C3(:)];
    W = [W1(:), W2(:), W3(:)];
    return
end
[C, W] = prisms(n, 'uniform', seed);
rng(4);
[D1, D2, D3] = ndgrid([-0.25, 0.25], [-0.25, 0.25], [-0.25, 0.25]);
D = [D1(:), D2(:), D3(:)];
for it = 1:2
    split = (rand(size(C, 1), 1) < 0.4) & (W(:, 1) <= min(W(:, 1)) * 1.0001);
    P = {C(~split, :)};
    Q = {W(~split, :)};
    Cs = C(split, :);
    Ws = W(split, :);
    for d = 1:8
        P{end+1} = Cs + D(d, :) .* Ws; %#ok<AGROW>
        Q{end+1} = Ws / 2; %#ok<AGROW>
    end
    C = vertcat(P{:});
    W = vertcat(Q{:});
end
end


%% ------------------------------------------------------------------ fields
function [phi, lap] = f_box(c)
X = c(:, 1) + L / 2;
Y = c(:, 2) + L / 2;
a = pi / L;
b = 2 * pi / L;
phi = cos(a * X) .* cos(b * Y);
lap = -(a * a + b * b) * phi;
end


function [phi, lap] = f_per(c)
a = 2 * pi / L;
b = pi / L;
phi = sin(a * c(:, 1)) .* cos(b * (c(:, 2) + L / 2));
lap = -(a * a + b * b) * phi;
end


function [phi, lap] = f_cyl(c)
R = 25e-9;
k = 3.8317059702 / R;
phi = besselj(0, k * hypot(c(:, 1), c(:, 2)));
lap = -k * k * phi;
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && value < limit);
end
