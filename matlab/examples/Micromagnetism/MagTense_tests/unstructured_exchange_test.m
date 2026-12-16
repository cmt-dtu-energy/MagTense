function checks = unstructured_exchange_test(options)
%UNSTRUCTURED_EXCHANGE_TEST
% Exchange operator of unstructured grids ('CellHessian') against exact Laplacians. This is the
% MATLAB counterpart of python/examples/micromagnetism/MagTense_tests/unstructured_exchange_test.py
% and uses the same problems and the same acceptance limits.
%
% The exchange matrix MagTense builds for a grid (returned as COO; A0 uniform, so it is the
% Laplacian with the boundary conditions of the problem) is applied to fields whose Laplacian is
% known and which satisfy those boundary conditions exactly, so the error is measured on ALL tiles,
% the tiles at the boundary included:
%
%   box       50 nm cube, free surfaces:   phi = cos(pi X/L) cos(2 pi Y/L), X = x + L/2, Y = y + L/2
%   periodic  50 nm cube, exchPBC along x: phi = sin(2 pi x/L) cos(pi Y/L)  (periodic, but NOT a
%             free surface at the x faces; without exchPBC the operator must miss it there)
%   cylinder  R = 25 nm, H = 30 nm, free surfaces: phi = J0(k r), k R = 3.8317 (first zero of J1),
%             a curved boundary; the mesh is the Delaunay tetrahedralisation of points in the cylinder
%
% Meshes (n = 5 and 10 tiles per edge): Kuhn tetrahedra, Kuhn tetrahedra with the interior nodes
% moved by up to 0.35 h (slivers; a few of them invert, which the cell Hessian fit tolerates),
% Delaunay tetrahedra of random points; uniform prisms, prisms with random widths 0.4-1.6 h
% (graded), and an octree-like refinement with hanging faces. The random meshes use MATLAB's rng
% with the seeds of the Python test, so they differ in detail from the Python ones.
%
% Checks: the error over all tiles is below the limit at n = 10 and decreases from n = 5 to n = 10
% (by at least a factor 1.8), on every mesh; the periodic field is reproduced with exchPBC and not
% without it; the operator annihilates a constant field. The previous Direct Laplacian failed all
% of these on the irregular meshes (zero exchange on the graded prisms, errors growing under
% refinement on the Kuhn, jittered and octree meshes).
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

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
meshes = {'Kuhn tetrahedra', 'jittered tetrahedra', 'Delaunay tetrahedra', ...
          'uniform prisms', 'graded prisms', 'octree prisms'};
jitter = 0.35;
ns = [5, 10];
for c = 1:numel(meshes)
    name = meshes{c};
    err = zeros(size(ns));
    const = NaN;
    for i = 1:numel(ns)
        g = make_mesh(name, ns(i), jitter);
        M = exchange_matrix(g, 'CellHessian', [0 0 0], p);
        err(i) = rel_err(M, g.cen, @f_box);
        if ns(i) == 10
            const = full(max(abs(M * ones(size(g.cen, 1), 1))) / max(abs(diag(M))));
        end
    end
    fprintf('%s: free-surface error n=5 %.3e, n=10 %.3e\n', name, err(1), err(2));
    checks(end+1) = make_check(sprintf('%s, free surfaces, error at n=10', name), err(2), 0.15); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, 1.8 - error ratio n=5/n=10', name), 1.8 - err(1) / err(2), 0); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, constant field annihilated', name), const, 1e-10); %#ok<AGROW>
end

for name = {'Kuhn tetrahedra', 'octree prisms'}
    g = make_mesh(name{1}, 10, jitter);
    M = exchange_matrix(g, 'CellHessian', [1 0 0], p);
    e_pbc = rel_err(M, g.cen, @f_per);
    M0 = exchange_matrix(g, 'CellHessian', [0 0 0], p);
    e_free = rel_err(M0, g.cen, @f_per);
    fprintf('%s: periodic field, with exchPBC %.3e, without %.3e\n', name{1}, e_pbc, e_free);
    checks(end+1) = make_check(sprintf('%s, periodic along x with exchPBC', name{1}), e_pbc, 0.15); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s, periodic field missed without exchPBC: 3 x error with exchPBC - error without', ...
                                       name{1}), 3 * e_pbc - e_free, 0); %#ok<AGROW>
end

hs = [10e-9, 5e-9];
err = zeros(size(hs));
for i = 1:numel(hs)
    [nodes, ele] = delaunay_cylinder(hs(i));
    g = tet_grid(nodes, ele);
    M = exchange_matrix(g, 'CellHessian', [0 0 0], p);
    err(i) = rel_err(M, g.cen, @f_cyl);
end
fprintf('cylinder (curved free surface): error h=10 nm %.3e, h=5 nm %.3e\n', err(1), err(2));
checks(end+1) = make_check('cylinder, curved free surface, error at h=5 nm', err(2), 0.15);
checks(end+1) = make_check('cylinder, 1.5 - error ratio 10 nm / 5 nm', 1.5 - err(1) / err(2), 0);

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
        disp('unstructured_exchange_test PASSED')
    else
        disp('unstructured_exchange_test FAILED')
    end
    clear checks
end
end


%% ------------------------------------------------------------------ MagTense
function M = exchange_matrix(g, method, pbc, p)
% The exchange matrix MagTense builds for the grid g (A0 uniform), as a sparse array.
N = size(g.cen, 1);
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
problem.A0 = p.A * ones(N, 1);
problem.K0 = zeros(N, 1);
problem.m0 = repmat(1 / sqrt(3) * [1, 1, 1], N, 1);
problem.exchPBC = int32(pbc);
problem.window_ena = int32(0);
problem = problem.setTime( linspace(0, 1e-13, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-13, 2) );
[~, GridInfo] = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );

% COO triplets, exported at exactly nnz entries, with zero or one based indexing
rows = double(GridInfo.ExchMat_r);
cols = double(GridInfo.ExchMat_c);
vals = double(GridInfo.ExchMat_v);
if isempty(rows)
    error('unstructured_exchange_test:emptyExchangeMatrix', 'MagTense returned an empty exchange matrix');
end
if min(rows) >= 1 && min(cols) >= 1
    base = 0;
else
    base = 1;
end
M = sparse(rows(:) + base, cols(:) + base, vals(:), N, N);
end


function e = rel_err(M, cen, f)
[phi, lap] = f(cen);
e = norm(M * phi - lap) / norm(lap);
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
