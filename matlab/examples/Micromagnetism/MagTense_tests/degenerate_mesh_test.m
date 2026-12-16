function checks = degenerate_mesh_test(options)
%DEGENERATE_MESH_TEST
% Exchange operators of unstructured grids on degenerate meshes: a clear error, not a crash. This
% is the MATLAB counterpart of
% python/examples/micromagnetism/MagTense_tests/degenerate_mesh_test.py and uses the same meshes.
%
% delaunayn on node coordinates of order 1e-8 m (a 50 nm box) can collapse to two tetrahedra that
% share no face. The cell Hessian exchange operator fits a quadratic (9 unknowns) to the
% neighbours of every cell, which such a mesh cannot support: the empty stencils made the fit
% matrix NaN, MKL refused it ("Parameter 4 was incorrect on entry to DGELSD") and MATLAB died
% with an access violation. The operator now stops with the error MagTense:abort, whose message
% says that the fit cannot be made and why.
%
% Cases (all at nm scale, built explicitly so that they do not depend on the Qhull version):
%
%   two disjoint tetrahedra    no cell has a neighbour                 cell Hessian: MagTense:abort
%   two tetrahedra, one face   a neighbour each, 7 fit rows < 9        cell Hessian: MagTense:abort
%   two prisms apart           the same for the prism grid             cell Hessian: MagTense:abort
%   one Kuhn cube (6 tets)     a small mesh that supports the fit      cell Hessian runs
%   the three degenerate ones  Direct Laplacian and SUSHI-g            run, finite matrix (a zero
%                              operator from SUSHI-g on the disjoint cells used to crash MATLAB)
%   delaunayn of a nm box      the mesh that crashed MATLAB, when Qhull still collapses it
%                              (otherwise the check is skipped and passes)
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false;
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

% exch_meth of the operators, set directly so that this does not depend on which names
% setMicroMagExchMethod knows
DIRECT_LAPLACIAN = 1;
CELL_HESSIAN = 3;
SUSHI = 4;
refusal = 'stencil fit cannot be made';

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
for name = {'two disjoint tetrahedra', 'two tetrahedra, one face', 'two prisms apart'}
    fprintf('Cell Hessian on %s: expected to stop with MagTense:abort\n', name{1});
    stopped = refused(make_mesh(name{1}), CELL_HESSIAN, options.use_CUDA, refusal);
    checks(end+1) = make_check(sprintf('cell Hessian, %s: MagTense:abort with a message (0 = yes)', name{1}), ...
                               double(~stopped), 0.5); %#ok<AGROW>
end

fprintf('Cell Hessian on one Kuhn cube (6 tetrahedra): expected to run\n');
v = exchange_values(make_mesh('one Kuhn cube'), CELL_HESSIAN, options.use_CUDA);
checks(end+1) = make_check('cell Hessian, one Kuhn cube: runs with a finite, non-zero matrix (0 = yes)', ...
                           double(~(~isempty(v) && all(isfinite(v)) && any(v ~= 0))), 0.5);

% The face based operators couple cells through shared faces only, so on these meshes they give a
% (nearly) zero operator; an exactly zero one used to crash the solver
for m = {{'Direct Laplacian', DIRECT_LAPLACIAN}, {'SUSHI-g', SUSHI}}
    for name = {'two disjoint tetrahedra', 'two tetrahedra, one face', 'two prisms apart'}
        fprintf('%s on %s: expected to run\n', m{1}{1}, name{1});
        v = exchange_values(make_mesh(name{1}), m{1}{2}, options.use_CUDA);
        checks(end+1) = make_check(sprintf('%s, %s: runs with a finite matrix (0 = yes)', m{1}{1}, name{1}), ...
                                   double(~all(isfinite(v))), 0.5); %#ok<AGROW>
    end
end

% The original report: the Delaunay tessellation of a nm-scale box
g = delaunay_nm_box();
if size(g.ele, 1) > 0 && size(g.ele, 1) < 10
    fprintf('Cell Hessian on delaunayn of a nm box (%d tetrahedra): expected to stop with MagTense:abort\n', ...
            size(g.ele, 1));
    stopped = refused(g, CELL_HESSIAN, options.use_CUDA, refusal);
else
    fprintf('delaunayn of a nm box gives %d tetrahedra with this MATLAB: case skipped\n', size(g.ele, 1));
    stopped = true;
end
checks(end+1) = make_check('cell Hessian, delaunayn of a nm box: MagTense:abort with a message (0 = yes)', ...
                           double(~stopped), 0.5);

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
        disp('degenerate_mesh_test PASSED')
    else
        disp('degenerate_mesh_test FAILED')
    end
    clear checks
end
end


%% ------------------------------------------------------------------ MagTense
function stopped = refused(g, method, use_CUDA, refusal)
% True if MagTense stopped on the mesh with MagTense:abort and the message of the cell Hessian
% check, so that the solve failing for any other reason is not taken for a refusal.
try
    exchange_values(g, method, use_CUDA);
    stopped = false;
    fprintf('    not stopped\n');
catch err
    stopped = strcmp(err.identifier, 'MagTense:abort') && contains(err.message, refusal);
    fprintf('    %s: %s\n', err.identifier, err.message);
end
end


function vals = exchange_values(g, method, use_CUDA)
% The values of the exchange matrix MagTense builds for the grid g (A0 uniform).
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
problem.exch_meth = int32(method);
problem = problem.setUseCuda(use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = 0;
problem.alpha = 4000;
problem.Ms = 8.0e5 * ones(N, 1);
problem.A0 = 1.3e-11 * ones(N, 1);
problem.K0 = zeros(N, 1);
problem.m0 = repmat(1 / sqrt(3) * [1, 1, 1], N, 1);
problem.exchPBC = int32([0 0 0]);
problem.window_ena = int32(0);
problem = problem.setTime( linspace(0, 1e-13, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-13, 2) );
[~, GridInfo] = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
vals = double(GridInfo.ExchMat_v(:));
end


%% ------------------------------------------------------------------ meshes
function v = H()
% Edge of the elements [m].
v = 10e-9;
end


function g = make_mesh(name)
unit = [0 0 0; 1 0 0; 0 1 0; 0 0 1] * H;
switch name
    case 'two disjoint tetrahedra'
        g = tet_grid([unit; unit + [3 * H, 0, 0]], [1 2 3 4; 5 6 7 8]);
    case 'two tetrahedra, one face'
        % the second tetrahedron is the reflection of the first through its face x + y + z = H
        g = tet_grid([unit; [1 1 1] * 2 / 3 * H], [1 2 3 4; 2 3 4 5]);
    case 'two prisms apart'
        cen = [0 0 0; 3 * H, 0, 0];
        g = struct('type', 'box', 'cen', cen, 'abc', H * ones(2, 3));
    case 'one Kuhn cube'
        [X, Y, Z] = ndgrid([0 1], [0 1], [0 1]);
        nodes = [X(:), Y(:), Z(:)] * H;
        orders = [1 2 3; 1 3 2; 2 1 3; 2 3 1; 3 1 2; 3 2 1];
        ele = zeros(6, 4);
        for q = 1:6
            c = [1 1 1];
            ele(q, 1) = sub2ind([2 2 2], c(1), c(2), c(3));
            for a = 1:3
                c(orders(q, a)) = 2;
                ele(q, a + 1) = sub2ind([2 2 2], c(1), c(2), c(3));
            end
        end
        g = tet_grid(nodes, ele);
end
end


function g = tet_grid(nodes, ele)
g = struct('type', 'tet', 'nodes', nodes, 'ele', ele);
g.cen = (nodes(ele(:, 1), :) + nodes(ele(:, 2), :) + nodes(ele(:, 3), :) + nodes(ele(:, 4), :)) / 4;
end


function g = delaunay_nm_box()
% delaunayn on random points in a 50 nm cube, on its faces, edges and corners, in metres (the
% delaunay_box mesh of unstructured_exchange_test, without its scaling to units of the box).
n = 5;
a = 25e-9;
rng(2);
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
g = tet_grid(nodes, delaunayn(nodes));
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && value < limit);
end
