function checks = tetra_exchange_test(options)
%TETRA_EXCHANGE_TEST
% Exchange operator on tetrahedral meshes against an analytical exchange field. This is the MATLAB
% counterpart of python/examples/micromagnetism/MagTense_tests/tetra_exchange_test.py and uses the
% same problems and the same acceptance limits.
%
% A helix m = (cos kx, sin kx, 0) has the exact exchange field H_exc = -(2A/(mu0 Ms)) k^2 m, and it
% satisfies the Neumann condition on the faces normal to y and z. MagTense builds the exchange
% operator of a tetrahedral mesh itself (mesh analysis plus the Direct Laplacian with a quadratic
% face fit, selected explicitly since the default for tetrahedra is 'Sushi'); the field it returns
% at t = 0 is compared with the exact one on the tiles at least 10 nm from the two x ends of a
% 50 nm cube.
%
% Meshes: the Kuhn mesh of create_tetra_mesh in python/src/magtense/utils.py (six tetrahedra per
% cube, ported below with the same node and element numbering) and the same mesh with its interior
% nodes moved at random by up to 0.2 of the cube edge (seed 1), which has no axis aligned interior
% faces. Each at 10 and 5 nm.
%
% Checks: the interior relative L2 error is below 0.15 at 5 nm on both meshes, and halving the
% tile size reduces it by at least a factor 1.6 (the scheme is first order on unstructured
% tetrahedra). Before the quadratic fit the Kuhn mesh gave errors of order one that did not
% decrease under refinement.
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
p.Ms = 8.0e5;
p.A = 1.3e-11;
p.L = 50e-9;
p.k = 2 * pi / 50e-9;
p.margin = 10e-9;
p.use_CUDA = options.use_CUDA;

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
meshes = {'Kuhn', false; 'jittered', true};
hs = [10e-9, 5e-9];
for c = 1:size(meshes, 1)
    name = meshes{c, 1};
    err = zeros(size(hs));
    for i = 1:numel(hs)
        h = hs(i);
        [nodes, elements] = create_tetra_mesh([p.L, p.L, p.L], h);
        if meshes{c, 2}
            nodes = jitter(nodes, h, 0.2, 1, p.L);
        end
        err(i) = helix_error(nodes, elements, p);
        fprintf('%s mesh, h = %g nm: interior relative L2 error %.3e\n', name, h * 1e9, err(i));
    end
    checks(end+1) = make_check(sprintf('%s mesh helix error at 5 nm', name), err(2), 0.15); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s mesh: 1.6 - error ratio 10 nm / 5 nm', name), ...
                               1.6 - err(1) / err(2), 0); %#ok<AGROW>
end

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
        disp('tetra_exchange_test PASSED')
    else
        disp('tetra_exchange_test FAILED')
    end
    clear checks
end
end


function err = helix_error(nodes, elements, p)
% Interior relative L2 error of the exchange field of the helix at t = 0. nodes is M x 3 and
% elements the 1-based N x 4 connectivity.
n = size(elements, 1);
pts = squeeze(mean(reshape(nodes(elements', :), 4, n, 3), 1));
m0 = [cos(p.k * pts(:, 1)), sin(p.k * pts(:, 1)), zeros(n, 1)];

problem = DefaultMicroMagProblem(n, 1, 1);
problem = problem.setMicroMagGridTetrahedron(nodes', elements');
problem.grid_L = [p.L, p.L, p.L];
problem = problem.setMicroMagExchMethod('DirectLaplacianNeumann');
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = 0;
problem.alpha = 4000;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = p.A * ones(n, 1);
problem.K0 = zeros(n, 1);
problem.m0 = m0;
problem.ReturnHall = int32(1);
problem.window_ena = int32(0);
problem = problem.setTime( linspace(0, 1e-13, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-13, 2) );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );

H = reshape(solution.H_exc(1, :, 1, :), [], 3);
exact = -(2 * p.A / (p.mu0 * p.Ms)) * p.k^2 * m0;
inner = abs(pts(:, 1)) <= p.L / 2 - p.margin;
err = norm(H(inner, :) - exact(inner, :), 'fro') / norm(exact(inner, :), 'fro');
end


function out = jitter(nodes, h, amount, seed, L)
% Move every node that is not on the boundary of the cube by up to amount*h per coordinate.
rng(seed);
out = nodes;
interior = all(abs(nodes) < L / 2 - 1e-3 * h, 2);
out(interior, :) = out(interior, :) + amount * h * (2 * rand(nnz(interior), 3) - 1);
end


function [nodes, elements, pts] = create_tetra_mesh(L, h_max)
% A tetrahedral mesh of a box centred on the origin, as create_tetra_mesh in
% python/src/magtense/utils.py, with the same node and element numbering: the box of side lengths
% L is cut into cubes of edge at most h_max and each cube into six tetrahedra (Kuhn). Returns the
% nodes as M x 3, the 1-based connectivity as N x 4 and the element centres as N x 3.
kuhn = [1 2 4 8; 1 2 6 8; 1 3 4 8; 1 3 7 8; 1 5 6 8; 1 5 7 8];
L = L(:)';
n = max(1, ceil(L / h_max));
nx = n(1);
ny = n(2);
nz = n(3);

% node (i, j, k) is number i (ny+1) (nz+1) + j (nz+1) + k + 1: k runs fastest, as numpy's ravel
[kk, jj, ii] = ndgrid(0:nz, 0:ny, 0:nx);
nodes = [ii(:), jj(:), kk(:)] .* (L ./ n) - L / 2;
node_id = @(i, j, k) i * (ny + 1) * (nz + 1) + j * (nz + 1) + k + 1;

elements = zeros(6 * nx * ny * nz, 4);
e = 0;
corners = zeros(1, 8);
for ic = 0:nx-1
    for jc = 0:ny-1
        for kc = 0:nz-1
            m = 0;
            for k = 0:1
                for j = 0:1
                    for i = 0:1
                        m = m + 1;
                        corners(m) = node_id(ic + i, jc + j, kc + k);
                    end
                end
            end
            elements(e + (1:6), :) = corners(kuhn);
            e = e + 6;
        end
    end
end
pts = squeeze(mean(reshape(nodes(elements', :), 4, [], 3), 1));
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && value < limit);
end
