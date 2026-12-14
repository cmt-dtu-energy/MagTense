function checks = prism_directlaplacian_test(options)
%PRISM_DIRECTLAPLACIAN_TEST
% Direct Laplacian exchange operator on unstructured prism meshes (graded and locally refined).
% This is the MATLAB counterpart of
% python/examples/micromagnetism/MagTense_tests/prism_directlaplacian_test.py and uses the same
% problems and the same acceptance limits.
%
% MagTense builds the exchange operator of an 'unstructuredPrisms' grid with the Direct Laplacian
% of Poulsen et al., J. Magn. Magn. Mater. 551, 169093 (2022) when the exchange method is
% 'DirectLaplacianNeumann': the gradient on each face is a weighted linear least-squares fit of the
% surrounding tiles, and the Laplacian of a tile is the sum of those gradients over its faces. Such
% an operator is exact for a linear phi on any mesh, and on a uniform grid it is the 7-point
% finite-difference Laplacian.
%
% The exchange matrix L (H_exc = (2A/(mu0 Ms)) L m per component) is taken from MagTense and
% applied to phi = x, y (exact Laplacian 0) and x^2 + y^2 (exact 4) on a 500 x 125 x 3 nm film, on
% the tiles at least two base tiles from the film edges:
%   uniform  40 x 10 tiles
%   graded   40 x 10 tiles, x widths varying smoothly between 0.76 and 1.24 times the mean
%   grains   a 40 x 10 base grid in which tiles cut by the boundaries of nine Voronoi grains are
%            split into four in x and y, twice (hanging faces)
%
% Checks: L x and L y vanish on all three meshes (below 1e-7 of the largest matrix entry: the mesh
% analysis rounds the tile bounds to 2^-21 of the smallest tile, which leaves ~1e-9 on the graded
% grid); L (x^2 + y^2) is 4 to round-off on the uniform grid and to 1 % on the graded grid, and
% stays within 4 +- 5 on the grain mesh, where the first order face fit leaves an O(1) error next
% to the hanging faces. Before the fix the graded grid lost the x part of the Laplacian (the mesh
% analysis rounded the tile centres to half the smallest tile, so the graded faces did not match),
% and on the grain mesh L x reached 200 and L (x^2 + y^2) -153 to 149 (the face fit kept only the
% gradient component along the face normal).
%
% The grain seeds are those of the Python test (numpy default_rng(2031).uniform(0.1, 0.9, (9, 2))),
% written out, so that both suites test the same grain mesh of 1390 tiles. The quadratic check on
% it depends on the layout: the refinement allows 4:1 hanging faces, where the first-order face fit
% leaves its largest error, and other random layouts reach 5.4, above the limit.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false;
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.L = [500e-9, 125e-9, 3e-9];
p.nx = 40;
p.ny = 10;
p.use_CUDA = options.use_CUDA;

s = linspace(0, 1, p.nx + 1);
xg = s + 0.12 * sin(2 * pi * s) / pi;
meshes = cell(3, 3);
[meshes{1, 2:3}] = film(s * p.L(1), p.ny, p.L);
[meshes{2, 2:3}] = film(xg / xg(end) * p.L(1), p.ny, p.L);
[meshes{3, 2:3}] = grain_mesh(2, p);
meshes(:, 1) = {'uniform'; 'graded'; 'grains'};
quad_limits = [1e-9, 0.04, 5.0];

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
for c = 1:size(meshes, 1)
    [name, pts, abc] = meshes{c, :};
    M = exchange_matrix(pts, abc, p) * p.L(1)^2;     % Laplacian in units of 1/L0^2
    x = pts(:, 1) / p.L(1);
    y = pts(:, 2) / p.L(1);
    h = 2 * p.L(1) / p.nx;
    inner = (pts(:, 1) > h) & (pts(:, 1) < p.L(1) - h) & (pts(:, 2) > h) & (pts(:, 2) < p.L(2) - h);
    scale = full(max(abs(nonzeros(M))));
    lin = max(max(abs(M(inner, :) * x)), max(abs(M(inner, :) * y))) / scale;
    quad = max(abs(M(inner, :) * (x .* x + y .* y) - 4));
    fprintf('%s: %d tiles\n', name, size(pts, 1));
    checks(end+1) = make_check(sprintf('%s: linear phi, max |L phi| / max |L|', name), full(lin), 1e-7); %#ok<AGROW>
    checks(end+1) = make_check(sprintf('%s: max |L (x^2 + y^2) - 4|', name), full(quad), quad_limits(c)); %#ok<AGROW>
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
        disp('prism_directlaplacian_test PASSED')
    else
        disp('prism_directlaplacian_test FAILED')
    end
    clear checks
end
end


function [pts, abc] = film(xb, ny, L)
% A film of tiles with the x bounds xb and ny equal tiles along y, one tile thick. The tiles are
% in the order of the Python test: y runs fastest.
xb = xb(:);
xc = 0.5 * (xb(2:end) + xb(1:end-1));
wx = diff(xb);
yc = ((0:ny-1)' + 0.5) * L(2) / ny;
[Y, X] = ndgrid(yc, xc);
[~, WX] = ndgrid(yc, wx);
n = numel(X);
pts = [X(:), Y(:), repmat(L(3) / 2, n, 1)];
abc = [WX(:), repmat(L(2) / ny, n, 1), repmat(L(3), n, 1)];
end


function [pts, abc] = grain_mesh(n_ref, p)
% A base grid of nx x ny tiles in which the tiles cut by the boundaries of nine Voronoi grains are
% split into four in x and y, n_ref times. The grain seeds are those of the Python test
% (numpy default_rng(2031).uniform(0.1, 0.9, (9, 2)) times the film size), see the header.
seeds = [0.40848705109238803, 0.5239819851361182; ...
         0.8424544069465272, 0.6187054704894033; ...
         0.5006636775374813, 0.7177542125100601; ...
         0.7937301069222301, 0.6541974573909052; ...
         0.37860727439563024, 0.2994415918045552; ...
         0.7390164395362278, 0.6546418120814168; ...
         0.24283321556474588, 0.8951544727201506; ...
         0.13769865396902478, 0.14749067801082758; ...
         0.8916576969406819, 0.6723588666563094] .* p.L(1:2);
a0 = p.L(1:2) ./ [p.nx, p.ny];
out = zeros(0, 4);
for ix = 0:p.nx-1
    for iy = 0:p.ny-1
        out = [out; refine(([ix, iy] + 0.5) .* a0, a0, 0, seeds, n_ref)]; %#ok<AGROW>
    end
end
n = size(out, 1);
pts = [out(:, 1), out(:, 2), repmat(p.L(3) / 2, n, 1)];
abc = [out(:, 3), out(:, 4), repmat(p.L(3), n, 1)];
end


function out = refine(c, a, level, seeds, n_ref)
% The tile of centre c and sides a, split in four while a grain boundary passes through it.
d = vecnorm(seeds - c, 2, 2);
[~, order] = sort(d);
i = order(1);
j = order(2);
dist = (d(j)^2 - d(i)^2) / (2 * norm(seeds(i, :) - seeds(j, :)));
if level < n_ref && dist <= 0.5 * hypot(a(1), a(2))
    out = zeros(0, 4);
    for ox = [-0.25, 0.25]
        for oy = [-0.25, 0.25]
            out = [out; refine(c + [ox * a(1), oy * a(2)], a / 2, level + 1, seeds, n_ref)]; %#ok<AGROW>
        end
    end
else
    out = [c(1), c(2), a(1), a(2)];
end
end


function A = exchange_matrix(pts, abc, p)
% The exchange matrix MagTense assembles for the prisms, as a sparse array.
ntot = size(pts, 1);
problem = DefaultMicroMagProblem(ntot, 1, 1);
problem = problem.setReturnExchangeMatrix(true);   % the test reads GridInfo.ExchMat_*
problem = problem.setMicroMagGridType('unstructuredPrisms');
problem.grid_pts = pts;
problem.grid_abc = abc;
problem.grid_L = p.L;
problem = problem.setMicroMagExchMethod('DirectLaplacianNeumann');
problem = problem.setUseCuda(p.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = 0;
problem.alpha = 4000;
problem.Ms = 8e5 * ones(ntot, 1);
problem.A0 = 1.3e-11 * ones(ntot, 1);
problem.K0 = zeros(ntot, 1);
problem.m0 = repmat(1 / sqrt(3) * [1, 1, 1], ntot, 1);
problem.window_ena = int32(0);
problem = problem.setTime( linspace(0, 1e-13, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-13, 2) );
[~, GridInfo] = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );

rows = double(GridInfo.ExchMat_r);
cols = double(GridInfo.ExchMat_c);
vals = double(GridInfo.ExchMat_v);
if isempty(rows)
    error('prism_directlaplacian_test:emptyExchangeMatrix', 'MagTense returned an empty exchange matrix');
end
% The matrix is exported from MKL in COO format, with either zero or one based indexing
if min(rows) >= 1 && min(cols) >= 1
    base = 0;
else
    base = 1;
end
A = sparse(rows + base, cols + base, vals, double(GridInfo.ExchMat_nr), double(GridInfo.ExchMat_nc));
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && value < limit);
end
