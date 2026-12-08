function checks = avgprism_farfield_test(options)
%AVGPRISM_FARFIELD_TEST
% Volume-averaged prism-prism demag tensor at all separations (tile type 'avgprism' with an
% observation size). This is the MATLAB counterpart of
% python/examples/micromagnetism/MagTense_tests/avgprism_farfield_test.py and uses the same
% problems and the same acceptance limits.
%
% The averaged tensor of two prisms in closed form (Fukushima et al. 2002) is a corner sum whose
% terms grow as the cube of the distance while the tensor falls as its inverse cube, so in double
% precision it cancels for well separated tiles (Chernyshenko and Fangohr, JMMM 381, 440, 2015).
% MagTense evaluates it in closed form, in units of the tile size, up to 1.5 summed vertex radii and
% as a Gauss average of the point tensor of the source over the receiving tile beyond.
%
% Two 5 nm cubes are placed from touching to 200 tiles apart along x (where coordinate differences
% vanish exactly) and along a generic direction. The reference is a 16-point-per-axis Gauss average
% of the point tensor (tile type 'prism'). Here both are taken from the field of the source tile
% magnetized along x, y and z in turn (getHFromTiles_mex, H = -N M), the averaged one with the
% observation size of the receiving cube. Check: the largest relative Frobenius difference is
% below 5e-9. The limit is set by the point tensor itself, whose own corner sum cancels as roughly
% 1e-16 (d/h)^3, about 1e-9 at 200 tiles, for every Gauss order and for the reference alike.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'.
arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false; %#ok<INUSA> % no solver involved
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath(genpath('../../../util'));

h = 5e-9;
checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
dirs = {'along x', [1, 0, 0]; 'generic direction', [1, 0.6, 0.35] / norm([1, 0.6, 0.35])};
for k = 1:size(dirs, 1)
    worst = 0;
    for d = [1, 2, 3, 5, 10, 20, 50, 100, 200]
        if k > 1 && d < 2
            continue
        end
        c = d * h * dirs{k, 2};
        ref = reference(c, h, 16);
        err = norm(averaged(c, h) - ref, 'fro') / norm(ref, 'fro');
        fprintf('%s, %5.0f tiles: %.2e\n', dirs{k, 1}, d, err);
        worst = max(worst, err);
    end
    checks(end+1) = make_check(sprintf('cubes %s, 1-200 cells: largest relative difference', dirs{k, 1}), worst, 5e-9); %#ok<AGROW>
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
        disp('avgprism_farfield_test PASSED')
    else
        disp('avgprism_farfield_test FAILED')
    end
    clear checks
end
end


function N = averaged(c, h)
% -N: the field averaged over the cube of side h at c from the cube at the origin, magnetized with
% 1 A/m along x, y and z in turn (one column each)
N = zeros(3, 3);
for j = 1:3
    M = zeros(1, 3);
    M(j) = 1;
    N(:, j) = -getHFromTiles_mex(struct(source('avgprism', h, M)), c, int32(1), int32(1), [h, h, h])';
end
end


function N = reference(c, h, q)
% 16-point Gauss average over the receiving cube of the point tensor of the source cube
[x, w] = gauss_legendre(q);
x = 0.5 * h * x;
w = 0.5 * w;
[X, Y, Z] = ndgrid(x, x, x);
W = reshape(w(:) .* reshape(w, 1, []) .* reshape(w, 1, 1, []), [], 1);
pts = c + [X(:), Y(:), Z(:)];
N = zeros(3, 3);
for j = 1:3
    M = zeros(1, 3);
    M(j) = 1;
    H = getHFromTiles_mex(struct(source('prism', h, M)), pts, int32(1), int32(size(pts, 1)));
    N(:, j) = -(W' * H)';
end
end


function tile = source(type, h, M)
% The source cube at the origin with the magnetization M [A/m]
tile = DefaultMagTile();
tile = tile.setMagnetType('hard');
tile = tile.setMagTileType(type);
tile.abc = [h, h, h];
tile.offset = [0, 0, 0];
tile.u_ea = M / norm(M);
tile.Mrem = norm(M);
tile.M = M;
end


function [x, w] = gauss_legendre(q)
% Nodes and weights on [-1, 1] (Golub-Welsch)
b = (1:q-1) ./ sqrt(4 * (1:q-1).^2 - 1);
[V, D] = eig(diag(b, 1) + diag(b, -1));
[x, i] = sort(diag(D));
w = 2 * V(1, i).^2;
x = x(:);
w = w(:);
end


function c = make_check(name, value, limit)
c = struct('check', name, 'value', value, 'limit', limit, 'passed', value < limit);
end
