function checks = dmi_test(options)
%DMI_TEST
% Dzyaloshinskii-Moriya interaction, interfacial (dmi_D, dmi_n) and bulk (dmi_D_bulk), on
% unstructured and uniform grids. This is the MATLAB counterpart of
% python/examples/micromagnetism/MagTense_tests/dmi_test.py and uses the same problems, the same
% checks and the same acceptance limits. The random states and the jitter of the tetrahedral
% meshes come from MATLAB's generator, so the values of the checks that use them differ from the
% python ones in their digits, not in what they test.
%
% The interfacial energy density is D [(m.n) div m - (m.grad)(m.n)] with n the interface normal (z
% here), the convention of mumax3; the bulk one is D m . curl m. The operator is built from the
% cell gradient and the face values of the symmetric exchange operator ('Sushi'), so that the DMI
% field is exactly minus the gradient of a discrete energy, and its field is returned as part of
% the exchange field. The checks, on prisms, Kuhn tetrahedra and tetrahedra with jittered nodes:
%
%   energy        periodic film, one cell thick, smooth state with a net Neel rotation: the DMI
%                 energy against the integral of the energy density, and its convergence
%   field         same state: the DMI field against 2D/(mu0 Ms) (dx mz, dy mz, -dx mx - dy my) on
%                 prisms and Kuhn tetrahedra (on irregular meshes the field of an energy-derived
%                 operator converges in the energy, not pointwise, so it is not checked there)
%   consistency   the energy returned equals -1/2 mu0 Ms sum V m.H of the returned field
%   symmetry      m1.V.H(m2) = m2.V.H(m1) for two random states with free surfaces
%   energy terms  the DMI energy is returned on its own (the fifth energy term): it equals
%                 -1/2 mu0 Ms sum V m.H of the DMI field, and the exchange energy returned with it
%                 is the one returned without DMI
%   edge tilt     perpendicular strip (uniaxial K along z, no demagnetization, periodic along y),
%                 relaxed with the energy minimizer: tan(theta/2) = tan(theta_e/2) exp(-x/delta),
%                 sin(theta_e) = D / (2 sqrt(A K)), delta = sqrt(A/K), with positive m_x at the
%                 edge x = 0 for D > 0 (as mumax3)
%
% The bulk DMI gets the same checks: energy and field (-2D/(mu0 Ms) curl m) of a smooth helical
% state in a periodic box, the symmetry with both terms switched on, and the edge twist of the
% strip, with the tilt along y (positive m_y at x = 0 for D > 0) and the strip periodic along z too.
%
% D per cell. Where D jumps from D1 to D2 the strip has a kink with
% sin(theta_i) = (D2 - D1) / (4 sqrt(A K)): checked with D in the left half only and with D and -D
% in the two halves, on all grids and for the bulk DMI.
%
% Uniform grid. Its DMI is built by the same routine and has to return the field of the same
% cells given as unstructured prisms.
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'. A check
% passes when value < limit, or when value > limit for the ones made with below = false.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = false;
    options.use_CUDA {mustBeNumericOrLogical} = false;
end

addpath('../../../MEX_files');
addpath('../../../util');

p = struct();
p.mu0 = 4e-7 * pi;
p.Ms = 5.8e5;
p.A = 1.5e-11;
p.D = 3.0e-3;
p.use_CUDA = options.use_CUDA;
pc = p;
pc.use_CUDA = false;
D = p.D;
w0 = p.mu0 * p.Ms;

checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
Lx = 80e-9; Ly = 40e-9; Lz = 2e-9;
names = {'prisms', 'Kuhn tetrahedra', 'jittered tetrahedra'};
film = {@(n) box_grid(4*n, 2*n, 1, Lx, Ly, Lz), @(n) kuhn_box(4*n, 2*n, 1, Lx, Ly, Lz, 0), ...
        @(n) kuhn_box(4*n, 2*n, 1, Lx, Ly, Lz, 0.2)};

%% Periodic film: energy and field of a smooth state
for k = 1:3
    eE = zeros(1, 2); eH = zeros(1, 2);
    ns = [4, 8];
    for q = 1:2
        g = film{k}(ns(q));
        [m, Hc, w] = smooth_state(g.cen, Lx, Ly, p);
        [H1, E1] = field_energy(g, m, D, 0, [1 1 0], p);
        [H0, E0] = field_energy(g, m, 0, 0, [1 1 0], p);
        Hd = H1 - H0;
        eE(q) = abs((E1 - E0) / sum(g.vol .* w) - 1);
        eH(q) = sqrt(sum(g.vol .* sum((Hd - Hc).^2, 2)) / sum(g.vol .* sum(Hc.^2, 2)));
        Efld = -0.5 * w0 * sum(g.vol .* sum(m .* Hd, 2));
    end
    checks(end+1) = make_check([names{k} ': DMI energy error, n = 8'], eE(2), 1e-2); %#ok<*AGROW>
    checks(end+1) = make_check([names{k} ': energy error ratio n = 4 / n = 8'], eE(1) / eE(2), 3.0, false);
    checks(end+1) = make_check([names{k} ': energy from the field against the energy returned'], ...
                               abs(Efld / (E1 - E0) - 1), 1e-9);
    if k < 3
        checks(end+1) = make_check([names{k} ': DMI field error, n = 8'], eH(2), 0.1);
        checks(end+1) = make_check([names{k} ': field error ratio n = 4 / n = 8'], eH(1) / eH(2), 1.7, false);
    end
end

%% Free surfaces: the field is the gradient of an energy
free = {'prisms', box_grid(12, 6, 2, Lx, Ly, Lz); 'jittered tetrahedra', kuhn_box(12, 6, 2, Lx, Ly, 6e-9, 0.2)};
for k = 1:2
    g = free{k, 2};
    [ma, mb] = random_states(size(g.cen, 1), 3);
    Ha = field_energy(g, ma, D, 0, [0 0 0], p) - field_energy(g, ma, 0, 0, [0 0 0], p);
    Hb = field_energy(g, mb, D, 0, [0 0 0], p) - field_energy(g, mb, 0, 0, [0 0 0], p);
    a = sum(g.vol .* sum(ma .* Hb, 2));
    b = sum(g.vol .* sum(mb .* Ha, 2));
    checks(end+1) = make_check([free{k, 1} ': |m1.V.H(m2) - m2.V.H(m1)| / |m1.V.H(m2)|'], abs(a - b) / abs(a), 1e-10);
end

%% Energy terms: the DMI energy on its own
terms = [free; {'uniform grid', uniform_grid(12, 6, 4, Lx, Ly, 8e-9)}];
for k = 1:3
    g = terms{k, 2};
    mm = random_states(size(g.cen, 1), 11);
    [H1, ~, Ex1, Ed1] = field_energy(g, mm, D, 0.7 * D, [0 0 0], p);
    [H0, ~, Ex0, Ed0] = field_energy(g, mm, 0, 0, [0 0 0], p);
    Efld = -0.5 * w0 * sum(g.vol .* sum(mm .* (H1 - H0), 2));
    name = ['energy terms, ' terms{k, 1}];
    checks(end+1) = make_check([name ': |E_DMI / (-1/2 mu0 Ms sum V m.H_DMI) - 1|'], abs(Ed1 / Efld - 1), 1e-10);
    checks(end+1) = make_check([name ': |E_exchange with DMI / E_exchange without - 1|'], abs(Ex1 / Ex0 - 1), 1e-10);
    checks(end+1) = make_check([name ': |E_DMI| without DMI [J]'], abs(Ed0), 1e-30);
    checks(end+1) = make_check([name ': |E_DMI / E_exchange|, not small'], abs(Ed1 / Ex1), 1e-4, false);
end

%% Edge tilt of a perpendicular strip
K = 6.0e5;
Dt = 0.5 * 4 * sqrt(p.A * K) / pi;          % half the critical D
delta = sqrt(p.A / K);
Ls = 200e-9;
th_e = asin(Dt / (2 * sqrt(p.A * K)));
th_i = asin(Dt / (4 * sqrt(p.A * K)));
tail = @(s, th0) 2 * atan(tan(th0 / 2) * exp(-s / delta));
strip = {box_grid(100, 4, 1, Ls, 8e-9, 2e-9), kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9, 0), ...
         kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9, 0.2)};
for k = 1:3
    g = strip{k};
    x = g.cen(:, 1);
    M = relax(g, repmat([0.02, 0, 1], numel(x), 1), Dt, 0, [0 1 0], K, p);
    ref = tail(x, th_e) - tail(Ls - x, th_e);
    [~, i0] = min(x);
    checks(end+1) = make_check([names{k} ': max |theta - analytical profile| [rad], h = 0.4 delta'], ...
                               max(abs(atan2(M(:, 1), M(:, 3)) - ref)), 5e-3);
    checks(end+1) = make_check([names{k} ': m_x of the cell at the edge x = 0'], M(i0, 1), 0.2, false);
end

%% Bulk DMI, periodic box: energy and field of a smooth helical state
Lb = [80e-9, 40e-9, 40e-9];
box = {@(n) box_grid(4*n, 2*n, 2*n, Lb(1), Lb(2), Lb(3)), @(n) kuhn_box(4*n, 2*n, 2*n, Lb(1), Lb(2), Lb(3), 0), ...
       @(n) kuhn_box(4*n, 2*n, 2*n, Lb(1), Lb(2), Lb(3), 0.2)};
for k = 1:3
    eE = zeros(1, 2); eH = zeros(1, 2);
    ns = [2, 4];
    for q = 1:2
        g = box{k}(ns(q));
        [m, curl] = helical_state(g.cen, Lb);
        [H1, E1] = field_energy(g, m, 0, D, [1 1 1], p);
        [H0, E0] = field_energy(g, m, 0, 0, [1 1 1], p);
        Hd = H1 - H0;
        Hc = -2 * D / w0 * curl;
        eE(q) = abs((E1 - E0) / sum(g.vol .* D .* sum(m .* curl, 2)) - 1);
        eH(q) = sqrt(sum(g.vol .* sum((Hd - Hc).^2, 2)) / sum(g.vol .* sum(Hc.^2, 2)));
        Efld = -0.5 * w0 * sum(g.vol .* sum(m .* Hd, 2));
    end
    name = ['bulk, ' names{k}];
    checks(end+1) = make_check([name ': DMI energy error, n = 4'], eE(2), 4e-2);
    checks(end+1) = make_check([name ': energy error ratio n = 2 / n = 4'], eE(1) / eE(2), 3.0, false);
    checks(end+1) = make_check([name ': energy from the field against the energy returned'], ...
                               abs(Efld / (E1 - E0) - 1), 1e-9);
    if k < 3
        checks(end+1) = make_check([name ': DMI field error, n = 4'], eH(2), 0.2);
        checks(end+1) = make_check([name ': field error ratio n = 2 / n = 4'], eH(1) / eH(2), 1.7, false);
    end
end

%% Bulk and interfacial DMI together, free surfaces: the field is the gradient of an energy
for k = 1:2
    g = free{k, 2};
    [ma, mb] = random_states(size(g.cen, 1), 3);
    Ha = field_energy(g, ma, D, 0.7 * D, [0 0 0], p) - field_energy(g, ma, 0, 0, [0 0 0], p);
    Hb = field_energy(g, mb, D, 0.7 * D, [0 0 0], p) - field_energy(g, mb, 0, 0, [0 0 0], p);
    a = sum(g.vol .* sum(ma .* Hb, 2));
    b = sum(g.vol .* sum(mb .* Ha, 2));
    checks(end+1) = make_check(['bulk + interfacial, ' free{k, 1} ': |m1.V.H(m2) - m2.V.H(m1)| / |m1.V.H(m2)|'], ...
                               abs(a - b) / abs(a), 1e-10);
end

%% Bulk DMI: edge twist of a perpendicular strip
strip = {box_grid(100, 4, 4, Ls, 8e-9, 8e-9), kuhn_box(100, 4, 4, Ls, 8e-9, 8e-9, 0), ...
         kuhn_box(100, 4, 4, Ls, 8e-9, 8e-9, 0.2)};
for k = 1:3
    g = strip{k};
    x = g.cen(:, 1);
    M = relax(g, repmat([0, 0.02, 1], numel(x), 1), 0, Dt, [0 1 1], K, p);
    ref = tail(x, th_e) - tail(Ls - x, th_e);
    [~, i0] = min(x);
    name = ['bulk, ' names{k}];
    checks(end+1) = make_check([name ': max |theta - analytical profile| [rad], h = 0.4 delta'], ...
                               max(abs(atan2(M(:, 2), M(:, 3)) - ref)), 5e-3);
    checks(end+1) = make_check([name ': m_y of the cell at the edge x = 0'], M(i0, 2), 0.2, false);
    checks(end+1) = make_check([name ': max |m_x|'], max(abs(M(:, 1))), 1e-3);
end

%% Uniform grid: the field of the same cells as unstructured prisms
pbcs = {'free surfaces', [0 0 0]; 'periodic along x and y', [1 1 0]; 'periodic along x, y and z', [1 1 1]};
gu = uniform_grid(12, 6, 4, Lx, Ly, 8e-9);
gp = struct('type', 'box', 'cen', gu.cen, 'abc', gu.abc, 'vol', gu.vol);
for k = 1:3
    mm = random_states(size(gu.cen, 1), 5);
    [Hu, Eu] = field_energy(gu, mm, D, 0.7 * D, pbcs{k, 2}, p);
    [Hp, Ep] = field_energy(gp, mm, D, 0.7 * D, pbcs{k, 2}, p);
    [H0, E0] = field_energy(gu, mm, 0, 0, pbcs{k, 2}, p);
    name = ['uniform, ' pbcs{k, 1}];
    checks(end+1) = make_check([name ': max |H - H(prisms)| / max |H_DMI|'], ...
                               max(abs(Hu(:) - Hp(:))) / max(abs(Hu(:) - H0(:))), 1e-10);
    checks(end+1) = make_check([name ': |E - E(prisms)| / |E_DMI|'], abs(Eu - Ep) / abs(Eu - E0), 1e-10);
    checks(end+1) = make_check([name ': max |H_DMI| / max |H_exchange|, not small'], ...
                               max(abs(Hu(:) - H0(:))) / max(abs(H0(:))), 0.01, false);
end

%% D per cell: kink of the perpendicular strip where D jumps
strips = {'prisms', box_grid(100, 4, 1, Ls, 8e-9, 2e-9), false; ...
          'Kuhn tetrahedra', kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9, 0), false; ...
          'uniform grid', uniform_grid(100, 4, 1, Ls, 8e-9, 2e-9), false; ...
          'bulk, prisms', box_grid(100, 4, 4, Ls, 8e-9, 8e-9), true; ...
          'bulk, uniform grid', uniform_grid(100, 4, 4, Ls, 8e-9, 8e-9), true};
for s = 1:size(strips, 1)
    [name, g, bulk] = strips{s, :};
    x = g.cen(:, 1);
    n = numel(x);
    left = x < Ls / 2;
    cases = {'D | 0', Dt * left, tail(x, th_e) - tail(abs(x - Ls / 2), th_i); ...
             'D | -D', Dt * (2 * left - 1), tail(x, th_e) - tail(abs(x - Ls / 2), th_e) + tail(Ls - x, th_e)};
    for c = 1:2
        [cname, Dc, ref] = cases{c, :};
        if bulk
            M = relax(g, repmat([0, 0.02, 1], n, 1), 0, Dc, [0 1 1], K, p);
            th = atan2(M(:, 2), M(:, 3));
        else
            M = relax(g, repmat([0.02, 0, 1], n, 1), Dc, 0, [0 1 0], K, p);
            th = atan2(M(:, 1), M(:, 3));
        end
        [~, mid] = min(abs(x - Ls / 2));
        checks(end+1) = make_check(sprintf('%s, %s: max |theta - analytical profile| [rad]', name, cname), ...
                                   max(abs(th - ref)), 1e-2);
        checks(end+1) = make_check(sprintf('%s, %s: theta next to the jump / analytical value', name, cname), ...
                                   th(mid) / ref(mid), 0.9, false);
    end
end

%% GPU: the field of the CPU
% The CPU reference needs the NoCUDA MEX as well as the CUDA one. A build with only the CUDA MEX,
% as on the CI runner, skips these checks.
haveCPU = exist('MagTenseLandauLifshitzSolverNoCUDA_mex', 'file') == 3;
if options.use_CUDA && ~haveCPU
    fprintf('GPU checks skipped: MagTenseLandauLifshitzSolverNoCUDA_mex is not on the path\n');
end
if options.use_CUDA && haveCPU
    gpu = {'jittered tetrahedra', kuhn_box(12, 6, 2, Lx, Ly, 6e-9, 0.2); 'uniform grid', gu};
    for k = 1:2
        g = gpu{k, 2};
        mm = random_states(size(g.cen, 1), 7);
        [Hg, Eg] = field_energy(g, mm, D, 0.7 * D, [0 0 0], p);
        [Hc, Ec] = field_energy(g, mm, D, 0.7 * D, [0 0 0], pc);
        H0 = field_energy(g, mm, 0, 0, [0 0 0], pc);
        checks(end+1) = make_check(['GPU, ' gpu{k, 1} ': max |H - H(CPU)| / max |H_DMI|'], ...
                                   max(abs(Hg(:) - Hc(:))) / max(abs(Hc(:) - H0(:))), 1e-10);
        checks(end+1) = make_check(['GPU, ' gpu{k, 1} ': |E - E(CPU)| / |E|'], abs(Eg - Ec) / abs(Ec), 1e-10);
    end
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
        disp('dmi_test PASSED')
    else
        disp('dmi_test FAILED')
    end
    clear checks
end
end


function problem = make_problem(g, m0, dmi, dmi_bulk, pbc, K, p)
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
problem.alpha = 4000;
problem.Ms = p.Ms * ones(n, 1);
problem.A0 = p.A * ones(n, 1);
problem.K0 = K * ones(n, 1);
problem.u_ea = repmat([0, 0, 1], n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.exchPBC = int32(pbc);
problem.dmi_D = dmi;
problem.dmi_D_bulk = dmi_bulk;
problem.ReturnHall = int32(1);
end


function M = relax(g, m0, dmi, dmi_bulk, pbc, K, p)
% The state relaxed by the energy minimizer in zero applied field.
problem = make_problem(g, m0, dmi, dmi_bulk, pbc, K, p);
problem = problem.setMicroMagSolver('Explicit');
problem.gamma = 2.21e5;
problem = problem.setTime( linspace(0, 1e-9, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), 0 );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
M = reshape(solution.M(end, :, end, :), [], 3);
end


function [H, E, Ex, Ed] = field_energy(g, m0, dmi, dmi_bulk, pbc, p)
% Exchange (+ DMI) field [A/m] of the state m0, the sum E of the exchange and the DMI energy [J],
% and the two separately, as the solver returns them.
problem = make_problem(g, m0, dmi, dmi_bulk, pbc, 0, p);
problem = problem.setMicroMagSolver('Dynamic');
problem.gamma = 0;
problem = problem.setTime( linspace(0, 1e-15, 2) );
problem = problem.setHext( @(t) zeros(numel(t), 3), linspace(0, 1e-15, 2) );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
H = reshape(solution.H_exc(1, :, 1, :), [], 3);
Ex = solution.E(1, 1, 1);
Ed = solution.E(1, 1, 5);
E = Ex + Ed;
end


function [ma, mb] = random_states(n, seed)
rng(seed);
ma = randn(n, 3); ma = ma ./ vecnorm(ma, 2, 2);
mb = randn(n, 3); mb = mb ./ vecnorm(mb, 2, 2);
end


function [m, H, w] = smooth_state(cen, Lx, Ly, p)
% Periodic state with one Neel turn along x; m, the continuum DMI field and energy density.
kx = 2 * pi / Lx; ky = 2 * pi / Ly;
x = cen(:, 1); y = cen(:, 2);
th = kx * x + 0.5 * sin(kx * x) .* cos(ky * y);
ph = 0.4 * cos(kx * x) + 0.7 * sin(ky * y);
dth = [kx + 0.5 * kx * cos(kx * x) .* cos(ky * y), -0.5 * ky * sin(kx * x) .* sin(ky * y)];
dph = [-0.4 * kx * sin(kx * x), 0.7 * ky * cos(ky * y)];
m = [sin(th) .* cos(ph), sin(th) .* sin(ph), cos(th)];
dmx = cos(th) .* cos(ph) .* dth - sin(th) .* sin(ph) .* dph;
dmy = cos(th) .* sin(ph) .* dth + sin(th) .* cos(ph) .* dph;
dmz = -sin(th) .* dth;
H = 2 * p.D / (p.mu0 * p.Ms) * [dmz(:, 1), dmz(:, 2), -dmx(:, 1) - dmy(:, 2)];
w = p.D * (m(:, 3) .* (dmx(:, 1) + dmy(:, 2)) - m(:, 1) .* dmz(:, 1) - m(:, 2) .* dmz(:, 2));
end


function [m, curl] = helical_state(cen, L)
% Periodic state in a box L with one helical turn along x; m and curl m (central differences of
% the analytical state).
k = 2 * pi ./ L;
e = 1e-5 * min(L);
d = cell(1, 3);                             % d{a}(:, c) = d m_c / d x_a
for a = 1:3
    s = zeros(1, 3);
    s(a) = e;
    d{a} = (helix(cen + s, k) - helix(cen - s, k)) / (2 * e);
end
curl = [d{2}(:, 3) - d{3}(:, 2), d{3}(:, 1) - d{1}(:, 3), d{1}(:, 2) - d{2}(:, 1)];
m = helix(cen, k);
end


function v = helix(r, k)
x = k(1) * r(:, 1); y = k(2) * r(:, 2); z = k(3) * r(:, 3);
ph = x + 0.4 * sin(y) + 0.3 * cos(z);
th = pi / 2 + 0.4 * sin(x) .* cos(z) + 0.3 * sin(y);
v = [cos(th), sin(th) .* cos(ph), sin(th) .* sin(ph)];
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


function g = kuhn_box(nx, ny, nz, Lx, Ly, Lz, jitter)
% Boxes split into six tetrahedra; jitter moves the inner nodes by that fraction of the box.
% Nodes 3 x M, 1-based connectivity 4 x N.
res = [nx, ny, nz];
L = [Lx, Ly, Lz];
h = L ./ res;
[I, J, K] = ndgrid(0:nx, 0:ny, 0:nz);
nodes = [I(:) * h(1), J(:) * h(2), K(:) * h(3)];
nid = reshape(1:size(nodes, 1), res + 1);
% the six orders in which a path from one corner of a box to the opposite one takes its steps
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
if jitter > 0
    rng(1);
    % an axis with one layer of boxes has no inner nodes: its coordinate is left alone and the
    % nodes are moved within the layer (the top and bottom surfaces stay flat)
    act = res > 1;
    inner = all(((nodes > 1e-3 * h) & (nodes < L - 1e-3 * h)) | ~act, 2);
    nodes(inner, :) = nodes(inner, :) + (2 * rand(nnz(inner), 3) - 1) * jitter .* h .* act;
end
nodes = nodes';
g = struct('type', 'tet', 'nodes', nodes, 'elements', elements);
P = reshape(nodes(:, elements), 3, 4, []);
g.cen = squeeze(mean(P, 2))';
v1 = squeeze(P(:, 2, :) - P(:, 1, :));
v2 = squeeze(P(:, 3, :) - P(:, 1, :));
v3 = squeeze(P(:, 4, :) - P(:, 1, :));
g.vol = abs(dot(v1, cross(v2, v3, 1), 1))' / 6;
end


function c = make_check(name, value, limit, below)
% A check passes when value < limit, or with below = false when value > limit.
if nargin < 4
    below = true;
end
if below
    ok = value < limit;
else
    ok = value > limit;
end
c = struct('check', name, 'value', value, 'limit', limit, 'passed', isfinite(value) && ok);
end
