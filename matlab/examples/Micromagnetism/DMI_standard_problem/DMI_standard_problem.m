function checks = DMI_standard_problem(options)
%DMI_STANDARD_PROBLEM
% Standard problems for the Dzyaloshinskii-Moriya interaction. This is the MATLAB counterpart of
% python/examples/micromagnetism/DMI_standard_problem/dmi_standard_problem.py and runs the same
% problems with the same checks and acceptance limits.
%
% D. Cortes-Ortuno et al., "Proposal for a micromagnetic standard problem for materials with
% Dzyaloshinskii-Moriya interaction", New J. Phys. 20, 113015 (2018), arXiv:1803.11174. Material of
% the wire and the disk: A = 13 pJ/m, D = 3 mJ/m^2, Ms = 0.86 MA/m, Ku = 0.4 MJ/m^3 along z, no
% applied field. The three static problems are without the demagnetizing field, as in the paper.
% The values the paper reports for the theory and for OOMMF, Fidimag and mumax3 are tabulated in
% documentation/examples_mumag_validation/Validation_DMI_standard_problem and read from there.
%
% Sign convention. The paper writes the interfacial energy density as D (m.grad mz - mz div m);
% MagTense (dmi_D) uses D [mz div m - m.grad mz], as mumax3 does. The two differ in the sign of D,
% so the paper's interfacial D = +3 mJ/m^2 is dmi_D = -3 mJ/m^2 here. The bulk energy density is
% D m . curl m in the paper, in mumax3 and here (dmi_D_bulk).
%
%   1D wire      100 x 1 x 1 nm wire along x, 1 nm cells: the magnetization tilts at the two ends.
%                Reference: the boundary value problem of the paper (its Eq. 11),
%                    theta'' = sin(theta) cos(theta) / Delta^2,  theta' = +-1/xi at x = 0 and x = L,
%                Delta = sqrt(A/K), xi = 2A/D. Interfacial: upper sign, m = (sin theta, 0, cos theta).
%                Bulk: lower sign, m = (0, sin theta, cos theta). The wire is periodic along y, and
%                with the bulk DMI along z as well: a wire one cell wide would otherwise also carry
%                the DMI boundary condition of its side faces.
%   2D disk      disk of radius 50 nm: an isolated skyrmion, relaxed from a skyrmion-like state
%                with the energy minimizer. Neel wall with the interfacial DMI, Bloch wall with
%                the bulk DMI (periodic along z), same m_z profile. The skyrmion radius r_sk
%                (mz = 0) against the paper: 22.03 nm (theory), 21.87 nm (OOMMF, Fidimag), 22.1 nm
%                (mumax3). Meshes: tetrahedra that follow the circular edge, and prisms.
%   3D cylinder  FeGe cylinder, radius 90 nm, thickness 20 nm, A = 8.78 pJ/m, D = 1.58 mJ/m^2 (bulk),
%                Ms = 0.384 MA/m, 0.4 T along z, free surfaces all round: a Bloch skyrmion whose
%                wall twists towards the top and bottom surfaces. The paper gives r_sk at z = 0 as
%                14.9 nm (Fidimag) and 15.9 nm (mumax3), both with 3 x 3 x 2 nm cells, as used here.
%   spin waves   stripe 2000 x 200 x 1 nm on a uniform grid (2 x 5 x 1 nm cells), interfacial DMI,
%                0.4 T along y, alpha = 0.01: dispersion f(k) of the waves running along x,
%                f(k) = gamma/(2 pi) [ sqrt(a (a + Ms)) - D* k ], a = H + J k^2, J = 2A/(mu0 Ms),
%                D* = 2D/(mu0 Ms) (D in the convention of dmi_D, magnetization along +y). Two
%                differences from the paper: the dipolar field is replaced by its thin-film limit,
%                an easy-plane anisotropy -mu0 Ms^2/2 along z, and the formula above is the
%                dispersion of that model; and the waves are excited by tilting the magnetization
%                of the two central columns of cells at t = 0 instead of by a field pulse there,
%                with undamped ends. m_z along the middle of the stripe is saved every 2 ps for
%                2 ns and Fourier transformed in x and t with a Hanning window in t; the minimum
%                of f(k) is taken from a fourth order fit of the peak positions. The minima the
%                paper reports, with the dipolar field, are shown for comparison.
%
% Syntax:
%   DMI_standard_problem()                       runs the four problems and shows the figures
%   checks = DMI_standard_problem('ShowTheResult', false, 'use_CUDA', true)
%
% Options:
%   ShowTheResult : logical, default true - show the figures
%   use_CUDA      : logical, default true - run on the GPU (needs the CUDA build of the MEX file)
%
% Returns a struct array of checks with the fields 'check', 'value', 'limit' and 'passed'. A check
% passes when value < limit, or when value > limit for the ones made with below = false.

arguments
    options.ShowTheResult {mustBeNumericOrLogical} = true;
    options.use_CUDA {mustBeNumericOrLogical} = true;
end

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', 'MEX_files'));
addpath(fullfile(here, '..', '..', '..', 'util'));
validation = fullfile(here, '..', '..', '..', '..', 'documentation', 'examples_mumag_validation', ...
                      'Validation_DMI_standard_problem');
% The values of the paper: r_sk of the disk (theory, OOMMF/Fidimag, mumax3), r_sk of the cylinder
% (Fidimag, mumax3) [m], and the minimum of f(k) (rows theory, Fidimag, OOMMF, mumax3; columns
% k [1/m], f [Hz])
r_disk = load(fullfile(validation, 'disk_skyrmion_radius.txt'));
r_cyl = load(fullfile(validation, 'cylinder_skyrmion_radius.txt'));
waves = load(fullfile(validation, 'spin_wave_minimum.txt'));

mu0 = 4e-7 * pi;
sp = struct('A', 13e-12, 'D', 3.0e-3, 'Ms', 0.86e6, 'K', 0.4e6, 'use_CUDA', options.use_CUDA, 'mu0', mu0);
fege = struct('A', 8.78e-12, 'D', 1.58e-3, 'Ms', 0.384e6, 'K', 0, 'use_CUDA', options.use_CUDA, 'mu0', mu0);
dmi_magtense = -sp.D;                       % interfacial, see 'Sign convention' above
R_disk = 50e-9;
R_cyl = 90e-9;
T_cyl = 20e-9;
checks = struct('check', {}, 'value', {}, 'limit', {}, 'passed', {});
results = struct();
xyz = 'xyz';

%% 1D wire
kinds = {'interfacial', 'bulk'};
results.wire = struct('kind', {}, 'c', {}, 'x', {}, 'M', {}, 'Mref', {});
for b = 1:2
    bulk = b == 2;
    c = b;                                  % the component that tilts: x, then y
    fprintf('1D wire, 100 x 1 x 1 nm, 1 nm cells, %s DMI\n', kinds{b});
    [cen, M, Mref] = run_wire(bulk, sp, dmi_magtense);
    row = abs(cen(:, 2) - min(cen(:, 2))) < 1e-12 & abs(cen(:, 3) - min(cen(:, 3))) < 1e-12;
    results.wire(b) = struct('kind', kinds{b}, 'c', c, 'x', cen(row, 1), 'M', M(row, :), 'Mref', Mref(row, :));
    et = mean(abs(M(row, c) - Mref(row, c))) / mean(abs(Mref(row, c)));
    ez = mean(abs(M(row, 3) - Mref(row, 3)) ./ abs(Mref(row, 3)));
    [~, i0] = min(cen(:, 1));
    fprintf('  m_%s at the first cell: %+.4f (reference %+.4f)\n', xyz(c), M(i0, c), Mref(i0, c));
    name = ['wire, ' kinds{b}];
    checks(end+1) = make_check(sprintf('%s: mean |m_%s - reference| / mean |m_%s|', name, xyz(c), xyz(c)), et, 0.04); %#ok<*AGROW>
    checks(end+1) = make_check([name ': mean relative error of m_z'], ez, 0.003);
    checks(end+1) = make_check(sprintf('%s: max |m_%s|', name, xyz(3 - c)), max(abs(M(:, 3 - c))), 1e-6);
    checks(end+1) = make_check(sprintf('%s: m_%s has the sign of the reference at x = 0', name, xyz(c)), ...
                               M(i0, c) * Mref(i0, c), 0.0, false);
end

%% 2D disk
ref = r_disk(1);
nzs = [1, 4];
results.disk = struct('label', {}, 'cen', {}, 'M', {}, 'rsk', {});
for b = 1:2
    bulk = b == 2;
    nz = nzs(b);
    fprintf('2D disk, radius 50 nm, %s DMI: skyrmion radius\n', kinds{b});
    meshes = {'tetrahedra, h = 2 nm', disk_tets(2e-9, R_disk, 2e-9 * nz, nz); ...
              'prisms, h = 2 nm', disk_prisms(2e-9, R_disk, 2e-9 * nz, nz)};
    for q = 1:2
        g = meshes{q, 2};
        m0 = skyrmion_start(g.cen, 20e-9, 6e-9, bulk);
        if bulk
            M = relax(g, m0, 0, sp.D, [0 0 1], sp, [0 0 0]);
        else
            M = relax(g, m0, dmi_magtense, 0, [0 0 0], sp, [0 0 0]);
        end
        [mr, mphi] = polar_components(g.cen, M);
        rsk = skyrmion_radius(g.cen, M, inf);
        rc = hypot(g.cen(:, 1), g.cen(:, 2));
        results.disk(end+1) = struct('label', sprintf('%s, %s', kinds{b}, meshes{q, 1}), 'cen', g.cen, 'M', M, 'rsk', rsk);
        fprintf('  %s: %d cells, r_sk = %.2f nm (paper: theory %.2f, OOMMF/Fidimag %.2f, mumax3 %.2f)\n', ...
                meshes{q, 1}, size(g.cen, 1), rsk * 1e9, r_disk * 1e9);
        name = sprintf('disk, %s, %s', kinds{b}, meshes{q, 1});
        checks(end+1) = make_check(sprintf('%s: |r_sk - %.2f nm| / %.2f nm', name, ref * 1e9, ref * 1e9), abs(rsk - ref) / ref, 0.02);
        [~, ic] = min(rc);
        checks(end+1) = make_check([name ': m_z at the centre'], M(ic, 3), -0.95);
        ring = abs(rc - rsk) < 2e-9;
        if bulk
            checks(end+1) = make_check([name ': mean |m_phi| at r_sk (Bloch wall)'], mean(abs(mphi(ring))), 0.95, false);
            % away from the edge: the steps of the prism mesh are not tangential, and the cells
            % on them get a radial component from the boundary condition (0.09 here)
            checks(end+1) = make_check([name ': max |m_r| for r < 45 nm'], max(abs(mr(rc < 45e-9))), 0.02);
        else
            checks(end+1) = make_check([name ': mean |m_r| at r_sk (Neel wall)'], mean(abs(mr(ring))), 0.95, false);
        end
    end
end

%% 3D cylinder
fprintf('3D cylinder, FeGe, radius 90 nm, thickness 20 nm, 0.4 T along z, bulk DMI\n');
g = disk_prisms(3e-9, R_cyl, T_cyl, 10);
g.cen(:, 3) = g.cen(:, 3) - T_cyl / 2;
M = relax(g, skyrmion_start(g.cen, 15e-9, 6e-9, true), 0, fege.D, [0 0 0], fege, [0, 0, 0.4 / mu0]);
[mr, mphi] = polar_components(g.cen, M);
rc = hypot(g.cen(:, 1), g.cen(:, 2));
z = g.cen(:, 3);
mid = abs(z) < 1.5e-9;
top = z > T_cyl / 2 - 2.5e-9;
bot = z < -T_cyl / 2 + 2.5e-9;
rmid = skyrmion_radius(g.cen(mid, :), M(mid, :), 0.5 * R_cyl);
rtop = skyrmion_radius(g.cen(top, :), M(top, :), 0.5 * R_cyl);
results.cylinder = struct('cen', g.cen, 'M', M, 'mr', mr, 'rmid', rmid, 'mid', mid, 'top', top, 'bot', bot, 'R', R_cyl);
fprintf('  prisms 3 x 3 x 2 nm: %d cells, r_sk = %.2f nm at z = 0, %.2f nm in the top layer (paper, z = 0: Fidimag %.1f, mumax3 %.1f)\n', ...
        size(g.cen, 1), rmid * 1e9, rtop * 1e9, r_cyl * 1e9);
lo = min(r_cyl);
hi = max(r_cyl);
checks(end+1) = make_check('cylinder: r_sk at z = 0 above the Fidimag value - 0.5 nm [nm]', rmid * 1e9, lo * 1e9 - 0.5, false);
checks(end+1) = make_check('cylinder: r_sk at z = 0 below the mumax3 value + 0.5 nm [nm]', rmid * 1e9, hi * 1e9 + 0.5);
checks(end+1) = make_check('cylinder: r_sk(z = 0) - r_sk(top layer) [nm], positive', (rmid - rtop) * 1e9, 0.0, false);
checks(end+1) = make_check('cylinder: r_sk(z = 0) - r_sk(top layer) [nm], small', (rmid - rtop) * 1e9, 1.0);
ring = abs(rc - rmid) < 3e-9;
checks(end+1) = make_check('cylinder: mean |m_phi| at r_sk, z = 0 (Bloch wall)', mean(abs(mphi(ring & mid))), 0.9, false);
% the two layers next to the mid plane, z = -1 and +1 nm, twist by the same small amount in
% opposite senses
checks(end+1) = make_check('cylinder: |mean m_r| at r_sk over the two mid layers', abs(mean(mr(ring & mid))), 0.01);
checks(end+1) = make_check('cylinder: mean |m_r| at r_sk in the two mid layers', mean(abs(mr(ring & mid))), 0.1);
checks(end+1) = make_check('cylinder: m_r at r_sk, top times bottom layer (opposite twist)', ...
                           mean(mr(ring & top)) * mean(mr(ring & bot)), -1e-3);
[~, ic] = min(rc + 1e3 * abs(z));
checks(end+1) = make_check('cylinder: m_z at the centre, z = 0', M(ic, 3), -0.95);

%% Spin waves
fprintf('Spin waves in a stripe 2000 x 200 x 1 nm, uniform grid, interfacial DMI, 0.4 T along y\n');
gam = 2.21e5;
B_stripe = 0.4;
theory = @(k) stripe_theory(k, dmi_magtense, sp, B_stripe, gam);
[k, fpk, f_axis, S] = run_stripe(sp, dmi_magtense, B_stripe, gam);
kt = linspace(-0.3e9, 0.3e9, 60001);
[f0, i0] = min(theory(kt));
k0 = kt(i0);
near = abs(k - k0) < 0.06e9;
c = polyfit(k(near) * 1e-9, fpk(near) * 1e-9, 4);
kf = linspace(min(k(near)), max(k(near)), 4001) * 1e-9;
pf = polyval(c, kf);
[fs, is] = min(pf);
ks = kf(is) * 1e9;
fs = fs * 1e9;
results.stripe = struct('k', k, 'fpk', fpk, 'f', f_axis, 'S', S, 'ks', ks, 'fs', fs, 'theory', theory);
fprintf('  minimum of f(k): k = %.4f /nm, f = %.2f GHz; thin-film formula %.4f /nm, %.2f GHz\n', ...
        ks * 1e-9, fs * 1e-9, k0 * 1e-9, f0 * 1e-9);
wave_names = {'theory', 'Fidimag', 'OOMMF', 'mumax3'};
for i = 1:size(waves, 1)
    fprintf('  paper, with the dipolar field, %s: %.4f /nm, %.2f GHz\n', wave_names{i}, waves(i, 1) * 1e-9, waves(i, 2) * 1e-9);
end
checks(end+1) = make_check('stripe: |k_min - formula| / |k_min|', abs(ks - k0) / abs(k0), 0.04);
checks(end+1) = make_check('stripe: |f_min - formula| / f_min', abs(fs - f0) / f0, 0.04);
[~, ip] = min(abs(k - 0.1e9));
[~, im] = min(abs(k + 0.1e9));
asym = fpk(ip) - fpk(im);
asym_t = theory(k(ip)) - theory(k(im));
fprintf('  f(+0.1 /nm) - f(-0.1 /nm) = %.2f GHz, formula %.2f GHz\n', asym * 1e-9, asym_t * 1e-9);
checks(end+1) = make_check('stripe: asymmetry f(+0.1 /nm) - f(-0.1 /nm) against the formula, relative', ...
                           abs(asym / asym_t - 1), 0.04);
band = abs(k) < 0.12e9;
checks(end+1) = make_check('stripe: mean |f - formula| for |k| < 0.12 /nm [GHz]', ...
                           mean(abs(fpk(band) - theory(k(band)))) * 1e-9, 0.75);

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

if options.ShowTheResult
    plot_results(results, r_disk, r_cyl, waves, wave_names);
end

if nargout == 0
    if all([checks.passed])
        disp('DMI_standard_problem PASSED')
    else
        disp('DMI_standard_problem FAILED')
    end
    clear checks
end
end


function plot_results(results, r_disk, r_cyl, waves, wave_names)
% The four figures: the wire against Eq. (11), the disk, the cylinder and the spin-wave spectrum.

% 1D wire
figure('Name', 'DMI standard problem: 1D wire');
tiledlayout(1, 2);
for b = 1:numel(results.wire)
    w = results.wire(b);
    nexttile;
    hold on
    comp = 'xyz';
    plot(w.x * 1e9, w.Mref(:, w.c), 'k-', 'DisplayName', sprintf('m_%s, Eq. (11)', comp(w.c)));
    plot(w.x * 1e9, w.Mref(:, 3), 'k--', 'DisplayName', 'm_z, Eq. (11)');
    plot(w.x * 1e9, w.M(:, w.c), 'o', 'MarkerSize', 3, 'DisplayName', sprintf('m_%s, MagTense', comp(w.c)));
    plot(w.x * 1e9, w.M(:, 3), 's', 'MarkerSize', 3, 'DisplayName', 'm_z, MagTense');
    hold off
    grid on
    xlabel('x [nm]');
    ylabel('m');
    title(sprintf('1D wire, %s DMI', w.kind));
    legend('Location', 'best');
end

% 2D disk: m_z map of the first run, m_z(r) of all four
figure('Name', 'DMI standard problem: 2D disk');
tiledlayout(1, 2);
nexttile;
d = results.disk(1);
scatter(d.cen(:, 1) * 1e9, d.cen(:, 2) * 1e9, 8, d.M(:, 3), 'filled');
hold on
q = 1:7:size(d.cen, 1);
quiver(d.cen(q, 1) * 1e9, d.cen(q, 2) * 1e9, d.M(q, 1), d.M(q, 2), 0.6, 'k');
th = linspace(0, 2 * pi, 200);
plot(d.rsk * 1e9 * cos(th), d.rsk * 1e9 * sin(th), 'k--');
hold off
axis equal tight
colormap(gca, redblue());
clim([-1, 1]);
colorbar;
xlabel('x [nm]');
ylabel('y [nm]');
title(['Disk, ' d.label]);
nexttile;
hold on
for i = 1:numel(results.disk)
    d = results.disk(i);
    r = hypot(d.cen(:, 1), d.cen(:, 2));
    [r, o] = sort(r);
    plot(r * 1e9, d.M(o, 3), '.', 'MarkerSize', 4, 'DisplayName', sprintf('%s: r_{sk} = %.2f nm', d.label, d.rsk * 1e9));
end
for v = r_disk
    xline(v * 1e9, ':k', 'HandleVisibility', 'off');
end
yline(0, 'k', 'HandleVisibility', 'off');
hold off
grid on
xlabel('r [nm]');
ylabel('m_z');
title(sprintf('Skyrmion profile; dotted: r_{sk} of the paper (%.2f, %.2f, %.2f nm)', r_disk * 1e9), 'FontSize', 9);
legend('Location', 'southeast', 'FontSize', 7);

% 3D cylinder
cy = results.cylinder;
r = hypot(cy.cen(:, 1), cy.cen(:, 2));
figure('Name', 'DMI standard problem: 3D cylinder');
tiledlayout(1, 2);
sels = {cy.mid, cy.top, cy.bot};
names = {'mid plane', 'top layer', 'bottom layer'};
ax1 = nexttile;
hold on
ax2 = nexttile;
hold on
for i = 1:3
    [rs, o] = sort(r(sels{i}));
    Ms = cy.M(sels{i}, :);
    mrs = cy.mr(sels{i});
    plot(ax1, rs * 1e9, Ms(o, 3), '.', 'MarkerSize', 4, 'DisplayName', names{i});
    plot(ax2, rs * 1e9, mrs(o), '.', 'MarkerSize', 4, 'DisplayName', names{i});
end
for v = r_cyl
    xline(ax1, v * 1e9, ':k', 'HandleVisibility', 'off');
end
hold(ax1, 'off');
hold(ax2, 'off');
xlim(ax1, [0, cy.R * 1e9]);
xlim(ax2, [0, cy.R * 1e9]);
grid(ax1, 'on');
grid(ax2, 'on');
xlabel(ax1, 'r [nm]');
xlabel(ax2, 'r [nm]');
ylabel(ax1, 'm_z');
ylabel(ax2, 'm_r');
title(ax1, sprintf('FeGe cylinder: r_{sk} = %.2f nm at z = 0; dotted: Fidimag, mumax3', cy.rmid * 1e9), 'FontSize', 9);
title(ax2, 'Radial component: opposite twist at top and bottom', 'FontSize', 9);
legend(ax1, 'Location', 'southeast');

% Spin waves
st = results.stripe;
figure('Name', 'DMI standard problem: spin waves');
sel = st.f < 60e9;
imagesc(st.k * 1e-9, st.f(sel) * 1e-9, log10(st.S(sel, :) + 1e-12 * max(st.S(:))));
set(gca, 'YDir', 'normal');
colormap(gca, hot);
top = log10(max(st.S(sel, :), [], 'all'));
clim([top - 4, top]);
hold on
kk = linspace(-0.3e9, 0.3e9, 601);
plot(kk * 1e-9, st.theory(kk) * 1e-9, 'c-', 'DisplayName', 'thin-film formula');
plot(st.k * 1e-9, st.fpk * 1e-9, 'k.', 'MarkerSize', 6, 'DisplayName', 'MagTense, peak');
plot(st.ks * 1e-9, st.fs * 1e-9, 'kp', 'MarkerSize', 14, 'MarkerFaceColor', 'w', ...
     'DisplayName', sprintf('MagTense minimum (%.3f /nm, %.2f GHz)', st.ks * 1e-9, st.fs * 1e-9));
markers = 'os^d';
for i = 1:size(waves, 1)
    plot(waves(i, 1) * 1e-9, waves(i, 2) * 1e-9, markers(i), 'Color', 'g', 'MarkerSize', 7, ...
         'DisplayName', ['paper, ' wave_names{i}]);
end
hold off
xlim([-0.3, 0.3]);
ylim([0, 60]);
xlabel('k [1/nm]');
ylabel('f [GHz]');
title('Spin waves in the stripe, interfacial DMI');
legend('Location', 'north', 'FontSize', 7);
end


function c = redblue()
% A blue-white-red colour map for m_z
n = 128;
up = linspace(0, 1, n)';
c = [[up, up, ones(n, 1)]; [ones(n, 1), flipud(up), flipud(up)]];
end


function problem = make_problem(g, m0, dmi, dmi_bulk, pbc, mat)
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
problem = problem.setUseCuda(mat.use_CUDA);
problem = problem.setUseCVODE(false);
problem = problem.setUseDemag(false);
problem.alpha = 4000;
problem.gamma = 2.21e5;
problem.Ms = mat.Ms * ones(n, 1);
problem.A0 = mat.A * ones(n, 1);
problem.K0 = mat.K * ones(n, 1);
problem.u_ea = repmat([0, 0, 1], n, 1);
problem.m0 = m0 ./ vecnorm(m0, 2, 2);
problem.exchPBC = int32(pbc);
problem.dmi_D = dmi;
problem.dmi_D_bulk = dmi_bulk;
problem.ReturnHall = int32(1);
end


function M = relax(g, m0, dmi, dmi_bulk, pbc, mat, H)
% The state relaxed by the energy minimizer in the constant applied field H.
problem = make_problem(g, m0, dmi, dmi_bulk, pbc, mat);
problem = problem.setMicroMagSolver('Explicit');
problem = problem.setTime( linspace(0, 1e-9, 2) );
problem = problem.setHext( @(t) repmat(H, numel(t), 1), 0 );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
M = reshape(solution.M(end, :, end, :), [], 3);
end


function th = wire_reference(x, L, bulk, sp)
% theta(x) of the paper's Eq. (11), in units of Delta so that the solver works with numbers of
% order one.
delta = sqrt(sp.A / sp.K);
xi = 2 * sp.A / sp.D;
sgn = 1 - 2 * bulk;
s = linspace(0, L / delta, 2001);
th0 = sgn * asin(delta / xi);
guess = @(q) [-th0 * exp(-q) + th0 * exp(-(L / delta - q)); th0 * (exp(-q) + exp(-(L / delta - q)))];
rhs = @(~, y) [y(2); sin(y(1)) * cos(y(1))];
bc = @(ya, yb) [ya(2) - sgn * delta / xi; yb(2) - sgn * delta / xi];
opts = bvpset('RelTol', 1e-9, 'AbsTol', 1e-11, 'NMax', 200000);
sol = bvp4c(rhs, bc, bvpinit(s, guess), opts);
y = deval(sol, x(:)' / delta);
th = y(1, :)';
end


function [cen, M, Mref] = run_wire(bulk, sp, dmi_magtense)
% The cell centres, the relaxed m and the reference m; the tilt is along x with the interfacial
% and along y with the bulk DMI.
L = 100e-9;
n = 100;
h = L / n;
if bulk
    g = box_grid(n, 4, 4, L, 4 * h, 4 * h);
    M = relax(g, repmat([0, 0, 1], size(g.cen, 1), 1), 0, sp.D, [0 1 1], sp, [0 0 0]);
else
    g = box_grid(n, 4, 1, L, 4 * h, 1e-9);
    M = relax(g, repmat([0, 0, 1], size(g.cen, 1), 1), dmi_magtense, 0, [0 1 0], sp, [0 0 0]);
end
cen = g.cen;
th = wire_reference(cen(:, 1), L, bulk, sp);
if bulk
    Mref = [0 * th, sin(th), cos(th)];
else
    Mref = [sin(th), 0 * th, cos(th)];
end
end


function g = disk_tets(h, R, t, nz)
% nz layers of tetrahedra on a disk: rings of points, Delaunay triangles, every wedge split into
% three tetrahedra (diagonals from the lower to the higher node number, so that the split is
% conforming).
pts = [0, 0];
nr = round(R / h);
for k = 1:nr
    rk = R * k / nr;
    nphi = round(2 * pi * rk / h);
    phi = 2 * pi * ((0:nphi-1)' + 0.5 * mod(k, 2)) / nphi;
    pts = [pts; rk * cos(phi), rk * sin(phi)];
end
tri = sort(delaunay(pts(:, 1), pts(:, 2)), 2);
npt = size(pts, 1);
nodes = zeros(npt * (nz + 1), 3);
for l = 0:nz
    nodes(l * npt + (1:npt), :) = [pts, repmat(t * l / nz, npt, 1)];
end
elements = zeros(0, 4);
for l = 0:nz-1
    a = tri + l * npt;
    b = tri + (l + 1) * npt;
    elements = [elements; a(:, 1), a(:, 2), a(:, 3), b(:, 3); ...
                          a(:, 1), a(:, 2), b(:, 2), b(:, 3); ...
                          a(:, 1), b(:, 1), b(:, 2), b(:, 3)];
end
g = tet_grid(nodes', elements');
end


function g = disk_prisms(h, R, t, nz)
n = round(2 * R / h);
g = box_grid(n, n, nz, 2 * R, 2 * R, t);
g.cen = g.cen - [R, R, 0];
keep = hypot(g.cen(:, 1), g.cen(:, 2)) < R;
g.cen = g.cen(keep, :);
g.abc = g.abc(keep, :);
g.vol = g.vol(keep);
end


function r0 = skyrmion_radius(cen, M, rmax)
% Radius where mz = 0, from a cubic fit of mz(r) over the cells near the crossing (in nm, so that
% the fit is well conditioned).
r = hypot(cen(:, 1), cen(:, 2)) * 1e9;
near = abs(M(:, 3)) < 0.5 & r < rmax * 1e9;
c = polyfit(r(near), M(near, 3), 3);
rt = roots(c);
rt = real(rt(abs(imag(rt)) < 1e-9 * max(1, abs(real(rt)))));
[~, i] = min(abs(rt - median(r(near))));
r0 = rt(i) * 1e-9;
end


function m0 = skyrmion_start(cen, r0, w, bulk)
% Skyrmion-like state, core down, radius r0, wall width w. The wall has the sense of rotation that
% the DMI selects (a start of the other sense unwinds to the uniform state): pointing inwards for
% the interfacial DMI, counterclockwise seen from +z for the bulk DMI.
r = hypot(cen(:, 1), cen(:, 2));
phi = atan2(cen(:, 2), cen(:, 1));
th = pi - 2 * atan(sinh(r / w) / sinh(r0 / w));
if bulk
    m0 = [-sin(th) .* sin(phi), sin(th) .* cos(phi), cos(th)];
else
    m0 = [-sin(th) .* cos(phi), -sin(th) .* sin(phi), cos(th)];
end
end


function [mr, mphi] = polar_components(cen, M)
phi = atan2(cen(:, 2), cen(:, 1));
mr = M(:, 1) .* cos(phi) + M(:, 2) .* sin(phi);
mphi = -M(:, 1) .* sin(phi) + M(:, 2) .* cos(phi);
end


function f = stripe_theory(k, dmi, sp, B, gam)
% f(k) [Hz] of the stripe with the dipolar field in the thin-film limit; dmi as dmi_D.
J = 2 * sp.A / (sp.mu0 * sp.Ms);
Ds = 2 * dmi / (sp.mu0 * sp.Ms);
H = B / sp.mu0;
a = H + J * k.^2;
f = gam / (2 * pi) * (sqrt(a .* (a + sp.Ms)) - Ds * k);
end


function [k, fpk, f_axis, S] = run_stripe(sp, dmi, B, gam)
% k [1/m] and the frequency [Hz] of the strongest peak of the spectrum at each k, for the waves
% exp(i (k x - 2 pi f t)), f > 0, and the spectrum itself (rows: the frequencies f_axis > 0,
% increasing; columns: k, increasing).
nx = 1000; ny = 40; t_end = 2e-9; nt = 1000;
L = 2000e-9; W = 200e-9;
g = uniform_grid(nx, ny, 1, L, W, 1e-9);
cen = g.cen;
n = size(cen, 1);
mat = sp;
mat.K = -0.5 * sp.mu0 * sp.Ms^2;
H = [0, B / sp.mu0, 0];
M0 = relax(g, repmat([0, 1, 0], n, 1), dmi, 0, [0 0 0], mat, H);

m1 = M0;
col = abs(cen(:, 1) - L / 2) < 1.01 * L / nx;
m1(col, 3) = m1(col, 3) + 0.05;
problem = make_problem(g, m1, dmi, 0, [0 0 0], mat);
problem = problem.setMicroMagSolver('Dynamic');
problem.alpha = 0.01 * gam;
problem.ReturnHall = int32(0);
problem = problem.setTime( linspace(0, t_end, nt) );
problem = problem.setHext( @(t) repmat(H, numel(t), 1), linspace(0, t_end, 2) );
solution = problem.MagTenseLandauLifshitzSolver_mex( struct(problem), struct() );
t = solution.t(:);

[~, ic] = min(abs(cen(:, 2) - W / 2));
row = find(abs(cen(:, 2) - cen(ic, 2)) < 1e-12);
[~, o] = sort(cen(row, 1));
row = row(o);
s = reshape(solution.M(:, row, end, 3), numel(t), numel(row)) - M0(row, 3)';
clear solution
win = 0.5 - 0.5 * cos(2 * pi * (0:numel(t)-1)' / (numel(t) - 1));      % Hanning
S = abs(fft2(s .* win));
fq = fft_frequencies(numel(t), t(2) - t(1));
k = 2 * pi * fft_frequencies(numel(row), L / nx);
% fft2 transforms with exp(-i 2 pi (fq t + q x)): the wave exp(i (k x - 2 pi f t)) is at fq = -f, q = k
neg = fq < 0;
fneg = fq(neg);
[~, imax] = max(S(neg, :), [], 1);
fpk = -fneg(imax);
[k, o] = sort(k);
fpk = fpk(o);
k = k(:)';
fpk = fpk(:)';
[f_axis, of] = sort(-fneg);
S = S(neg, :);
S = S(of, o);
end


function f = fft_frequencies(n, d)
% The frequencies of the discrete Fourier transform of n samples spaced by d, in its order.
f = [0:ceil(n / 2) - 1, -floor(n / 2):-1] / (n * d);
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


function g = tet_grid(nodes, elements)
% Tetrahedral grid from nodes (3 x M) and 1-based connectivity (4 x N), with centres and volumes.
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
