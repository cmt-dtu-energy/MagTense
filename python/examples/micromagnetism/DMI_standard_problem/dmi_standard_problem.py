"""Standard problems for the Dzyaloshinskii-Moriya interaction.

D. Cortes-Ortuno et al., "Proposal for a micromagnetic standard problem for materials with
Dzyaloshinskii-Moriya interaction", New J. Phys. 20, 113015 (2018), arXiv:1803.11174. Material of
the wire and the disk: A = 13 pJ/m, D = 3 mJ/m^2, Ms = 0.86 MA/m, Ku = 0.4 MJ/m^3 along z, no
applied field. The three static problems are without the demagnetizing field, as in the paper.
The values the paper reports for the theory and for OOMMF, Fidimag and mumax3 are tabulated in
documentation/examples_mumag_validation/Validation_DMI_standard_problem and read from there.

Sign convention. The paper writes the interfacial energy density as D (m.grad mz - mz div m);
MagTense (dmi_D) uses D [mz div m - m.grad mz], as mumax3 does. The two differ in the sign of D,
so the paper's interfacial D = +3 mJ/m^2 is dmi_D = -3 mJ/m^2 here, and that is what is run. The
bulk energy density is D m . curl m in the paper, in mumax3 and here (dmi_D_bulk).

  1D wire      100 x 1 x 1 nm wire along x, 1 nm cells: the magnetization tilts at the two ends.
               Reference: the boundary value problem of the paper (its Eq. 11),
                   theta'' = sin(theta) cos(theta) / Delta^2,  theta' = +-1/xi at x = 0 and x = L,
               Delta = sqrt(A/K), xi = 2A/D, solved here with scipy. Interfacial: upper sign,
               m = (sin theta, 0, cos theta). Bulk: lower sign, m = (0, sin theta, cos theta).
               The wire is periodic along y: with free side faces a wire one cell wide also
               carries the DMI boundary condition of those faces (the paper notes the same for
               mumax3, which it also runs with periodic boundaries along y). With the bulk DMI it
               is periodic along z as well, for the same reason.
  2D disk      disk of radius 50 nm: an isolated skyrmion, stabilised by the confinement, relaxed
               from a skyrmion-like state with the energy minimizer. Neel wall with the
               interfacial DMI, Bloch wall with the bulk DMI (periodic along z), same m_z profile.
               The skyrmion radius r_sk (m_z = 0) is compared with the values of the paper:
               22.03 nm (theory), 21.87 nm (OOMMF, Fidimag), 22.1 nm (mumax3). Meshes: a
               tetrahedral mesh that follows the circular edge, and prisms that approximate it
               by steps.
  3D cylinder  FeGe cylinder, radius 90 nm, thickness 20 nm, A = 8.78 pJ/m, D = 1.58 mJ/m^2 (bulk),
               Ms = 0.384 MA/m, 0.4 T along z, free surfaces all round: a Bloch skyrmion whose
               wall twists towards the top and bottom surfaces (radial component of opposite
               sign at the two, none in the mid plane). The paper gives r_sk at z = 0 as 14.9 nm
               (Fidimag) and 15.9 nm (mumax3), both with 3 x 3 x 2 nm cells, as used here.
  spin waves   stripe 2000 x 200 x 1 nm on a uniform grid (2 x 5 x 1 nm cells), interfacial DMI,
               0.4 T along y, alpha = 0.01: dispersion f(k) of the waves running along x, which the
               DMI makes asymmetric, f(k) = gamma/(2 pi) [ sqrt(a (a + Ms)) - D* k ],
               a = H + J k^2, J = 2A/(mu0 Ms), D* = 2D/(mu0 Ms) (D in the convention of dmi_D,
               magnetization along +y). Two differences from the paper. The dipolar field is
               replaced by its thin-film limit, an easy-plane anisotropy -mu0 Ms^2/2 along z (the
               full demagnetization tensor of 40000 cells is out of reach here), and the formula
               above is the dispersion of that model. The waves are excited by tilting the
               magnetization of the two central columns of cells at t = 0 instead of by a field
               pulse there (the applied field of the solver is uniform), and the ends are not
               damped. m_z along the middle of the stripe is saved every 2 ps for 2 ns and
               Fourier transformed in x and t with a Hanning window in t; the minimum of f(k) is
               taken from a fourth order fit of the peak positions, as in the paper. The paper's
               values, with the dipolar field, are shown for comparison; the frequencies found
               here lie about 0.2 GHz above the formula, which is the size of the shift expected
               from the finite width of the stripe (J (pi/W)^2 added to a).

Run as a script to see the figures; it uses CUDA unless given the word 'cpu'. ``run_example()``
returns the checks {'check', 'value', 'limit', 'passed'} that the test suite applies.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.spatial import Delaunay

from magtense.micromag import MicromagProblem

VALIDATION_DIR = (Path(__file__).resolve().parents[4] / "documentation" / "examples_mumag_validation"
                  / "Validation_DMI_standard_problem")

MU0 = 4e-7 * np.pi
A_SP, D_SP, MS_SP, K_SP = 13e-12, 3.0e-3, 0.86e6, 0.4e6
DMI_MAGTENSE = -D_SP                      # interfacial, see 'Sign convention' above
R_DISK = 50e-9
A_FEGE, D_FEGE, MS_FEGE, B_FEGE = 8.78e-12, 1.58e-3, 0.384e6, 0.4
R_CYL, T_CYL = 90e-9, 20e-9
B_STRIPE, GAMMA = 0.4, 2.21e5


def reference_values():
    """The values of the paper: r_sk of the disk (theory, OOMMF/Fidimag, mumax3), r_sk of the
    cylinder (Fidimag, mumax3) [m], and the minimum of f(k) (rows theory, Fidimag, OOMMF, mumax3;
    columns k [1/m], f [Hz])."""
    def load(name):
        return np.loadtxt(VALIDATION_DIR / name, comments="%", ndmin=2)
    disk = load("disk_skyrmion_radius.txt")[0]
    cyl = load("cylinder_skyrmion_radius.txt")[0]
    waves = load("spin_wave_minimum.txt")
    return ({"theory": disk[0], "OOMMF, Fidimag": disk[1], "mumax3": disk[2]},
            {"Fidimag": cyl[0], "mumax3": cyl[1]},
            {name: waves[i] for i, name in enumerate(("theory", "Fidimag", "OOMMF", "mumax3"))})


# ------------------------------------------------------------------------------------- meshes
def box_grid(nx, ny, nz, Lx, Ly, Lz):
    hx, hy, hz = Lx / nx, Ly / ny, Lz / nz
    X, Y, Z = np.meshgrid((np.arange(nx) + 0.5) * hx, (np.arange(ny) + 0.5) * hy,
                          (np.arange(nz) + 0.5) * hz, indexing="ij")
    cen = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    return ("box", cen, np.tile([hx, hy, hz], (len(cen), 1)))


def uniform_grid(nx, ny, nz, Lx, Ly, Lz):
    """Uniform grid; the cell centres are in the order of the solver (x runs fastest)."""
    hx, hy, hz = Lx / nx, Ly / ny, Lz / nz
    Z, Y, X = np.meshgrid((np.arange(nz) + 0.5) * hz, (np.arange(ny) + 0.5) * hy,
                          (np.arange(nx) + 0.5) * hx, indexing="ij")
    cen = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    return ("uni", cen, np.tile([hx, hy, hz], (len(cen), 1)), (nx, ny, nz), (Lx, Ly, Lz))


def disk_tets(h, R=R_DISK, t=2e-9, nz=1):
    """nz layers of tetrahedra on a disk: rings of points, Delaunay triangles, every wedge split
    into three tetrahedra (diagonals from the lower to the higher node number, so that the
    split is conforming)."""
    pts = [[0.0, 0.0]]
    nr = int(round(R / h))
    for k in range(1, nr + 1):
        rk = R * k / nr
        nphi = int(round(2 * np.pi * rk / h))
        phi = 2 * np.pi * (np.arange(nphi) + 0.5 * (k % 2)) / nphi
        pts += list(zip(rk * np.cos(phi), rk * np.sin(phi)))
    pts = np.array(pts)
    tri = np.sort(Delaunay(pts).simplices, axis=1)
    npt = len(pts)
    nodes = np.vstack([np.column_stack([pts, np.full(npt, t * l / nz)]) for l in range(nz + 1)])
    ele = []
    for l in range(nz):
        a, b = tri + l * npt, tri + (l + 1) * npt
        ele += [np.column_stack([a[:, 0], a[:, 1], a[:, 2], b[:, 2]]),
                np.column_stack([a[:, 0], a[:, 1], b[:, 1], b[:, 2]]),
                np.column_stack([a[:, 0], b[:, 0], b[:, 1], b[:, 2]])]
    return ("tet", nodes, np.vstack(ele))


def disk_prisms(h, R=R_DISK, t=2e-9, nz=1):
    n = int(round(2 * R / h))
    g = box_grid(n, n, nz, 2 * R, 2 * R, t)
    cen = g[1] - np.array([R, R, 0.0])
    keep = np.hypot(cen[:, 0], cen[:, 1]) < R
    return ("box", cen[keep], g[2][keep])


def cylinder_prisms():
    g = disk_prisms(3e-9, R_CYL, T_CYL, 10)
    return ("box", g[1] - np.array([0.0, 0.0, T_CYL / 2]), g[2])


def geometry(grid):
    if grid[0] == "tet":
        v = grid[1][grid[2]]
        vol = np.abs(np.einsum("ij,ij->i", v[:, 1] - v[:, 0], np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 0]))) / 6
        return v.mean(axis=1), vol
    return grid[1], np.prod(grid[2], axis=1)


def problem(grid, m0, dmi, pbc=(0, 0, 0), K0=0.0, solver="dynamic", gamma=0.0, cuda=False, Ms=MS_SP, A0=A_SP,
            dmi_bulk=0.0):
    """A problem without demagnetization on any of the three kinds of grid, easy axis along z."""
    cen, _ = geometry(grid)
    res = (len(cen), 1, 1)
    if grid[0] == "tet":
        ext = grid[1].max(axis=0) - grid[1].min(axis=0)
        kw = dict(grid_type="tetrahedron", grid_nod=grid[1], grid_ele=(grid[2] + 1).T, grid_pts=cen)
    elif grid[0] == "uni":
        res, ext = grid[3], grid[4]
        kw = dict(grid_type="uniform")
    else:
        ext = (cen + grid[2] / 2).max(axis=0) - (cen - grid[2] / 2).min(axis=0)
        kw = dict(grid_type="unstructuredPrisms", grid_pts=cen, grid_abc=grid[2])
    p = MicromagProblem(res=res, grid_L=list(ext), m0=m0, Ms=Ms, A0=A0, K0=K0,
                        alpha=4000.0, gamma=gamma, solver=solver, cuda=cuda, usedemag=False,
                        exch_presize=400, exch_meth="sushi", exchPBC=list(pbc), usereturnhall=True,
                        dmi_D=dmi, dmi_D_bulk=dmi_bulk, **kw)
    p.window_enabled = 0
    p.u_ea = np.asfortranarray(np.tile([0.0, 0.0, 1.0], (len(cen), 1)))
    return p


def no_field(t):
    return np.zeros((len(t), 3))


# ------------------------------------------------------------------------------------ 1D wire
def wire_reference(x, L, bulk=False):
    """theta(x) of the paper's Eq. (11)."""
    delta, xi = np.sqrt(A_SP / K_SP), 2 * A_SP / D_SP
    sgn = -1.0 if bulk else 1.0

    # in units of Delta, so that the solver works with numbers of order one
    def rhs(_, y):
        return np.vstack([y[1], np.sin(y[0]) * np.cos(y[0])])

    def bc(ya, yb):
        return np.array([ya[1] - sgn * delta / xi, yb[1] - sgn * delta / xi])

    s = np.linspace(0, L / delta, 2001)
    th0 = sgn * np.arcsin(delta / xi)
    guess = np.vstack([-th0 * np.exp(-s) + th0 * np.exp(-(L / delta - s)),
                       th0 * (np.exp(-s) + np.exp(-(L / delta - s)))])
    sol = solve_bvp(rhs, bc, s, guess, tol=1e-10, max_nodes=200000)
    assert sol.success, sol.message
    return sol.sol(x / delta)[0]


def run_wire(n=100, cuda=False, bulk=False):
    """Returns the cell centres, the relaxed m and the reference m; the tilt is along x with the
    interfacial and along y with the bulk DMI."""
    L = 100e-9
    h = L / n
    g = box_grid(n, 4, 4 if bulk else 1, L, 4 * h, 4 * h if bulk else 1e-9)
    cen, _ = geometry(g)
    p = problem(g, np.tile([0.0, 0.0, 1.0], (len(cen), 1)), 0.0 if bulk else DMI_MAGTENSE,
                pbc=(0, 1, 1) if bulk else (0, 1, 0), K0=K_SP, solver="explicit", gamma=2.21e5, cuda=cuda,
                Ms=MS_SP, A0=A_SP, dmi_bulk=D_SP if bulk else 0.0)
    r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=no_field, nt_h_ext=1)
    M = np.asarray(r[1])[-1, :, 0, :]
    th = wire_reference(cen[:, 0], L, bulk)
    ref = [0 * th, np.sin(th), np.cos(th)] if bulk else [np.sin(th), 0 * th, np.cos(th)]
    return cen, M, np.stack(ref, axis=1)


# ----------------------------------------------------------------------- 2D disk, 3D cylinder
def skyrmion_radius(cen, M, rmax=np.inf):
    """Radius where m_z = 0, from a cubic fit of m_z(r) over the cells near the crossing."""
    r = np.hypot(cen[:, 0], cen[:, 1])
    near = (np.abs(M[:, 2]) < 0.5) & (r < rmax)
    c = np.polyfit(r[near], M[near, 2], 3)
    roots = np.roots(c)
    roots = roots[np.isreal(roots)].real
    return float(roots[np.argmin(np.abs(roots - np.median(r[near])))])


def skyrmion_start(cen, r0, w, bulk):
    """Skyrmion-like state, core down, radius r0, wall width w. The wall has the sense of rotation
    that the DMI selects (a start of the other sense unwinds to the uniform state): pointing
    inwards for the interfacial DMI, counterclockwise seen from +z for the bulk DMI."""
    r = np.hypot(cen[:, 0], cen[:, 1])
    phi = np.arctan2(cen[:, 1], cen[:, 0])
    th = np.pi - 2 * np.arctan(np.sinh(r / w) / np.sinh(r0 / w))
    if bulk:
        return np.stack([-np.sin(th) * np.sin(phi), np.sin(th) * np.cos(phi), np.cos(th)], axis=1)
    return np.stack([-np.sin(th) * np.cos(phi), -np.sin(th) * np.sin(phi), np.cos(th)], axis=1)


def polar_components(cen, M):
    phi = np.arctan2(cen[:, 1], cen[:, 0])
    return M[:, 0] * np.cos(phi) + M[:, 1] * np.sin(phi), -M[:, 0] * np.sin(phi) + M[:, 1] * np.cos(phi)


def run_disk(grid, cuda=False, bulk=False):
    """Returns the cell centres, m, its radial and azimuthal components, r_sk and the status of
    the minimizer. With the bulk DMI the grid has to have a few layers: it is periodic along z."""
    cen, _ = geometry(grid)
    p = problem(grid, skyrmion_start(cen, 20e-9, 6e-9, bulk), 0.0 if bulk else DMI_MAGTENSE,
                pbc=(0, 0, 1) if bulk else (0, 0, 0), K0=K_SP, solver="explicit", gamma=2.21e5, cuda=cuda,
                Ms=MS_SP, A0=A_SP, dmi_bulk=D_SP if bulk else 0.0)
    res = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=no_field, nt_h_ext=1)
    M = np.asarray(res[1])[-1, :, 0, :]
    mr, mphi = polar_components(cen, M)
    return cen, M, mr, mphi, skyrmion_radius(cen, M), int(np.ravel(p.min_status)[0])


def run_cylinder(grid, cuda=False):
    """FeGe cylinder in 0.4 T along z; the grid has z = 0 in the mid plane."""
    cen, _ = geometry(grid)
    p = problem(grid, skyrmion_start(cen, 15e-9, 6e-9, True), 0.0, solver="explicit", gamma=2.21e5,
                cuda=cuda, Ms=MS_FEGE, A0=A_FEGE, dmi_bulk=D_FEGE)
    res = p.run_simulation(t_end=1e-9, nt=2, nt_h_ext=1,
                           fct_h_ext=lambda t: np.tile([0.0, 0.0, B_FEGE / MU0], (len(t), 1)))
    M = np.asarray(res[1])[-1, :, 0, :]
    mr, mphi = polar_components(cen, M)
    return cen, M, mr, mphi, int(np.ravel(p.min_status)[0])


# --------------------------------------------------------------------------------- spin waves
def stripe_theory(k, dmi):
    """f(k) [Hz] of the stripe with the dipolar field in the thin-film limit; dmi as dmi_D."""
    J, Ds, H = 2 * A_SP / (MU0 * MS_SP), 2 * dmi / (MU0 * MS_SP), B_STRIPE / MU0
    a = H + J * k ** 2
    return GAMMA / (2 * np.pi) * (np.sqrt(a * (a + MS_SP)) - Ds * k)


def run_stripe(nx=1000, ny=40, t_end=2e-9, nt=1000, cuda=False):
    """Returns k [1/m], the frequency [Hz] of the strongest peak of the spectrum at each k, for the
    waves exp(i (k x - 2 pi f t)), f > 0, and the spectrum itself (frequencies f > 0 by k)."""
    L, W = 2000e-9, 200e-9
    g = uniform_grid(nx, ny, 1, L, W, 1e-9)
    cen = g[1]

    def hext(t):
        return np.tile([0.0, B_STRIPE / MU0, 0.0], (len(t), 1))

    kw = dict(K0=-0.5 * MU0 * MS_SP ** 2, gamma=GAMMA, cuda=cuda, Ms=MS_SP, A0=A_SP)
    p = problem(g, np.tile([0.0, 1.0, 0.0], (len(cen), 1)), DMI_MAGTENSE, solver="explicit", **kw)
    r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=hext, nt_h_ext=1)
    M0 = np.asarray(r[1])[-1, :, 0, :]

    m1 = M0.copy()
    m1[np.abs(cen[:, 0] - L / 2) < 1.01 * L / nx, 2] += 0.05
    p = problem(g, m1 / np.linalg.norm(m1, axis=1, keepdims=True), DMI_MAGTENSE, solver="dynamic", **kw)
    p.alpha = 0.01 * GAMMA
    r = p.run_simulation(t_end=t_end, nt=nt, fct_h_ext=hext, nt_h_ext=2)
    t = np.asarray(r[0]).ravel()
    M = np.asarray(r[1])[:, :, 0, :]

    row = np.where(np.abs(cen[:, 1] - cen[np.argmin(np.abs(cen[:, 1] - W / 2)), 1]) < 1e-12)[0]
    row = row[np.argsort(cen[row, 0])]
    s = M[:, row, 2] - M0[row, 2]
    S = np.abs(np.fft.fft2(s * np.hanning(len(t))[:, None]))
    fq = np.fft.fftfreq(len(t), t[1] - t[0])
    k = 2 * np.pi * np.fft.fftfreq(len(row), L / nx)
    # numpy transforms with exp(-i 2 pi (fq t + q x)): the wave exp(i (k x - 2 pi f t)) is at fq = -f, q = k
    neg = fq < 0
    fpk = -fq[neg][np.argmax(S[neg], axis=0)]
    o = np.argsort(k)
    of = np.argsort(-fq[neg])
    return k[o], fpk[o], -fq[neg][of], S[neg][of][:, o]


# ------------------------------------------------------------------------------------- checks
def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def run_example(cuda: bool = True, plotting: bool = True, figpath: Path | None = None) -> list[dict]:
    """Runs the four problems; with plotting the figures are shown (figpath None) or saved into
    figpath. Returns the checks."""
    r_disk, r_cyl, waves = reference_values()
    checks, results = [], {}

    results["wire"] = []
    for bulk, kind, c in ((False, "interfacial", 0), (True, "bulk", 1)):
        print(f"1D wire, 100 x 1 x 1 nm, 1 nm cells, {kind} DMI")
        cen, M, Mref = run_wire(cuda=cuda, bulk=bulk)
        row = (np.abs(cen[:, 1] - cen[:, 1].min()) < 1e-12) & (np.abs(cen[:, 2] - cen[:, 2].min()) < 1e-12)
        results["wire"].append((kind, c, cen[row, 0], M[row], Mref[row]))
        et = np.mean(np.abs(M[row, c] - Mref[row, c])) / np.mean(np.abs(Mref[row, c]))
        ez = np.mean(np.abs(M[row, 2] - Mref[row, 2]) / np.abs(Mref[row, 2]))
        i0 = np.argmin(cen[:, 0])
        xyz = "xyz"
        print(f"  m_{xyz[c]} at the first cell: {M[i0, c]:+.4f} (reference {Mref[i0, c]:+.4f})")
        checks.append(check(f"wire, {kind}: mean |m_{xyz[c]} - reference| / mean |m_{xyz[c]}|", et, 0.04))
        checks.append(check(f"wire, {kind}: mean relative error of m_z", ez, 0.003))
        checks.append(check(f"wire, {kind}: max |m_{xyz[1 - c]}|", np.max(np.abs(M[:, 1 - c])), 1e-6))
        checks.append(check(f"wire, {kind}: m_{xyz[c]} has the sign of the reference at x = 0",
                            M[i0, c] * Mref[i0, c], 0.0, below=False))

    ref = r_disk["theory"]
    results["disk"] = []
    for bulk, kind, nz in ((False, "interfacial", 1), (True, "bulk", 4)):
        print(f"2D disk, radius 50 nm, {kind} DMI: skyrmion radius")
        for name, g in (("tetrahedra, h = 2 nm", disk_tets(2e-9, t=2e-9 * nz, nz=nz)),
                        ("prisms, h = 2 nm", disk_prisms(2e-9, t=2e-9 * nz, nz=nz))):
            cen, M, mr, mphi, rsk, status = run_disk(g, cuda=cuda, bulk=bulk)
            rc = np.hypot(cen[:, 0], cen[:, 1])
            results["disk"].append((f"{kind}, {name}", cen, M, rsk))
            print(f"  {name}: {len(cen)} cells, r_sk = {rsk * 1e9:.2f} nm (paper: "
                  + ", ".join(f"{k} {v * 1e9:.2f}" for k, v in r_disk.items()) + f"), minimizer status {status}")
            name = f"disk, {kind}, {name}"
            checks.append(check(f"{name}: |r_sk - {ref * 1e9:.2f} nm| / {ref * 1e9:.2f} nm", abs(rsk - ref) / ref, 0.02))
            checks.append(check(f"{name}: m_z at the centre", M[np.argmin(rc), 2], -0.95))
            ring = np.abs(rc - rsk) < 2e-9
            if bulk:
                checks.append(check(f"{name}: mean |m_phi| at r_sk (Bloch wall)", np.mean(np.abs(mphi[ring])),
                                    0.95, below=False))
                # away from the edge: the steps of the prism mesh are not tangential, and the
                # cells on them get a radial component from the boundary condition (0.09 here)
                checks.append(check(f"{name}: max |m_r| for r < 45 nm", np.max(np.abs(mr[rc < 45e-9])), 0.02))
            else:
                checks.append(check(f"{name}: mean |m_r| at r_sk (Neel wall)", np.mean(np.abs(mr[ring])),
                                    0.95, below=False))

    print("3D cylinder, FeGe, radius 90 nm, thickness 20 nm, 0.4 T along z, bulk DMI")
    g = cylinder_prisms()
    cen, M, mr, mphi, status = run_cylinder(g, cuda=cuda)
    rc, z = np.hypot(cen[:, 0], cen[:, 1]), cen[:, 2]
    mid, top, bot = np.abs(z) < 1.5e-9, z > T_CYL / 2 - 2.5e-9, z < -T_CYL / 2 + 2.5e-9
    rmid = skyrmion_radius(cen[mid], M[mid], rmax=0.5 * R_CYL)
    rtop = skyrmion_radius(cen[top], M[top], rmax=0.5 * R_CYL)
    results["cylinder"] = (cen, M, mr, rmid, rtop, mid, top, bot)
    print(f"  prisms 3 x 3 x 2 nm: {len(cen)} cells, r_sk = {rmid * 1e9:.2f} nm at z = 0, {rtop * 1e9:.2f} nm in "
          "the top layer (paper, z = 0: " + ", ".join(f"{k} {v * 1e9:.1f}" for k, v in r_cyl.items())
          + f"), minimizer status {status}")
    lo, hi = min(r_cyl.values()), max(r_cyl.values())
    checks.append(check("cylinder: r_sk at z = 0 above the Fidimag value - 0.5 nm [nm]", rmid * 1e9, lo * 1e9 - 0.5,
                        below=False))
    checks.append(check("cylinder: r_sk at z = 0 below the mumax3 value + 0.5 nm [nm]", rmid * 1e9, hi * 1e9 + 0.5))
    checks.append(check("cylinder: r_sk(z = 0) - r_sk(top layer) [nm], positive", (rmid - rtop) * 1e9, 0.0, below=False))
    checks.append(check("cylinder: r_sk(z = 0) - r_sk(top layer) [nm], small", (rmid - rtop) * 1e9, 1.0))
    ring = np.abs(rc - rmid) < 3e-9
    checks.append(check("cylinder: mean |m_phi| at r_sk, z = 0 (Bloch wall)", np.mean(np.abs(mphi[ring & mid])), 0.9,
                        below=False))
    # the two layers next to the mid plane, z = -1 and +1 nm, twist by the same small amount
    # in opposite senses
    checks.append(check("cylinder: |mean m_r| at r_sk over the two mid layers", abs(np.mean(mr[ring & mid])), 0.01))
    checks.append(check("cylinder: mean |m_r| at r_sk in the two mid layers", np.mean(np.abs(mr[ring & mid])), 0.1))
    checks.append(check("cylinder: m_r at r_sk, top times bottom layer (opposite twist)",
                        np.mean(mr[ring & top]) * np.mean(mr[ring & bot]), -1e-3))
    checks.append(check("cylinder: m_z at the centre, z = 0", M[np.argmin(rc + 1e3 * np.abs(z)), 2], -0.95))

    print("Spin waves in a stripe 2000 x 200 x 1 nm, uniform grid, interfacial DMI, 0.4 T along y")
    k, fpk, f_axis, S = run_stripe(cuda=cuda)
    kt = np.linspace(-0.3e9, 0.3e9, 60001)
    k0 = kt[np.argmin(stripe_theory(kt, DMI_MAGTENSE))]
    f0 = stripe_theory(k0, DMI_MAGTENSE)
    near = np.abs(k - k0) < 0.06e9
    c = np.polyfit(k[near] * 1e-9, fpk[near] * 1e-9, 4)
    kf = np.linspace(k[near].min(), k[near].max(), 4001) * 1e-9
    pf = np.polyval(c, kf)
    ks, fs = kf[np.argmin(pf)] * 1e9, pf.min() * 1e9
    results["stripe"] = (k, fpk, f_axis, S, ks, fs, waves)
    print(f"  minimum of f(k): k = {ks * 1e-9:.4f} /nm, f = {fs * 1e-9:.2f} GHz; thin-film formula {k0 * 1e-9:.4f} /nm, "
          f"{f0 * 1e-9:.2f} GHz; paper (with the dipolar field) "
          + ", ".join(f"{v[0] * 1e-9:.4f}, {v[1] * 1e-9:.2f} ({name})" for name, v in waves.items()))
    checks.append(check("stripe: |k_min - formula| / |k_min|", abs(ks - k0) / abs(k0), 0.04))
    checks.append(check("stripe: |f_min - formula| / f_min", abs(fs - f0) / f0, 0.04))
    ip, im = np.argmin(np.abs(k - 0.1e9)), np.argmin(np.abs(k + 0.1e9))
    asym = fpk[ip] - fpk[im]
    asym_t = stripe_theory(k[ip], DMI_MAGTENSE) - stripe_theory(k[im], DMI_MAGTENSE)
    print(f"  f(+0.1 /nm) - f(-0.1 /nm) = {asym * 1e-9:.2f} GHz, formula {asym_t * 1e-9:.2f} GHz")
    checks.append(check("stripe: asymmetry f(+0.1 /nm) - f(-0.1 /nm) against the formula, relative",
                        abs(asym / asym_t - 1), 0.04))
    band = np.abs(k) < 0.12e9
    checks.append(check("stripe: mean |f - formula| for |k| < 0.12 /nm [GHz]",
                        np.mean(np.abs(fpk[band] - stripe_theory(k[band], DMI_MAGTENSE))) * 1e-9, 0.75))

    if plotting:
        plot_results(results, r_disk, r_cyl, figpath)
    return checks


# ------------------------------------------------------------------------------------ figures
def plot_results(results, r_disk, r_cyl, figpath=None):
    import matplotlib.pyplot as plt

    figs = {}

    # wire: the tilt at the ends against the boundary value problem
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, (kind, c, x, M, Mref) in zip(axes, results["wire"]):
        comp = "xyz"[c]
        ax.plot(x * 1e9, Mref[:, c], "k-", lw=1, label=f"$m_{comp}$, Eq. (11)")
        ax.plot(x * 1e9, Mref[:, 2], "k--", lw=1, label="$m_z$, Eq. (11)")
        ax.plot(x * 1e9, M[:, c], "o", ms=3, mfc="none", label=f"$m_{comp}$, MagTense")
        ax.plot(x * 1e9, M[:, 2], "s", ms=3, mfc="none", label="$m_z$, MagTense")
        ax.set_title(f"1D wire, {kind} DMI")
        ax.set_xlabel("x [nm]")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("m")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    figs["dmi_wire"] = fig

    # disk: m_z map of the first run and m_z(r) of all four
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11, 4.5))
    label, cen, M, rsk = results["disk"][0]
    bottom = cen[:, 2] < cen[:, 2].min() + 1e-12 if label.startswith("bulk") else np.ones(len(cen), bool)
    sc = ax0.scatter(cen[bottom, 0] * 1e9, cen[bottom, 1] * 1e9, c=M[bottom, 2], s=6, cmap="RdBu_r", vmin=-1, vmax=1)
    q = slice(None, None, 7)
    ax0.quiver(cen[bottom][q, 0] * 1e9, cen[bottom][q, 1] * 1e9, M[bottom][q, 0], M[bottom][q, 1],
               scale=30, width=0.003)
    ax0.add_patch(plt.Circle((0, 0), rsk * 1e9, fill=False, ls="--", color="k"))
    ax0.set_aspect("equal")
    ax0.set_xlabel("x [nm]")
    ax0.set_ylabel("y [nm]")
    ax0.set_title(f"Disk, {label}")
    fig.colorbar(sc, ax=ax0, label="$m_z$")
    for label, cen, M, rsk in results["disk"]:
        r = np.hypot(cen[:, 0], cen[:, 1])
        o = np.argsort(r)
        ax1.plot(r[o] * 1e9, M[o, 2], ".", ms=2, label=f"{label}: $r_{{sk}}$ = {rsk * 1e9:.2f} nm")
    for name, v in r_disk.items():
        ax1.axvline(v * 1e9, lw=0.8, ls=":", color="k")
    ax1.axhline(0, lw=0.5, color="k")
    ax1.set_xlabel("r [nm]")
    ax1.set_ylabel("$m_z$")
    ax1.set_title("Skyrmion profile; dotted: $r_{sk}$ of the paper ("
                  + ", ".join(f"{v * 1e9:.2f}" for v in r_disk.values()) + " nm)", fontsize=9)
    ax1.legend(fontsize=7, markerscale=4)
    ax1.grid(alpha=0.3)
    fig.tight_layout()
    figs["dmi_disk"] = fig

    # cylinder: m_z and m_r against r in the mid plane, the top and the bottom layer
    cen, M, mr, rmid, rtop, mid, top, bot = results["cylinder"]
    r = np.hypot(cen[:, 0], cen[:, 1])
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(11, 4))
    for sel, name in ((mid, "mid plane"), (top, "top layer"), (bot, "bottom layer")):
        o = np.argsort(r[sel])
        ax0.plot(r[sel][o] * 1e9, M[sel][o, 2], ".", ms=2, label=name)
        ax1.plot(r[sel][o] * 1e9, mr[sel][o], ".", ms=2, label=name)
    for v in r_cyl.values():
        ax0.axvline(v * 1e9, lw=0.8, ls=":", color="k")
    ax0.set_xlim(0, R_CYL * 1e9)
    ax1.set_xlim(0, R_CYL * 1e9)
    ax0.set_xlabel("r [nm]")
    ax1.set_xlabel("r [nm]")
    ax0.set_ylabel("$m_z$")
    ax1.set_ylabel("$m_r$")
    ax0.set_title(f"FeGe cylinder: $r_{{sk}}$ = {rmid * 1e9:.2f} nm at z = 0; dotted: Fidimag, mumax3", fontsize=9)
    ax1.set_title("Radial component: opposite twist at top and bottom", fontsize=9)
    ax0.legend(fontsize=8, markerscale=4)
    ax0.grid(alpha=0.3)
    ax1.grid(alpha=0.3)
    fig.tight_layout()
    figs["dmi_cylinder"] = fig

    # spin waves: spectrum, peak positions, formula and the minima of the paper
    k, fpk, f_axis, S, ks, fs, waves = results["stripe"]
    fig, ax = plt.subplots(figsize=(7, 5))
    sel = f_axis < 60e9
    top = np.log10(S[sel].max())
    ax.pcolormesh(k * 1e-9, f_axis[sel] * 1e-9, np.log10(S[sel] + 1e-12 * S.max()), shading="nearest", cmap="magma",
                  vmin=top - 4, vmax=top)
    kk = np.linspace(-0.3e9, 0.3e9, 601)
    ax.plot(kk * 1e-9, stripe_theory(kk, DMI_MAGTENSE) * 1e-9, "c-", lw=1, label="thin-film formula")
    ax.plot(k * 1e-9, fpk * 1e-9, "w.", ms=2, label="MagTense, peak")
    ax.plot(ks * 1e-9, fs * 1e-9, "w*", ms=10, label=f"MagTense minimum ({ks * 1e-9:.3f} /nm, {fs * 1e-9:.2f} GHz)")
    for (name, v), mk in zip(waves.items(), "os^D"):
        ax.plot(v[0] * 1e-9, v[1] * 1e-9, mk, mfc="none", color="lime", ms=6, label=f"paper, {name}")
    ax.set_xlim(-0.3, 0.3)
    ax.set_ylim(0, 60)
    ax.set_xlabel("k [1/nm]")
    ax.set_ylabel("f [GHz]")
    ax.set_title("Spin waves in the stripe, interfacial DMI")
    ax.legend(fontsize=7, loc="upper center")
    fig.tight_layout()
    figs["dmi_spin_waves"] = fig

    if figpath is None:
        plt.show()
    else:
        for name, fig in figs.items():
            fig.savefig(Path(figpath) / f"{name}.png", dpi=150)
            plt.close(fig)


if __name__ == "__main__":
    results = run_example(cuda="cpu" not in sys.argv[1:])
    print(f"{sum(c['passed'] for c in results)}/{len(results)} checks passed")
    print("all passed" if all(c["passed"] for c in results) else "FAILED")
