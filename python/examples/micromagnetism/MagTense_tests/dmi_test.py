"""Dzyaloshinskii-Moriya interaction, interfacial (dmi_D, dmi_n) and bulk (dmi_D_bulk), on
unstructured and uniform grids.

The interfacial energy density is D [(m.n) div m - (m.grad)(m.n)] with n the interface normal (z
here), the convention of mumax3; the bulk one is D m . curl m. The operator is built from the cell gradient and the face values of the
symmetric exchange operator (exch_meth='sushi'), so that the DMI field is exactly minus the
gradient of a discrete energy, and its field is returned as part of the exchange field. The
checks, on prisms, Kuhn tetrahedra and tetrahedra with jittered nodes:

  energy        periodic film, one cell thick, smooth state with a net Neel rotation: the DMI
                energy (difference of the exchange energy with and without D) against the integral
                of the energy density, and its convergence under refinement
  field         same state: the DMI field against 2D/(mu0 Ms) (dx mz, dy mz, -dx mx - dy my) on
                prisms and Kuhn tetrahedra (on irregular meshes the field of an energy-derived
                operator converges in the energy, not pointwise, so it is not checked there)
  consistency   the energy returned equals -1/2 mu0 Ms sum V m.H of the returned field
  symmetry      m1.V.H(m2) = m2.V.H(m1) for two random states with free surfaces, i.e. the field
                is the gradient of an energy also where the boundary condition acts
  energy terms  the DMI energy is returned on its own (the fifth energy term): it equals
                -1/2 mu0 Ms sum V m.H of the DMI field, and the exchange energy returned with it
                is the one returned without DMI
  edge tilt     perpendicular strip (uniaxial K along z, no demagnetization, periodic along y),
                relaxed with the energy minimizer: the magnetization tilts at the two edges,
                tan(theta/2) = tan(theta_e/2) exp(-x/delta), sin(theta_e) = D / (2 sqrt(A K)),
                delta = sqrt(A/K), with positive m_x at the edge x = 0 for D > 0 (as mumax3)

The bulk DMI gets the same checks: energy and field (-2D/(mu0 Ms) curl m) of a smooth helical
state in a periodic box, the symmetry with free surfaces and both terms switched on, and the edge
twist of the strip, which has the same profile with the tilt along y (positive m_y at x = 0 for
D > 0, as mumax3). There the strip is periodic along z as well: the bulk DMI also acts on the top
and bottom surfaces of a film, which the one-dimensional profile does not contain.

D per cell. dmi_D and dmi_D_bulk are one value or one value per cell. Where D jumps between two
materials the magnetization of the perpendicular strip has a kink: in one dimension the DMI
energy density is D d(theta)/dx, a total derivative inside each material, so that a jump from D1
to D2 at x0 leaves the energy (D1 - D2) theta(x0) there and the profile is
    tan(theta/2) = tan(theta_i/2) exp(-|x - x0|/delta),  sin(theta_i) = (D2 - D1) / (4 sqrt(A K)),
half the tilt of a free edge for the same step in D, since the wall energy is paid on both sides.
Checked for the strip with D in its left half only (edge tilt at x = 0, kink in the middle, no
tilt at x = L) and with D and -D in the two halves, on all grids, and for the bulk DMI.

Uniform grid. Its exchange operator, the 7-point Laplacian, is what the symmetric operator reduces
to on equal boxes, so the DMI of a uniform grid is built by the same routine and has to return the
field of the same cells given as unstructured prisms: checked for a random state with free
surfaces and with periodic directions, both DMI terms switched on.

``run_test()`` returns a list of checks {'check', 'value', 'limit', 'passed'} like the other tests.
"""

from __future__ import annotations

import numpy as np

from magtense.micromag import MicromagProblem

MU0 = 4e-7 * np.pi
MS, A, D = 5.8e5, 1.5e-11, 3.0e-3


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


def kuhn_box(nx, ny, nz, Lx, Ly, Lz, jitter=0.0, seed=1):
    """Boxes split into six tetrahedra; jitter moves the inner nodes by that fraction of the box."""
    gx, gy, gz = (np.arange(n + 1) * (Lg / n) for n, Lg in ((nx, Lx), (ny, Ly), (nz, Lz)))
    X, Y, Z = np.meshgrid(gx, gy, gz, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    nid = np.arange(len(nodes)).reshape(nx + 1, ny + 1, nz + 1)
    ele = []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for pm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                    c = [i, j, k]
                    t = [nid[tuple(c)]]
                    for ax in pm:
                        c[ax] += 1
                        t.append(nid[tuple(c)])
                    ele.append(t)
    if jitter:
        rng = np.random.default_rng(seed)
        h = np.array([Lx / nx, Ly / ny, Lz / nz])
        # an axis with one layer of boxes has no inner nodes: its coordinate is left alone and
        # the nodes are moved within the layer (the top and bottom surfaces stay flat)
        act = np.array([nx, ny, nz]) > 1
        inner = np.all(((nodes > 1e-3 * h) & (nodes < np.array([Lx, Ly, Lz]) - 1e-3 * h)) | ~act, axis=1)
        nodes = nodes.copy()
        nodes[inner] += rng.uniform(-jitter, jitter, size=(inner.sum(), 3)) * h * act
    return ("tet", nodes, np.array(ele))


def geometry(grid):
    if grid[0] == "tet":
        v = grid[1][grid[2]]
        vol = np.abs(np.einsum("ij,ij->i", v[:, 1] - v[:, 0], np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 0]))) / 6
        return v.mean(axis=1), vol
    return grid[1], np.prod(grid[2], axis=1)


def problem(grid, m0, dmi, pbc=(0, 0, 0), K0=0.0, solver="dynamic", gamma=0.0, cuda=False, Ms=MS, A0=A,
            dmi_bulk=0.0):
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


def field_energy(grid, m0, dmi, pbc=(0, 0, 0), cuda=False, dmi_bulk=0.0, terms=False):
    """Exchange (+ DMI) field [A/m] and energy [J] of the state m0: the sum of the exchange and
    the DMI energy, or with terms the two separately, as the solver returns them."""
    p = problem(grid, m0, dmi, pbc, cuda=cuda, dmi_bulk=dmi_bulk)
    r = p.run_simulation(t_end=1e-15, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=2)
    H, E = np.asarray(r[3])[0, :, 0, :], p.E_out[0, 0, :]
    if terms:
        return H, float(E[0]), float(E[4])
    return H, float(E[0] + E[4])


def smooth_state(cen, Lx, Ly):
    """Periodic state with one Neel turn along x; returns m, the continuum DMI field and energy density."""
    kx, ky = 2 * np.pi / Lx, 2 * np.pi / Ly
    x, y = cen[:, 0], cen[:, 1]
    th = kx * x + 0.5 * np.sin(kx * x) * np.cos(ky * y)
    ph = 0.4 * np.cos(kx * x) + 0.7 * np.sin(ky * y)
    dth = (kx + 0.5 * kx * np.cos(kx * x) * np.cos(ky * y), -0.5 * ky * np.sin(kx * x) * np.sin(ky * y))
    dph = (-0.4 * kx * np.sin(kx * x), 0.7 * ky * np.cos(ky * y))
    m = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], axis=1)
    dmx = [np.cos(th) * np.cos(ph) * dth[a] - np.sin(th) * np.sin(ph) * dph[a] for a in (0, 1)]
    dmy = [np.cos(th) * np.sin(ph) * dth[a] + np.sin(th) * np.cos(ph) * dph[a] for a in (0, 1)]
    dmz = [-np.sin(th) * dth[a] for a in (0, 1)]
    H = 2 * D / (MU0 * MS) * np.stack([dmz[0], dmz[1], -dmx[0] - dmy[1]], axis=1)
    w = D * (m[:, 2] * (dmx[0] + dmy[1]) - m[:, 0] * dmz[0] - m[:, 1] * dmz[1])
    return m, H, w


def helical_state(cen, L):
    """Periodic state in a box L with one helical turn along x; returns m and curl m (central
    differences of the analytical state)."""
    k = 2 * np.pi / np.asarray(L)

    def mfun(r):
        x, y, z = (k[a] * r[:, a] for a in range(3))
        ph = x + 0.4 * np.sin(y) + 0.3 * np.cos(z)
        th = np.pi / 2 + 0.4 * np.sin(x) * np.cos(z) + 0.3 * np.sin(y)
        return np.stack([np.cos(th), np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph)], axis=1)

    eps = 1e-5 * min(L)
    d = []                                  # d[a][:, c] = d m_c / d x_a
    for a in range(3):
        e = np.zeros(3)
        e[a] = eps
        d.append((mfun(cen + e) - mfun(cen - e)) / (2 * eps))
    curl = np.stack([d[1][:, 2] - d[2][:, 1], d[2][:, 0] - d[0][:, 2], d[0][:, 1] - d[1][:, 0]], axis=1)
    return mfun(cen), curl


def check(name, value, limit, below=True):
    ok = bool(np.isfinite(value) and (value < limit if below else value > limit))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {value:.3e} (limit {'<' if below else '>'} {limit:g})")
    return {"check": name, "value": float(value), "limit": float(limit), "passed": ok}


def run_test(cuda: bool = False) -> list[dict]:
    checks = []
    Lx, Ly, Lz = 80e-9, 40e-9, 2e-9
    meshes = {
        "prisms": lambda n: box_grid(4 * n, 2 * n, 1, Lx, Ly, Lz),
        "Kuhn tetrahedra": lambda n: kuhn_box(4 * n, 2 * n, 1, Lx, Ly, Lz),
        "jittered tetrahedra": lambda n: kuhn_box(4 * n, 2 * n, 1, Lx, Ly, Lz, jitter=0.2),
    }

    print("Periodic film: energy and field of a smooth state")
    for name, make in meshes.items():
        eE, eH = [], []
        for n in (4, 8):
            g = make(n)
            cen, vol = geometry(g)
            m, Hc, w = smooth_state(cen, Lx, Ly)
            H1, E1 = field_energy(g, m, D, pbc=(1, 1, 0), cuda=cuda)
            H0, E0 = field_energy(g, m, 0.0, pbc=(1, 1, 0), cuda=cuda)
            Hd = H1 - H0
            eE.append(abs((E1 - E0) / np.sum(vol * w) - 1))
            eH.append(np.sqrt(np.sum(vol[:, None] * (Hd - Hc) ** 2) / np.sum(vol[:, None] * Hc ** 2)))
            Efld = -0.5 * MU0 * MS * np.sum(vol[:, None] * m * Hd)
        checks.append(check(f"{name}: DMI energy error, n = 8", eE[1], 1e-2))
        checks.append(check(f"{name}: energy error ratio n = 4 / n = 8", eE[0] / eE[1], 3.0, below=False))
        checks.append(check(f"{name}: energy from the field against the energy returned",
                            abs(Efld / (E1 - E0) - 1), 1e-9))
        if name != "jittered tetrahedra":
            checks.append(check(f"{name}: DMI field error, n = 8", eH[1], 0.1))
            checks.append(check(f"{name}: field error ratio n = 4 / n = 8", eH[0] / eH[1], 1.7, below=False))

    print("Free surfaces: the field is the gradient of an energy")
    for name, g in (("prisms", box_grid(12, 6, 2, Lx, Ly, Lz)),
                    ("jittered tetrahedra", kuhn_box(12, 6, 2, Lx, Ly, 6e-9, jitter=0.2))):
        cen, vol = geometry(g)
        rng = np.random.default_rng(3)
        ms = [v / np.linalg.norm(v, axis=1, keepdims=True) for v in rng.normal(size=(2, len(cen), 3))]
        Hd = [field_energy(g, mm, D, cuda=cuda)[0] - field_energy(g, mm, 0.0, cuda=cuda)[0] for mm in ms]
        a = np.sum(vol[:, None] * ms[0] * Hd[1])
        b = np.sum(vol[:, None] * ms[1] * Hd[0])
        checks.append(check(f"{name}: |m1.V.H(m2) - m2.V.H(m1)| / |m1.V.H(m2)|", abs(a - b) / abs(a), 1e-10))

    print("Energy terms: the DMI energy on its own")
    for name, g in (("prisms", box_grid(12, 6, 2, Lx, Ly, Lz)),
                    ("jittered tetrahedra", kuhn_box(12, 6, 2, Lx, Ly, 6e-9, jitter=0.2)),
                    ("uniform grid", uniform_grid(12, 6, 4, Lx, Ly, 8e-9))):
        cen, vol = geometry(g)
        rng = np.random.default_rng(11)
        mm = rng.normal(size=(len(cen), 3))
        mm /= np.linalg.norm(mm, axis=1, keepdims=True)
        H1, Ex1, Ed1 = field_energy(g, mm, D, cuda=cuda, dmi_bulk=0.7 * D, terms=True)
        H0, Ex0, Ed0 = field_energy(g, mm, 0.0, cuda=cuda, terms=True)
        Efld = -0.5 * MU0 * MS * np.sum(vol[:, None] * mm * (H1 - H0))
        checks.append(check(f"energy terms, {name}: |E_DMI / (-1/2 mu0 Ms sum V m.H_DMI) - 1|", abs(Ed1 / Efld - 1), 1e-10))
        checks.append(check(f"energy terms, {name}: |E_exchange with DMI / E_exchange without - 1|",
                            abs(Ex1 / Ex0 - 1), 1e-10))
        checks.append(check(f"energy terms, {name}: |E_DMI| without DMI [J]", abs(Ed0), 1e-30))
        checks.append(check(f"energy terms, {name}: |E_DMI / E_exchange|, not small", abs(Ed1 / Ex1), 1e-4, below=False))

    print("Edge tilt of a perpendicular strip")
    K = 6.0e5
    Dt = 0.5 * 4 * np.sqrt(A * K) / np.pi        # half the critical D
    delta = np.sqrt(A / K)
    Ls = 200e-9
    th_e = np.arcsin(Dt / (2 * np.sqrt(A * K)))
    for name, g in (("prisms", box_grid(100, 4, 1, Ls, 8e-9, 2e-9)),
                    ("Kuhn tetrahedra", kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9)),
                    ("jittered tetrahedra", kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9, jitter=0.2))):
        cen, _ = geometry(g)
        p = problem(g, np.tile([0.02, 0.0, 1.0], (len(cen), 1)), Dt, pbc=(0, 1, 0), K0=K,
                    solver="explicit", gamma=2.21e5, cuda=cuda)
        r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=1)
        M = np.asarray(r[1])[-1, :, 0, :]
        x = cen[:, 0]
        ref = 2 * np.arctan(np.tan(th_e / 2) * np.exp(-x / delta)) \
            - 2 * np.arctan(np.tan(th_e / 2) * np.exp(-(Ls - x) / delta))
        err = np.max(np.abs(np.arctan2(M[:, 0], M[:, 2]) - ref))
        checks.append(check(f"{name}: max |theta - analytical profile| [rad], h = 0.4 delta", err, 5e-3))
        checks.append(check(f"{name}: m_x of the cell at the edge x = 0", M[np.argmin(x), 0], 0.2, below=False))

    print("Bulk DMI, periodic box: energy and field of a smooth helical state")
    Lb = (80e-9, 40e-9, 40e-9)
    meshes = {
        "prisms": lambda n: box_grid(4 * n, 2 * n, 2 * n, *Lb),
        "Kuhn tetrahedra": lambda n: kuhn_box(4 * n, 2 * n, 2 * n, *Lb),
        "jittered tetrahedra": lambda n: kuhn_box(4 * n, 2 * n, 2 * n, *Lb, jitter=0.2),
    }
    for name, make in meshes.items():
        eE, eH = [], []
        for n in (2, 4):
            g = make(n)
            cen, vol = geometry(g)
            m, curl = helical_state(cen, Lb)
            H1, E1 = field_energy(g, m, 0.0, pbc=(1, 1, 1), cuda=cuda, dmi_bulk=D)
            H0, E0 = field_energy(g, m, 0.0, pbc=(1, 1, 1), cuda=cuda)
            Hd, Hc = H1 - H0, -2 * D / (MU0 * MS) * curl
            eE.append(abs((E1 - E0) / np.sum(vol * D * np.sum(m * curl, axis=1)) - 1))
            eH.append(np.sqrt(np.sum(vol[:, None] * (Hd - Hc) ** 2) / np.sum(vol[:, None] * Hc ** 2)))
            Efld = -0.5 * MU0 * MS * np.sum(vol[:, None] * m * Hd)
        checks.append(check(f"bulk, {name}: DMI energy error, n = 4", eE[1], 4e-2))
        checks.append(check(f"bulk, {name}: energy error ratio n = 2 / n = 4", eE[0] / eE[1], 3.0, below=False))
        checks.append(check(f"bulk, {name}: energy from the field against the energy returned",
                            abs(Efld / (E1 - E0) - 1), 1e-9))
        if name != "jittered tetrahedra":
            checks.append(check(f"bulk, {name}: DMI field error, n = 4", eH[1], 0.2))
            checks.append(check(f"bulk, {name}: field error ratio n = 2 / n = 4", eH[0] / eH[1], 1.7, below=False))

    print("Bulk and interfacial DMI together, free surfaces: the field is the gradient of an energy")
    for name, g in (("prisms", box_grid(12, 6, 2, Lx, Ly, Lz)),
                    ("jittered tetrahedra", kuhn_box(12, 6, 2, Lx, Ly, 6e-9, jitter=0.2))):
        cen, vol = geometry(g)
        rng = np.random.default_rng(3)
        ms = [v / np.linalg.norm(v, axis=1, keepdims=True) for v in rng.normal(size=(2, len(cen), 3))]
        Hd = [field_energy(g, mm, D, cuda=cuda, dmi_bulk=0.7 * D)[0] - field_energy(g, mm, 0.0, cuda=cuda)[0]
              for mm in ms]
        a = np.sum(vol[:, None] * ms[0] * Hd[1])
        b = np.sum(vol[:, None] * ms[1] * Hd[0])
        checks.append(check(f"bulk + interfacial, {name}: |m1.V.H(m2) - m2.V.H(m1)| / |m1.V.H(m2)|",
                            abs(a - b) / abs(a), 1e-10))

    print("Bulk DMI: edge twist of a perpendicular strip")
    for name, g in (("prisms", box_grid(100, 4, 4, Ls, 8e-9, 8e-9)),
                    ("Kuhn tetrahedra", kuhn_box(100, 4, 4, Ls, 8e-9, 8e-9)),
                    ("jittered tetrahedra", kuhn_box(100, 4, 4, Ls, 8e-9, 8e-9, jitter=0.2))):
        cen, _ = geometry(g)
        p = problem(g, np.tile([0.0, 0.02, 1.0], (len(cen), 1)), 0.0, pbc=(0, 1, 1), K0=K,
                    solver="explicit", gamma=2.21e5, cuda=cuda, dmi_bulk=Dt)
        r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=1)
        M = np.asarray(r[1])[-1, :, 0, :]
        x = cen[:, 0]
        ref = 2 * np.arctan(np.tan(th_e / 2) * np.exp(-x / delta)) \
            - 2 * np.arctan(np.tan(th_e / 2) * np.exp(-(Ls - x) / delta))
        err = np.max(np.abs(np.arctan2(M[:, 1], M[:, 2]) - ref))
        checks.append(check(f"bulk, {name}: max |theta - analytical profile| [rad], h = 0.4 delta", err, 5e-3))
        checks.append(check(f"bulk, {name}: m_y of the cell at the edge x = 0", M[np.argmin(x), 1], 0.2, below=False))
        checks.append(check(f"bulk, {name}: max |m_x|", np.max(np.abs(M[:, 0])), 1e-3))

    print("Uniform grid: the field of the same cells as unstructured prisms")
    for name, pbc in (("free surfaces", (0, 0, 0)), ("periodic along x and y", (1, 1, 0)),
                      ("periodic along x, y and z", (1, 1, 1))):
        gu = uniform_grid(12, 6, 4, Lx, Ly, 8e-9)
        gp = ("box", gu[1], gu[2])
        rng = np.random.default_rng(5)
        mm = rng.normal(size=(len(gu[1]), 3))
        mm /= np.linalg.norm(mm, axis=1, keepdims=True)
        Hu, Eu = field_energy(gu, mm, D, pbc=pbc, cuda=cuda, dmi_bulk=0.7 * D)
        Hp, Ep = field_energy(gp, mm, D, pbc=pbc, cuda=cuda, dmi_bulk=0.7 * D)
        H0, E0 = field_energy(gu, mm, 0.0, pbc=pbc, cuda=cuda)
        checks.append(check(f"uniform, {name}: max |H - H(prisms)| / max |H_DMI|",
                            np.max(np.abs(Hu - Hp)) / np.max(np.abs(Hu - H0)), 1e-10))
        checks.append(check(f"uniform, {name}: |E - E(prisms)| / |E_DMI|", abs(Eu - Ep) / abs(Eu - E0), 1e-10))
        checks.append(check(f"uniform, {name}: max |H_DMI| / max |H_exchange|, not small",
                            np.max(np.abs(Hu - H0)) / np.max(np.abs(H0)), 0.01, below=False))

    print("D per cell: kink of the perpendicular strip where D jumps")
    th_i = np.arcsin(Dt / (4 * np.sqrt(A * K)))

    def tail(s, th0):
        return 2 * np.arctan(np.tan(th0 / 2) * np.exp(-s / delta))

    strips = (("prisms", box_grid(100, 4, 1, Ls, 8e-9, 2e-9), False),
              ("Kuhn tetrahedra", kuhn_box(100, 4, 1, Ls, 8e-9, 2e-9), False),
              ("uniform grid", uniform_grid(100, 4, 1, Ls, 8e-9, 2e-9), False),
              ("bulk, prisms", box_grid(100, 4, 4, Ls, 8e-9, 8e-9), True),
              ("bulk, uniform grid", uniform_grid(100, 4, 4, Ls, 8e-9, 8e-9), True))
    for name, g, bulk in strips:
        cen, _ = geometry(g)
        x = cen[:, 0]
        left = x < Ls / 2
        for case, Dc, ref in (
                ("D | 0", np.where(left, Dt, 0.0), tail(x, th_e) - tail(np.abs(x - Ls / 2), th_i)),
                ("D | -D", np.where(left, Dt, -Dt),
                 tail(x, th_e) - tail(np.abs(x - Ls / 2), th_e) + tail(Ls - x, th_e))):
            m0 = np.tile([0.0, 0.02, 1.0] if bulk else [0.02, 0.0, 1.0], (len(cen), 1))
            p = problem(g, m0, 0.0 if bulk else Dc, pbc=(0, 1, 1) if bulk else (0, 1, 0), K0=K,
                        solver="explicit", gamma=2.21e5, cuda=cuda, dmi_bulk=Dc if bulk else 0.0)
            r = p.run_simulation(t_end=1e-9, nt=2, fct_h_ext=lambda t: np.zeros((len(t), 3)), nt_h_ext=1)
            M = np.asarray(r[1])[-1, :, 0, :]
            th = np.arctan2(M[:, 1 if bulk else 0], M[:, 2])
            mid = np.argmin(np.abs(x - Ls / 2))
            checks.append(check(f"{name}, {case}: max |theta - analytical profile| [rad]", np.max(np.abs(th - ref)), 1e-2))
            checks.append(check(f"{name}, {case}: theta next to the jump / analytical value", th[mid] / ref[mid], 0.9,
                                below=False))

    if cuda:
        print("GPU: the field of the CPU (the DMI operator is applied with the exchange operator)")
        for name, g in (("jittered tetrahedra", kuhn_box(12, 6, 2, Lx, Ly, 6e-9, jitter=0.2)),
                        ("uniform grid", uniform_grid(12, 6, 4, Lx, Ly, 8e-9))):
            rng = np.random.default_rng(7)
            mm = rng.normal(size=(len(geometry(g)[0]), 3))
            mm /= np.linalg.norm(mm, axis=1, keepdims=True)
            Hg, Eg = field_energy(g, mm, D, cuda=True, dmi_bulk=0.7 * D)
            Hc, Ec = field_energy(g, mm, D, cuda=False, dmi_bulk=0.7 * D)
            H0, _ = field_energy(g, mm, 0.0, cuda=False)
            checks.append(check(f"GPU, {name}: max |H - H(CPU)| / max |H_DMI|",
                                np.max(np.abs(Hg - Hc)) / np.max(np.abs(Hc - H0)), 1e-10))
            checks.append(check(f"GPU, {name}: |E - E(CPU)| / |E|", abs(Eg - Ec) / abs(Ec), 1e-10))
    return checks


if __name__ == "__main__":
    import sys

    results = run_test(cuda="cuda" in sys.argv[1:])
    print("all passed" if all(c["passed"] for c in results) else "FAILED")
