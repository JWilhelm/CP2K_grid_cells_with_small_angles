#!/usr/bin/env python3
"""Direct summation of one s-s Gaussian product on a periodic grid.

Independent reference for the grid kernels of CP2K (src/grid): every grid
point and every periodic image inside the sphere of radius R around the
Gaussian centre is summed explicitly with exp(-zetp*r**2), no tables, no
recursions.  The task files written here use the format "#Grid task v10" of
src/grid/grid_replay.c.

  python3 direct_sum.py check <task file>      compare with a task file
  python3 direct_sum.py scan <outdir>          write the angle-scan tasks
"""
import sys
from pathlib import Path

import numpy as np


def read_task(path):
    head, grid = {}, {}
    for line in Path(path).read_text().splitlines():
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if w[0] == "grid":
            grid[tuple(int(x) for x in w[1:4])] = float(w[4])
        elif w[0] in ("dh", "dh_inv", "virial"):
            head.setdefault(w[0], [None] * 3)[int(w[1])] = [float(x) for x in w[2:]]
        else:
            head.setdefault(w[0], w[1:])
    return head, grid


def gaussian_sum(dh, ra, npts, radius, zetp, potential=None):
    """Return (grid, hab, dhab_dra, virial_sum) of g(r) = exp(-zetp*|r-ra|^2).

    grid[i,j,k] = sum over images of g, hab = sum V*g,
    dhab_dra    = sum V * 2*zetp*(r - ra) * g,
    virial_sum  = sum V * 2*zetp*(r - ra)_a (r - ra)_b * g.
    """
    dh = np.asarray(dh)
    ra = np.asarray(ra)
    n = np.asarray(npts)
    gp = ra @ np.linalg.inv(dh)
    # image range: every lattice translation whose cube can touch the sphere
    hinv = np.linalg.inv(dh * n[:, None])
    ext = radius * np.linalg.norm(hinv, axis=0) + 1.0
    idx = np.stack(np.meshgrid(*[np.arange(m) for m in n], indexing="ij"), -1)
    grid = np.zeros(tuple(n))
    hab = 0.0
    force = np.zeros(3)
    vir = np.zeros((3, 3))
    frac_c = gp / n
    lo = np.floor(frac_c - ext).astype(int)
    hi = np.ceil(frac_c + ext).astype(int)
    for a in range(lo[0], hi[0] + 1):
        for b in range(lo[1], hi[1] + 1):
            for c in range(lo[2], hi[2] + 1):
                ijk = idx + n * np.array([a, b, c])
                r = ijk @ dh - ra
                r2 = np.einsum("...i,...i", r, r)
                inside = r2 <= radius * radius
                if not inside.any():
                    continue
                g = np.where(inside, np.exp(-zetp * np.where(inside, r2, 0.0)), 0.0)
                grid += g
                if potential is not None:
                    vg = potential * g
                    hab += vg.sum()
                    force += 2.0 * zetp * np.einsum("ijk,ijkx->x", vg, r)
                    vir += 2.0 * zetp * np.einsum("ijk,ijkx,ijky->xy", vg, r, r)
    return grid, hab, force, vir


def check(path):
    h, gref = read_task(path)
    assert h["la_max"] == ["0"] and h["lb_max"] == ["0"], "s-s tasks only"
    zeta, zetb = float(h["zeta"][0]), float(h["zetb"][0])
    assert float(h["rab"][0]) == float(h["rab"][1]) == float(h["rab"][2]) == 0.0
    npts = [int(x) for x in h["npts_global"]]
    assert npts == [int(x) for x in h["npts_local"]]
    ra = [float(x) for x in h["ra"]]
    rscale = float(h["rscale"][0])
    pab = float(h["pab"][2])
    radius = float(h["radius"][0])
    shift = [int(x) for x in h["shift_local"]]
    assert shift == [0, 0, 0]
    g, *_ = gaussian_sum(h["dh"], ra, npts, radius, zeta + zetb)
    rho = rscale * pab * g
    full = np.zeros(npts)
    for k, v in gref.items():
        full[k] = v
    print(f"{path}: max |grid - ref| = {np.abs(rho - full).max():.3e}"
          f"  (max |ref| {np.abs(full).max():.3e})")
    # integrate with V = the reference grid
    _, hab, force, vir = gaussian_sum(h["dh"], ra, npts, radius, zeta + zetb, full)
    hab_ref = float(h["hab"][2])
    fa = np.array([float(x) for x in h["force_a"]])
    vref = np.array(h["virial"])
    print(f"  hab {hab:.15e} ref {hab_ref:.15e}")
    print(f"  dhab/dra*pab {pab * force} ref force_a {fa}")
    print(f"  virial*pab diag {pab * np.diag(vir)} ref {np.diag(vref)}")


def rhombohedral_dh(alpha_deg, a_len, npts):
    """Cell vectors of length a_len with all three angles alpha (z = 3-fold axis)."""
    al = np.radians(alpha_deg)
    cz = np.sqrt((1.0 + 2.0 * np.cos(al)) / 3.0)
    s = np.sqrt(1.0 - cz * cz)
    vecs = []
    for m in range(3):
        phi = 2.0 * np.pi * m / 3.0
        vecs.append(a_len * np.array([s * np.cos(phi), s * np.sin(phi), cz]))
    return np.array(vecs) / npts


def fmt(x):
    return f"{x:.20e}"


def write_task(path, dh, ra, npts, radius, zeta, rscale, pab, grid, hab, force, vir):
    dh_inv = np.linalg.inv(dh)
    lines = ["#Grid task v10", "orthorhombic 0", "border_mask 0", "func 100",
             "la_max 0", "la_min 0", "lb_max 0", "lb_min 0",
             f"zeta {fmt(zeta)}", f"zetb {fmt(0.0)}", f"rscale {fmt(rscale)}"]
    lines += [f"dh {i} " + " ".join(fmt(x) for x in dh[i]) for i in range(3)]
    lines += [f"dh_inv {i} " + " ".join(fmt(x) for x in dh_inv[i]) for i in range(3)]
    lines += ["ra " + " ".join(fmt(x) for x in ra), "rab " + " ".join(fmt(0.0) for _ in range(3))]
    lines += [f"npts_global {npts} {npts} {npts}", f"npts_local {npts} {npts} {npts}",
              "shift_local 0 0 0", "border_width 0 0 0", f"radius {fmt(radius)}",
              "o1 0", "o2 0", "n1 1", "n2 1", f"pab 0 0 {fmt(pab)}"]
    nz = [(i, j, k) for k in range(npts) for j in range(npts) for i in range(npts)
          if grid[i, j, k] != 0.0]
    lines.append(f"ngrid_nonzero {len(nz)}")
    lines += [f"grid {i} {j} {k} {fmt(grid[i, j, k])}" for (i, j, k) in nz]
    lines.append(f"hab 0 0 {fmt(hab)}")
    lines.append("force_a " + " ".join(fmt(x) for x in force))
    lines.append("force_b " + " ".join(fmt(0.0) for _ in range(3)))
    lines += [f"virial {i} " + " ".join(fmt(x) for x in vir[i]) for i in range(3)]
    lines.append("#THE_END")
    Path(path).write_text("\n".join(lines) + "\n")


def scan(outdir):
    """Se core Gaussian of Bi2Se3 in a rhombohedral cell, angle 20..90 degrees.

    Collocate task: grid = rscale*pab*sum_images g.
    Integrate task: grid = V, a smooth periodic potential of the fractional
    coordinates; hab, force_a and virial from the direct sum.
    """
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    zeta, rscale, pab, radius = 1.9523, -1.0, 2.9394, 7.302
    a_len, npts = 18.0, 24  # bohr, grid points per cell vector
    s = np.arange(npts) / npts
    s1, s2, s3 = np.meshgrid(s, s, s, indexing="ij")
    pot = (np.cos(2 * np.pi * s1) + 0.5 * np.sin(2 * np.pi * s2)
           + 0.25 * np.cos(2 * np.pi * (s3 + 0.1)))
    for alpha in np.arange(20.0, 90.01, 2.5):
        dh = rhombohedral_dh(alpha, a_len, npts)
        ra = 0.37 * dh[0] * npts + 0.21 * dh[1] * npts + 0.11 * dh[2] * npts
        g, hab, dra, vir = gaussian_sum(dh, ra, [npts] * 3, radius, zeta, pot)
        write_task(out / f"collocate_{alpha:05.1f}.task", dh, ra, npts, radius, zeta,
                   rscale, pab, rscale * pab * g, 0.0, np.zeros(3), np.zeros((3, 3)))
        write_task(out / f"integrate_{alpha:05.1f}.task", dh, ra, npts, radius, zeta,
                   rscale, pab, pot, hab, pab * dra, pab * vir)
        print(f"alpha {alpha:5.1f}  hab {hab: .15e}  force_a {pab * dra}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "check":
        for p in sys.argv[2:]:
            check(p)
    else:
        scan(sys.argv[2])
