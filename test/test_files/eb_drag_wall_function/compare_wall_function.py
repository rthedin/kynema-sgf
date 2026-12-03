#!/usr/bin/env python3
"""Check eb_drag_wall_function against its closed-form solutions.

A solid slab fills the periodic x-y plane for 103 m < z < 203 m, on a mesh with
dz = 10 m. Both faces cut cells: eb_blank = 0.7 in k = 10 and 0.3 in k = 20.
The flow starts at u = U0 everywhere. With no viscosity and u = u(z), only
EBDragForcing acts. With the log-law wall model, the wall cells are the first
mostly-fluid cells, k = 9 and k = 20, and they have no drag:

    du/dt = -a u^2,   u(t) = U0 / (1 + a U0 t),

with a = (kappa / ln(h / z0))^2 / dz and h the distance from the wall to the
fluid centroid: h = dz / 2 + (1 - 0.7) dz = 8 m in k = 9 (next to the cut cell
k = 10) and h = (1 - 0.3) dz / 2 = 3.5 m in k = 20. In the mostly-solid cells
du/dt = -b (Cd / dz) u, with b = 0.7 in k = 10 and 1 in k = 11 to 19. Elsewhere
in the fluid u stays at U0. The script extracts u(z) at the domain center with
amrex_fextract and checks:

  1. eb_blank is 0.7 in k = 10, 1 in k = 11 to 19, 0.3 in k = 20 and 0
     elsewhere;
  2. u in the fluid away from the slab equals U0 exactly;
  3. u in k = 9 to 20 equals the explicit (forward Euler) update of its
     equation to round-off;
  4. u in k = 9 and k = 20 lies within the forward Euler error bound
     dt t max|u''| / 2 of the closed-form solution.

Usage:
    compare_wall_function.py --fextract <amrex_fextract> --plotfile plt00100 \
        [--dt 0.5]
"""

import argparse
import math
import pathlib
import subprocess
import sys
import tempfile

U0 = 10.0
DRAG_COEFFICIENT = 1.0
DZ = 10.0
Z0 = 0.1
KAPPA = 0.41
B_LOW = 0.7  # cut cell k = 10 at the bottom of the slab
B_CUT = 0.3  # cut cell k = 20 at the top of the slab
K_FACE = 9  # fluid wall cell below the slab, next to the cut cell k = 10
K_LOW = 10
K_CUT = 20  # mostly-fluid cut wall cell at the top of the slab


def coefficient(h):
    """(kappa / ln(h / z0))^2 / dz"""
    return (KAPPA / math.log(h / Z0)) ** 2 / DZ


A9 = coefficient((0.5 + (1.0 - B_LOW)) * DZ)
A20 = coefficient(0.5 * (1.0 - B_CUT) * DZ)
LAM_LOW = B_LOW * DRAG_COEFFICIENT / DZ
LAM_SLAB = DRAG_COEFFICIENT / DZ


def euler(f, dt, nsteps):
    u = U0
    for _ in range(nsteps):
        u = u + dt * f(u)
    return u


def extract(fextract, plotfile):
    """Return the time and a list of (z, u, eb_blank) at the domain center."""
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp) / "slice.dat"
        subprocess.run(
            [
                fextract,
                "-d",
                "2",
                "-v",
                "velocityx eb_blank",
                "-e",
                "-p",
                "16",
                "-s",
                str(out),
                plotfile,
            ],
            check=True,
            cwd=tmp,
            stdout=subprocess.DEVNULL,
        )
        time = None
        rows = []
        for line in out.read_text().splitlines():
            if line.startswith("# time"):
                time = float(line.split("=")[1])
            elif not line.startswith("#") and line.strip():
                rows.append(tuple(float(v) for v in line.split()))
    return time, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--fextract", required=True)
    parser.add_argument("--plotfile", required=True)
    parser.add_argument(
        "--dt", type=float, default=0.5, help="time.fixed_dt of the run (s)"
    )
    args = parser.parse_args()
    dt = args.dt

    # amrex_fextract runs in a temporary directory: pass absolute paths
    time, rows = extract(
        str(pathlib.Path(args.fextract).resolve()),
        str(pathlib.Path(args.plotfile).resolve()),
    )
    nsteps = round(time / dt)

    def f9(u):
        return -A9 * u * abs(u)

    def f20(u):
        return -A20 * u * abs(u)

    def flow(u):
        return -LAM_LOW * u

    def fslab(u):
        return -LAM_SLAB * u

    euler9 = euler(f9, dt, nsteps)
    euler20 = euler(f20, dt, nsteps)
    euler_low = euler(flow, dt, nsteps)
    euler_slab = euler(fslab, dt, nsteps)
    exact9 = U0 / (1.0 + A9 * U0 * time)
    exact20 = U0 / (1.0 + A20 * U0 * time)
    # u'' = f'(u) f(u) = 2 a^2 u^3 is largest at u = U0 (u decreases)
    bound9 = 0.5 * dt * time * 2.0 * A9 * A9 * U0**3
    bound20 = 0.5 * dt * time * 2.0 * A20 * A20 * U0**3

    failures = []
    for z, u, blank in rows:
        k = int(z // DZ)
        if k == K_CUT:
            b_exact, u_euler = B_CUT, euler20
        elif k == K_LOW:
            b_exact, u_euler = B_LOW, euler_low
        elif K_LOW < k < K_CUT:
            b_exact, u_euler = 1.0, euler_slab
        elif k == K_FACE:
            b_exact, u_euler = 0.0, euler9
        else:
            b_exact, u_euler = 0.0, None
        if abs(blank - b_exact) > 1.0e-12:
            failures.append(f"z = {z}: eb_blank = {blank}, not {b_exact}")
        if u_euler is None:
            if u != U0:
                failures.append(f"z = {z}: u = {u!r} in the fluid, not {U0}")
        elif abs(u - u_euler) > 1.0e-12 * U0:
            failures.append(
                f"z = {z}: u = {u:.15f}, forward Euler {u_euler:.15f}"
            )
        if k == K_FACE and abs(u - exact9) > bound9:
            failures.append(
                f"k = 9: u = {u:.9f}, closed form {exact9:.9f}, "
                f"bound {bound9:.3e}"
            )
        if k == K_CUT and abs(u - exact20) > bound20:
            failures.append(
                f"k = 20: u = {u:.9f}, closed form {exact20:.9f}, "
                f"bound {bound20:.3e}"
            )

    u9 = [u for z, u, _ in rows if int(z // DZ) == K_FACE]
    u20 = [u for z, u, _ in rows if int(z // DZ) == K_CUT]
    print(f"t = {time}, steps = {nsteps}")
    print(f"a9 = {A9:.12e} 1/m, a20 = {A20:.12e} 1/m")
    print(
        f"k = 9:  u = {u9[0]:.12f}, forward Euler {euler9:.12f}, "
        f"closed form {exact9:.12f}"
    )
    print(
        f"k = 20: u = {u20[0]:.12f}, forward Euler {euler20:.12f}, "
        f"closed form {exact20:.12f}"
    )
    if failures:
        print("FAIL")
        for f in failures:
            print("  " + f)
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
