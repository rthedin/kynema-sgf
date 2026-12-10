#!/usr/bin/env python3
"""Compare the side-wall treatments of DragTempForcing and DragForcing.

Runs terrain_side_wall_log_law.inp once per treatment (or reads existing plot
files with --no-run): DragTempForcing.side_wall_treatment = open, adiabatic
and log_law with DragForcing.side_wall_treatment = open, and with --momentum
also both set to log_law. Reports, at the last step:

- the mean temperature of the fluid cells next to an x or y wall of the
  blanked building, below the roof (the cells that the side walls heat);
- the mean temperature of the fluid cells right above the roof (heated
  through the roof face, which no treatment changes);
- the heat stored in the fluid relative to the initial 300 K,
  sum(T - 300) dV, in K m^3;
- the mean wind speed of the side-wall air cells and of the blanked wall
  cells.

Needs numpy only (matplotlib for the optional figure). Reads single-level,
uncompressed AMReX plot files.
"""

import argparse
import pathlib
import subprocess

import numpy as np

# (label, DragTempForcing.side_wall_treatment, DragForcing...)
CASES = (
    ("open", "open", "open"),
    ("adiabatic", "adiabatic", "open"),
    ("log_law", "log_law", "open"),
)
MOMENTUM_CASE = ("log_law + momentum", "log_law", "log_law")


def read_plotfile(path):
    """Return (names, dict name -> 3-D array, dx) of a single-level plot file."""
    path = pathlib.Path(path)
    lines = (path / "Header").read_text().split("\n")
    nvars = int(lines[1])
    names = lines[2 : 2 + nvars]
    pos = 2 + nvars
    pos += 1  # spacedim
    pos += 1  # time
    finest = int(lines[pos])
    pos += 1
    if finest != 0:
        raise ValueError("only single-level plot files are supported")
    pos += 2  # prob_lo, prob_hi
    pos += 1  # ref ratio (empty)
    dom = lines[pos].replace("(", " ").replace(")", " ").replace(",", " ")
    lo_hi = [int(v) for v in dom.split()[:6]]
    shape = tuple(lo_hi[3 + d] - lo_hi[d] + 1 for d in range(3))
    pos += 2  # domain, level steps
    dx = [float(v) for v in lines[pos].split()]
    data = np.zeros((nvars,) + shape)
    cell_h = (path / "Level_0" / "Cell_H").read_text().split("\n")
    boxes = []
    fabs = []
    for line in cell_h:
        if line.startswith("(("):
            b = line.replace("(", " ").replace(")", " ").replace(",", " ")
            boxes.append([int(v) for v in b.split()[:6]])
        if line.startswith("FabOnDisk:"):
            _, fname, offset = line.split()
            fabs.append((fname, int(offset)))
    for box, (fname, offset) in zip(boxes, fabs):
        with open(path / "Level_0" / fname, "rb") as f:
            f.seek(offset)
            f.readline()  # FAB header
            n = [box[3 + d] - box[d] + 1 for d in range(3)]
            a = np.fromfile(f, dtype="<f8", count=nvars * n[0] * n[1] * n[2])
        a = a.reshape((nvars, n[2], n[1], n[0])).transpose(0, 3, 2, 1)
        data[
            :,
            box[0] : box[3] + 1,
            box[1] : box[4] + 1,
            box[2] : box[5] + 1,
        ] = a
    return names, {nm: data[i] for i, nm in enumerate(names)}, dx


def metrics(plt):
    """Side-wall, roof and stored-heat metrics of one plot file."""
    _, f, dx = read_plotfile(plt)
    blank = f["terrain_blank"] > 0.5
    temp = f["temperature"]
    fluid = ~blank
    # Fluid cells with a blanked x or y neighbour (periodic in x and y)
    side = np.zeros_like(blank)
    for axis in (0, 1):
        for shift in (1, -1):
            side |= np.roll(blank, shift, axis=axis)
    side &= fluid
    # Fluid cells with a blanked cell below: the roof (the ground is not
    # blanked: TerrainDrag blanks only cells above prob_lo)
    roof = np.zeros_like(blank)
    roof[:, :, 1:] = blank[:, :, :-1]
    roof &= fluid
    dv = dx[0] * dx[1] * dx[2]
    # Blanked cells with a fluid x or y neighbour (the wall surface)
    edge = np.zeros_like(blank)
    for axis in (0, 1):
        for shift in (1, -1):
            edge |= np.roll(fluid, shift, axis=axis)
    edge &= blank
    # Rough advective heat flux out of the walls through the x and y faces:
    # face velocity from the mean of the two cells, upwind temperature
    adv = 0.0
    for axis, vel in ((0, f["velocityx"]), (1, f["velocityy"])):
        vf = 0.5 * (vel + np.roll(vel, -1, axis=axis))
        blank_hi = np.roll(blank, -1, axis=axis)
        t_up = np.where(vf > 0, temp, np.roll(temp, -1, axis=axis))
        sign = np.where(blank, 1.0, -1.0)
        adv += np.sum(
            np.where(blank != blank_hi, vf * (t_up - 300.0) * sign, 0.0)
        ) * dx[(axis + 1) % 3] * dx[2]
    speed = np.sqrt(
        f["velocityx"] ** 2 + f["velocityy"] ** 2 + f["velocityz"] ** 2
    )
    return {
        "speed_side": speed[side].mean(),
        "speed_edge": speed[edge].mean(),
        "edge": temp[edge].mean(),
        "adv": adv,
        "side": temp[side].mean(),
        "roof": temp[roof].mean(),
        "stored": ((temp - 300.0) * fluid).sum() * dv,
        "n_side": int(side.sum()),
    }


def main():
    """Run the three treatments and print the table."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--exe", default="kynema_sgf", help="solver")
    parser.add_argument("--steps", type=int, default=400, help="time steps")
    parser.add_argument("--no-run", action="store_true", help="reuse plots")
    parser.add_argument("--plot", help="write a bar chart to this file")
    parser.add_argument(
        "--soil", type=float, default=320.0, help="soil temperature (K)"
    )
    parser.add_argument(
        "--outdir",
        default=".",
        help="directory for the plot files (default: current directory)",
    )
    parser.add_argument(
        "--momentum",
        action="store_true",
        help="also run DragForcing.side_wall_treatment = log_law",
    )
    args = parser.parse_args()
    here = pathlib.Path(__file__).resolve().parent
    outdir = pathlib.Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    cases = CASES + ((MOMENTUM_CASE,) if args.momentum else ())
    rows = {}
    for label, tr, mom in cases:
        tag = tr if mom == "open" else f"{tr}_mom"
        prefix = f"plt_{tag}_{args.soil:g}K_"
        plt = outdir / f"{prefix}{args.steps:05d}"
        if not args.no_run:
            subprocess.run(
                [
                    args.exe,
                    str(here / "terrain_side_wall_log_law.inp"),
                    f"TerrainDrag.terrain_file={here / 'terrain.amrwind'}",
                    f"DragTempForcing.side_wall_treatment={tr}",
                    f"DragForcing.side_wall_treatment={mom}",
                    f"time.max_step={args.steps}",
                    f"time.plot_interval={args.steps}",
                    f"DragTempForcing.soil_temperature={args.soil}",
                    f"io.plot_file={prefix}",
                ],
                cwd=outdir,
                check=True,
                stdout=subprocess.DEVNULL,
            )
        rows[label] = metrics(plt)
    print(f"After {args.steps} steps; soil {args.soil:g} K, air 300 K")
    print("| side_wall_treatment | wall (blanked) cells (K) "
          "| side-wall air cells (K) | roof air cells (K) "
          "| heat stored in air (K m^3) | advected out of walls (K m^3/s) "
          "| speed, side-wall air (m/s) | speed, wall cells (m/s) |")
    print("|---|---|---|---|---|---|---|---|")
    for label, _, _ in cases:
        r = rows[label]
        print(f"| {label} | {r['edge']:.3f} | {r['side']:.3f} "
              f"| {r['roof']:.3f} | {r['stored']:.4g} | {r['adv']:.3g} "
              f"| {r['speed_side']:.3f} | {r['speed_edge']:.3f} |")
    print(f"({rows['open']['n_side']} side-wall cells)")
    if args.plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(5, 3.2))
        labels = [c[0] for c in cases]
        vals = [rows[lb]["side"] - 300.0 for lb in labels]
        ax.bar(labels, vals, color="#4c78a8")
        ax.set_ylabel("side-wall cell T - 300 K")
        ax.set_title(f"Heated block, {args.steps} steps")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150)


if __name__ == "__main__":
    main()
