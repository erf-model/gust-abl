#!/usr/bin/env python3
"""Wind libraries for Askervein, Bolund and Big Southern Butte: the blend against direct runs and the ensemble
against the masts (case Library_Validation).

    library_validation.py prepare WNTOOLS WORKDIR      terrain files, masts.csv and the YAML files in WORKDIR
    library_validation.py blend WORKDIR [--site S]     RT-13.6.1: blend at the measured direction vs the direct run
    library_validation.py ensemble WORKDIR [--site S]  RT-13.6.2: ensemble range at the masts vs the measurements
    library_validation.py cost WORKDIR                 PT-13.6.1: iterations per sector and per library

WNTOOLS is a checkout of windninja-tools (N. Wagenbrenner). WORKDIR holds the three case folders made by
tools/make_gust_case.py from askervein.yaml, bolund.yaml and butte.yaml; README.md gives the steps.
"""
import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))

# The measured cases: the direction of the direct run (degrees from), the inflow's reference speed and height,
# the masts' height and the upstream point (case frame, m from domain.center) where the inflow speed is taken.
SITES = {
    "askervein": dict(case_dir="askervein_library", center=(0.0, 0.0), cases={"210": dict(uref=8.9, agl=10.0)}),
    "bolund": dict(case_dir="bolund_library", center=(0.0, 0.0),
                   cases={"270": dict(uref=10.9, agl=5.0), "239": dict(uref=8.7, agl=5.0),
                          "90": dict(uref=7.6, agl=5.0)}),
    "bsb": dict(case_dir="butte_library", center=(9555.0, 11145.0), cases={"222": dict(uref=8.3, agl=3.0)}),
}
SECTORS = [5.0 + 10.0 * i for i in range(36)]
YAML = {"askervein": "askervein.yaml", "bolund": "bolund.yaml", "bsb": "butte.yaml"}
BOLUND_WATER = 0.75      # m: Bolund's water level in bolund.xyz (the blind comparison's case description)
BOLUND_PAD_Y = 330.0     # m: bolund.xyz is padded with water out to |y| = this (the tif ends at |y| = 210 m)


# ---------------------------------------------------------------------------------------------------------------
def erf_grid_to_xyz(src, out):
    """extern_erf/askervein.txt (nx, ny, the x values, the y values, z with x fastest) as x y z points."""
    vals = [float(v) for v in open(src).read().split()]
    nx, ny = int(vals[0]), int(vals[1])
    xs = vals[2:2 + nx]
    ys = vals[2 + nx:2 + nx + ny]
    zs = vals[2 + nx + ny:]
    if len(zs) != nx * ny:
        sys.exit(f"{src}: {len(zs)} heights, expected {nx} x {ny}")
    with open(out, "w") as f:
        f.write(f"# {os.path.basename(src)}: {nx} x {ny} points (the frame of the Askervein masts)\n")
        for j in range(ny):
            for i in range(nx):
                f.write(f"{xs[i]:.3f} {ys[j]:.3f} {zs[j * nx + i]:.3f}\n")


def pad_bolund(path):
    """Extend bolund.xyz with water (z = 0.75 m) on the same 1 m spacing out to |y| = BOLUND_PAD_Y, so a square
    domain fits: the tif covers |y| <= 210 m only, and Bolund stands in the fjord there."""
    pts = [l for l in open(path) if l[0] != "#"]
    xs = sorted({float(l.split()[0]) for l in pts})
    ys = sorted({float(l.split()[1]) for l in pts})
    dy = ys[1] - ys[0]
    extra = []
    y = ys[-1] + dy
    while y <= BOLUND_PAD_Y + 1e-9:
        extra.append(y)
        y += dy
    y = ys[0] - dy
    while y >= -BOLUND_PAD_Y - 1e-9:
        extra.append(y)
        y -= dy
    with open(path, "a") as f:
        for y in extra:
            for x in xs:
                f.write(f"{x:.3f} {y:.3f} {BOLUND_WATER:.3f}\n")
    print(f"{path}: {len(extra)} rows of water added out to |y| = {BOLUND_PAD_Y} m")


def prepare(a):
    os.makedirs(a.workdir, exist_ok=True)
    wn = os.path.join(ROOT, "Tests", "Real_Terrain", "WindNinja2019", "windninja2019.py")
    subprocess.run([sys.executable, wn, "prepare", os.path.abspath(a.wntools), os.path.abspath(a.workdir)],
                   check=True)
    pad_bolund(os.path.join(a.workdir, "bolund.xyz"))
    erf_grid_to_xyz(os.path.join(ROOT, "extern_erf", "askervein.txt"), os.path.join(a.workdir, "askervein.xyz"))
    for y in YAML.values():
        shutil.copyfile(os.path.join(HERE, y), os.path.join(a.workdir, y))
    print(f"{a.workdir}: terrain, masts.csv and the case files written")


# ---------------------------------------------------------------------------------------------------------------
# Pre-registered (README, written before the runs): the targets of RT-13.6.1 and the members of RT-13.6.2.
UPSTREAM = {"askervein": 1800.0, "bolund": 180.0, "bsb": 3000.0}   # m upstream of domain.center along the case's
#                                         direction: where the wind is scaled to the case's inflow speed
BLEND_MAST_RMS = 0.02      # RT-13.6.1: RMS of |blend - direct| at the masts, over the inflow speed
BLEND_FIELD_RMS = 0.02     # RT-13.6.1: RMS over the interior columns, over the inflow speed
FACE_CELLS = 4             # columns next to each lateral face left out of the field statistics
SPREAD_DIRECTIONS = [-15.0, -10.0, -5.0, 0.0, 5.0, 10.0, 15.0]   # RT-13.6.2 members: degrees about the case's
SPREAD_SPEEDS = [0.9, 1.0, 1.1]                                    # and times its inflow speed, equal weights
THRESHOLDS = (0.25, 0.5, 1.0)   # m/s: columns where |blend - direct| exceeds each (counts reported)


def library_dir(workdir, site):
    return os.path.join(workdir, SITES[site]["case_dir"])


def upstream_point(site, direction):
    """(x, y) case frame: UPSTREAM[site] m from the domain centre towards where the wind comes from."""
    r = UPSTREAM[site]
    a = math.radians(direction)
    return (r * math.sin(a), r * math.cos(a))


def read_masts(workdir, site, case):
    rows = [r for r in csv.DictReader(open(os.path.join(workdir, "masts.csv")))
            if r["site"] == site and r["case"] == case]
    cx, cy = SITES[site]["center"]
    return [dict(r, xc=float(r["x"]) - cx, yc=float(r["y"]) - cy) for r in rows]


def direct_fields(workdir, site, case, height):
    """u, v (nx, ny) of the direct run at the case's direction and height, and the column centres."""
    from gust_library import index
    entry, stored, grid, _ = index.sector(os.path.join(library_dir(workdir, site), "dir_%03d" % int(case)),
                                          [height], None)
    if not entry["converged"]:
        raise SystemExit("%s %s: the direct run did not reach the steady verdict (%s)" % (site, case, entry["status"]))
    return stored["u"][0], stored["v"][0], grid["x"], grid["y"], entry


def scaled(u, v, x, y, site, case):
    """u, v scaled so that the horizontal speed at the upstream point is the case's inflow speed."""
    from gust_library.sample import at_point
    px, py = upstream_point(site, float(case))
    s = math.hypot(float(at_point(x, y, u, px, py)), float(at_point(x, y, v, px, py)))
    f = SITES[site]["cases"][case]["uref"] / s
    return u * f, v * f


def interior(a):
    return a[FACE_CELLS:-FACE_CELLS, FACE_CELLS:-FACE_CELLS]


def blend(a):
    import numpy as np
    from gust_library import Library
    from gust_library.sample import at_point
    ok = True
    print("RT-13.6.1: the 36-sector blend at the measured direction against the direct run")
    print("%-9s %4s %6s %9s %9s %9s %9s %9s  %s" % ("site", "case", "masts", "mast RMS", "mast max", "field RMS",
                                                    "field max", "ref", "columns |dS| > 0.25 / 0.5 / 1 m/s"))
    for site in ([a.site] if a.site else SITES):
        lib = Library(library_dir(a.workdir, site))
        for case, c in SITES[site]["cases"].items():
            h = c["agl"]
            du, dv, x, y, _ = direct_fields(a.workdir, site, case, h)
            du, dv = scaled(du, dv, x, y, site, case)
            w = lib.wind(float(case), 1.0, h)
            bu, bv = scaled(w["u"], w["v"], x, y, site, case)
            ds = np.hypot(bu, bv) - np.hypot(du, dv)
            dsi = interior(ds)
            masts = read_masts(a.workdir, site, case)
            dm = np.array([float(at_point(x, y, ds, m["xc"], m["yc"])) for m in masts])
            u0 = c["uref"]
            mast_rms, mast_max = float(np.sqrt(np.mean(dm ** 2))) / u0, float(np.abs(dm).max()) / u0
            f_rms, f_max = float(np.sqrt(np.mean(dsi ** 2))) / u0, float(np.abs(dsi).max()) / u0
            counts = " / ".join("%d" % int((np.abs(dsi) > t).sum()) for t in THRESHOLDS)
            print("%-9s %4s %6d %8.2f%% %8.2f%% %8.2f%% %8.2f%% %8.2f  %s of %d" % (
                site, case, len(masts), 100 * mast_rms, 100 * mast_max, 100 * f_rms, 100 * f_max, u0, counts, dsi.size))
            ok &= mast_rms <= BLEND_MAST_RMS and f_rms <= BLEND_FIELD_RMS
            if a.out:
                np.savez(os.path.join(a.out, "blend_%s_%s.npz" % (site, case)), x=x, y=y, ds=ds,
                         direct=np.hypot(du, dv), blend=np.hypot(bu, bv), ground=w["ground"])
    print("RT-13.6.1 %s (targets: mast RMS <= %g %%, field RMS <= %g %%)"
          % ("PASS" if ok else "FAIL", 100 * BLEND_MAST_RMS, 100 * BLEND_FIELD_RMS))
    return 0 if ok else 1


def ensemble(a):
    import numpy as np
    from gust_library import Library
    from gust_library.sample import at_point
    print("RT-13.6.2: ensemble range at the masts (members: direction %+g to %+g degrees in 5, speed x %s)"
          % (SPREAD_DIRECTIONS[0], SPREAD_DIRECTIONS[-1], " ".join("%g" % s for s in SPREAD_SPEEDS)))
    rows = []
    for site in ([a.site] if a.site else SITES):
        lib = Library(library_dir(a.workdir, site))
        for case, c in SITES[site]["cases"].items():
            h, u0 = c["agl"], c["uref"]
            masts = read_masts(a.workdir, site, case)
            per_dir = []
            for dd in SPREAD_DIRECTIONS:
                d = (float(case) + dd) % 360.0
                w = lib.wind(d, 1.0, h)
                # each member is scaled at the upstream point of its own direction
                u, v = _scaled_dir(w, lib, site, d, u0)
                per_dir.append(np.array([math.hypot(float(at_point(lib.x, lib.y, u, m["xc"], m["yc"])),
                                                    float(at_point(lib.x, lib.y, v, m["xc"], m["yc"])))
                                         for m in masts]))
            s_dir = np.array(per_dir)                                  # (directions, masts), at speed u0
            obs = np.array([float(m["speed"]) for m in masts])
            central = s_dir[SPREAD_DIRECTIONS.index(0.0)]
            lo_d, hi_d = s_dir.min(axis=0), s_dir.max(axis=0)
            lo_s, hi_s = lo_d * min(SPREAD_SPEEDS), hi_d * max(SPREAD_SPEEDS)
            in_d = (obs >= lo_d) & (obs <= hi_d)
            in_s = (obs >= lo_s) & (obs <= hi_s)
            rms = float(np.sqrt(np.mean((central - obs) ** 2)))
            print("%-9s %4s  masts %2d  central RMS %.2f m/s  inside (direction only) %2d = %3.0f %%  "
                  "inside (direction and speed) %2d = %3.0f %%  mean width %.2f / %.2f m/s"
                  % (site, case, len(masts), rms, in_d.sum(), 100 * in_d.mean(), in_s.sum(), 100 * in_s.mean(),
                     float((hi_d - lo_d).mean()), float((hi_s - lo_s).mean())))
            for m, o, ce, a0, a1, b0, b1 in zip(masts, obs, central, lo_d, hi_d, lo_s, hi_s):
                rows.append(dict(site=site, case=case, mast=m["mast"], obs=o, central=ce, lo_dir=a0, hi_dir=a1,
                                 lo_all=b0, hi_all=b1))
    if a.out:
        with open(os.path.join(a.out, "ensemble_masts.csv"), "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]))
            wr.writeheader()
            for r in rows:
                wr.writerow({k: ("%.4f" % v if isinstance(v, float) else v) for k, v in r.items()})
    return 0


def _scaled_dir(w, lib, site, direction, uref):
    """A member's wind scaled to uref at the upstream point of its own direction."""
    from gust_library.sample import at_point
    px, py = upstream_point(site, direction)
    s = math.hypot(float(at_point(lib.x, lib.y, w["u"], px, py)), float(at_point(lib.x, lib.y, w["v"], px, py)))
    return w["u"] * uref / s, w["v"] * uref / s


def cost(a):
    import numpy as np
    from gust_library import index
    print("PT-13.6.1: iterations per sector (4 ranks)")
    for site in SITES:
        d = library_dir(a.workdir, site)
        its, secs = [], []
        for s in SECTORS:
            folder = os.path.join(d, "dir_%03d" % int(s))
            try:
                status, n, _, _ = index.read_log(folder)
            except Exception as err:     # noqa: BLE001  a run not finished: reported, not counted
                print("  %s: %s" % (folder, err))
                continue
            its.append(n)
            t = os.path.join(folder, "time.txt")
            if os.path.isfile(t):
                for line in open(t):
                    if line.startswith("real"):
                        secs.append(float(line.split()[1]))
        if its:
            print("%-9s sectors %2d  iterations min %d median %d max %d total %d  wall %s"
                  % (site, len(its), min(its), int(np.median(its)), max(its), sum(its),
                     "%.1f h" % (sum(secs) / 3600) if secs else "n/a"))
    return 0


# ---------------------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("wntools")
    p.add_argument("workdir")
    for name in ("blend", "ensemble"):
        q = sub.add_parser(name)
        q.add_argument("workdir")
        q.add_argument("--site", choices=list(SITES))
        q.add_argument("--out", help="folder for the npz / csv results")
    c = sub.add_parser("cost")
    c.add_argument("workdir")
    a = ap.parse_args(argv)
    return {"prepare": prepare, "blend": blend, "ensemble": ensemble, "cost": cost}[a.cmd](a) or 0


if __name__ == "__main__":
    sys.exit(main())
