#!/usr/bin/env python3
"""Build the ERF terrain file of the BPA Moro site from USGS 3DEP elevations.

    python3 prepare_terrain.py --out DIR --cache DEM_DIR [--length-x 4000]
                               [--length-y 6000] [--dx 25] [--blend 600] [--west 3500]
                               [--inflow-apron 0] [--inflow-blend BLEND] [--smooth 0] [--x-faces periodic|flat]

Writes into DIR:
  terrain_moro.txt     ERF terrain file (erf.terrain_file_name; StaticFittedMesh): nx, ny, the x
                       and y node coordinates, then the heights row by row (x outer), in metres
                       above the domain floor, in the case frame of make_case.py
  terrain_moro.json    the frame: tower 16/4's UTM position and ground elevation, the floor
                       elevation, the rotation, the domain size and the 16/4 node indices
  terrain_moro.png     map of the raster with the line

The case frame: +x along the line from tower 16/3 towards 16/5 (true azimuth 172 deg; in the UTM grid
172 deg less the meridian convergence, 1.56 deg at 16/4), +y to its left
looking down (azimuth 82 deg), the origin at tower 16/4 shifted so the domain starts at (0, 0).
--west is the distance from the domain's west (y = 0) face to the line: the default 3.5 km takes in
the Deschutes canyon, 2 km west of the line, which the west winds cross before they reach it
(Kadaba 1988, p. 41 and Fig. 7).

Tower 16/4 is the OpenStreetMap node of BPA's John Day - Grizzly No. 2 500 kV line at
45.479394 N, 120.813506 W: the only node whose spans, 449.6 m south and 249.2 m north at a bearing
of 351.8 deg, match Kadaba's Fig. 9 (449.6 m and 251.5 m) and p. 41 (8 deg west of north).

The elevations are USGS 3DEP (public domain), fetched once from the 3DEPElevation ImageServer at
10 m in UTM zone 10N and cached in --cache; nothing from 3DEP is kept in the repository.
"""
import argparse
import json
import math
import os
import re
import sys
import urllib.request

TOWER_16_4 = (45.479394, -120.813506)   # lat, lon (OpenStreetMap, John Day - Grizzly No. 2)
LINE_TOWARD_SOUTH = 172.0               # deg, the case frame's +x (moro_site.LINE_TOWARD_SOUTH)
SERVICE = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
DEM_RES = 10.0                          # m, the fetched raster's spacing
UTM = "EPSG:32610"


def fetch(cache, cx, cy, half):
    """The 3DEP raster (UTM 10N, DEM_RES) of the square of half-width `half` (m) centred on (cx, cy):
    fetched once into `cache`."""
    n = int(round(2.0 * half / DEM_RES))
    name = os.path.join(cache, "moro_3dep_%dm_%dm.tif" % (int(2 * half), int(DEM_RES)))
    # every tile is centred on (cx, cy): a cached tile at least as large covers the square too
    if not os.path.exists(name) and os.path.isdir(cache):
        sizes = []
        for f in os.listdir(cache):
            m = re.fullmatch(r"moro_3dep_(\d+)m_%dm\.tif" % int(DEM_RES), f)
            if m and int(m.group(1)) >= 2 * half:
                sizes.append((int(m.group(1)), os.path.join(cache, f)))
        if sizes:
            return min(sizes)[1]
    if not os.path.exists(name):
        if n > 4000:
            raise SystemExit("prepare_terrain: a %d x %d request is larger than the service allows" % (n, n))
        os.makedirs(cache, exist_ok=True)
        url = ("%s?bbox=%.1f,%.1f,%.1f,%.1f&bboxSR=32610&imageSR=32610&size=%d,%d&format=tiff"
               "&pixelType=F32&noData=-9999&interpolation=RSP_BilinearInterpolation&f=image"
               % (SERVICE, cx - half, cy - half, cx + half, cy + half, n, n))
        part = name + ".part"
        with urllib.request.urlopen(url, timeout=300) as r, open(part, "wb") as f:
            f.write(r.read())
        os.replace(part, name)
        print("fetched %s" % name)
    return name


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--cache", required=True,
                    help="directory where the fetched 3DEP raster is kept and reused (outside the repository)")
    ap.add_argument("--length-x", type=float, default=4000.0, help="domain length along the line (m), in [1000, 20000], a multiple of --dx; default 4000")
    ap.add_argument("--length-y", type=float, default=6000.0,
                    help="domain length across the line (m), in [1000, 20000], a multiple of --dx; default 6000")
    ap.add_argument("--dx", type=float, default=25.0,
                    help="node spacing of the terrain file (m), in [5, 200]; also the flow's horizontal cell size "
                         "(make_flow.py); default 25")
    ap.add_argument("--blend", type=float, default=600.0,
                    help="width (m) over which the x faces and the east face are blended, in [0, a quarter of the "
                         "shorter side]; default 600")
    ap.add_argument("--west", type=float, default=3500.0,
                    help="distance (m) from the y = 0 face to the line, beyond the west apron and ramp and the east "
                         "blend; default 3500")
    ap.add_argument("--inflow-apron", type=float, default=0.0,
                    help="width (m) of a flat strip along the y = 0 (west, inflow) face, for the inflow perturbation boxes, "
                         "in [0, a quarter of --length-y]; default 0")
    ap.add_argument("--inflow-blend", type=float, default=None,
                    help="width (m) of the ramp from that strip to the real terrain, in [0, a quarter of --length-y]; "
                         "default --blend")
    ap.add_argument("--smooth", type=float, default=0.0,
                    help="standard deviation (m) of a Gaussian filter applied to the ground before the edges are "
                         "blended, in [0, 500]; 0 (the default) leaves the DEM's ground; a test setting that eases "
                         "the steepest slopes")
    ap.add_argument("--x-faces", choices=("periodic", "flat"), default="periodic",
                    help="periodic: both ends along the line take one profile across it (geometry.is_periodic in x); "
                         "flat: each end is blended to its own mean height")
    a = ap.parse_args(argv)
    for key, lo, hi in (("length_x", 1000.0, 20000.0), ("length_y", 1000.0, 20000.0), ("dx", 5.0, 200.0), ("smooth", 0.0, 500.0)):
        v = getattr(a, key)
        if not lo <= v <= hi:
            ap.error("--%s must be in [%g, %g]" % (key.replace("_", "-"), lo, hi))
    if not 0.0 <= a.blend <= 0.25 * min(a.length_x, a.length_y):
        ap.error("--blend must be in [0, a quarter of the shorter side]")
    if a.inflow_blend is None:
        a.inflow_blend = a.blend
    if not 0.0 <= a.inflow_apron <= 0.25 * a.length_y or not 0.0 <= a.inflow_blend <= 0.25 * a.length_y:
        ap.error("--inflow-apron and --inflow-blend must each be in [0, a quarter of --length-y]")
    if not a.inflow_apron + a.inflow_blend < a.west < a.length_y - a.blend:
        ap.error("--west must put the line outside the blended edges")
    for v, k in ((a.length_x, "--length-x"), (a.length_y, "--length-y")):
        if abs(v / a.dx - round(v / a.dx)) > 1.0e-9:
            ap.error("%s must be a multiple of --dx" % k)
    try:
        import numpy as np
        import rasterio
        from pyproj import Proj, Transformer
        from scipy.interpolate import RegularGridInterpolator
    except ImportError as e:
        sys.exit("prepare_terrain.py needs numpy, rasterio, pyproj and scipy: %s" % e)

    to_utm = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
    cx, cy = to_utm.transform(TOWER_16_4[1], TOWER_16_4[0])
    x16 = 0.5 * a.length_x                 # tower 16/4 in the case frame
    y16 = a.west
    half = math.ceil(math.hypot(max(x16, a.length_x - x16), max(y16, a.length_y - y16)) / 500.0) * 500.0 + 500.0
    tif = fetch(a.cache, cx, cy, half)
    r = rasterio.open(tif)
    z = r.read(1).astype(float)
    if (z < -1000.0).any():
        sys.exit("prepare_terrain: %s has voids" % tif)
    b = r.bounds
    east = b.left + DEM_RES * (0.5 + np.arange(z.shape[1]))
    north = b.top - DEM_RES * (0.5 + np.arange(z.shape[0]))
    interp = RegularGridInterpolator((north[::-1], east), z[::-1, :], bounds_error=True)

    # case frame -> UTM: +x points to true azimuth 172 deg, +y to 82 deg. UTM grid north lies
    # `convergence` east of true north here (1.56 deg at 16/4, east of zone 10's central meridian), so
    # a true azimuth A is the grid azimuth A - convergence.
    convergence = Proj(UTM).get_factors(TOWER_16_4[1], TOWER_16_4[0]).meridian_convergence
    ax = math.radians(LINE_TOWARD_SOUTH - convergence)
    ay = math.radians(LINE_TOWARD_SOUTH - 90.0 - convergence)
    nx = int(round(a.length_x / a.dx)) + 1
    ny = int(round(a.length_y / a.dx)) + 1
    xs = a.dx * np.arange(nx)
    ys = a.dx * np.arange(ny)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    E = cx + (X - x16) * math.sin(ax) + (Y - y16) * math.sin(ay)
    N = cy + (X - x16) * math.cos(ax) + (Y - y16) * math.cos(ay)
    Z = interp(np.stack([N.ravel(), E.ravel()], axis=1)).reshape(nx, ny)
    ground16 = float(interp([[cy, cx]])[0])
    floor = float(math.floor(Z.min()))
    Zr = Z - floor
    if a.smooth > 0.0:
        from scipy.ndimage import gaussian_filter
        Zr = gaussian_filter(Zr, sigma=a.smooth / a.dx, mode="nearest")

    # Blend the y faces (across the line) with a raised cosine. The west (inflow) face: flat for
    # --inflow-apron metres, at the mean height of the ramp's terrain, then a ramp of --inflow-blend
    # metres to the real terrain, so the perturbation boxes sit on level ground and the ramp stays
    # gentle. The east (outflow) face: the outer --blend metres go to that face's mean.
    def weight(d, width=a.blend):
        if width == 0.0:
            return np.ones_like(d) if d.min() >= 0.0 else (d >= 0.0).astype(float)
        w = np.clip(d / width, 0.0, 1.0)
        return 0.5 - 0.5 * np.cos(math.pi * w)
    ramp = (Y >= a.inflow_apron) & (Y <= a.inflow_apron + a.inflow_blend)
    west_level = float(Zr[ramp].mean()) if ramp.any() else float(Zr[:, 0].mean())
    w = weight(Y - a.inflow_apron, a.inflow_blend)
    Zr = w * Zr + (1.0 - w) * west_level
    east_face = Zr[:, -1].copy()
    w = weight(a.length_y - Y)
    Zr = w * Zr + (1.0 - w) * float(east_face.mean())
    # The x faces (the ends along the line): with --x-faces periodic both are blended to one
    # profile across the line, the mean of the two, so the canyon runs on through a periodic x;
    # with flat each is blended to its own mean, which fills the canyon at both ends.
    if a.x_faces == "periodic":
        common = 0.5 * (Zr[0, :] + Zr[-1, :])
        w = weight(np.minimum(X, a.length_x - X))
        Zr = w * Zr + (1.0 - w) * common[np.newaxis, :]
    else:
        for face, dist in ((Zr[0, :].copy(), X), (Zr[-1, :].copy(), a.length_x - X)):
            w = weight(dist)
            Zr = w * Zr + (1.0 - w) * float(face.mean())

    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "terrain_moro.txt"), "w") as f:
        f.write("%d\n%d\n" % (nx, ny))
        f.write("".join("%.2f\n" % v for v in xs))
        f.write("".join("%.2f\n" % v for v in ys))
        for i in range(nx):
            f.write("".join("%.3f\n" % v for v in Zr[i, :]))
    i16, j16 = int(round(x16 / a.dx)), int(round(y16 / a.dx))
    meta = {"tower_16_4_latlon": TOWER_16_4, "tower_16_4_utm10n": [cx, cy], "tower_16_4_xy": [x16, y16],
            "ground_16_4_m": ground16, "floor_m": floor, "ground_16_4_above_floor": float(Zr[i16, j16]),
            "length_x": a.length_x, "length_y": a.length_y, "dx": a.dx, "blend": a.blend, "inflow_apron": a.inflow_apron, "inflow_blend": a.inflow_blend,
            "x_faces": a.x_faces, "smooth": a.smooth, "x_azimuth_deg": LINE_TOWARD_SOUTH, "y_azimuth_deg": LINE_TOWARD_SOUTH - 90.0, "meridian_convergence_deg": convergence,
            "relief_m": float(Zr.max() - Zr.min()), "dem": os.path.basename(tif),
            "dem_source": "USGS 3DEP, 3DEPElevation ImageServer, %g m, UTM 10N" % DEM_RES}
    with open(os.path.join(a.out, "terrain_moro.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print("terrain_moro.txt: %d x %d nodes at %g m; floor %.0f m; 16/4 ground %.1f m (%.1f m above the floor); relief %.0f m"
          % (nx, ny, a.dx, floor, ground16, meta["ground_16_4_above_floor"], meta["relief_m"]))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return 0
    fig, axp = plt.subplots(figsize=(6, 6 * a.length_x / a.length_y + 0.5))
    im = axp.imshow(Zr, origin="lower", extent=[0, a.length_y, 0, a.length_x], cmap="terrain")
    axp.contour(ys, xs, Zr, levels=np.arange(0.0, Zr.max(), 25.0), colors="k", linewidths=0.3)
    axp.plot([y16, y16], [x16 - 251.5, x16 + 449.6], "r.-")
    axp.invert_yaxis()   # +x (towards azimuth 172) points down the page, so north is roughly up
    axp.set_xlabel("y (m), towards azimuth 82 deg")
    axp.set_ylabel("x (m), towards azimuth 172 deg")
    fig.colorbar(im, ax=axp, label="m above the floor")
    fig.savefig(os.path.join(a.out, "terrain_moro.png"), dpi=100, bbox_inches="tight")
    return 0


if __name__ == "__main__":
    sys.exit(main())
