import json, re, sys, tempfile
from datetime import date
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
import rasterio
from rasterio.features import bounds, geometry_mask
from rasterio.transform import from_origin

import argparse
parser = argparse.ArgumentParser()
parser.add_argument("footprint", type=Path)
parser.add_argument("--basin", required=True)
parser.add_argument("--wus", required=True, type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
root = args.wus
features = json.loads(args.footprint.read_text())["features"]
if len(features) != 1 or features[0]["properties"].get("basin") != args.basin:
    raise SystemExit("Expected one matching basin feature")
geom = features[0]["geometry"]
west, south, east, north = bounds(geom)
years = list(range(1985, 2022))
months = (2, 3, 4)
step = 1 / 225  # 16 arcseconds
tiles = {}
for p in root.glob("*_SD_POST.nc"):
    match = re.search(r"_N(\d+)_0W(\d+)_0_agg_16_WY(\d{4})_(\d{2})_", p.name)
    if not match:
        raise SystemExit(f"Unexpected filename: {p.name}")
    lat, west_deg, start, end = map(int, match.groups())
    lon, year = -west_deg, start + 1
    if end != year % 100:
        raise SystemExit(f"Invalid water year: {p.name}")
    if west < lon + 1 and east > lon and south < lat + 1 and north > lat:
        group = tiles.setdefault((lon, lat), {})
        if year in group:
            raise SystemExit(f"Duplicate tile/year: {p.name}")
        group[year] = p

if not tiles:
    raise SystemExit("No matching tiles")
x0, y0 = int(np.floor(west)), int(np.ceil(north))
shape = ((y0 - int(np.floor(south))) * 225, (int(np.ceil(east)) - x0) * 225)
transform = from_origin(x0, y0, step, step)
inside = geometry_mask([geom], out_shape=shape, transform=transform, invert=True)
cube = np.full((3, len(years), *shape), np.nan, dtype="float32")
covered = np.zeros(shape, dtype=bool)
print("Footprint bounds:", bounds(geom), "Selected cells:", inside.sum())

for (lon, lat), files in sorted(tiles.items()):
    r, c = (y0 - lat - 1) * 225, (lon - x0) * 225
    window = np.s_[r:r+225, c:c+225]
    mask = inside[window]
    if not mask.any():
        continue
    if set(files) != set(years):
        raise SystemExit(f"Tile {(lon, lat)}: missing years {sorted(set(years)-files.keys())}")
    print("Tile:", lon, lat, "Years:", len(files), "Cells:", mask.sum())
    covered[window] = True
    for j, year in enumerate(years):
        start = date(year - 1, 10, 1)
        days = (date(year, 10, 1) - start).days
        with Dataset(files[year]) as ds:
            v = ds["SD_Post"]
            if v.dimensions != ("Day", "Stats", "Longitude", "Latitude") or \
               v.shape != (days, 5, 225, 225) or v.Units != "meters":
                raise SystemExit(f"Unexpected layout or calendar: {files[year].name}")
            # Check coordinate order and alignment with the nominal tile grid.
            for name, expected in (
                ("Longitude", lon + (np.arange(225) + 0.5) * step),
                ("Latitude", lat + 1 - (np.arange(225) + 0.5) * step)):
                actual = np.asarray(ds[name][:])
                if not np.allclose(actual, expected, atol=step/4, rtol=0):
                    raise SystemExit(f"Coordinate mismatch: {name} {files[year].name}")
            for i, month in enumerate(months):
                day = (date(year, month, 1) - start).days
                a = np.ma.filled(v[day, 2, :, :], np.nan).T
                cube[i, j][window] = np.where(mask & np.isfinite(a) & (a >= 0), a, np.nan)

if not inside.any() or np.any(inside & ~covered):
    raise SystemExit("Missing tile coverage or empty footprint")

args.output.mkdir(parents=True, exist_ok=True)
out = Path(tempfile.mkdtemp(prefix=f"{args.basin}_WUS_provisional_", dir=args.output))
print("Output:", out.resolve())
for i, month in enumerate(months):
    count = np.isfinite(cube[i]).sum(axis=0)
    valid = inside & (count > 0)
    if not valid.any():
        raise SystemExit(f"No usable observations for month {month}")
    median = np.full(shape, -999, dtype="float32")
    median[valid] = np.nanmedian(cube[i][:, valid], axis=0)
    print(f"{month:02d}-01: valid cells={valid.sum()}, "
          f"all 37 years={np.count_nonzero(inside & (count == 37))}, "
          f"no data={np.count_nonzero(inside & ~valid)}, "
          f"range={median[valid].min():.3f}–{median[valid].max():.3f} m")
    for label, data, nodata in (
        ("median_m", median, -999),
        ("valid_years", np.where(inside, count, 255).astype("uint8"), 255)):
        path = out / f"{args.basin}_{month:02d}-01_{label}_1985-2021.tif"
        with rasterio.open(path, "w", driver="GTiff", height=shape[0],
                           width=shape[1], count=1, dtype=data.dtype,
                           crs="EPSG:4326", transform=transform,
                           nodata=nodata, compress="deflate") as dst:
            dst.write(data, 1)
            dst.update_tags(source="WUS_UCLA_SR v01", statistic=("historical median of daily ensemble medians" if label == "median_m" else "valid year count"),
                            footprint="provisional ASO coverage", years="1985-2021")
