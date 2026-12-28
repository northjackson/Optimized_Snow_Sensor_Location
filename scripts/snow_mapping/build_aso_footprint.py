from pathlib import Path
import json, shutil, subprocess, sys, tempfile

import numpy as np
import rasterio
from rasterio.features import shapes, rasterize
from rasterio.warp import transform_geom

import argparse
parser = argparse.ArgumentParser()
parser.add_argument("folder", type=Path)
parser.add_argument("--basin", required=True)
parser.add_argument("--aso3", required=True, type=Path)
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
folder = args.folder
basin = args.basin
files = sorted(folder.glob(f"*_{basin}_*.tif"))
dates = {p.stem.split("_")[-1] for p in files}
expected = {p.stem.split("_")[-1] for p in args.aso3.rglob(f"*_{basin}_*.tif")}
if not expected or dates != expected or len(files) != len(dates):
    raise SystemExit(f"Missing dates: {sorted(expected-dates)}; "
                     f"extra dates: {sorted(dates-expected)}; files: {len(files)}")

with rasterio.open(files[0]) as ref:
    crs, grid, transform = ref.crs, ref.shape, ref.transform

base = np.zeros(grid, dtype=bool)
positive = np.zeros(grid, dtype=bool)
n_base = 0
for p in files:
    with rasterio.open(p) as src:
        if src.crs != crs or src.shape != grid or not np.allclose(
                tuple(src.transform), tuple(transform), rtol=0, atol=0.0002):
            raise SystemExit(f"Grid mismatch: {p.name}")
        a = src.read(1, masked=True)
        valid = (~np.ma.getmaskarray(a) & np.isfinite(a.data)
                 & (a.data != -9999))
        idx = ([0, 0, -1, -1], [0, -1, 0, -1])
        if not valid[idx].any():
            base |= valid
            n_base += 1
        elif valid[idx].all() and (a.data[idx] == 0).all():
            positive |= valid & (a.data > 0)
        else:
            raise SystemExit(f"Unexpected corners: {p.name}")

extra = positive & ~base
union = base | extra
if not union.any() or union.all():
    raise SystemExit("Empty or full-grid footprint; review inputs")
print("Flights:", len(files), "Masks with missing corners:", n_base)
args.output.mkdir(parents=True, exist_ok=True)

out = Path(tempfile.mkdtemp(prefix=f"{basin}_provisional_", dir=args.output))
print("Output:", out.resolve())
classes = base.astype("uint8") + 2 * extra.astype("uint8")
with rasterio.open(out / "coverage.tif", "w", driver="GTiff",
                   height=grid[0], width=grid[1], count=1, dtype="uint8",
                   crs=crs, transform=transform, nodata=0, compress="deflate") as dst:
    dst.write(classes, 1)

# Polygonize the combined mask, preserving holes and disconnected areas.
parts = [g["coordinates"] for g, _ in shapes(
    union.astype("uint8"), mask=union, transform=transform, connectivity=4)]
geometry = {"type": "MultiPolygon", "coordinates": parts}
feature = {"type": "Feature", "properties": {"basin": basin},
           "geometry": transform_geom(crs, "EPSG:4326", geometry)}
geojson = out / f"{basin}_provisional.geojson"
geojson.write_text(json.dumps({"type": "FeatureCollection", "features": [feature]}))
shp = out / f"{basin}_provisional.shp"

try:
    import fiona
except ImportError:
    if not shutil.which("ogr2ogr"):
        raise SystemExit("GeoTIFF and GeoJSON saved; need Fiona or ogr2ogr for shapefile")
    subprocess.run(["ogr2ogr", "-f", "ESRI Shapefile", "-t_srs", str(crs),
                    str(shp), str(geojson)], check=True)
    result = subprocess.check_output(["ogr2ogr", "-f", "GeoJSON",
                                      "/vsistdout/", str(shp)])
    saved = [f["geometry"] for f in json.loads(result)["features"]]
else:
    schema = {"geometry": "MultiPolygon", "properties": {"basin": "str:16"}}
    with fiona.open(shp, "w", driver="ESRI Shapefile", schema=schema,
                    crs_wkt=crs.to_wkt()) as dst:
        dst.write({"geometry": geometry, "properties": {"basin": basin}})
    with fiona.open(shp) as src:
        saved = [f["geometry"] for f in src]

check = rasterize(saved, out_shape=grid, transform=transform, dtype="uint8")
diff = np.count_nonzero(check != union)
print("Included cells:", union.sum(), "Extra cells:", extra.sum())
print("Shapefile mismatch cells:", diff)
if diff:
    raise SystemExit("Shapefile does not reproduce the mask")
print("Verified:", shp.resolve())
