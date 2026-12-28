# Tuolumne snow-depth workflow

Run from `scripts/snow_mapping` with Python, NumPy, Rasterio, netCDF4,
earthaccess, and either Fiona or ogr2ogr. Keep data outside the repository.

## Reproduce the Tuolumne run

Set these paths to your local copies. The 50 m folder should contain the
28 selected GeoTIFFs, not the full catalog.

```bash
aso3="$HOME/johnsonrc-group2/ASO/snow_depth"
aso50="$HOME/snow_mapping/USCATB/aso50_8vqp7bqp"
wus="$HOME/johnsonrc-group2/UCLA_SD"

python fetch_aso50.py --basin USCATB --aso3 "$aso3" \
  --dry-run --compare "$aso50"

out=$(mktemp -d "$HOME/snow_mapping/tuolumne.XXXXXX")
python build_aso_footprint.py "$aso50" --basin USCATB \
  --aso3 "$aso3" --output "$out" &&
python wus_medians.py "$out"/USCATB_provisional_*/USCATB_provisional.geojson \
  --basin USCATB --wus "$wus" --output "$out"
```

The dry run checks filenames without downloading. If the 50 m files
are missing, run the downloader on a transfer node with `--output DIR`
instead of `--dry-run --compare`. Use the printed folder as `aso50`.
Run the processing steps on a compute node.

## Expected results and limitations

- 28 survey dates: 25 SWE files and 3 snow-depth files.
- The provisional footprint contains 607,716 cells at nominal 50 m
  resolution. Untagged zeros may hide surveyed snow-free ground.
- February 1, March 1 and April 1 each have 7,888 cells with 37 valid
  years. Values are 1985–2021 historical medians of daily ensemble
  medians in meters, on the native 16-arcsecond WUS-SR grid.
- A repeat run matched all seven raster arrays. The March 1 maximum
  of 10.178 m matched the source and was retained for review.
- The workflow assumes one survey per basin per date and aligned ASO
  grids. Colorado and model integration remain untested.
