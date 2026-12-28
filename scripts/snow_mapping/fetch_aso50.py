import argparse
from collections import Counter
from datetime import datetime
from pathlib import Path
import re
import tempfile

import earthaccess
import numpy as np
import rasterio


def select_flights(basin, root):
    dates = set()
    for path in root.rglob(f"ASO_3M_SD_{basin}_*.tif"):
        day = path.stem.rsplit("_", 1)[-1]
        if not re.fullmatch(r"\d{8}", day):
            raise SystemExit(f"Unexpected filename: {path.name}")
        datetime.strptime(day, "%Y%m%d")
        if day in dates:
            raise SystemExit(f"Duplicate 3 m survey date: {day}")
        dates.add(day)
    if not dates:
        raise SystemExit(f"No 3 m survey files for {basin} under {root}")

    selected = {}
    for product in ("ASO_50M_SWE", "ASO_50M_SD"):
        needed = dates - selected.keys()
        if not needed:
            break
        for g in earthaccess.search_data(short_name=product, granule_name=f"*{basin}*"):
            name = g["umm"]["GranuleUR"]
            match = re.fullmatch(rf"{product}_{basin}_(\d{{8}})\.tif", name)
            if not match or match[1] not in needed:
                continue
            day = match[1]
            if day in selected:
                raise SystemExit(f"Duplicate {product} catalog entries for {day}")
            selected[day] = (product, name, g)

    missing = dates - selected.keys()
    if missing:
        raise SystemExit(f"Missing 50 m matches: {sorted(missing)}")
    return [selected[d] for d in sorted(dates)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--basin", required=True)
    parser.add_argument("--aso3", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--compare", type=Path, help="Compare with an existing 50 m folder")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Z0-9]+", args.basin):
        parser.error("Use the uppercase ASO basin code")
    if not args.dry_run and args.output is None:
        parser.error("--output is required for downloads")
    if args.compare and not args.dry_run:
        parser.error("--compare is for dry runs only")

    flights = select_flights(args.basin, args.aso3)
    names = {name for _, name, _ in flights}
    for _, name, _ in flights:
        print(name)
    print("Selected:", len(flights), dict(Counter(p for p, _, _ in flights)))
    if args.compare:
        existing = {p.name for p in args.compare.glob("*.tif")}
        if names != existing:
            raise SystemExit(f"Missing locally: {sorted(names-existing)}; "
                             f"extra locally: {sorted(existing-names)}")
        print(f"PASS: all {len(names)} filenames match the existing folder")
    if args.dry_run:
        return

    auth = earthaccess.login(strategy="interactive", persist=False)
    if not auth.authenticated:
        raise SystemExit("Earthdata login failed")
    args.output.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix=f"{args.basin}_aso50_", dir=args.output))
    print("Download folder:", folder)
    earthaccess.download([g for _, _, g in flights], local_path=str(folder), threads=2)
    grids, checks = Counter(), Counter()
    for product, name, _ in flights:
        with rasterio.open(folder / name) as src:
            grids[(str(src.crs), src.shape, tuple(src.transform)[:6])] += 1
            data = src.read(1)
            corners = data[[0, 0, -1, -1], [0, -1, 0, -1]]
            flags = tuple(f.name for f in src.mask_flag_enums[0])
            checks[(product, src.nodata, flags, tuple(map(float, corners)))] += 1
    print("Files read:", sum(grids.values()))
    print("Grids:", grids)
    print("Mask and corner summary:", checks)


if __name__ == "__main__":
    main()
