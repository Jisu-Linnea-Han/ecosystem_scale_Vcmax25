"""Export daily, per-site LAI and Vcmax25 time series for publication."""

import csv
import math
import os
from pathlib import Path


# Start from the repository root after unpacking the data.
publication_root = './'

PACKAGE_ROOT = Path(publication_root).resolve()
WORK_ROOT = Path(os.environ.get("WATER_STRESS_WORKDIR", PACKAGE_ROOT)).expanduser().resolve()
MERGED = PACKAGE_ROOT / "outputs/New_Phyto/compiled_data/compiled_Vcmax_all_sites.csv"
POSTPROCESSED = WORK_ROOT / "outputs/New_Phyto/postprocessed"
OUTPUT = PACKAGE_ROOT / "outputs/site_level_Vcmax25_timeseries"
OUTPUT_COLUMNS = (
    "date",
    "LAI_true",
    "Vcmax25_leaf",
    "Vcmax25_eco",
    "std_Vcmax25_leaf",
)


def standard_deviations(site):
    paths = list((POSTPROCESSED / site).glob("*/*/Vcmax25.csv"))
    if len(paths) != 1:
        raise ValueError(f"Expected one Vcmax25.csv for {site}, found {len(paths)}")

    values = {}
    with paths[0].open(newline="") as source:
        for row in csv.DictReader(source):
            date = row[""]
            if date in values:
                raise ValueError(f"Duplicate Vcmax25 date for {site}: {date}")
            variance = row["Vcmax25_final_var_smooth"]
            values[date] = math.sqrt(float(variance)) if variance else ""
    return values


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    completed_sites = set()
    current_site = None
    destination = None

    try:
        with MERGED.open(newline="") as source:
            for row in csv.DictReader(source):
                site = row["site"]
                if site != current_site:
                    if destination is not None:
                        destination.close()
                    if site in completed_sites:
                        raise ValueError(f"Merged rows for {site} are not grouped")
                    completed_sites.add(site)
                    current_site = site
                    standard_deviation_by_date = standard_deviations(site)
                    destination = (OUTPUT / f"{site}.csv").open("w", newline="")
                    writer = csv.DictWriter(destination, fieldnames=OUTPUT_COLUMNS)
                    writer.writeheader()

                writer.writerow(
                    {
                        "date": row["date"],
                        "LAI_true": row["LAI"],
                        "Vcmax25_leaf": row["Vcmax25 Ensemble Gveg leaf"],
                        "Vcmax25_eco": row["Vcmax25 Ensemble Gveg eco"],
                        "std_Vcmax25_leaf": standard_deviation_by_date.get(row["date"], ""),
                    }
                )
    finally:
        if destination is not None:
            destination.close()

    print(f"Wrote {len(completed_sites)} site files to {OUTPUT}")


if __name__ == "__main__":
    main()
