"""Build the New_Phyto site index used by the technical-note figures.

The selection table contains the reviewed exclusions. Pass --recheck with
full tower and postprocessed inputs to repeat the annual Vcmax coverage check.
"""

import argparse
import csv
from pathlib import Path


# Start from the repository root after unpacking the data.
publication_root = './'

PACKAGE_ROOT = Path(publication_root).resolve()
METADATA = PACKAGE_ROOT / "data/metadata"
TOWER_SUBDIRS = {
    "FLUXNET": "AmeriFlux/meteo_flux/FLUXNET",
    "BASE": "AmeriFlux/meteo_flux/BASE",
    "FLUXNET2015": "FLUXNET2015/hourly",
    "ICOS": "ICOS/meteo",
    "OzFlux": "OzFlux/meteo_flux",
}


def coverage_reason(site, network, swc_type, tower_root, postprocessed):
    import pandas as pd

    vcmax_file = postprocessed / site / network / swc_type / "Vcmax25.csv"
    if not vcmax_file.is_file():
        return "no Vcmax"
    tower_file = tower_root / TOWER_SUBDIRS[network] / f"{site}.csv"
    vcmax = pd.read_csv(vcmax_file, index_col=0, parse_dates=True)
    tower = pd.read_csv(tower_file, index_col=0, parse_dates=True)
    tower["Date"] = pd.to_datetime(tower["Date"])
    growing_season = tower.assign(flag_GS=tower["flag_GS"].replace(0, float("nan")))
    daily_gs = growing_season.groupby("Date")["flag_GS"].mean()
    daily_gs.index = pd.to_datetime(daily_gs.index)

    for year in vcmax.index.year.unique():
        annual_v = vcmax.loc[str(year), "Vcmax25_final"].count()
        annual_gs = daily_gs.loc[daily_gs.index.year == year].eq(1).sum()
        if annual_gs and annual_v / annual_gs > 0.5:
            return None
    return "poor Gveg"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selection", type=Path, default=METADATA / "EF-SWC_summarized.csv")
    parser.add_argument("--output", type=Path, default=METADATA / "index_filtered.csv")
    parser.add_argument("--recheck", action="store_true", help="repeat the Vcmax coverage check")
    parser.add_argument("--tower-root", type=Path, default=PACKAGE_ROOT / "data/fluxtower")
    parser.add_argument("--postprocessed", type=Path,
                        default=PACKAGE_ROOT / "outputs/New_Phyto/postprocessed")
    args = parser.parse_args()

    with args.selection.open(newline="") as source:
        selected = [row for row in csv.DictReader(source)
                    if row["use_NewPhyto"] in {"1", "1.0"}]
    if args.recheck:
        for row in selected:
            site, network, swc_type = (row[key] for key in ("sitecode", "network", "swc_type"))
            reason = coverage_reason(site, network, swc_type,
                                     args.tower_root, args.postprocessed)
            if reason is not None:
                row["drop_site_NewPhyto"] = reason

    filtered = [row for row in selected if not row["drop_site_NewPhyto"]]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as destination:
        writer = csv.writer(destination)
        writer.writerow(("sitecode", "network", "swc_type"))
        writer.writerows((row["sitecode"], row["network"], row["swc_type"])
                         for row in filtered)
    print(f"Wrote {len(filtered)} sites to {args.output}")


if __name__ == "__main__":
    main()
