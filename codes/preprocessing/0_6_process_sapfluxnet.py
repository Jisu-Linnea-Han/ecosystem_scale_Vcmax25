"""Build daily SAPFLUXNET transpiration for the selected publication sites.

Run with Python, pandas and NumPy. By default all inputs and outputs live
under Publication/data/SAPFLUXNET. To refresh the raw subset and metadata
from the project archive, pass --source data/SAPFLUXNET from the project root.
"""

import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


# Start from the repository root after unpacking the data.
publication_root = './'

DATA = Path(publication_root).resolve() / "data" / "SAPFLUXNET"
SITE_RECORDS = {
    "FR-Fon": ("FRA_FON",),
    "US-UMB": ("USA_UMB_CON",),
    "FR-Pue": ("FRA_PUE",),
    "AU-Cum": ("AUS_RIC_EUC_ELE",),
    "CA-TP3": ("CAN_TUR_P74",),
    "CA-TP4": ("CAN_TUR_P39_PRE", "CAN_TUR_P39_POS"),
}
RAW_TABLES = ("sapf_data", "sapf_flags", "env_data", "plant_md", "species_md", "stand_md")
TRANSPIRATION = "T [mm/day]"


def read_metadata(path):
    metadata = pd.read_csv(path, dtype=str, keep_default_na=False)
    selected = metadata[metadata["fluxtower_id"].isin(SITE_RECORDS)]
    expected = {(site, code) for site, codes in SITE_RECORDS.items() for code in codes}
    actual = set(zip(selected["fluxtower_id"], selected["si_code"]))
    if actual != expected or len(selected) != len(expected):
        raise ValueError(f"Unexpected site-to-record mapping in {path}")
    return selected


def local_timeseries(path, offset, columns=None, **csv_options):
    frame = pd.read_csv(path, usecols=columns, **csv_options)
    utc = pd.to_datetime(frame.pop("TIMESTAMP"), utc=True)
    frame.index = pd.DatetimeIndex(utc).tz_convert(offset).tz_localize(None)
    return frame.drop(columns=["solar_TIMESTAMP", "TIMESTAMP_solar"], errors="ignore")


def daily_summary(sap, plants, species, stand_basal_area, coverage_cut, daily_cut):
    dates = sap.index.normalize().rename("date")
    grouped = sap.groupby(dates)
    # Count time slots in the selected period, including slots with missing sap.
    sufficient = grouped.count().ge(np.floor(daily_cut * grouped.size()), axis=0)
    hours = sap.index.hour.to_series(index=dates).groupby(level=0)
    duration = hours.max() - hours.min() + 1
    daily_kg = grouped.mean().where(sufficient).mul(duration, axis=0) * 0.001
    tree_area_m2 = plants["pl_dbh"].pow(2) * np.pi / 4 * 1e-4
    per_area = daily_kg.div(tree_area_m2, axis="columns")

    daily = pd.DataFrame(index=daily_kg.index)
    coverage = pd.DataFrame(index=daily.index)
    stand_columns = []
    for row in species.itertuples():
        name = row.sp_name
        fraction = row.sp_basal_area_perc / 100
        trees = per_area[plants.index[plants["pl_species"] == name]]
        daily[name] = trees.mean(axis=1).replace(0, np.nan)
        daily[f"{name}_ratio"] = trees.count(axis=1) / len(trees.columns)
        column = f"{name}_stand"
        daily[column] = daily[name] * fraction * (stand_basal_area / 1e4)
        stand_columns.append(column)
        coverage[name] = fraction * daily[name].notna()

    covered = coverage.sum(axis=1).replace(0, np.nan)
    daily["sum_basal_area_sp_perc"] = covered
    total = daily[stand_columns].sum(axis=1, min_count=1).replace(0, np.nan)
    daily[TRANSPIRATION] = total.where(covered >= coverage_cut)
    return daily


def process_record(raw, meta):
    code = meta["si_code"]
    offset = meta["env_time_zone"].split("UTC")[1].split(",")[0]
    plants = pd.read_csv(raw / f"{code}_plant_md.csv").set_index("pl_code", verify_integrity=True)
    species = pd.read_csv(raw / f"{code}_species_md.csv")
    stand = pd.read_csv(raw / f"{code}_stand_md.csv")["st_basal_area"].iat[0]
    columns = ["TIMESTAMP", *plants.index]
    sap = local_timeseries(raw / f"{code}_sapf_data.csv", offset, columns)
    flags = local_timeseries(raw / f"{code}_sapf_flags.csv", offset, columns, dtype=str)
    sap = sap.where(flags.isna() & sap.ne(0))

    radiation_columns = ("sw_in", "ext_rad", "netrad")
    env = local_timeseries(
        raw / f"{code}_env_data.csv", offset,
        columns=lambda col: col == "TIMESTAMP" or col in radiation_columns,
    )
    radiation = next(col for col in radiation_columns if col in env)
    light = env[radiation].reindex(sap.index)
    hour = sap.index.hour
    daytime = (hour >= 5) & (hour <= 20) & (light.isna() | light.gt(20))
    daily_cut = 0.5 if code == "AUS_RIC_EUC_ELE" else 0.8
    coverage_cut = 0.8 * float(meta["covered_basal_area_%"]) / 100
    for period, samples in (("daytime", sap.loc[daytime]), ("whole_day", sap)):
        yield period, daily_summary(samples, plants, species, stand, coverage_cut, daily_cut)


def build(metadata, raw, output):
    for site, records in metadata.groupby("fluxtower_id", sort=False):
        site_parts = {"daytime": [], "whole_day": []}
        for _, meta in records.iterrows():
            for period, daily in process_record(raw, meta):
                folder = output / "per_file" / period
                folder.mkdir(parents=True, exist_ok=True)
                daily.to_csv(folder / f"{meta['si_code']}.csv")

                # Preserve the species contributions included in these archived site tables.
                columns = [TRANSPIRATION]
                if site in ("AU-Cum", "FR-Fon", "FR-Pue"):
                    columns = [c for c in daily if c.endswith("_stand")]
                    columns.extend(["sum_basal_area_sp_perc", TRANSPIRATION])
                site_daily = daily[columns]
                if len(records) > 1:
                    # CA-TP4 records share a calendar. Keep each record's measured years.
                    years = site_daily[TRANSPIRATION].dropna().index.year.unique()
                    site_daily = site_daily.loc[site_daily.index.year.isin(years)]
                site_parts[period].append(site_daily)

        folder = output / "per_site" / site
        folder.mkdir(parents=True, exist_ok=True)
        for period, parts in site_parts.items():
            combined = pd.concat(parts, verify_integrity=True).sort_index()
            index_label = "" if list(combined.columns) == [TRANSPIRATION] else "date"
            combined.to_csv(folder / f"{period}.csv", index_label=index_label)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path,
        help="archive directory containing meta_file.csv and SAPFLUXNET/raw_file/plant",
    )
    args = parser.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    # Finish all calculations before replacing any publication files.
    with TemporaryDirectory(dir=DATA) as staging:
        stage = Path(staging)
        raw = DATA / "raw_file"
        if args.source:
            metadata = read_metadata(args.source / "meta_file.csv")
            metadata.to_csv(stage / "meta_file.csv", index=False)
            raw = stage / "raw_file"
            raw.mkdir()
            source_raw = args.source / "SAPFLUXNET" / "raw_file" / "plant"
            for code in metadata["si_code"]:
                for table in RAW_TABLES:
                    filename = f"{code}_{table}.csv"
                    copyfile(source_raw / filename, raw / filename)
        else:
            metadata = read_metadata(DATA / "meta_file.csv")

        build(metadata, raw, stage / "processed_daily_sap")
        for file in stage.rglob("*.csv"):
            destination = DATA / file.relative_to(stage)
            destination.parent.mkdir(parents=True, exist_ok=True)
            file.replace(destination)


if __name__ == "__main__":
    main()
