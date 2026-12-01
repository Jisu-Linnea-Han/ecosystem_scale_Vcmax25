"""Export observation-level TRY Vcmax25 descriptive statistics for Figure 2.

Input values are standardized TRY DataID 550 in µmol m⁻² s⁻¹. Each available
observation has equal weight. Figure 2 uses GRA as its label for C3 grass
and includes documented evergreen tree palms in the EBF distribution.
Note that the csv file "Vcmax_TRY_observations_with_PFT.csv" is not included due to TRY's no redistribution policy.
This file additionally inlcudes the PFT classification based on its taxa, which is available upon request.
"""

import csv
from pathlib import Path
from statistics import mean, median, quantiles, stdev

# Start from the repository root after unpacking the data.
publication_root = './'

TRY_DIR = Path(publication_root).resolve() / "data/TRY_database"
INPUT = TRY_DIR / "Vcmax_TRY_observations_with_PFT.csv"
OUTPUT = TRY_DIR / "Vcmax25_TRY_PFT_descriptions.csv"
VALUE_COLUMN = "Vcmax25_TRY550_umol_m2_s"
# The TRY taxon review records tree form and evergreen habit for these palms
# (GIFT, https://doi.org/10.1111/jbi.13623).
EVERGREEN_TREE_PALMS = {"Euterpe precatoria", "Oenocarpus bataua", "Prestoea acuminata"}


def main():
    descriptions = {}
    observations = {}
    with INPUT.open(encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            pft = row["PFT"]
            description = row["PFT_description"]
            if pft == "PALM" and row["AccSpeciesName"] in EVERGREEN_TREE_PALMS:
                pft = "EBF"
                description = "Evergreen broadleaf tree"
            if descriptions.setdefault(pft, description) != description:
                raise ValueError(f"Conflicting descriptions for {pft}")
            values = observations.setdefault(pft, [])
            if row[VALUE_COLUMN].strip():
                values.append(float(row[VALUE_COLUMN]))

    fields = ["PFT", "plot_PFT", "description", "n_observations",
              "mean", "std", "min", "q25", "median", "q75", "max"]
    with OUTPUT.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for pft, values in sorted(observations.items()):
            result = {
                "PFT": pft,
                "plot_PFT": "GRA" if pft == "C3_GRA" else pft,
                "description": descriptions[pft],
                "n_observations": len(values),
            }
            if values:
                # Inclusive quartiles match pandas' default linear interpolation.
                if len(values) == 1:
                    q25 = q75 = values[0]
                else:
                    q25, _, q75 = quantiles(values, n=4, method="inclusive")
                    result["std"] = stdev(values)
                result.update(mean=mean(values), min=min(values), q25=q25,
                              median=median(values), q75=q75, max=max(values))
            writer.writerow(result)


if __name__ == "__main__":
    main()
