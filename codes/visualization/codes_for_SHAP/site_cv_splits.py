"""Target-blind environmental stratification of site folds for interpolation.

Use raw site metadata (before PFT one-hot encoding). Fold labels are indexed
by site, so the same assignments can be reused after target-specific filtering.
The environmental design distributes similar sites ACROSS folds. It does not
provide geographic independence or evaluate transfer to new regions.
"""

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform


SPLIT_COLUMNS = ["Latitude", "Longitude", "elevation", "PFT", "Tair_mean"]


def site_distances(metadata):
    """Return mixed-feature dissimilarity and great-circle distance in km.

    Four equally weighted components: geography, elevation, PFT, temperature.
    Geography is divided by the maximum pairwise distance in this site set;
    elevation and temperature by their observed ranges; PFT mismatch is 0/1.
    A constant component contributes zero. These are design choices, not
    parameters to optimize against target values or CV scores.
    """
    if not metadata.index.is_unique:
        raise ValueError("Metadata must have one row per unique site.")
    selected = metadata[SPLIT_COLUMNS]
    if len(selected) < 2 or selected.isna().any().any():
        raise ValueError("Need at least two sites and complete split metadata.")
    numeric = selected.drop(columns="PFT").to_numpy(dtype=float)
    if not np.isfinite(numeric).all():
        raise ValueError("Split metadata must contain finite numeric values.")
    lat_deg = selected.Latitude.to_numpy(dtype=float)
    lon_deg = selected.Longitude.to_numpy(dtype=float)
    if (np.abs(lat_deg) > 90).any() or (np.abs(lon_deg) > 180).any():
        raise ValueError("Latitude/longitude must be in geographic degrees.")
    lat, lon = np.deg2rad(lat_deg), np.deg2rad(lon_deg)
    hav = (np.sin((lat[:, None] - lat[None, :]) / 2) ** 2
           + np.cos(lat[:, None]) * np.cos(lat[None, :])
           * np.sin((lon[:, None] - lon[None, :]) / 2) ** 2)
    geographic_km = 6371.0088 * 2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))
    distance = geographic_km / max(float(geographic_km.max()), 1e-12)
    for column in ["elevation", "Tair_mean"]:
        values = selected[column].to_numpy(dtype=float)
        distance += np.abs(values[:, None] - values[None, :]) / max(
            float(np.ptp(values)), 1e-12
        )
    pft = selected.PFT.to_numpy()
    distance += (pft[:, None] != pft[None, :]).astype(float)
    distance /= 4
    np.fill_diagonal(distance, 0)
    np.fill_diagonal(geographic_km, 0)
    return distance, geographic_km


def environmental_folds(metadata, n_splits=5, max_pool_size=10, random_state=4147,
                        min_pool_size=1):
    """Cluster similar sites, then distribute each pool across the folds.

    Average-linkage clustering defines pools using only SPLIT_COLUMNS. Split
    the clustering tree until each pool has at most max_pool_size members;
    this prevents common PFTs from remaining in a single large, broad pool.
    Within every pool, randomized sites are assigned in batches of n_splits,
    one to each fold. Remainders go to the smallest folds, with randomized ties.
    Pools smaller than min_pool_size are excluded before fold assignment.
    Cluster memberships and IDs are defined using all supplied metadata and
    are not recomputed after exclusion. Set min_pool_size=6 for pools >5 sites.
    This criterion uses metadata counts, before any target-label filtering.
    Global retained fold sizes and within-pool counts differ by at most one.
    Returns fold (0-based) and pool labels for retained sites only.
    """
    if not 2 <= n_splits <= len(metadata):
        raise ValueError("n_splits must be between 2 and the number of sites.")
    if not 2 <= max_pool_size <= len(metadata):
        raise ValueError("max_pool_size must be between 2 and number of sites.")
    if not isinstance(min_pool_size, (int, np.integer)) or not 1 <= min_pool_size <= max_pool_size:
        raise ValueError("min_pool_size must be an integer between 1 and max_pool_size.")
    distance, _ = site_distances(metadata)
    tree = linkage(squareform(distance, checks=True), method="average")
    pools = np.full(len(metadata), -1, dtype=int)
    pending = [to_tree(tree)]
    pool_id = 0
    while pending:
        node = pending.pop()
        if node.count <= max_pool_size:
            pools[node.pre_order()] = pool_id
            pool_id += 1
        else:
            pending.extend([node.right, node.left])
    pool_sizes = np.bincount(pools)
    eligible = pool_sizes[pools] >= min_pool_size
    if eligible.sum() < n_splits:
        raise ValueError("Too few retained sites for the requested number of folds.")
    rng = np.random.default_rng(random_state)
    fold = np.full(len(metadata), -1, dtype=int)
    counts = np.zeros(n_splits, dtype=int)
    pool_order = sorted(np.unique(pools[eligible]), key=lambda p: (-pool_sizes[p], p))
    for pool in pool_order:
        members = rng.permutation(np.flatnonzero(pools == pool))
        for start in range(0, len(members), n_splits):
            batch = members[start:start + n_splits]
            destinations = np.lexsort((rng.random(n_splits), counts))[:len(batch)]
            fold[batch] = destinations
            counts[destinations] += 1
    return pd.DataFrame({"fold": fold[eligible], "pool": pools[eligible]},
                        index=metadata.index[eligible])


def splits_for_sites(fold_by_site, site_index, always_train_sites=None):
    """Yield positional train/test arrays aligned to a target's retained sites.

    Sites explicitly listed in always_train_sites are included in every training
    set and never in validation. All other sites require a fold assignment.
    Example:
        valid = df_model[target].notna()
        sites = df_model.index[valid]
        for tr, te in splits_for_sites(fold_by_site, sites):
            model.fit(X_by_target[target][tr], Y_raw_by_target[target][tr])
    """
    if not fold_by_site.index.is_unique or not pd.Index(site_index).is_unique:
        raise ValueError("Site IDs must be unique.")
    background = pd.Index([] if always_train_sites is None else always_train_sites)
    if not background.is_unique or background.isin(fold_by_site.index).any():
        raise ValueError("Always-training sites must be unique and have no validation fold.")
    if fold_by_site.isna().any() or len(fold_by_site.unique()) < 2:
        raise ValueError("Need at least two nonmissing validation fold labels.")
    assigned = fold_by_site.reindex(site_index)
    if (assigned.isna() & ~assigned.index.isin(background)).any():
        raise ValueError("Some target sites have no fold assignment.")
    for fold in sorted(fold_by_site.unique()):
        is_test = assigned.eq(fold).fillna(False).to_numpy(dtype=bool)
        tr, te = np.flatnonzero(~is_test), np.flatnonzero(is_test)
        if len(tr) == 0 or len(te) == 0:
            raise ValueError(f"Fold {fold} is empty after target filtering.")
        yield tr, te
