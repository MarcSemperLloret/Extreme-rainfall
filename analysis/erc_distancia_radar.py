"""Exploratory distance-to-site sensitivity on the common ERC wet intervals.

The site catalogue provides geometry. A nearest site need not have supplied
the composite maximum. This diagnostic uses no per-pixel source attribution.
"""

import json

import numpy as np
import pandas as pd
from pyproj import Geod

import c_escalado as scaling
import f_clasificadores as classifiers
from erc_diagnosticos import (
    CLASSES, DATES, MIN_BIN, OUT, REGIONS, bin_codes, bootstrap_rates,
    class_cells, date_frequencies, interval, log_slope, paired_slopes,
)
from r_clasificadores_publicados import wq

CATALOGUE = OUT / "opera_catalogue_snapshot.json"


def gauge_distances(sample):
    sites_data = json.loads(CATALOGUE.read_text(encoding="utf-8"))
    sites = pd.DataFrame(sites_data[0]["sites"])
    archived = pd.DataFrame(sites_data[1]["sites"])
    archived = archived[pd.to_numeric(archived.finishyear, errors="coerce") >= 2024]
    sites = pd.concat([sites[sites.status == "1"], archived], ignore_index=True)
    sites = sites[sites.band.isin(["C", "S"]) & (pd.to_numeric(sites.startyear, errors="coerce") <= 2024)]
    for column in ["latitude", "longitude"]:
        sites[column] = pd.to_numeric(sites[column], errors="coerce")
    sites = sites.dropna(subset=["latitude", "longitude"]).reset_index(drop=True)
    coords = []
    for net in ("xema", "avamet"):
        gauges = pd.read_csv(
            scaling.R / "a_intervalos" / net / "estaciones.csv",
            usecols=["station", "lon", "lat", "alt"], dtype={"station": str},
        )
        coords.append(gauges.assign(net=net))
    stations = sample[["net", "station", "region"]].drop_duplicates()
    stations = stations.merge(pd.concat(coords).drop_duplicates(), on=["net", "station"], validate="one_to_one")
    if stations.alt.isna().any() or len(stations) != 545:
        raise ValueError("Missing or repeated gauge metadata")
    lon, radar_lon = np.broadcast_arrays(stations.lon.to_numpy()[:, None], sites.longitude.to_numpy())
    lat, radar_lat = np.broadcast_arrays(stations.lat.to_numpy()[:, None], sites.latitude.to_numpy())
    _, _, distance = Geod(ellps="WGS84").inv(lon.copy(), lat.copy(), radar_lon.copy(), radar_lat.copy())
    nearest = np.argmin(distance, axis=1)
    stations["distance_km"] = distance[np.arange(len(stations)), nearest] / 1000
    stations["nearest_odim"] = sites.odimcode.to_numpy()[nearest]
    return stations


def relative_weights(reference, subset):
    shares = np.bincount(subset, minlength=len(reference))
    return reference[subset] / shares[subset]


def standardised_fit(sample, strata, bins, kind):
    """Reweight season by elevation cells to the pooled bin mix on common support."""
    medians = {k: [] for k in strata}
    percentiles = {k: [] for k in strata}
    used = []
    for b in bins:
        pooled = sample[sample["bin"] == b]
        pieces = {
            k: part[(part["bin"] == b) & (part.radar == kind)]
            for k, part in strata.items()
        }
        common = set.intersection(*(set(part.adjustment) for part in pieces.values()))
        target = np.bincount(pooled.adjustment, minlength=8)
        target[list(set(range(8)) - common)] = 0
        if target.sum() == 0:
            continue
        pieces = {k: part[part.adjustment.isin(common)] for k, part in pieces.items()}
        if min(map(len, pieces.values())) < MIN_BIN:
            continue
        used.append(b)
        for key, part in pieces.items():
            weights = relative_weights(target, part.adjustment.to_numpy())
            medians[key].append(wq(part.td_prev3h.to_numpy(), weights, .5))
            percentiles[key].append(wq(part.p30.to_numpy(), weights, .99))
    return {"bins": used, "rates": {k: log_slope(medians[k], percentiles[k]) for k in strata}}


def compare(sample, stations, seed):
    distance_cut = stations.distance_km.median()
    elevation_cut = stations.alt.median()
    code = sample.season.map({"DJF": 0, "MAM": 1, "JJA": 2, "SON": 3})
    edges = scaling.edges_of(sample.td_prev3h.to_numpy())
    sample = sample.assign(
        adjustment=2 * code + (sample.alt > elevation_cut).astype(int),
        bin=bin_codes(sample, edges),
    )
    strata = {
        "near": sample[sample.distance_km <= distance_cut],
        "far": sample[sample.distance_km > distance_cut],
    }
    data = {k: class_cells(group, edges, ("radar",)) for k, group in strata.items()}
    dates = np.sort(sample.date_index.unique())
    weights = date_frequencies(np.random.default_rng(seed), 1000, dates, 7)
    results = {"distance_cut_km": distance_cut, "elevation_cut_m": elevation_cut, "seed": seed,
               "shares": {}, "class_rates": {}, "nearest": stations.nearest_odim.value_counts().to_dict()}
    common = set.intersection(*(set(group.adjustment) for group in strata.values()))
    target = np.bincount(sample.adjustment, minlength=8)
    target[list(set(range(8)) - common)] = 0
    for key, part in strata.items():
        sites = part[["net", "station", "distance_km", "alt"]].drop_duplicates()
        sub = part[part.adjustment.isin(common)]
        adjusted = relative_weights(target, sub.adjustment.to_numpy())
        results["shares"][key] = {
            "n": len(part), "stations": len(sites),
            "median_km": float(sites.distance_km.median()), "median_elevation_m": float(sites.alt.median()),
            "raw": {kind: float((part.radar == kind).mean()) for kind in (*CLASSES, "ambiguous")},
            "adjusted": {kind: float(np.average(sub.radar == kind, weights=adjusted))
                         for kind in (*CLASSES, "ambiguous")},
        }
    for kind in CLASSES:
        bins, rates = paired_slopes({key: table["radar", kind] for key, table in data.items()})
        groups = {key: part[part.radar == kind] for key, part in strata.items()}
        draws = bootstrap_rates(groups, edges, bins, weights)
        results["class_rates"][kind] = {
            "bins": bins, "rates": rates,
            "far_minus_near_block7": interval(draws["far"] - draws["near"]),
            "standardised": standardised_fit(sample, strata, bins, kind),
        }
    return results


def main():
    sample, _ = classifiers.build()
    stations = gauge_distances(sample)
    sample = sample.merge(stations, on=["net", "station", "region"], validate="many_to_one")
    sample["date_index"] = DATES.get_indexer(sample.day)
    if len(sample) != 568526 or (sample.date_index < 0).any():
        raise ValueError("Expected the matched common cohort")
    output = {"regions": {}}
    for i, region in enumerate(REGIONS):
        output["regions"][region] = compare(
            sample[sample.region == region], stations[stations.region == region], 202612032 + i
        )
    (OUT / "radar_distance.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
