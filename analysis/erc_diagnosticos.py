"""Exploratory diagnostics requested in the ERC-106518 revision.

The common cohort and the seven labels come from D10/D17. Separate yearly and
seasonal summaries use pooled equal-count bins within each sample, with at
least 300 intervals in both rules for each bin used in a slope contrast.

The tail-support sensitivity fixes the full-cohort pooled bins and retains
only bins with at least five distinct dates at or above the class P99 in both
rules. Day/night fits use the intersection of eligible pooled bins across
both light regimes and both rules, class by class. All bootstrap comparisons
use paired date frequencies and refit the class medians and empirical P99s
on the fixed bins. The date criterion is evaluated on the original sample.

Usage: python analysis/erc_diagnosticos.py [--replicates 1000]
"""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, ScalarFormatter

import c_escalado as scaling
import r_clasificadores_publicados as published
from v_lluvia_sin_rayos import D14, stations

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/revision-diagnostics"
FIGURES = ROOT / "generated/figures"
REGIONS = {"ES51": "Catalonia", "ES52": "Valencia region"}
RULES = ("radar", "lightning")
ALL_RULES = (*published.CLS, "lightning_px", "combined")
CLASSES = ("convective", "stratiform")
MIN_BIN = 300
MIN_FIT = 5
THRESHOLD_MM = 0.5 * (10**3.5 / 200)**(1 / 1.6)
START = pd.Timestamp("2024-07-04")
END = pd.Timestamp("2026-10-16")
DATES = pd.date_range(START, END, inclusive="left")


def solar_elevation(midpoint, lat, lon):
    """Approximate geometric solar elevation, NOAA GML fractional-year method."""
    hour = midpoint.dt.hour.to_numpy() + midpoint.dt.minute.to_numpy() / 60
    year_length = np.where(midpoint.dt.is_leap_year, 366, 365)
    gamma = 2 * np.pi * (midpoint.dt.dayofyear.to_numpy() - 1 + (hour - 12) / 24) / year_length
    eqtime = 229.18 * (
        0.000075 + 0.001868 * np.cos(gamma) - 0.032077 * np.sin(gamma)
        - 0.014615 * np.cos(2 * gamma) - 0.040849 * np.sin(2 * gamma)
    )
    declination = (
        0.006918 - 0.399912 * np.cos(gamma) + 0.070257 * np.sin(gamma)
        - 0.006758 * np.cos(2 * gamma) + 0.000907 * np.sin(2 * gamma)
        - 0.002697 * np.cos(3 * gamma) + 0.00148 * np.sin(3 * gamma)
    )
    hour_angle = np.deg2rad(15 * (hour - 12) + (eqtime + 4 * lon) / 4)
    latitude = np.deg2rad(lat)
    sine = np.sin(latitude) * np.sin(declination) + np.cos(latitude) * np.cos(declination) * np.cos(hour_angle)
    return np.rad2deg(np.arcsin(np.clip(sine, -1, 1)))


def cohort(availability_path):
    wet = published.build()
    coords = stations().drop_duplicates()
    wet = wet.merge(coords, on=["net", "station"], how="left", validate="many_to_one")
    available = pd.read_parquet(availability_path, columns=["net", "station", "bin_start", "available"])
    available["station"] = available.station.astype(str)
    wet = wet.merge(available, on=["net", "station", "bin_start"], how="left", validate="one_to_one")
    if len(wet) != 568526 or wet[["lat", "lon", "available", *ALL_RULES]].isna().any().any():
        raise ValueError("Common cohort is incomplete or differs from D10")
    wet["solar_elevation"] = solar_elevation(
        wet.bin_start + pd.Timedelta(minutes=15), wet.lat.to_numpy(), wet.lon.to_numpy()
    )
    wet["date_index"] = DATES.get_indexer(wet.day)
    if (wet.date_index < 0).any():
        raise ValueError("Common-cohort date outside the recorded interval")
    return wet


def bin_codes(sample, edges):
    return np.clip(np.searchsorted(edges, sample.td_prev3h, side="right") - 1, 0, len(edges) - 2)


def log_slope(x, y):
    if len(x) < MIN_FIT or len(np.unique(x)) < 2:
        return None
    return float(100 * np.expm1(np.polyfit(x, np.log(y), 1)[0]))


def paired_slopes(groups):
    """Compare class fits over the same bin indices for all named groups."""
    common = sorted(set.intersection(*(set(group) for group in groups.values())))
    rates = {}
    for label, group in groups.items():
        x = [group[b]["dewpoint_median"] for b in common]
        y = [group[b]["p99"] for b in common]
        rates[label] = log_slope(x, y)
    return common, rates


def class_cells(sample, edges, rules=ALL_RULES):
    """Full bin and tail counts, retaining original dates for episode support."""
    code = bin_codes(sample, edges)
    td, rain = sample.td_prev3h.to_numpy(), sample.p30.to_numpy()
    day, z = sample.date_index.to_numpy(), sample.zmax6.to_numpy()
    cells = {}
    for rule in rules:
        for kind in CLASSES:
            selected = sample[rule].to_numpy() == kind
            bins = {}
            for b in np.unique(code[selected]):
                mask = selected & (code == b)
                n = int(mask.sum())
                if n < MIN_BIN:
                    continue
                p99 = float(np.quantile(rain[mask], 0.99))
                tail = mask & (rain >= p99)
                bins[int(b)] = {
                    "n": n,
                    "dewpoint_median": float(np.median(td[mask])),
                    "p99": p99,
                    "above_35_reference": int((mask & (rain > THRESHOLD_MM)).sum()),
                    "above_35_reference_no_echo": int((mask & (rain > THRESHOLD_MM) & (z == -99)).sum()),
                    "exceedances_inclusive": int(tail.sum()),
                    "tail_dates": sorted(set(day[tail].tolist())),
                }
            cells[rule, kind] = bins
    return cells


def episode_support(sample, cells):
    base = set(sample.loc[sample.p30 >= 5, "date_index"])
    tail_dates = {d for bins in cells.values() for cell in bins.values() for d in cell["tail_dates"]}
    days = np.array(sorted(base | tail_dates))
    episodes = dict(zip(days, np.cumsum(np.r_[True, np.diff(days) > 1])))
    result = {}
    for (rule, kind), bins in cells.items():
        all_episodes = set()
        for cell in bins.values():
            dates = cell.pop("tail_dates")
            these_episodes = {episodes[d] for d in dates}
            cell["days"] = len(dates)
            cell["episodes"] = len(these_episodes)
            all_episodes |= these_episodes
        result[f"{rule}|{kind}"] = {"unique_episodes": len(all_episodes), "bins": bins}
    return result


def date_frequencies(rng, replicates, observed, length):
    weights = np.zeros((replicates, len(DATES)), dtype=np.uint16)
    for j in range(replicates):
        if length == 1:
            draw = rng.choice(observed, len(observed), replace=True)
        else:
            starts = rng.integers(0, len(DATES) - length + 1, size=int(np.ceil(len(DATES) / length)))
            draw = (starts[:, None] + np.arange(length)).ravel()[:len(DATES)]
        weights[j] = np.bincount(draw, minlength=len(DATES))
    return weights


def repeated_quantile(values, dates, frequencies, q):
    """Exactly match a linear quantile of repeated observations, without expanding rows."""
    order = np.argsort(values)
    sorted_values = values[order]
    source_days = dates[order]
    result = np.empty(len(frequencies))
    for offset in range(0, len(frequencies), 64):
        weights = frequencies[offset:offset + 64, source_days]
        cumulative = np.cumsum(weights, axis=1, dtype=np.int32)
        n = cumulative[:, -1]
        rank = (n - 1) * q
        lower = (cumulative <= np.floor(rank)[:, None]).sum(axis=1)
        upper = (cumulative <= np.ceil(rank)[:, None]).sum(axis=1)
        fraction = rank - np.floor(rank)
        upper = np.minimum(upper, len(sorted_values) - 1)
        output = sorted_values[lower] * (1 - fraction) + sorted_values[upper] * fraction
        output[n == 0] = np.nan
        result[offset:offset + len(n)] = output
    return result


def bootstrap_rates(groups, edges, common, frequencies):
    rates = {}
    if len(common) < MIN_FIT:
        return {key: np.full(len(frequencies), np.nan) for key in groups}
    for key, sample in groups.items():
        code = bin_codes(sample, edges)
        x = []
        y = []
        for b in common:
            cell = sample[code == b]
            days = cell.date_index.to_numpy()
            x.append(repeated_quantile(cell.td_prev3h.to_numpy(), days, frequencies, .5))
            y.append(repeated_quantile(cell.p30.to_numpy(), days, frequencies, .99))
        rates[key] = np.array([
            log_slope(xx, yy) if np.isfinite(xx).all() and np.isfinite(yy).all() else np.nan
            for xx, yy in zip(np.array(x).T, np.array(y).T)
        ], dtype=float)
    return rates


def interval(values):
    finite = values[np.isfinite(values)]
    ci = np.percentile(finite, [2.5, 97.5]).tolist() if len(finite) >= .9 * len(values) else None
    return {"ci95": ci, "finite_replicates": len(finite)}


def compare_supported(sample, edges, support, weights):
    output = {}
    for kind in CLASSES:
        eligible = {
            rule: {b: cell for b, cell in support[f"{rule}|{kind}"]["bins"].items() if cell["days"] >= 5}
            for rule in RULES
        }
        common, rates = paired_slopes(eligible)
        groups = {rule: sample[sample[rule] == kind] for rule in RULES}
        output[kind] = {"bins": common, "rates": rates}
        if len(common) >= MIN_FIT:
            output[kind]["radar_minus_li"] = rates["radar"] - rates["lightning"]
            for label, frequencies in weights.items():
                draws = bootstrap_rates(groups, edges, common, frequencies)
                output[kind][label] = interval(draws["radar"] - draws["lightning"])
    return output


def diurnal(sample, edges, frequencies, limits):
    day_min, night_max = limits
    times = {
        "day": sample[sample.solar_elevation > day_min],
        "night": sample[sample.solar_elevation <= night_max],
    }
    data = {time: class_cells(group, edges, RULES) for time, group in times.items()}
    output = {"counts": {time: int(len(group)) for time, group in times.items()}, "classes": {}}
    for kind in CLASSES:
        eligible = {(time, rule): data[time][rule, kind] for time in times for rule in RULES}
        common, estimates = paired_slopes(eligible)
        comparison = {"bins": common, "rates": {}}
        output["classes"][kind] = comparison
        groups = {(time, rule): group[group[rule] == kind] for time, group in times.items() for rule in RULES}
        draws = bootstrap_rates(groups, edges, common, frequencies)
        for time in times:
            r, l = (time, "radar"), (time, "lightning")
            comparison["rates"][time] = {
                "radar": estimates[r], "lightning": estimates[l],
                "radar_block7": interval(draws[r]), "lightning_block7": interval(draws[l]),
                "radar_minus_li_block7": interval(draws[r] - draws[l]),
            }
        comparison["day_minus_night_li_block7"] = interval(draws["day", "lightning"] - draws["night", "lightning"])
        radar_li_day = draws["day", "radar"] - draws["day", "lightning"]
        radar_li_night = draws["night", "radar"] - draws["night", "lightning"]
        comparison["day_minus_night_radar_li_block7"] = interval(radar_li_day - radar_li_night)
    return output


def temporal(sample):
    groups = []
    for year, year_data in sample.groupby(sample.bin_start.dt.year):
        groups.append((str(year), year_data))
        for season, season_data in year_data.groupby("season"):
            groups.append((f"{year} {season}", season_data))
        comparable = year_data.bin_start.dt.strftime("%m-%d").between("07-04", "10-15")
        groups.append((f"{year} Jul 4--Oct 15", year_data[comparable]))
    groups.append(("Excluding Oct 2024 flood", sample[~sample.day.between("2024-10-28", "2024-11-01")]))
    rows = {}
    for label, group in groups:
        edges = scaling.edges_of(group.td_prev3h.to_numpy())
        classes = {}
        if edges is not None:
            data = class_cells(group, edges, RULES)
            for kind in CLASSES:
                bins, rates = paired_slopes({rule: data[rule, kind] for rule in RULES})
                classes[kind] = {"bins": len(bins), "rates": rates}
        rows[label] = {
            "n": len(group), "dates": group.day.nunique(),
            "first": group.day.min().date().isoformat(), "last": group.day.max().date().isoformat(),
            "classes": classes,
        }
    return rows


def plot_tail(wet):
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.05), sharex=True, sharey=True, layout="constrained")
    for i, (axis, (region, name)) in enumerate(zip(axes, REGIONS.items())):
        sample = wet[wet.region == region]
        for rule, label, colour, style in (
            ("radar", "Reflectivity threshold", "#0072B2", "-"),
            ("lightning", "LI proximity", "#D55E00", "--"),
        ):
            rain, counts = np.unique(sample.loc[sample[rule] == "stratiform", "p30"].round(3), return_counts=True)
            survival = (counts.sum() - counts.cumsum()) / counts.sum()
            valid = survival > 0
            axis.step(rain[valid], survival[valid], where="post", label=label, color=colour, linestyle=style)
        axis.axvline(THRESHOLD_MM, color="#404040", linestyle=":", label="35 dBZ reference")
        axis.set(xscale="log", yscale="log", ylim=(8e-6, 1), xticks=[.2, 1, 3, 10, 30, 80], xlabel="30-minute gauge total (mm)")
        axis.xaxis.set_major_formatter(ScalarFormatter())
        axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{100 * value:g}%"))
        axis.set_title(f"{'AB'[i]}   {name}", loc="left", fontweight="bold")
    axes[0].set_ylabel("Intervals exceeding gauge total")
    axes[1].legend(loc="upper right", frameon=False, fontsize=8)
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "fig_erc_radar_tail.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def summary_for_region(sample, replicates, seed):
    edges = scaling.edges_of(sample.td_prev3h.to_numpy())
    support = episode_support(sample, class_cells(sample, edges))
    observed = np.sort(sample.date_index.unique())
    rng = np.random.default_rng(seed)
    weights = {label: date_frequencies(rng, replicates, observed, length)
               for label, length in (("day", 1), ("block7", 7))}
    result = {
        "n": len(sample), "stations": len(sample[["net", "station"]].drop_duplicates()),
        "seed": seed, "edges": edges.tolist(), "episode_support": support,
        "five_day_support": compare_supported(sample, edges, support, weights),
        "temporal": temporal(sample),
        "diurnal": diurnal(sample, edges, weights["block7"], (0, 0)),
        "diurnal_available_without_twilight": diurnal(
            sample[sample.available], edges, weights["block7"], (0, -6)
        ),
    }
    tail = {}
    for rule in RULES:
        p = sample.loc[sample[rule] == "stratiform", "p30"]
        tail[rule] = {
            "n": len(p), "n_above_reference": int((p > THRESHOLD_MM).sum()),
            "p95": float(p.quantile(.95)), "p99": float(p.quantile(.99)), "max": float(p.max()),
        }
    result["stratiform_tail"] = tail
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=1000)
    parser.add_argument("--availability", type=Path, default=D14, help="D14 archive-availability table")
    args = parser.parse_args()
    if args.replicates < 100:
        parser.error("Use at least 100 replicates")
    wet = cohort(args.availability)
    data = {"replicates": args.replicates, "threshold_mm": THRESHOLD_MM, "regions": {}}
    data["code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    with args.availability.open("rb") as source:
        data["availability_sha256"] = hashlib.file_digest(source, "sha256").hexdigest()
    for i, region in enumerate(REGIONS):
        print(f"Analysing {region}", flush=True)
        data["regions"][region] = summary_for_region(wet[wet.region == region], args.replicates, 202612030 + i)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "diagnostics.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_tail(wet)


if __name__ == "__main__":
    main()
