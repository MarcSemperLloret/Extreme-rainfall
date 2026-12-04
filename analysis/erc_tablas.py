"""Render ERC revision diagnostics as supplementary LaTeX tables from JSON."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs/revision-diagnostics/diagnostics.json"
TARGET = ROOT / "generated/tables/supp_revision_erc.tex"
REGIONS = {"ES51": "Catalonia", "ES52": "Valencia region"}
RULES = {
    "lightning": "LI", "lightning_px": "LI, parallax corrected", "radar": "Reflectivity threshold",
    "combined": "LI or reflectivity", "dasilva300": "Storm-scale LI, 300 km",
    "dasilva100": "Storm-scale LI, 100 km", "molnar": "Event-level LI",
}


def rate(value):
    if value is None:
        return r"\textemdash"
    return f"$-{abs(value):.1f}$" if round(value, 1) < 0 else f"{abs(value):.1f}"


def ci(bounds):
    if bounds is None:
        return r"\textemdash"
    return f"({rate(bounds[0])} to {rate(bounds[1])})"


def count(value):
    return f"{value:,}".replace(",", r"\,")


def table(caption, label, headers, rows, columns):
    content = [r"\begin{table}[p]", r"\centering", rf"\caption{{{caption}}}", rf"\label{{{label}}}",
               r"\small", r"\begin{adjustbox}{max width=\textwidth}", rf"\begin{{tabular}}{{@{{}}{columns}@{{}}}}",
               r"\toprule", " & ".join(headers) + r"\\", r"\midrule"]
    content.extend(row if isinstance(row, str) else " & ".join(row) + r"\\" for row in rows)
    content.extend([r"\bottomrule", r"\end{tabular}", r"\end{adjustbox}", r"\end{table}"])
    return "\n".join(content)


def region_row(reg, width):
    return rf"\multicolumn{{{width}}}{{@{{}}l}}{{\textit{{{REGIONS[reg]}}}}}\\"


def episode_rows(regions):
    rows = []
    for region, case in regions.items():
        rows.append(region_row(region, 5))
        for rule, name in RULES.items():
            for kind in ("convective", "stratiform"):
                support = case["episode_support"][f"{rule}|{kind}"]
                mins = min(cell["days"] for cell in support["bins"].values())
                minimum_episodes = min(cell["episodes"] for cell in support["bins"].values())
                rows.append([name, kind.title(), str(support["unique_episodes"]), str(minimum_episodes), str(mins)])
    return rows


def support_rows(regions):
    rows = []
    for region, case in regions.items():
        rows.append(region_row(region, 7))
        for kind, results in case["five_day_support"].items():
            rows.append([kind.title(), str(len(results["bins"])), rate(results["rates"]["radar"]),
                         rate(results["rates"]["lightning"]), rate(results.get("radar_minus_li")),
                         ci(results.get("day", {}).get("ci95")), ci(results.get("block7", {}).get("ci95"))])
    return rows


def temporal_rows(temporal):
    rows = []
    for sample, case in temporal.items():
        c, s = case["classes"]["convective"], case["classes"]["stratiform"]
        rows.append([sample, count(case["n"]), str(case["dates"]),
                     rate(c["rates"]["radar"]), rate(c["rates"]["lightning"]), str(c["bins"]),
                     rate(s["rates"]["radar"]), rate(s["rates"]["lightning"]), str(s["bins"])])
    return rows


def diurnal_rows(regions):
    rows = []
    for region, case in regions.items():
        rows.append(region_row(region, 8))
        for key, name in (("diurnal", "All"), ("diurnal_available_without_twilight", "Available")):
            data = case[key]
            for kind, result in data["classes"].items():
                for light, row in result["rates"].items():
                    contrast = row["radar"] - row["lightning"]
                    rows.append([name, kind.title(), light.title(), count(data["counts"][light]), str(len(result["bins"])),
                                 rate(row["radar"]), rate(row["lightning"]) + " " + ci(row["lightning_block7"]["ci95"]),
                                 rate(contrast) + " " + ci(row["radar_minus_li_block7"]["ci95"])])
                rows.append(["", "", "Day $-$ night", "", "", "", "",
                             ci(result["day_minus_night_radar_li_block7"]["ci95"])])
    return rows


def distance_rows(regions):
    rows = []
    for region, case in regions.items():
        rows.append(region_row(region, 9))
        slopes = case["class_rates"]
        for key in ("near", "far"):
            share = case["shares"][key]
            rows.append([key.title(), count(share["stations"]), count(share["n"]), rate(share["median_km"]),
                         rate(share["median_elevation_m"]), rate(100 * share["raw"]["convective"]),
                         rate(100 * share["raw"]["stratiform"]),
                         rate(slopes["convective"]["rates"][key]), rate(slopes["stratiform"]["rates"][key])])
            rows.append([key.title() + ", weighted", "", "", "", "",
                         rate(100 * share["adjusted"]["convective"]), rate(100 * share["adjusted"]["stratiform"]),
                         rate(slopes["convective"]["standardised"]["rates"][key]),
                         rate(slopes["stratiform"]["standardised"]["rates"][key])])
        rows.append(["Far $-$ near interval", "", "", "", "", "",
                     "", ci(slopes["convective"]["far_minus_near_block7"]["ci95"]),
                     ci(slopes["stratiform"]["far_minus_near_block7"]["ci95"])])
    return rows


def mixture_rows(regions, original):
    rows = []
    labels = {"lightning": "LI rules (three identical labels)", "radar": "Reflectivity threshold",
              "molnar": "Event-level LI", "range": "Range across rules"}
    for region, case in regions.items():
        rows.append(region_row(region, 5))
        for key, label in labels.items():
            influence = case["leave_one_episode_range"][key]
            rows.append([label, rate(case["point"][key]), ci(original[region]["summary"][key]["ci95"]),
                         ci(case["block7"][key]["ci95"]), f"{rate(influence[0])} to {rate(influence[1])}"])
    return rows


def main():
    data = json.loads(SOURCE.read_text(encoding="utf-8"))
    regions = data["regions"]
    reps = data["replicates"]
    content = [table(
        r"Support of the class P99 across dewpoint bins on the common cohort. Regional episode groups join consecutive "
        r"calendar days having a gauge interval of at least 5\,mm or an observation at or above any class P99 in its bin. "
        r"Unique groups count each episode once per rule and class. Minimum groups and dates refer to the least "
        r"supported eligible bin. All supporting counts include P99 ties.",
        "tab:erc_episodes", ["Rule", "Class", "Unique groups", "Min. groups", "Min. dates"], episode_rows(regions), "llrrr"
    ), table(
        r"Class slopes with at least five distinct dates at or above the observed P99 in both the reflectivity and LI "
        r"classes for each retained bin. Pooled edges and eligible bins are held fixed in resampling. Radar and LI "
        r"rates are in \%\,$^\circ$C$^{-1}$. The radar-minus-LI contrast and 95\,\% intervals are in percentage points "
        rf"per degree Celsius. Each interval uses {reps} paired day or moving seven-day-block draws.",
        "tab:erc_support", ["Class", "Bins", "Radar", "LI", "Difference", "Day interval", "7-day interval"],
        support_rows(regions), "lrrrrll"
    )]
    headers = ["Sample", "Intervals", "Wet dates", "C, radar", "C, LI", "C, bins", "S, radar", "S, LI", "S, bins"]
    rows = []
    for region, case in regions.items():
        rows.append(region_row(region, 9))
        rows.extend(temporal_rows(case["temporal"]))
    content.append(table(
        r"Calendar-year and season diagnostics. Rates are point estimates in \%\,$^\circ$C$^{-1}$ for convective (C) "
        r"and stratiform (S) classes. Both rules must supply at least 300 class intervals per pooled bin, and at least "
        r"five bins are required per fit. DJF groups winter months within a calendar year. 2024 starts in July and "
        r"2026 ends on 15 October. The flood exclusion removes 28 October--1 November 2024 inclusive.",
        "tab:erc_temporal", headers, rows, "lrrrrrrrr"
    ))
    content.append(table(
        r"Class-slope sensitivity to light regime. All uses $>0^\circ$ solar elevation for day and $\leq0^\circ$ for "
        r"night at the gauge and interval midpoint. Available additionally requires complete LI archive coverage "
        r"and a solar elevation $\leq-6^\circ$ at night. Interval counts refer to the pooled subsample. "
        r"Each class uses bins with at least 300 observations in both rules and solar regimes. Rates are in "
        r"\%\,$^\circ$C$^{-1}$. The LI column includes its 95\,\% interval. The last column gives the radar-minus-LI "
        r"contrast with its interval, followed by "
        rf"the interval for its change between day and night. All intervals use {reps} paired seven-day-block draws.",
        "tab:erc_diurnal", ["Sample", "Class", "Light", "Intervals", "Bins", "Radar", "LI", "Difference"],
        diurnal_rows(regions), "lllrrrrl"
    ))
    distance = json.loads((SOURCE.parent / "radar_distance.json").read_text(encoding="utf-8"))["regions"]
    content.append(table(
        r"Radar class shares and slopes by gauge distance to the nearest listed OPERA C- or S-band site. Near and far "
        rf"split at the regional gauge median ({distance['ES51']['distance_cut_km']:.1f}\,km in Catalonia and "
        rf"{distance['ES52']['distance_cut_km']:.1f}\,km in Valencia). Distance and elevation columns show within-group "
        r"gauge medians. C and S are the convective and stratiform shares and rates. Weighted rows standardise the joint "
        r"season and gauge-elevation distribution. Rates use class bins supported in both distance groups. "
        r"Intervals are for the unweighted slope difference with 1000 paired seven-day-block draws.",
        "tab:erc_range", ["Group", "Gauges", "Intervals", "km", "m", r"C (\%)", r"S (\%)",
                         r"C (\%\,$^\circ$C$^{-1}$)", r"S (\%\,$^\circ$C$^{-1}$)"], distance_rows(distance), "lrrrrrrll"
    ))
    mixture = json.loads((SOURCE.parent / "mixture_episodes.json").read_text(encoding="utf-8"))["regions"]
    original = json.loads((ROOT / "outputs/common-sample-mixture/results.json").read_text(encoding="utf-8"))["cells"]
    content.append(table(
        r"Mixture reduction on the 157\,443 intervals that all five rules classify. The day intervals reproduce "
        r"Table S20. Seven-day intervals use 1000 paired moving blocks of calendar days. Leave-one-episode values "
        r"are the minimum and maximum point estimates after excluding one regional episode at a time. "
        r"Episodes join consecutive dates with a half-hour of at least 5\,mm anywhere in the regional matched "
        rf"sample ({mixture['ES51']['episodes']} exclusions in Catalonia and {mixture['ES52']['episodes']} in "
        r"Valencia). Values are percentage points per degree Celsius.",
        "tab:erc_mixture_episodes", ["Rule", "Estimate", "Day interval", "7-day interval", "Leave one episode"],
        mixture_rows(mixture, original), "lrlll"
    ))
    TARGET.parent.mkdir(parents=True, exist_ok=True)
    TARGET.write_text("\n\n".join(content) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
