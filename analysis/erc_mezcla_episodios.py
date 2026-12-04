"""Re-evaluate D19 on the identical five-rule resolved sample.

The original estimator is unchanged. The two sensitivities are a paired
seven-day moving-block bootstrap and leave-one-episode-out influence. An
episode is a run of dates with at least one 5 mm half-hour anywhere in the
region's matched cohort, defined before the unanimous-label restriction.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

import m_contraste_clasificadores as contrasts
import r_clasificadores_publicados as published
from erc_diagnosticos import OUT, REGIONS, interval
from w_mezcla_comun import stats

REPLICATES = 1000
ROOT = Path(__file__).resolve().parents[1]


def episodes(region):
    dates = np.sort(region.loc[region.p30 >= 5, "day"].unique())
    starts = np.r_[True, np.diff(dates) / np.timedelta64(1, "D") > 1]
    return pd.Series(np.cumsum(starts), index=dates)


def sensitivity(region, seed):
    episode_by_day = episodes(region)
    sample = region[region[list(published.CLS)].ne("ambiguous").all(axis=1)]
    td, p = sample.td_prev3h.to_numpy(), sample.p30.to_numpy()
    labels = {rule: sample[rule].to_numpy() for rule in published.CLS}

    def evaluate(indices):
        return stats(td[indices], p[indices], {rule: x[indices] for rule, x in labels.items()})

    point = evaluate(slice(None))
    rng = np.random.default_rng(seed)
    draw = contrasts.blocks(sample, 7)
    draws = [evaluate(draw(rng)) for _ in range(REPLICATES)]
    episode_ids = sample.day.map(episode_by_day).to_numpy()
    influences = []
    for episode in sorted(set(episode_ids[np.isfinite(episode_ids)])):
        grouped_dates = episode_by_day.index[episode_by_day == episode]
        kept = episode_ids != episode
        influences.append({
            "first": grouped_dates.min().date().isoformat(),
            "last": grouped_dates.max().date().isoformat(),
            "omitted_intervals": int((~kept).sum()),
            **evaluate(kept),
        })
    return {
        "n": len(sample),
        "seed": seed,
        "point": point,
        "block7": {key: interval(np.array([d[key] for d in draws])) for key in point},
        "episodes": len(influences),
        "leave_one_episode": influences,
        "leave_one_episode_range": {
            key: [min(row[key] for row in influences), max(row[key] for row in influences)]
            for key in point
        },
    }


def main():
    matched = published.build()
    original = json.loads((ROOT / "outputs/common-sample-mixture/results.json").read_text(encoding="utf-8"))["cells"]
    result = {"replicates": REPLICATES, "regions": {}}
    for i, region in enumerate(REGIONS):
        print(f"Analysing D19 episode sensitivity in {region}", flush=True)
        out = sensitivity(matched[matched.region == region], 202612034 + i)
        assert out["n"] == original[region]["n"], "D19 sample differs"
        for key, value in out["point"].items():
            np.testing.assert_allclose(value, original[region]["summary"][key]["estimate"], atol=1e-10)
        result["regions"][region] = out
    (OUT / "mixture_episodes.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
