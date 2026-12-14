import argparse
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description="Recompute the S16ab tissue-wise permutation inputs.")
parser.add_argument("source", type=Path, help="Fig4e donor-tissue age-gap table including gap_mae_units")
parser.add_argument("out", type=Path, help="S16ab input directory")
args = parser.parse_args()
source = args.source
out = args.out
out.mkdir(parents=True, exist_ok=True)
columns = ["mean_age_gap", "donor_tissue_gap_z", "gap_mae_units"]
data = pd.read_csv(source).sort_values(["individual", "tissue"]).reset_index(drop=True)
assert data[["individual", "tissue"]].notna().all().all()
assert not data.duplicated(["individual", "tissue"]).any()
values = data[columns].to_numpy()
assert np.isfinite(values).all()
donors = data.groupby("individual", sort=False).indices
eligible = [idx for idx in donors.values() if len(idx) >= 2]
tissues = list(data.groupby("tissue").indices.values())
counts = np.array([len(idx) for idx in eligible])
theory = np.mean(1 - 2.0 ** (1 - counts))


def statistics(gaps):
    minima = np.array([gaps[idx].min(axis=0) for idx in eligible])
    maxima = np.array([gaps[idx].max(axis=0) for idx in eligible])
    mixed = ((minima < 0) & (maxima > 0)).mean(axis=0)
    return mixed[0], (maxima[:, 2] - minima[:, 2]).mean(), mixed[1]


metrics = ["mixed_sign_raw", "mean_within_donor_mae_scaled_gap_range", "mixed_sign_z_sensitivity"]
observed = np.array(statistics(values))
rng = np.random.default_rng(4218)
n_permutations = 10_000
null = np.empty((n_permutations, len(metrics)))
for iteration in range(n_permutations):
    shuffled = values.copy()
    for idx in tissues:
        shuffled[idx] = values[rng.permutation(idx)]
    null[iteration] = statistics(shuffled)

lower, upper = np.quantile(null, [0.025, 0.975], axis=0)
summary = pd.DataFrame({
    "statistic": metrics,
    "observed": observed,
    "null_mean": null.mean(axis=0),
    "null_q025": lower,
    "null_q975": upper,
    "p_lower": (1 + (null <= observed).sum(axis=0)) / (1 + n_permutations),
    "eligible_donors": len(eligible),
    "total_donors": len(donors),
    "theoretical_mixed_sign_fair_coins": [theory, np.nan, theory],
})
distribution = pd.DataFrame(null, columns=metrics)
distribution.index = pd.RangeIndex(1, n_permutations + 1, name="permutation")
distribution.to_csv(out / "null_distribution.csv")
summary.to_csv(out / "summary.csv", index=False)
print(summary.to_string(index=False))
