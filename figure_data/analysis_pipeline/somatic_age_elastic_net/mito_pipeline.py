"""Fold-specific fitting for the November 22 nuclear and mitochondrial clocks."""
from __future__ import annotations

import hashlib

import numpy as np
import pandas as pd
from sklearn.linear_model import ElasticNet
from sklearn.preprocessing import StandardScaler

import mito_coverage
from mito_tuning import tune_inner as tune_grid

FEATURES = (mito_coverage.COUNT_RESID_W, mito_coverage.AF_RESID_W)
MODE = "mito_donor_weighted"
MASTER_SEED = 20260821
L1_RATIOS = (0.25, 0.50, 0.75, 0.90)
ALPHAS = tuple(np.logspace(np.log10(0.02), np.log10(5.0), 20))
GRID = [(l1_ratio, alpha) for l1_ratio in L1_RATIOS for alpha in ALPHAS]


def seed_for(*parts: object) -> int:
    value = "|".join(map(str, (MASTER_SEED, *parts))).encode()
    return int(hashlib.sha256(value).hexdigest()[:8], 16)


def build_rfe_matrix(samples, auxiliary, tissues):
    """Build the full-cohort RFE matrix using out-of-donor mtDNA residuals."""
    residuals = []
    donors = auxiliary.donor.astype(str)
    for donor in sorted(donors.unique()):
        held_out = donors.eq(donor)
        nuisance = mito_coverage.fit_nuisance(auxiliary.loc[~held_out], tissues, True)
        residuals.append(mito_coverage.apply_nuisance(auxiliary.loc[held_out], nuisance, True))

    coverage_features = pd.concat(residuals, ignore_index=True)
    matrix = samples.merge(coverage_features[["sample", *FEATURES]], on="sample", validate="one_to_one")
    assert len(matrix) == len(samples)
    for feature in FEATURES:
        tissue_medians = matrix.groupby("tissue")[feature].transform("median")
        matrix[feature] = matrix[feature].fillna(tissue_medians)
    return matrix


def tune_inner(train, features, auxiliary, tissues, seed):
    def prepare(fit, valid):
        adjusted_fit, nuisance = mito_coverage.transform_subset(
            fit, auxiliary, set(fit.donor), tissues, True
        )
        adjusted_valid = mito_coverage.transform_subset_with_model(valid, auxiliary, nuisance, True)
        return adjusted_fit, adjusted_valid

    return tune_grid(train, features, seed, GRID, mito_coverage.impute_pair, prepare)


def run_outer(mode, tissue, donor, samples, features, auxiliary, tissues):
    """Tune and refit on training donors, then predict the held-out donor."""
    if mode != MODE:
        raise ValueError(mode)

    held_out = samples.donor.eq(donor)
    train = samples.loc[~held_out].copy().reset_index(drop=True)
    test = samples.loc[held_out].copy().reset_index(drop=True)
    seed = seed_for(tissue, donor, mode)
    (l1_ratio, alpha), inner = tune_inner(train, features, auxiliary, tissues, seed)

    adjusted_train, nuisance = mito_coverage.transform_subset(
        train, auxiliary, set(train.donor.astype(str)), tissues, True
    )
    adjusted_test = mito_coverage.transform_subset_with_model(test, auxiliary, nuisance, True)
    train_x, test_x, used_features = mito_coverage.impute_pair(adjusted_train, adjusted_test, features)
    scaler = StandardScaler().fit(train_x)
    train_x, test_x = scaler.transform(train_x), scaler.transform(test_x)
    model = ElasticNet(
        alpha=alpha, l1_ratio=l1_ratio, max_iter=5000, random_state=seed, precompute=True
    ).fit(train_x, train.age.to_numpy(float))

    prediction = test[["sample", "tissue", "age", "donor"]].rename(columns={"age": "true_age"}).copy()
    prediction["held_out_donor"] = donor
    prediction["predicted_age_enet"] = model.predict(test_x)
    prediction["predicted_age"] = prediction["predicted_age_enet"]
    prediction["model"] = mode

    used = np.asarray([feature in used_features for feature in features], dtype=bool)
    all_coefficients = np.zeros(len(features))
    all_coefficients[used] = model.coef_
    total_abs_coef = np.abs(all_coefficients).sum()
    coefficients = [
        {
            "tissue": tissue, "held_out_donor": donor, "feature": feature, "enet_coef": float(coef),
            "enet_norm": float(abs(coef) / total_abs_coef) if total_abs_coef else 0.0,
        }
        for feature, coef in zip(features, all_coefficients)
    ]
    audit = {
        "model": mode,
        "tissue": tissue,
        "held_out_donor": donor,
        "n_train_samples": len(train),
        "n_test_samples": len(test),
        "n_train_donors": int(train.donor.nunique()),
        "n_RFE_features": len(features),
        "n_EN_features_used": len(used_features),
        "selected_features": ";".join(features),
        "selected_mito_features": ";".join(f for f in features if f.startswith("mito_")),
        "inner_l1_ratio": float(l1_ratio),
        "inner_alpha": float(alpha),
        "outer_validation": "donor LODO; RFE frozen from full cohort",
        "coverage_residualizer_weighting": "equal_total_weight_per_donor",
        **inner,
        "count_coverage_slope": float(nuisance["beta_count"][1]),
        "positive_total_heteroplasmy_coverage_slope": float(nuisance["beta_af"][1]),
    }
    return {"prediction": prediction, "audit": audit, "coefficients": coefficients}
