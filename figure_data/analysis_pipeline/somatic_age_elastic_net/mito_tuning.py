"""Batch donor aggregation for the unchanged Elastic Net grid."""
import warnings

import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import ElasticNet
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler


def tune_inner(train, features, seed, grid, impute_pair, prepare_fold=None):
    donors = train.donor.to_numpy(str)
    age = train.age.to_numpy(float)
    folds = list(GroupKFold(n_splits=min(5, len(np.unique(donors)))).split(
        np.arange(len(train)), age, donors))
    predictions = np.full((len(grid), len(train)), np.nan)
    warning_count = 0
    for fold, (train_rows, validation_rows) in enumerate(folds):
        fit_rows = train.iloc[train_rows]
        valid_rows = train.iloc[validation_rows]
        if prepare_fold is not None:
            fit_rows, valid_rows = prepare_fold(fit_rows, valid_rows)
        x_train, x_valid, _ = impute_pair(fit_rows, valid_rows, features)
        scaler = StandardScaler().fit(x_train)
        x_train, x_valid = scaler.transform(x_train), scaler.transform(x_valid)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            for index, (l1, alpha) in enumerate(grid):
                model = ElasticNet(alpha=alpha, l1_ratio=l1, max_iter=5000,
                                   random_state=seed + fold, precompute=True)
                model.fit(x_train, age[train_rows])
                predictions[index, validation_rows] = model.predict(x_valid)
            warning_count += sum(issubclass(item.category, ConvergenceWarning) for item in caught)
    if not np.isfinite(predictions).all():
        raise ValueError("Incomplete donor GroupKFold OOF predictions")
    donor_predictions = pd.DataFrame(predictions.T).groupby(donors).mean().to_numpy().T
    donor_ages = pd.Series(age).groupby(donors).first().to_numpy()
    errors = np.array([np.abs(donor_ages - prediction).mean() for prediction in donor_predictions])
    candidates = np.flatnonzero(errors == errors.min())

    def correlation(index):
        prediction = donor_predictions[index]
        return float(pearsonr(donor_ages, prediction)[0]) if prediction.std(ddof=1) else float("nan")

    correlations = [correlation(index) for index in candidates]
    winner = max(range(len(candidates)),
                 key=lambda i: correlations[i] if np.isfinite(correlations[i]) else -np.inf)
    index = candidates[winner]
    return grid[index], {"inner_mae": float(errors[index]), "inner_pearson_r": correlations[winner],
                         "inner_cv_folds": len(folds), "convergence_warnings": warning_count}
