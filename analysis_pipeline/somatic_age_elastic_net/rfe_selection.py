"""Full-cohort RFE paths and donor-LODO scoring for the November 22 model."""
import json

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import pearsonr
from sklearn.feature_selection import RFE
from sklearn.linear_model import ElasticNet, ElasticNetCV
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import MinMaxScaler

import mito_pipeline

def feature_counts(n_features):
    quarter = n_features // 4
    counts = [n_features, n_features // 2, quarter, max(2, n_features // 8), 5, 3]
    if n_features > 50:
        counts.extend([n_features * 3 // 4, n_features // 3, max(2, int(round(n_features / 16)))])
    else:
        counts.append(n_features - quarter)
    return sorted({n for n in counts if 2 <= n <= n_features})


def build_path(samples, features, counts):
    """Select features on all donors and record the sample-level RFE path."""
    x = MinMaxScaler().fit_transform(samples[features].to_numpy(float))
    age = samples.age.to_numpy(float)
    cv_model = ElasticNetCV(
        l1_ratio=[0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99],
        alphas=np.logspace(-2, 3, 50),
        cv=min(5, len(age)), max_iter=5000, tol=1e-4, random_state=42, n_jobs=1,
    ).fit(x, age)
    estimator = ElasticNet(
        alpha=max(float(cv_model.alpha_), 0.01), l1_ratio=float(cv_model.l1_ratio_),
        max_iter=5000, tol=1e-4, random_state=42,
    )
    rows = []
    for n_features in counts:
        selector = RFE(
            estimator=estimator, n_features_to_select=n_features,
            step=max(1, (len(features) - n_features) // 10),
        ).fit(x, age)
        selected_x = x[:, selector.support_]
        prediction = np.zeros(len(age), dtype=float)
        for train, test in LeaveOneOut().split(selected_x):
            estimator.fit(selected_x[train], age[train])
            prediction[test[0]] = estimator.predict(selected_x[test])[0]

        r, p = (float("nan"), float("nan"))
        if len(age) >= 3 and np.std(age) != 0 and np.std(prediction) != 0:
            r, p = pearsonr(age, prediction)
        rows.append({
            "n_features": n_features,
            "mae": float(mean_absolute_error(age, prediction)),
            "pearson_r": float(r),
            "pearson_p": float(p),
            "selected_features": json.dumps([features[i] for i in np.flatnonzero(selector.support_)]),
            "predictions": json.dumps(prediction.tolist()),
        })
    return pd.DataFrame(rows)


def fit_count(mode, tissue, n_features, features, samples, auxiliary, tissues, n_workers):
    """Score a fixed RFE feature set using held-out predictions averaged by donor."""
    fits = Parallel(n_jobs=n_workers)(
        delayed(mito_pipeline.run_outer)(mode, tissue, donor, samples, features, auxiliary, tissues)
        for donor in sorted(samples.donor.unique())
    )
    prediction = pd.concat([fit["prediction"] for fit in fits], ignore_index=True)
    donor = prediction.groupby("donor", as_index=False).agg(
        age=("true_age", "first"), prediction=("predicted_age_enet", "mean"),
    )
    r, p = pearsonr(donor.age, donor.prediction)
    return {
        "mode": mode, "tissue": tissue, "n_features": n_features,
        "n_samples": len(prediction), "n_donors": len(donor),
        "mae": float(np.mean(np.abs(donor.age - donor.prediction))),
        "pearson_r": float(r), "pearson_p": float(p), "selected_features": ";".join(features),
    }
