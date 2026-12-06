from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

SAMPLE = 'sample'
DONOR = 'donor'
TISSUE = 'tissue'
AGE = 'age'
COVERAGE = 'log10_mean_chrM_coverage'
COUNT = 'mito_log1p_count_raw'
AF_POS = 'mito_total_heteroplasmy_positive'
COUNT_RESID = 'mito_log1p_count_coverage_residual'
AF_RESID = 'mito_total_heteroplasmy_positive_coverage_residual'
COUNT_RESID_W = COUNT_RESID + '_donor_weighted'
AF_RESID_W = AF_RESID + '_donor_weighted'


def make_design(frame: pd.DataFrame, tissue_levels: list[str]) -> np.ndarray:
    x = frame[COVERAGE].to_numpy(float)
    parts = [np.ones(len(frame)), x]
    parts.extend(frame[TISSUE].eq(level).to_numpy(float) for level in tissue_levels[1:])
    return np.column_stack(parts)


def weighted_lstsq(x: np.ndarray, y: np.ndarray, donor: pd.Series,
                   equal_donor: bool) -> np.ndarray:
    if equal_donor:
        size = donor.groupby(donor).transform('size').to_numpy(float)
        weight = 1 / np.sqrt(size)
        x = x * weight[:, None]
        y = y * weight
    return np.linalg.lstsq(x, y, rcond=None)[0]


def fit_nuisance(aux_train: pd.DataFrame, tissue_levels: list[str],
                 equal_donor: bool) -> dict:
    aux_train = aux_train.loc[aux_train[COUNT].notna() & aux_train[COVERAGE].notna()].copy()
    x_count = make_design(aux_train, tissue_levels)
    beta_count = weighted_lstsq(x_count, aux_train[COUNT].to_numpy(float),
                                aux_train[DONOR], equal_donor)
    positive = aux_train.loc[aux_train[AF_POS].notna()].copy()
    if len(positive) < 3:
        raise ValueError('Fewer than three positive mtDNA profiles in nuisance training data')
    x_af = make_design(positive, tissue_levels)
    beta_af = weighted_lstsq(x_af, positive[AF_POS].to_numpy(float),
                             positive[DONOR], equal_donor)
    return {'tissue_levels': tissue_levels, 'beta_count': beta_count,
            'beta_af': beta_af, 'n_count_rows': int(len(aux_train)),
            'n_count_donors': int(aux_train[DONOR].nunique()),
            'n_af_rows': int(len(positive)), 'n_af_donors': int(positive[DONOR].nunique())}


def apply_nuisance(aux_frame: pd.DataFrame, nuisance: dict,
                   equal_donor: bool) -> pd.DataFrame:
    design = make_design(aux_frame, nuisance['tissue_levels'])
    out = aux_frame[[SAMPLE, DONOR, TISSUE]].copy()
    count_name = COUNT_RESID_W if equal_donor else COUNT_RESID
    af_name = AF_RESID_W if equal_donor else AF_RESID
    out[count_name] = aux_frame[COUNT].to_numpy(float) - design @ nuisance['beta_count']
    af_residual = np.zeros(len(aux_frame), dtype=float)
    positive = aux_frame[AF_POS].notna().to_numpy()
    if positive.any():
        af_residual[positive] = (aux_frame.loc[positive, AF_POS].to_numpy(float)
                                 - design[positive] @ nuisance['beta_af'])
    af_residual[aux_frame[COUNT].isna().to_numpy()] = np.nan
    out[af_name] = af_residual
    return out


def transform_subset(subset: pd.DataFrame, auxiliary: pd.DataFrame,
                     train_donors: set[str], tissue_levels: list[str],
                     equal_donor: bool) -> tuple[pd.DataFrame, dict]:
    train_aux = auxiliary[auxiliary[DONOR].isin(train_donors)].copy()
    nuisance = fit_nuisance(train_aux, tissue_levels, equal_donor)
    target_aux = auxiliary[auxiliary[SAMPLE].isin(subset[SAMPLE])].copy()
    adjusted = apply_nuisance(target_aux, nuisance, equal_donor)
    count_name = COUNT_RESID_W if equal_donor else COUNT_RESID
    af_name = AF_RESID_W if equal_donor else AF_RESID
    out = subset.drop(columns=[COUNT_RESID, AF_RESID, COUNT_RESID_W, AF_RESID_W],
                      errors='ignore').copy()
    lookup = adjusted.set_index(SAMPLE)
    out[count_name] = out[SAMPLE].map(lookup[count_name])
    out[af_name] = out[SAMPLE].map(lookup[af_name])
    assert set(subset[SAMPLE]).issubset(set(auxiliary[SAMPLE]))
    return out, nuisance


def transform_subset_with_model(subset: pd.DataFrame, auxiliary: pd.DataFrame,
                                nuisance: dict, equal_donor: bool) -> pd.DataFrame:
    target_aux = auxiliary[auxiliary[SAMPLE].isin(subset[SAMPLE])].copy()
    adjusted = apply_nuisance(target_aux, nuisance, equal_donor)
    count_name = COUNT_RESID_W if equal_donor else COUNT_RESID
    af_name = AF_RESID_W if equal_donor else AF_RESID
    out = subset.drop(columns=[COUNT_RESID, AF_RESID, COUNT_RESID_W, AF_RESID_W],
                      errors='ignore').copy()
    lookup = adjusted.set_index(SAMPLE)
    out[count_name] = out[SAMPLE].map(lookup[count_name])
    out[af_name] = out[SAMPLE].map(lookup[af_name])
    assert set(subset[SAMPLE]).issubset(set(auxiliary[SAMPLE]))
    return out


def impute_pair(train: pd.DataFrame, valid: pd.DataFrame,
                features: list[str]) -> tuple[np.ndarray, np.ndarray, list[str]]:
    x = train[features].to_numpy(float)
    z = valid[features].to_numpy(float)
    finite = np.isfinite(x).any(axis=0)
    x, z = x[:, finite], z[:, finite]
    names = [feature for feature, keep in zip(features, finite) if keep]
    if not names:
        raise ValueError('No observed training features')
    median = np.asarray([np.nanmedian(x[:, j]) for j in range(x.shape[1])])
    median[~np.isfinite(median)] = 0
    x = np.where(np.isfinite(x), x, median[None, :])
    z = np.where(np.isfinite(z), z, median[None, :])
    variable = x.std(axis=0) > 1e-10
    x, z = x[:, variable], z[:, variable]
    names = [feature for feature, keep in zip(names, variable) if keep]
    if not names:
        raise ValueError('All training features are constant')
    return x, z, names


def metrics_by_donor(prediction: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    donor = prediction.groupby(['model', TISSUE, DONOR], as_index=False).agg(
        true_age=('true_age','first'), prediction=('predicted_age_enet','mean'),
        n_samples=(SAMPLE,'size'))
    rows=[]
    for (model,tissue),frame in donor.groupby(['model',TISSUE],sort=True):
        r,p=pearsonr(frame.true_age,frame.prediction)
        rows.append({'model':model,TISSUE:tissue,'n_donors':len(frame),
                     'n_samples':int(frame.n_samples.sum()),'pearson_r':float(r),
                     'pearson_p':float(p),
                     'mae':float(np.mean(np.abs(frame.true_age-frame.prediction)))})
    for model,frame in donor.groupby('model',sort=True):
        r,p=pearsonr(frame.true_age,frame.prediction)
        rows.append({'model':model,TISSUE:'Pooled_donor_tissue_profiles',
                     'n_donors':int(frame[DONOR].nunique()),
                     'n_samples':int(frame.n_samples.sum()),'pearson_r':float(r),
                     'pearson_p':float(p),
                     'mae':float(np.mean(np.abs(frame.true_age-frame.prediction)))})
    return donor,pd.DataFrame(rows)
