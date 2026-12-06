"""Train tissue-specific somatic age clocks from prepared feature tables."""

import argparse
import json
import os
import traceback
from pathlib import Path

# Limit numerical library threads before starting the parallel donor fits.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import joblib
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import ElasticNet
from sklearn.preprocessing import StandardScaler

import mito_coverage
import mito_pipeline
import rfe_selection

MODE = mito_pipeline.MODE
MITO_FEATURES = list(mito_pipeline.FEATURES)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, default=Path("study_inputs/nuclear_matrix.csv"))
    parser.add_argument("--features", type=Path, default=Path("study_inputs/nuclear_features.csv"))
    parser.add_argument("--variability", type=Path,
                        default=Path("study_inputs/feature_variability.csv"))
    parser.add_argument("--coverage", type=Path, default=Path("study_inputs/mtDNA_coverage.tsv"))
    parser.add_argument("--reference-rfe-dir", type=Path, default=Path("study_inputs/reference_rfe"),
                        help="Optional directory of <tissue>_rfe_path.tsv files with n_features columns.")
    parser.add_argument("--out-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    for name in ("matrix", "features", "variability", "coverage"):
        path = getattr(args, name)
        if not path.is_file():
            parser.error(f"--{name} requires an input file: {path}")
    if args.reference_rfe_dir is not None and not args.reference_rfe_dir.is_dir():
        parser.error("--reference-rfe-dir must be an existing directory")
    return args


def write_status(output_dir, **fields):
    (output_dir / "run_status.json").write_text(json.dumps(fields, indent=2))


def build_rfe_path(tissue, rfe_samples, eligible_features, output_dir, reference_dir):
    """Generate feature sets on the full tissue cohort before LODO scoring."""
    filename = f"{tissue}_rfe_path.tsv"
    n_eligible = len(eligible_features)
    candidate_counts = set(rfe_selection.feature_counts(n_eligible))
    if reference_dir is not None:
        reference = pd.read_csv(reference_dir / filename, sep="\t")
        candidate_counts.update(int(n) for n in reference.n_features if 2 <= n <= n_eligible)
    rfe_path = rfe_selection.build_path(
        rfe_samples, eligible_features, sorted(candidate_counts)
    ).assign(clock=tissue)
    rfe_path.to_csv(output_dir / filename, sep="\t", index=False)
    return rfe_path


def score_rfe_path(tissue, rfe_path, samples, coverage_aux, tissues, completed_tissues, args):
    """Compare the fixed RFE feature sets by donor-level LODO performance."""
    scores = []
    for row in rfe_path.itertuples():
        features = json.loads(row.selected_features)
        score = rfe_selection.fit_count(
            MODE, tissue, int(row.n_features), features, samples, coverage_aux, tissues, args.workers
        )
        scores.append(score)
        write_status(
            args.out_dir,
            status="running",
            active_tissue=tissue,
            candidate_models_finished=len(scores),
            candidate_models_total=len(rfe_path),
            completed_tissues=completed_tissues,
        )
        print(tissue, row.n_features, score["mae"], score["pearson_r"], flush=True)
    return pd.DataFrame(scores)


def save_full_cohort_model(tissue, samples, features, coverage_aux, tissues, output_dir):
    """Fit and save the final model for this tissue using all of its donors."""
    seed = mito_pipeline.seed_for(tissue, "full", MODE)
    (l1_ratio, alpha), inner_tuning = mito_pipeline.tune_inner(
        samples, features, coverage_aux, tissues, seed
    )
    adjusted, nuisance = mito_coverage.transform_subset(
        samples, coverage_aux, set(samples.donor), tissues, True
    )
    x_train, _, used_features = mito_coverage.impute_pair(adjusted, adjusted, features)
    scaler = StandardScaler().fit(x_train)
    estimator = ElasticNet(
        alpha=alpha, l1_ratio=l1_ratio, max_iter=5000, random_state=seed, precompute=True
    ).fit(scaler.transform(x_train), samples.age.to_numpy(float))
    joblib.dump(
        {
            "features": used_features,
            "imputation_medians": adjusted[used_features].median(),
            "scaler": scaler,
            "model": estimator,
            "tissue": tissue,
            "nuisance": nuisance,
            "inner_tuning": inner_tuning,
        },
        output_dir / f"{tissue}_fullsample_model.joblib",
    )


def main(args):
    nuclear_samples = pd.read_csv(args.matrix, dtype={"sample": str, "donor": str, "tissue": str})
    nuclear_features = pd.read_csv(args.features).feature.tolist()
    coverage_aux = pd.read_csv(
        args.coverage, sep="\t", dtype={"sample": str, "donor": str, "tissue": str}
    )
    variability = pd.read_csv(args.variability, dtype={"tissue": str, "feature": str})
    variable_before_clr = variability.variable_before_clr.astype(str).str.strip().str.lower()
    if not variable_before_clr.isin(["true", "false", "1", "0"]).all():
        raise ValueError("variable_before_clr must contain TRUE/FALSE or 1/0.")
    variable_before_clr = variable_before_clr.isin(["true", "1"])

    all_features = nuclear_features + MITO_FEATURES
    if not nuclear_features or len(all_features) != len(set(all_features)):
        raise ValueError("The candidate feature list must be nonempty and contain unique names.")
    identity_columns = ["sample", "donor", "tissue"]
    if set(nuclear_features).intersection([*identity_columns, "age", "sex"]):
        raise ValueError("The feature list must omit sample metadata and chronological age.")
    if not nuclear_samples[[*identity_columns, "age"]].notna().all().all():
        raise ValueError("The matrix requires sample, donor, tissue, and chronological age on each row.")
    if not np.isfinite(nuclear_samples.age.to_numpy(float)).all():
        raise ValueError("Chronological ages must be finite numeric values.")
    if nuclear_samples.groupby("donor").age.nunique().gt(1).any():
        raise ValueError("Chronological age must be consistent within each donor.")
    metadata = nuclear_samples[identity_columns].set_index("sample").sort_index()
    coverage_metadata = coverage_aux[identity_columns].set_index("sample").sort_index()
    if len(metadata) == 0 or not metadata.index.is_unique or not metadata.equals(coverage_metadata):
        raise ValueError("Sample, donor, and tissue keys must match uniquely in both input tables.")
    if nuclear_samples.groupby("tissue").donor.nunique().lt(3).any():
        raise ValueError("Each tissue must have at least three distinct donors for grouped tuning.")

    tissues = sorted(nuclear_samples.tissue.unique())
    rfe_matrix = mito_pipeline.build_rfe_matrix(nuclear_samples, coverage_aux, tissues)
    feature_availability = []
    candidate_scores = []
    selections = []
    predictions = []
    fold_audits = []
    fold_coefficients = []
    for tissue in tissues:
        samples = nuclear_samples[nuclear_samples.tissue.eq(tissue)].reset_index(drop=True)
        rfe_samples = rfe_matrix[rfe_matrix.tissue.eq(tissue)].reset_index(drop=True)
        variable_nuclear_features = set(
            variability.loc[variability.tissue.eq(tissue) & variable_before_clr, "feature"]
        )
        tissue_candidates = [f for f in nuclear_features if f in variable_nuclear_features] + MITO_FEATURES
        eligible_features = [
            feature
            for feature in tissue_candidates
            if rfe_samples[feature].nunique(dropna=True) > 1
            and rfe_samples[feature].var() > 1e-8
            and rfe_samples[feature].notna().all()
        ]
        feature_availability.extend(
            {"tissue": tissue, "feature": feature, "feature_available": feature in eligible_features}
            for feature in all_features
        )

        if len(eligible_features) < 3:
            raise ValueError(f"{tissue}: fewer than three eligible features for RFE.")
        rfe_path = build_rfe_path(
            tissue, rfe_samples, eligible_features, args.out_dir, args.reference_rfe_dir
        )
        scores = score_rfe_path(
            tissue, rfe_path, samples, coverage_aux, tissues, [row["tissue"] for row in selections], args
        )
        candidate_scores.append(scores)
        winner = scores.sort_values(
            ["mae", "pearson_r", "n_features"], ascending=[True, False, True]
        ).iloc[0]
        selected_features = winner.selected_features.split(";")
        selections.append({"n_candidate_features": len(eligible_features), **winner.to_dict()})

        # Keep the selected features fixed. Each outer fold retunes and refits the model.
        donor_fits = Parallel(n_jobs=args.workers)(
            delayed(mito_pipeline.run_outer)(
                MODE, tissue, donor, samples, selected_features, coverage_aux, tissues
            )
            for donor in sorted(samples.donor.unique())
        )
        for fit in donor_fits:
            predictions.append(fit["prediction"])
            fold_audits.append(fit["audit"])
            fold_coefficients.extend(fit["coefficients"])

        save_full_cohort_model(tissue, samples, selected_features, coverage_aux, tissues, args.out_dir)
        pd.DataFrame(selections).to_csv(args.out_dir / "selection_summary.csv", index=False)
        pd.concat(candidate_scores).to_csv(args.out_dir / "candidate_scores.csv", index=False)

    out_of_fold = pd.concat(predictions, ignore_index=True)
    out_of_fold["model"] = "somatic_age_elastic_net"
    assert len(out_of_fold) == len(nuclear_samples)
    assert out_of_fold.donor.eq(out_of_fold.held_out_donor).all()
    out_of_fold.to_csv(args.out_dir / "oof_predictions.csv", index=False)
    pd.DataFrame(fold_audits).to_csv(args.out_dir / "fold_pipeline_audit.csv", index=False)
    pd.DataFrame(fold_coefficients).to_csv(args.out_dir / "fold_feature_coefficients.csv", index=False)
    pd.DataFrame(feature_availability).to_csv(args.out_dir / "feature_availability.csv", index=False)

    donor_predictions, tissue_performance = mito_coverage.metrics_by_donor(out_of_fold)
    donor_predictions.to_csv(args.out_dir / "donor_level_predictions.csv", index=False)
    tissue_performance.to_csv(args.out_dir / "tissue_performance.csv", index=False)

    write_status(
        args.out_dir,
        status="complete",
        samples=len(nuclear_samples),
        donors=int(nuclear_samples.donor.nunique()),
        profiles=len(donor_predictions),
        candidate_features=len(all_features),
        interpretation="Internal LODO evaluation with feature sets selected using the full tissue cohort.",
    )
    print(tissue_performance.to_string(index=False), flush=True)


if __name__ == "__main__":
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    try:
        write_status(args.out_dir, status="starting")
        main(args)
    except Exception:
        write_status(args.out_dir, status="failed", error=traceback.format_exc())
        raise
