#!/usr/bin/env python3
"""Sei chromatin predictions followed by nucleosome-adjusted ALT-minus-REF class scores."""
from pathlib import Path
import sys
import h5py
import numpy as np
import pandas as pd
from selene_sdk.sequences import Genome
from selene_sdk.utils import load_path, parse_configs_and_run

vcf, framework, output_dir, output = sys.argv[1:]
framework, output_dir = Path(framework).resolve(), Path(output_dir).resolve()
sys.path.insert(0, str(framework))
from utils import sc_hnorm_varianteffect

def resolve_paths(obj):
    for key, value in obj.items():
        if hasattr(value, "keywords"):
            resolve_paths(value.keywords)
        elif isinstance(value, dict):
            resolve_paths(value)
        elif isinstance(value, str):
            obj[key] = value.replace("<PATH>", str(framework))

configuration = load_path(str(framework / "model/sei_varianteffect_prediction.yml"), instantiate=False)
resolve_paths(configuration)
configuration["analyze_sequences"].bind(
    reference_sequence=Genome(str(framework / "resources/hg38_UCSC.fa")), use_cuda=True)
configuration["variant_effect_prediction"].update(
    vcf_files=[str(Path(vcf).resolve())], output_dir=str(output_dir), save_data=["predictions"])
parse_configs_and_run(configuration)
prefix = Path(vcf).stem
with h5py.File(output_dir / f"{prefix}.ref_predictions.h5") as ref, \
     h5py.File(output_dir / f"{prefix}.alt_predictions.h5") as alt:
    scores = sc_hnorm_varianteffect(
        ref["data"][:], alt["data"][:], np.load(framework / "model/projvec_targets.npy"),
        np.load(framework / "model/histone_inds.npy"))
labels = pd.read_csv(output_dir / f"{prefix}_row_labels.txt", sep="\t")
names = (framework / "model/seqclass.names").read_text().splitlines()
assert scores.shape == (len(labels), len(names))
result = pd.concat([labels.rename(columns={"name": "mutation_key"}), pd.DataFrame(scores, columns=names)], axis=1)
result.to_csv(output, sep="\t", index=False, float_format="%.17g")
