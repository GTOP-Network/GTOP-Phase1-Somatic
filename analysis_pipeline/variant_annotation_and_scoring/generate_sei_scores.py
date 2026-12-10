#!/usr/bin/env python3
# Input: GRCh38 VCF and Sei YAML with absolute model/resource paths.
from pathlib import Path
import sys
import h5py
import numpy as np
from selene_sdk.sequences import Genome
from selene_sdk.utils import load_path, parse_configs_and_run

# ---- 0. Inputs, model and reference ----
SEI_DIR = Path("/path/to/software/sei-framework")
CONFIG = Path("/path/to/input/sei_varianteffect_prediction.yml")
VCF = Path("/path/to/input/variants.vcf")
HG38 = Path("/path/to/reference/hg38.fa")
OUT = Path("/path/to/output/sei_predictions")
sys.path.insert(0, str(SEI_DIR))
from utils import sc_hnorm_varianteffect

# Model: https://zenodo.org/record/4906997/files/sei_model.tar.gz
# Resources: https://zenodo.org/record/4906962/files/sei_framework_resources.tar.gz

# ---- 1. REF and ALT chromatin predictions ----
configuration = load_path(str(CONFIG), instantiate=False)
configuration["analyze_sequences"].bind(
    reference_sequence=Genome(str(HG38)), use_cuda=True
)
configuration["variant_effect_prediction"].update(
    vcf_files=[str(VCF)], output_dir=str(OUT), save_data=["predictions"]
)
parse_configs_and_run(configuration)

# ---- 2. Histone-adjusted sequence-class effects ----
prefix = VCF.stem
with h5py.File(OUT / f"{prefix}.ref_predictions.h5") as ref, \
     h5py.File(OUT / f"{prefix}.alt_predictions.h5") as alt:
    scores = sc_hnorm_varianteffect(
        ref["data"][:],
        alt["data"][:],
        np.load(SEI_DIR / "model/projvec_targets.npy"),
        np.load(SEI_DIR / "model/histone_inds.npy"),
    )
