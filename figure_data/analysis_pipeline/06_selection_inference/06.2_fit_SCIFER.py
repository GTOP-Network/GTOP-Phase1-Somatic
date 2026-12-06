#!/usr/bin/env python3
import math
import multiprocessing
import os
import sys
import pandas as pd
import pyabc
from pyabc.external.r import R
from rpy2 import robjects

out, sample = sys.argv[1:]
multiprocessing.set_start_method("fork", force=True)
metadata = pd.read_csv(f"{out}/sample_metadata.tsv", sep="\t").set_index("sample").loc[sample]
variants = pd.read_csv(f"{out}/selection_variants.tsv", sep="\t")
vaf = variants.loc[variants["sample"].eq(sample), "VAF"]
# Supply the same global variables consumed by the upstream R model.
robjects.r("library(SCIFER)")
for name, value in {"patient.id": sample, "seq.type": "bulk"}.items():
    robjects.globalenv[name] = robjects.StrVector([value])
for name, value in {"age": metadata.age_years * 365, "depth": round(metadata.depth),
                    "min.vaf": 0.01, "min.clone.size": 0.01, "min.prior.size": 0.001}.items():
    robjects.globalenv[name] = robjects.FloatVector([float(value)])
robjects.globalenv["use.sensitivity"] = robjects.BoolVector([False])
frame = robjects.DataFrame({"VAF": robjects.FloatVector(vaf.tolist())})
robjects.globalenv["snvs"] = robjects.ListVector({sample: frame})
interface = R(os.environ["SCIFER_MODEL"])
# Keep the existing divergent-integral handling; other model errors remain fatal.
robjects.r('''
upstream_myModel <- myModel
myModel <- function(parms) {
    tryCatch(upstream_myModel(parms), error = function(e) {
        if (!grepl("integral is probably divergent", conditionMessage(e), fixed = TRUE)) stop(e)
        list(modelResult = list(rep(1e5, length(vafs.of.interest))))
    })
}
''')
model, distance = interface.model("myModel"), interface.distance("myDistance")
observation = interface.observation("mySumStatData")
counts = [float(x) for x in observation.rx2("mutation.count")[0]]
epsilon = 0.05 ** 2 * math.fsum(x * x for x in counts)
prior = pyabc.Distribution(
    mu=pyabc.RV("uniform", 0.1, 9.9), offset=pyabc.RV("uniform", 0, 10),
    N=pyabc.RV("uniform", 2.5, 5.5), delta_exp=pyabc.RV("uniform", 0, 0.75),
    lambda_ss=pyabc.RV("uniform", -3, 2), t_s=pyabc.RV("uniform", 0, 1),
    s=pyabc.RV("uniform", 0, 0.99),
)
abc = pyabc.ABCSMC(model, prior, distance, population_size=1000,
    sampler=pyabc.sampler.MulticoreParticleParallelSampler(n_procs=8))
history = abc.new(f"sqlite:///{out}/{sample}.fit.db", observation)
history = abc.run(minimum_epsilon=epsilon, max_nr_populations=15, min_acceptance_rate=0)
posterior, weights = history.get_distribution(m=0, t=history.max_t)
posterior = posterior.add_prefix("par_")
posterior.insert(0, "weight", weights)
posterior.to_csv(f"{out}/{sample}.posterior.csv", index=False)
