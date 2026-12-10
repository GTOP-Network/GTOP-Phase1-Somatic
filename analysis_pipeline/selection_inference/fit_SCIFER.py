#!/usr/bin/env python3
# Input: sample ID, vaf vector (fractions), age_days and sequencing depth for one sample.
# SCIFER 0.0.0.9000; pyABC 0.12.18.
import math
import pyabc
from pyabc.external.r import R
from rpy2 import robjects

# ---- 0. Model and output database ----
MODEL = "/path/to/software/Clonal_hematopoiesis/Parameter_estimation/Bayesian_fit.R"
DATABASE_URL = "sqlite:////path/to/output/sample.fit.db"
N_PROCS = 8

# Model: https://github.com/VerenaK90/Clonal_hematopoiesis/blob/main/Parameter_estimation/Bayesian_fit.R

# ---- 1. SCIFER observations and model interface ----
robjects.r("library(SCIFER)")
robjects.globalenv["patient.id"] = robjects.StrVector([sample])
robjects.globalenv["seq.type"] = robjects.StrVector(["bulk"])
settings = {
    "age": age_days,
    "depth": round(depth),
    "min.vaf": 0.01,
    "min.clone.size": 0.01,
    "min.prior.size": 0.001,
}
for name, value in settings.items():
    robjects.globalenv[name] = robjects.FloatVector([float(value)])
robjects.globalenv["use.sensitivity"] = robjects.BoolVector([False])
robjects.globalenv["snvs"] = robjects.ListVector({
    sample: robjects.DataFrame({"VAF": robjects.FloatVector(vaf)})
})

interface = R(MODEL)
model = interface.model("myModel")
distance = interface.distance("myDistance")
observation = interface.observation("mySumStatData")

# ---- 2. Priors and ABC-SMC fit ----
prior = pyabc.Distribution(
    mu=pyabc.RV("uniform", 0.1, 9.9),
    offset=pyabc.RV("uniform", 0, 10),
    N=pyabc.RV("uniform", 2.5, 5.5),
    delta_exp=pyabc.RV("uniform", 0, 0.75),
    lambda_ss=pyabc.RV("uniform", -3, 2),
    t_s=pyabc.RV("uniform", 0, 1),
    s=pyabc.RV("uniform", 0, 0.99),
)
counts = [float(x) for x in observation.rx2("mutation.count")[0]]
epsilon = 0.05**2 * math.fsum(x*x for x in counts)
abc = pyabc.ABCSMC(
    model, prior, distance, population_size=1000,
    sampler=pyabc.sampler.MulticoreParticleParallelSampler(n_procs=N_PROCS),
)
abc.new(DATABASE_URL, observation)
history = abc.run(
    minimum_epsilon=epsilon, max_nr_populations=15, min_acceptance_rate=0
)
