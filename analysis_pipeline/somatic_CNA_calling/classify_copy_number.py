#!/usr/bin/env python3
# events: autosomal event dicts with bpStart/bpEnd (1-based), bdev, depth, in_artifact, in_vdj.

# ---- 1. Retain events >=1 Mb outside the artifact mask ----
calls = [
    event.copy()
    for event in events
    if event["bpEnd"] - event["bpStart"] + 1 >= 1_000_000
    and not event["in_artifact"]
]

# ---- 2. UKB copy-number state and cell fraction ----
for event in calls:
    bdev = event["bdev"]
    depth = event["depth"]
    state = "LOSS" if event["in_vdj"] else "CN-LOH"

    if depth > 0.8 * bdev:
        state = "GAIN"
    if depth < -0.6 * bdev:
        state = "LOSS"

    event["copy_number_state"] = state
    if state == "CN-LOH":
        event["cell_fraction"] = 2 * bdev
    else:
        event["cell_fraction"] = 2 * abs(depth)
