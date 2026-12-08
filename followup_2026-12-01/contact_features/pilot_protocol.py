"""Pilot protocol for the contact-fingerprint test, fixed before any dye is cast.

The question: does a 44-feature contact description carry more usable signal than
the five docking scores, on a pool that can actually attribute signal to the
method?

Everything below is decided here, in one file, before the docking runs that it
constrains. The numbers are chosen so that a failure is informative rather than
ambiguous.
"""

# ---------------------------------------------------------------------------
# STAGE A - build the pose set (this is the only step that costs docking)
# ---------------------------------------------------------------------------
# 100 actives and 100 decoys are drawn from the cap-50 caliper-matched pool.
# They are drawn by a fixed seed, from the pool, not cherry-picked.
#
# Why 100 + 100: 200 ligands x 5 conformations = 1,000 docking runs, which is
# about 1-2 days on the hardware measured in the turkey MD work (69 ns/day is
# irrelevant here; the binding constraint is the ~4 s per Vina ligand across five
# boxes, so 1,000 runs is a few hours).
#
# The remaining 103 actives and 893 negatives stay untouched, so the pilot can be
# extended without redoing anything.

STAGE_A = dict(
    actives=100,
    decoys=100,
    seed=20261208,
    cap_pool="library_property_matched",   # caliper-matched, cap 50
    conformations=5,
    expected_runs=1000,
)

# ---------------------------------------------------------------------------
# STAGE B - the comparison, on identical folds
# ---------------------------------------------------------------------------
# Four models, same pool, same seeds, same folds:
#
#   B1  five docking scores                 (the incumbent)
#   B2  44 contact features                 (the candidate)
#   B3  five scores + 44 features           (do they add to each other?)
#   B4  molecular weight, logP, heavy atoms (the thing that beat everything)
#
# B4 is included in the pilot rather than added later. If it wins again, the
# contact features are not worth a full run, and that is worth knowing after 1,000
# docking runs rather than 15,920.

STAGE_B = dict(
    models=["B1_docking5", "B2_contacts44", "B3_combined49", "B4_descriptors3"],
    outer_seeds=list(range(42, 52)),
    folds=5,
    classifier="logistic regression, L2",
    C=1.0,
    group_by="Bemis-Murcko scaffold",
    # a shallow tree is reported as a secondary check, because the December work
    # showed depth helps nothing here
    secondary="XGBoost depth 3, same folds",
)

# ---------------------------------------------------------------------------
# PASS RULE - written before any metric is read
# ---------------------------------------------------------------------------
# The candidate (B2) passes only if ALL of the following hold:
#
#   P1  AUROC(B2) exceeds AUROC(B1) by more than one standard error,
#       on at least 8 of the 10 outer seeds
#   P2  AUROC(B2) exceeds AUROC(B4) by more than one standard error,
#       on at least 8 of the 10 outer seeds
#   P3  enrichment at the top 5% is higher than B1 and than B4,
#       on at least 8 of the 10 outer seeds
#
# Top 5% rather than top 1%, because at 200 molecules the top 1% is two
# molecules and the December work already showed that number is unusable.
#
# P2 is the rule that matters. Beating the five docking scores is easy to fake;
# beating three descriptors on a matched pool is not.

PASS_RULE = dict(
    seeds_required=8,
    of_seeds=10,
    primary_metric="AUROC",
    margin="one standard error",
    enrichment_cutoff=0.05,
    must_beat=["B1_docking5", "B4_descriptors3"],
)

# ---------------------------------------------------------------------------
# WHAT EACH OUTCOME MEANS - also written in advance
# ---------------------------------------------------------------------------
INTERPRETATION = {
    "pass": (
        "Contact description carries information the docking score does not. "
        "Extend to the full cap-50 pool and write it up as a positive result."
    ),
    "fail_beats_docking_only": (
        "Contacts beat the five scores but not three descriptors. That means the "
        "contact features are re-encoding molecular size and greasiness, which is "
        "the confound the December work identified. Do not extend."
    ),
    "fail_all": (
        "Rigid-receptor docking has reached its ceiling at this input size. "
        "Publishable as a negative result: the limitation is the pose, not the "
        "learner and not the feature set."
    ),
    "mixed": (
        "Seeds disagree. Report the distribution, do not pick the favourable end, "
        "and treat the result as undetermined at n=200."
    ),
}

# ---------------------------------------------------------------------------
# WHAT THIS PILOT CANNOT SHOW
# ---------------------------------------------------------------------------
LIMITS = [
    "200 molecules cannot support a top-1% claim; the cutoff is 5%.",
    "Decoys are DUD-E generated, not measured inactives.",
    "A single receptor conformation per score; the five conformations are inputs, "
    "not independent measurements.",
    "Success here licenses a larger run; it does not establish a hit rate.",
]


if __name__ == "__main__":
    import json
    print(json.dumps(dict(
        stage_a=STAGE_A, stage_b=STAGE_B,
        pass_rule=PASS_RULE, interpretation=INTERPRETATION, limits=LIMITS,
    ), indent=2))
