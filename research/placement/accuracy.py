"""Audit species calls at a fixed operating point.

Rows are the units of the pooled estimates, including repeated observations.
All named predictions for absent species count as errors. Empty denominators
produce '' so a policy that abstains on every query cannot claim precision.
The one-sided Clopper-Pearson bound is an iid diagnostic for a fixed policy.
It does not account for clustered observations, policy selection or shifts in
the prevalence of species absent from the reference.
"""

import numpy as np
from scipy.stats import beta


def _ratio(numerator, denominator):
    return float(numerator / denominator) if denominator else ""


def _lower(correct, calls):
    if not calls:
        return ""
    if not correct:
        return 0.0
    return float(beta.ppf(0.05, correct, calls - correct + 1))


def _observations(records, prediction_key):
    called = np.empty(len(records), dtype=bool)
    correct = np.empty(len(records), dtype=bool)
    for i, row in enumerate(records):
        known = row["known"]
        if not isinstance(known, (bool, np.bool_)):
            raise ValueError("known must be a Boolean for each evaluation row")
        truth = row["truth"]
        if not isinstance(truth, str) or not truth.strip():
            raise ValueError("Each evaluation row needs a nonempty truth ID")
        prediction = row[prediction_key]
        if not isinstance(prediction, str):
            raise ValueError("Predictions must be string IDs or '' for abstentions")
        called[i] = bool(prediction.strip())
        correct[i] = known and prediction == truth
    return called, correct


def _groups(records):
    # Stable group order makes the bootstrap invariant to input row order.
    return np.unique([row["truth"] for row in records], return_inverse=True)[1].ravel()


def assess(records, prediction_key):
    """Return scalar metrics for a list of labelled outcomes.

    Each record gets equal weight in pooled metrics. Balanced metrics instead
    give each truth species unit total weight, including species never called.
    Balanced precision is weighted correct / weighted calls, not the mean of
    nonempty species-specific precisions. A blank study is an unknown source.
    """
    called, hit = _observations(records, prediction_key)
    known = np.array([r["known"] for r in records], dtype=bool)
    n, calls, correct = len(records), int(called.sum()), int(hit.sum())
    kn, kc = int(known.sum()), int((called & known).sum())
    mn, mc = n - kn, calls - kc
    precision = _ratio(correct, calls)
    lcb = _lower(correct, calls)
    groups = _groups(records)
    counts = np.bincount(groups)
    weights = 1.0 / counts[groups]
    weighted_calls = weights[called].sum()
    study = [(row.get("study") or "").strip() for row in records]
    known_sources = {s for s, k in zip(study, known) if s and k}
    absent_sources = {s for s, k in zip(study, known) if s and not k}
    return dict(
        n=n,
        calls=calls,
        correct=correct,
        wrong=calls - correct,
        deferred=n - calls,
        precision=precision,
        coverage=_ratio(calls, n),
        yield_all=_ratio(correct, n),
        known_n=kn,
        known_calls=kc,
        known_correct=correct,
        known_wrong=kc - correct,
        known_precision=_ratio(correct, kc),
        known_coverage=_ratio(kc, kn),
        known_yield=_ratio(correct, kn),
        missing_n=mn,
        missing_calls=mc,
        missing_fpr=_ratio(mc, mn),
        balanced_precision=_ratio(weights[hit].sum(), weighted_calls),
        balanced_coverage=_ratio(weighted_calls, len(counts)),
        precision_lcb95=lcb,
        meets_99=(100 * correct >= 99 * calls) if calls else "",
        iid_lcb_meets_99=(lcb >= 0.99) if calls else "",
        species=len(counts),
        studies=len(known_sources | absent_sources),
        known_studies=len(known_sources),
        missing_studies=len(absent_sources),
        unknown_study_n=study.count(""),
        missing_unknown_study_n=sum(1 for s, k in zip(study, known) if not s and not k),
    )


def paired(records, base_key, trial_key, *, draws=2000, seed=1729):
    """Trial minus baseline pooled metrics with paired truth-species resampling.

    Resample the distinct truth species with replacement and include every
    row of each selected species, retaining paired predictions and repeats.
    Intervals are two-sided 95% percentile intervals, conditional on fitted
    models. Precision intervals condition on both methods making calls.
    Always check the valid draw counts. One cluster cannot quantify between-
    species variation, so its interval and all undefined estimates are blank.
    """
    if not isinstance(draws, (int, np.integer)) or draws < 0:
        raise ValueError("draws must be a nonnegative integer")
    bc, bh = _observations(records, base_key)
    tc, th = _observations(records, trial_key)
    groups = _groups(records)
    counts = np.bincount(groups)
    k = len(counts)
    result = dict(
        n=len(records),
        species=k,
        bootstrap_draws=int(draws),
        bootstrap_seed=int(seed),
        delta_precision=(
            float(th.sum() / tc.sum() - bh.sum() / bc.sum())
            if tc.any() and bc.any()
            else ""
        ),
        delta_coverage=_ratio(int(tc.sum()) - int(bc.sum()), len(records)),
        gained_correct=int((th & ~bh).sum()),
        lost_correct=int((bh & ~th).sum()),
        gained_wrong=int((tc & ~th & ~(bc & ~bh)).sum()),
        avoided_wrong=int((bc & ~bh & ~(tc & ~th)).sum()),
    )
    delta_p, delta_c = [], []
    if k > 1 and draws:
        # Aggregate first so each replicate scales with species, not records.
        totals = np.column_stack(
            [counts]
            + [np.bincount(groups, weights=x, minlength=k) for x in (bc, bh, tc, th)]
        )
        rng = np.random.default_rng(seed)
        block = max(1, min(128, 200_000 // k))
        for start in range(0, draws, block):
            picks = rng.integers(0, k, size=(min(block, draws - start), k))
            n, b_calls, b_correct, t_calls, t_correct = totals[picks].sum(axis=1).T
            valid = (b_calls > 0) & (t_calls > 0)
            delta_c.extend((t_calls - b_calls) / n)
            delta_p.extend(
                t_correct[valid] / t_calls[valid] - b_correct[valid] / b_calls[valid]
            )
    for metric, values in (("precision", delta_p), ("coverage", delta_c)):
        result[metric + "_boot_valid"] = len(values)
        low, high = ("", "")
        if len(values) >= 2:
            low, high = map(float, np.quantile(values, [0.025, 0.975]))
        result["delta_" + metric + "_lo"] = low
        result["delta_" + metric + "_hi"] = high
    return result
