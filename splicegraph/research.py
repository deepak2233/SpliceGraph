"""Development-only training, externally evaluated policy, and reproducible metrics."""

from __future__ import annotations

import json
import math
import statistics
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

from .genome import FEATURES, Allele
from .ingest import open_study
from .sources import digest

SEED = 20261130
LOCUS_WINDOW = 2_000
TISSUE_ASSAY = ("blood", "targeted_rna")
POLICY = "blood-rna-assay-transfer-v1"
SERVING_POLICY = "blood-rna-logistic-v1"


def logit_score(model, values):
    return model["intercept"] + sum(w * x for w, x in zip(model["weights"], values, strict=True))


def sigmoid(x):
    return 1 / (1 + math.exp(-max(-500, min(x, 500))))


def fit_linear(x, y, *, classifier=True, strength=0.3):
    import numpy as np
    from sklearn.linear_model import LogisticRegression, Ridge
    from sklearn.preprocessing import StandardScaler

    scale = StandardScaler().fit(x)
    normalized = scale.transform(x)
    if classifier:
        model = LogisticRegression(C=strength, max_iter=500, random_state=SEED).fit(normalized, y)
    else:
        model = Ridge(alpha=25).fit(normalized, y)
    coefficients = np.ravel(model.coef_) / scale.scale_
    intercept = float(np.ravel(model.intercept_)[0] - coefficients @ scale.mean_)
    return {"weights": coefficients.tolist(), "intercept": intercept}


def labeled_blood(rows):
    eligible = defaultdict(list)
    for row in rows:
        item = row["observation"]
        if (item["tissue"], item["assay"]) == TISSUE_ASSAY:
            eligible[row["allele"]].append(row)
    filtered = []
    counts = Counter({"candidate_alleles": len(eligible)})
    for records in eligible.values():
        usable = [row for row in records if row["label"] in (0, 1)]
        if not usable:
            counts["inconclusive"] += 1
            continue
        if len({row["label"] for row in usable}) != 1:
            counts["conflicting"] += 1
            continue
        counts["duplicate_interpretable_assays"] += len(usable) - 1
        filtered.append(usable[0])
    counts["used"] = len(filtered)
    counts["positives"] = sum(row["label"] for row in filtered)
    counts["genes"] = len({row["gene"] for row in filtered})
    return filtered, dict(counts)


def locus_groups(rows):
    """Connected components of same-gene records and neighboring variant windows."""
    parents = list(range(len(rows)))

    def root(i):
        while parents[i] != i:
            parents[i] = parents[parents[i]]
            i = parents[i]
        return i

    coords = defaultdict(list)
    by_gene = {}
    for index, row in enumerate(rows):
        gene = row["gene"]
        if gene in by_gene:
            parents[root(index)] = root(by_gene[gene])
        else:
            by_gene[gene] = index
        allele = Allele.parse(row["allele"])
        coords[allele.chrom].append((allele.pos, index))
    for chromosome_rows in coords.values():
        chromosome_rows.sort()
        for (left, ii), (right, jj) in zip(chromosome_rows, chromosome_rows[1:]):
            if right - left <= LOCUS_WINDOW:
                parents[root(ii)] = root(jj)
    return [root(i) for i in range(len(rows))]


def remove_locus_overlap(rows, excluded):
    genes = {r["gene"] for r in excluded}
    exact = {r["allele"] for r in excluded}
    loci = defaultdict(list)
    for key in exact:
        allele = Allele.parse(key)
        loci[allele.chrom].append(allele.pos)
    for positions in loci.values():
        positions.sort()

    def keep(row):
        if row["gene"] in genes:
            return False
        allele = Allele.parse(row["allele"])
        positions = loci[allele.chrom]
        index = bisect_left(positions, allele.pos - LOCUS_WINDOW)
        return index == len(positions) or positions[index] > allele.pos + LOCUS_WINDOW

    return [row for row in rows if keep(row)]


def blood_inputs(models, row):
    x = row["features"]
    return x + [
        sigmoid(logit_score(models["reporter_loss"], x)),
        logit_score(models["reporter_signed"], x),
    ]


def train(prepared, destination, reference_inputs=None):
    import numpy as np
    from sklearn.model_selection import StratifiedGroupKFold

    prepared, destination = Path(prepared), Path(destination)
    wai_all = open_study(prepared, "Wai")
    drost = open_study(prepared, "Drost")
    vex = open_study(prepared, "VexSeq")
    canson = open_study(prepared, "Canson")
    held_keys = {r["allele"] for r in drost + vex + canson}
    wai, ledger = labeled_blood([r for r in wai_all if r["allele"] not in held_keys])
    mfass = open_study(prepared, "MFASS")
    # Reporter and patient models learn from disjoint genes and local windows.
    reporter = remove_locus_overlap(mfass, wai_all + drost + vex + canson)
    reporter_x = [r["features"] for r in reporter]
    models = {
        "reporter_loss": fit_linear(reporter_x, [r["label"] for r in reporter]),
        "reporter_signed": fit_linear(reporter_x, [r["delta"] for r in reporter], classifier=False),
    }
    y = np.asarray([r["label"] for r in wai])
    x = np.asarray([blood_inputs(models, r) for r in wai])
    mini = np.asarray([r["features"] for r in wai])
    groups = locus_groups(wai)
    if len(set(groups)) < 5 or len(set(y)) != 2:
        raise ValueError("Blood RNA development requires at least five independent groups and both labels")
    oof, blood_only_oof = np.full(len(wai), np.nan), np.full(len(wai), np.nan)
    folds = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=SEED)
    for tr, val in folds.split(x, y, groups):
        if len(set(y[tr])) < 2:
            raise ValueError("Development folds do not have both outcomes")
        model = fit_linear(x[tr], y[tr])
        baseline = fit_linear(mini[tr], y[tr])
        oof[val] = [logit_score(model, vector) for vector in x[val]]
        blood_only_oof[val] = [logit_score(baseline, vector) for vector in mini[val]]
    policy_model = fit_linear(x, y)
    pooled_x = [r["features"] for r in reporter + wai]
    pooled_y = [r["label"] for r in reporter + wai]
    models.update(
        {
            "blood_transfer": policy_model,
            "blood_only": fit_linear(mini, y),
            "pooled": fit_linear(pooled_x, pooled_y),
            "calibrator": fit_linear(oof.reshape(-1, 1), y, strength=1.0),
            "blood_only_calibrator": fit_linear(blood_only_oof.reshape(-1, 1), y, strength=1.0),
        }
    )
    defined = [r for r in wai if "SpliceAI" in r["predictors"] and r["predictors"]["SpliceAI"] is not None]
    if len({r["label"] for r in defined}) == 2:
        # The published score is frozen. Only its calibrator learns from Wai.
        models["published_spliceai_calibrator"] = fit_linear(
            [[r["predictors"]["SpliceAI"]] for r in defined], [r["label"] for r in defined], strength=1.0
        )
    training = {
        "policy": SERVING_POLICY,
        "experiment": POLICY,
        "active_blood_model": "blood_only",
        "feature_names": FEATURES,
        "blood_features": FEATURES + ["reporter_large_loss_index", "reporter_signed_change"],
        "models": models,
        "blood_ledger": ledger,
        "blood_removed_overlapping_alleles": len({r["allele"] for r in wai_all} & held_keys),
        "blood_training_genes": sorted({r["gene"] for r in wai}),
        "reporter_training_genes": sorted({r["gene"] for r in reporter}),
        "grouped_folds": 5,
        "blood_independent_groups": len(set(groups)),
        "reporter_training_count": len(reporter),
        "reporter_training_positives": sum(r["label"] for r in reporter),
        "calibration_serving": False,
        "calibration_serving_reason": "Pending prospective validation in the intended lab population",
        "source_hashes": {
            s: digest(prepared / f"{s}.parquet") for s in ("MFASS", "Wai", "Drost", "VexSeq", "Canson")
        },
    }
    if reference_inputs is not None:
        from .sequence_research import SMITH_GENES, fit_sequence

        locked = json.loads((prepared / "intake.json").read_text())["sources"]
        sequence_reporter = [r for r in reporter if r["gene"] not in SMITH_GENES]
        sequence_blood = [r for r in wai if r["gene"] not in SMITH_GENES]
        held = {r["gene"] for r in drost + vex + canson}
        training["sequence"] = fit_sequence(reference_inputs, locked, sequence_reporter, sequence_blood, held)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temp = destination.with_name(destination.name + ".tmp")
    temp.write_text(json.dumps(training, sort_keys=True, allow_nan=False, indent=2) + "\n")
    temp.replace(destination)
    return training


def benchmark_scores(rows, training):
    models = training["models"]
    scores = {}
    for row in rows:
        x = row["features"]
        score = logit_score(models["blood_transfer"], blood_inputs(models, row))
        blood_only = logit_score(models["blood_only"], x)
        published = row["predictors"]
        result = {
            "distance": -x[0],
            "pooled": logit_score(models["pooled"], x),
            "blood_only": blood_only,
            "assay_transfer": score,
            "SpliceAI": published.get("SpliceAI"),
            "Pangolin_exploratory": published.get("Pangolin"),
            "prevalence_probability": training["blood_ledger"]["positives"]
            / training["blood_ledger"]["used"],
            "assay_transfer_probability": sigmoid(logit_score(models["calibrator"], [score])),
            "blood_only_probability": sigmoid(logit_score(models["blood_only_calibrator"], [blood_only])),
        }
        if published.get("SpliceAI") is not None and "published_spliceai_calibrator" in models:
            result["published_spliceai_probability"] = sigmoid(
                logit_score(models["published_spliceai_calibrator"], [published["SpliceAI"]])
            )
        scores[row["allele"]] = result
    return scores


def sorted_scored(rows, scores, policy):
    return sorted(
        (row for row in rows if scores[row["allele"]].get(policy) is not None),
        key=lambda row: (-scores[row["allele"]][policy], row["allele"]),
    )


def ranking(rows, scores, policy, budget):
    from sklearn.metrics import average_precision_score

    order = sorted_scored(rows, scores, policy)
    hits = sum(row["label"] for row in order[:budget])
    total = sum(row["label"] for row in rows)
    return {
        "eligible": len(rows),
        "scored": len(order),
        "unscored": len(rows) - len(order),
        "positives": total,
        "positive_fraction": total / len(rows) if rows else None,
        "slot_budget": budget,
        "filled_slots": len(order[:budget]),
        "empty_slots": budget - len(order[:budget]),
        "confirmed_in_slots": hits,
        "yield_per_slot": hits / budget,
        "missed_positives": total - hits,
        "average_precision_on_scored": float(
            average_precision_score([r["label"] for r in order], [scores[r["allele"]][policy] for r in order])
        )
        if len({r["label"] for r in order}) == 2
        else None,
    }


def clustered_delta(rows, scores, challenger, baseline, budget, reps=1000):
    import numpy as np

    grouped = defaultdict(list)
    for row in rows:
        grouped[row["gene"]].append(row)
    genes = sorted(grouped)
    if len(genes) < 6:
        return None
    rng = np.random.default_rng(SEED)
    results = []
    for _ in range(reps):
        sample = [r for g in rng.choice(genes, size=len(genes), replace=True) for r in grouped[g]]
        a = sum(r["label"] for r in sorted_scored(sample, scores, challenger)[:budget])
        b = sum(r["label"] for r in sorted_scored(sample, scores, baseline)[:budget])
        results.append(a - b)
    return [float(x) for x in np.quantile(results, [0.025, 0.975])]


def calibration(rows, scores, column):
    from math import log

    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import brier_score_loss

    pairs = [
        (scores[r["allele"]][column], r["label"]) for r in rows if scores[r["allele"]].get(column) is not None
    ]
    if not pairs:
        return None
    prediction, truth = zip(*pairs)
    bins = []
    for i in range(5):
        inside = [(p, y) for p, y in pairs if min(4, int(p * 5)) == i]
        if inside:
            bins.append(
                {
                    "lower": i / 5,
                    "upper": (i + 1) / 5,
                    "count": len(inside),
                    "mean_score": statistics.mean(p for p, _ in inside),
                    "observed": statistics.mean(y for _, y in inside),
                }
            )
    slope = None
    if len(set(truth)) == 2 and len(set(prediction)) > 1:
        clipped = [max(1e-6, min(1 - 1e-6, p)) for p in prediction]
        lm = LogisticRegression(C=100, max_iter=500).fit([[log(p / (1 - p))] for p in clipped], truth)
        slope = float(lm.coef_[0][0])
    return {
        "count": len(pairs),
        "brier": float(brier_score_loss(truth, prediction)),
        "estimated_slope": slope,
        "bins": bins,
    }


def reporter_transfer(rows, model):
    from scipy.stats import spearmanr

    result = {}
    for tissue in ("k562", "hepg2"):
        eligible = [r for r in rows if r["observation"]["tissue"] == tissue]
        values = [logit_score(model, r["features"]) for r in eligible]
        corr = spearmanr(values, [r["delta"] for r in eligible]).statistic if len(eligible) > 3 else None
        result[tissue] = {
            "usable": len(eligible),
            "spearman": corr if corr is not None and math.isfinite(corr) else None,
        }
    return result


def paired_assay_audit(rows):
    paired = defaultdict(list)
    for row in rows:
        paired[row["pair"]].append(row)
    counts = Counter()
    comparisons = Counter()
    for records in paired.values():
        results = {r["observation"]["assay"]: set() for r in records}
        for r in records:
            item = r["observation"]
            results[item["assay"]].add(item["outcome"])
        patient = results.get("targeted_rna", set())
        reporter = results.get("reporter", set())
        if len(patient) != 1 or len(reporter) != 1:
            counts["ambiguous"] += 1
            continue
        a, b = "effect" in patient, "effect" in reporter
        counts["same_direction" if a == b else ("reporter_only" if b else "patient_only")] += 1
        for value in {r["comparison"] for r in records if r.get("comparison")}:
            comparisons[value] += 1
    return {
        "mapped_pairs": len(paired),
        "direction": dict(counts),
        "published_comparison": dict(comparisons),
        "reporter_aberration_threshold": 0.2,
    }


def evaluate(prepared, model_path, destination, budget=20, predictor_feed=None, reference_inputs=None):
    from .external import parse_scores

    prepared, model_path, destination = Path(prepared), Path(model_path), Path(destination)
    bundle = json.loads(model_path.read_text())
    for study, checksum in bundle["source_hashes"].items():
        if digest(prepared / f"{study}.parquet") != checksum:
            raise ValueError("Prepared cohort differs from the frozen model")
    intake = json.loads((prepared / "intake.json").read_text())
    rows, cohort = labeled_blood(open_study(prepared, "Drost"))
    scores = benchmark_scores(rows, bundle)
    external = {}
    for provider, version, allele, payload in parse_scores(predictor_feed, set(scores)):
        if payload["tissue"] not in ("all", "blood") or payload["assay"] not in ("all", "targeted_rna"):
            continue
        name = f"{provider}@{version}"
        external[name] = version
        entry = scores[allele]
        entry[name] = max(entry.get(name, 0), payload["score"])
    primary = [
        "distance",
        "pooled",
        "blood_only",
        "assay_transfer",
        "SpliceAI",
        "Pangolin_exploratory",
    ] + sorted(external)
    common_spliceai = [r for r in rows if scores[r["allele"]].get("SpliceAI") is not None]
    full = {name: ranking(rows, scores, name, budget) for name in primary}
    common = {
        name: ranking(common_spliceai, scores, name, budget)
        for name in ("distance", "assay_transfer", "SpliceAI")
    }
    pairwise = {}
    for name in primary[4:]:
        same = [r for r in rows if scores[r["allele"]].get(name) is not None]
        pairwise[name] = {key: ranking(same, scores, key, budget) for key in ("assay_transfer", name)}
    seen = set(bundle["blood_training_genes"]) | set(bundle["reporter_training_genes"])
    unseen = [r for r in rows if r["gene"] not in seen]
    report = {
        "design": "retrospective referred adult blood RNA with confirmed target assay and validated mapped human SNVs",
        "primary_prespecified_comparator": "SpliceAI",
        "active_blood_model": bundle["active_blood_model"],
        "model_sha256": digest(model_path),
        "intake": intake["counts"],
        "external_blood_cohort": cohort,
        "metrics_full_denominator": full,
        "spliceai_common_denominator": common,
        "assay_transfer_minus_spliceai_at_budget": common["assay_transfer"]["confirmed_in_slots"]
        - common["SpliceAI"]["confirmed_in_slots"],
        "gene_cluster_bootstrap_95_interval": clustered_delta(
            common_spliceai, scores, "assay_transfer", "SpliceAI", budget
        ),
        "pairwise_comparisons": pairwise,
        "unseen_gene_full_denominator": {
            name: ranking(unseen, scores, name, budget) for name in ("distance", "assay_transfer", "SpliceAI")
        },
        "calibration_exploratory": {
            col: calibration(rows, scores, col)
            for col in (
                "assay_transfer_probability",
                "blood_only_probability",
                "published_spliceai_probability",
                "prevalence_probability",
            )
        },
        "vexseq_reporter_transfer": reporter_transfer(
            open_study(prepared, "VexSeq"), bundle["models"]["reporter_signed"]
        ),
        "canson_paired_audit": paired_assay_audit(open_study(prepared, "Canson")),
        "development": {
            k: bundle[k]
            for k in (
                "reporter_training_count",
                "reporter_training_positives",
                "blood_ledger",
                "blood_independent_groups",
                "blood_removed_overlapping_alleles",
            )
        },
        "limitations": [
            "External population was referred for research follow-up.",
            "Pangolin uses the paper's published scores and is an exploratory comparison.",
            "Gene bootstrap is retrospective and does not measure between-site variation.",
            "Coverage-aware assay routing requires a separate matched bulk RNA cohort.",
            "Calibration is evaluated offline. Serving probabilities is disabled.",
        ],
    }
    if bundle.get("sequence"):
        from .sequence_research import evaluate_sequence

        if reference_inputs is None:
            raise ValueError("Sequence benchmark requires the locked reference inputs")
        report["sequence_challenge"] = evaluate_sequence(
            reference_inputs, intake["sources"], bundle["sequence"], rows,
            open_study(prepared, "VexSeq"), bundle["sequence"]["motifs"], open_study(prepared, "Drost"),
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    temporary.write_text(json.dumps(report, sort_keys=True, allow_nan=False, indent=2) + "\n")
    temporary.replace(destination)
    return report
