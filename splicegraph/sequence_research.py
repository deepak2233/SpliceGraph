"""Train assay-masked sequence heads and evaluate an independently curated challenge."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

from .events import learn_motifs, predict_events
from .genome import Allele
from .ingest import References, number
from .reference import check_reference_inputs
from .sequence import FORMAT, HEADS, WIDTH, sequence_features, sequence_scores

SMITH_FILE = "smith-alt.xlsx"
SMITH_URL = "https://doi.org/10.1186/s13059-023-03144-z"
SMITH_SHEETS = {
    "FAS exon 6": ("FAS", "reporter"),
    "RON exon 11": ("MST1R", "reporter"),
    "POU1F1 exon 2": ("POU1F1", "reporter"),
    "WT1 exon 9": ("WT1", "reporter"),
    "BRCA1": ("BRCA1", "sge_rna"),
    "MLH1": ("MLH1", "clinical_mixed"),
}
SMITH_GENES = {gene for gene, _ in SMITH_SHEETS.values()}
REFERENCE_FILES = ("hg38.2bit", "lift.chain.gz", "annotation.gtf.gz", "mane.gz")


def sequence_reader(ref):
    sizes = ref.sequence.chroms()

    def read(chrom, start, end):
        name = "chr" + chrom
        if not 1 <= start <= end <= sizes.get(name, 0):
            return None
        return ref.sequence.sequence(name, start - 1, end).upper()

    return read


def training_matrix(rows, read, assay):
    inputs, expected = [], []
    for row in rows:
        x = sequence_features(read, Allele.parse(row["allele"]), row["transcripts"][0])
        if x is None:
            continue
        if assay == "reporter":
            target = [row["label"], row["delta"], float("nan")]
        else:
            target = [float("nan"), float("nan"), row["label"]]
        inputs.append(x)
        expected.append(target)
    return inputs, expected


def fit_sequence(reference_inputs, source_lock, reporter, blood, held_genes):
    import numpy as np
    from threadpoolctl import threadpool_limits

    check_reference_inputs(reference_inputs, source_lock, REFERENCE_FILES)
    ref = References(Path(reference_inputs), load_crosswalk=False)
    try:
        read = sequence_reader(ref)
        reporter_x, reporter_y = training_matrix(reporter, read, "reporter")
        blood_x, blood_y = training_matrix(blood, read, "blood")
        motif = learn_motifs(read, ref.unique_transcripts(), set(held_genes) | SMITH_GENES)
    finally:
        ref.sequence.close()
    if len(reporter_x) < 100 or len(blood_x) < 30:
        raise ValueError("Insufficient usable sequence training observations")
    x = np.array(reporter_x + blood_x, dtype=np.float32)
    targets = np.array(reporter_y + blood_y, dtype=np.float32)
    counts = np.isfinite(targets).sum(axis=0)
    if any(len(set(targets[np.isfinite(targets[:, j]), j])) < 2 for j in range(targets.shape[1])):
        raise ValueError("Sequence model needs heterogeneous observed results for every head")
    mean = x.mean(axis=0)
    scale = np.maximum(x.std(axis=0), 0.10)
    x = (x - mean) / scale
    with threadpool_limits(limits=1, user_api="blas"):
        hidden, bias, output, output_bias = fit_masked_heads(x, targets, len(reporter_x))
    return {
        "format": FORMAT,
        "heads": list(HEADS),
        "mean": mean.tolist(),
        "scale": scale.tolist(),
        "hidden_weights": hidden.T.tolist(),
        "hidden_bias": bias.tolist(),
        "output_weights": output.T.tolist(),
        "output_bias": output_bias.tolist(),
        "training_counts": {k: int(n) for k, n in zip(HEADS, counts, strict=True)},
        "held_out_smith_genes": sorted(SMITH_GENES),
        "serving_policy": "research_sequence_index_v1",
        "motifs": motif,
    }


def fit_masked_heads(x, targets, reporter_count):
    """Optimize two binary endpoints and one signed change on their observed rows."""
    import numpy as np

    rng = np.random.default_rng(20261202)
    hidden = rng.normal(0, 0.075, (WIDTH, 24)).astype(np.float32)
    h_bias = np.zeros(24, dtype=np.float32)
    output = rng.normal(0, 0.05, (24, len(HEADS))).astype(np.float32)
    prior = np.nanmean(targets, axis=0).clip(0.01, 0.99)
    o_bias = np.array([np.log(prior[0] / (1 - prior[0])), 0, np.log(prior[2] / (1 - prior[2]))],
                      dtype=np.float32)
    params = (hidden, h_bias, output, o_bias)
    first = [np.zeros_like(p) for p in params]
    second = [np.zeros_like(p) for p in params]
    step = 0
    for _ in range(24):
        permutation = rng.permutation(reporter_count)
        for start in range(0, len(permutation), 384):
            indexes = np.concatenate((permutation[start:start + 384],
                                      rng.integers(reporter_count, len(x), size=64)))
            u, y = x[indexes], targets[indexes]
            latent = np.tanh(u @ hidden + h_bias)
            logits = latent @ output + o_bias
            mask = np.isfinite(y)
            observed = np.nan_to_num(y)
            residual = np.empty_like(logits)
            for j in (0, 2):
                residual[:, j] = 1 / (1 + np.exp(-logits[:, j].clip(-30, 30))) - observed[:, j]
            residual[:, 1] = np.clip(logits[:, 1] - observed[:, 1], -0.4, 0.4)
            weight = np.ones_like(logits)
            weight[:, 0] += 2 * observed[:, 0]
            weight *= mask
            residual *= weight / np.maximum(1, weight.sum(axis=0))
            hidden_gradient = (residual @ output.T) * (1 - latent * latent)
            gradients = (
                u.T @ hidden_gradient + 0.002 * hidden, hidden_gradient.sum(axis=0),
                latent.T @ residual + 0.002 * output, residual.sum(axis=0),
            )
            step += 1
            for parameter, g, m, v in zip(params, gradients, first, second, strict=True):
                m *= 0.9
                m += 0.1 * g
                v *= 0.999
                v += 0.001 * g * g
                parameter -= 0.0015 * (m / (1 - 0.9 ** step)) / (np.sqrt(v / (1 - 0.999 ** step)) + 1e-7)
    return params


def study_scores(rows, read, model, head):
    scores = {}
    for row in rows:
        allele = Allele.parse(row["allele"])
        vector = sequence_features(read, allele, row["transcripts"][0])
        scores[allele.key] = sequence_scores(model, vector)[head] if vector is not None else None
    return scores


def smith_rows(path, ref):
    from openpyxl import load_workbook

    groups = Counter()
    rows = {}
    conflicting = set()
    with path.open("rb") as handle:
        book = load_workbook(handle, read_only=True, data_only=True)
        try:
            for sheet, (gene, assay) in SMITH_SHEETS.items():
                values = book[sheet].values
                header = next(values)
                for ordinal, values_row in enumerate(values, 2):
                    groups["input_rows"] += 1
                    row = dict(zip(header, values_row))
                    if type(row["Splice disruptive"]) is not bool:
                        groups["label_missing"] += 1
                        continue
                    if assay == "sge_rna" and number(row["RNA (measured)"]) is None:
                        groups["no_direct_RNA_measurement"] += 1
                        continue
                    if assay == "clinical_mixed" and row["Variant class"] == "Essential Splice Site":
                        groups["clinical_essential_site_without_confirmed_assay"] += 1
                        continue
                    try:
                        original = Allele(str(row["Chrom"]), int(row["HG19 pos"]), row["ref"], row["alt"])
                        _, a, annotations = ref.map(original, "GRCh37", gene)
                    except (TypeError, ValueError) as error:
                        code = str(error)
                        groups[code if code in ("reference_mismatch", "no_transcript",
                                               "gene_annotation_mismatch",
                                               "liftover_missing_or_ambiguous") else "invalid_coordinate"] += 1
                        continue
                    if assay == "clinical_mixed" and annotations[0]["canonical"]:
                        groups["clinical_essential_site_without_confirmed_assay"] += 1
                        continue
                    spliceai = "SpliceAI delta max (both)" if sheet in ("POU1F1 exon 2", "WT1 exon 9") else (
                        "SpliceAI delta max"
                    )
                    item = {
                        "allele": a.key, "original": original.key, "gene": gene,
                        "assay": assay, "transcripts": annotations, "label": int(row["Splice disruptive"]),
                        "source_row": f"{sheet}!{ordinal}", "published_context": row["Variant class"],
                        "predictors": {"SpliceAI": number(row[spliceai]),
                                       "Pangolin": number(row["Pangolin delta max (abs)"])},
                    }
                    if a.key in rows and rows[a.key]["label"] != item["label"]:
                        conflicting.add(a.key)
                    rows.setdefault(a.key, item)
        finally:
            book.close()
    groups["ambiguous_allele_labels"] = len(conflicting)
    usable = [row for key, row in sorted(rows.items()) if key not in conflicting]
    groups["usable"] = len(usable)
    return usable, dict(groups)


def evaluate_sequence(reference_inputs, source_lock, model, blood_rows, vex_rows, motif, drost):
    from scipy.stats import spearmanr

    from .research import ranking

    check_reference_inputs(reference_inputs, source_lock, (*REFERENCE_FILES, SMITH_FILE))
    ref = References(Path(reference_inputs), load_crosswalk=False)
    try:
        read = sequence_reader(ref)
        rows, counts = smith_rows(Path(reference_inputs) / SMITH_FILE, ref)
        sequence = study_scores(rows, read, model, "reporter_loss")
        scores = {
            row["allele"]: {
                "distance": -row["transcripts"][0]["distance"], "sequence": sequence[row["allele"]],
                **row["predictors"],
            }
            for row in rows
        }
        comparisons = ("distance", "sequence", "SpliceAI", "Pangolin")
        reporter = [r for r in rows if r["assay"] == "reporter"]
        noncanonical = [r for r in reporter if r["transcripts"][0]["inside_exon"]
                        and not r["transcripts"][0]["canonical"]]

        def compare(pool):
            shared = [r for r in pool if all(scores[r["allele"]][p] is not None for p in comparisons)]
            return {
                "full": {policy: ranking(pool, scores, policy, 20) for policy in comparisons},
                "matched": {policy: ranking(shared, scores, policy, 20) for policy in comparisons},
                "matched_budget_50": {policy: ranking(shared, scores, policy, 50) for policy in comparisons},
            }

        reporter_results = compare(reporter)
        noncanonical_results = compare(noncanonical)
        ancillary = {
            assay: compare([r for r in rows if r["assay"] == assay])
            for assay in ("sge_rna", "clinical_mixed")
        }
        blood = study_scores(blood_rows, read, model, "blood_rna")
        blood_metrics = ranking(blood_rows, {k: {"sequence": v} for k, v in blood.items()},
                                "sequence", 20)
        vex = {}
        for tissue in ("k562", "hepg2"):
            cohort = [r for r in vex_rows if r["observation"]["tissue"] == tissue]
            estimates = study_scores(cohort, read, model, "reporter_delta")
            pairs = [(estimates[r["allele"]], r["delta"]) for r in cohort
                     if estimates[r["allele"]] is not None and r["delta"] is not None]
            statistic = number(spearmanr(*zip(*pairs, strict=True)).statistic) if len(pairs) > 3 else None
            vex[tissue] = {"eligible": len(cohort), "scored": len(pairs), "spearman": statistic}
        events = Counter()
        transcripts = {tx.accession: tx for tx in ref.unique_transcripts()}
        for row in reporter:
            tx = transcripts.get(row["transcripts"][0]["transcript"])
            hypotheses = predict_events(read, Allele.parse(row["allele"]), tx, motif)
            if hypotheses:
                events["with_candidate"] += 1
                events[hypotheses[0]["kind"]] += 1
        exact = exact_event_audit(drost, read, transcripts, motif)
    finally:
        ref.sequence.close()
    return {
        "source": SMITH_URL,
        "workbook": source_lock[SMITH_FILE]["sha256"],
        "ledger": counts,
        "primary_noncanonical_exonic_reporter": noncanonical_results,
        "all_reporter": reporter_results,
        "separate_endpoints": ancillary,
        "drost_sequence_exploratory": blood_metrics,
        "vexseq_sequence_transfer": vex,
        "event_candidate_coverage": dict(events),
        "drost_exact_exon_skip_audit": exact,
        "event_labels": "This challenge does not report comparable exact endpoints for every measured allele",
        "limitations": ["Different reporter assays use source-defined splicing disruption thresholds",
                        "The external study is retrospective and the probability heads are uncalibrated",
                        "The coordinate audit covers only simple complete exon skipping where RNA HGVS maps"],
    }


def exact_event_audit(drost, read, transcripts, motif):
    fields = ("chrom", "left", "right", "strand")
    grouped = {}
    for row in drost:
        obs = row["observation"]
        if obs["assay"] == "targeted_rna" and obs["tissue"] in ("blood", "fibroblasts"):
            if junction := obs.get("observed_junction"):
                group = grouped.setdefault(row["allele"], (row, set()))
                group[1].add(tuple(junction[f] for f in fields))
    counts = Counter(eligible=len(grouped), with_candidate=0, top1=0, top3=0)
    for allele, (row, observe) in grouped.items():
        tx = transcripts.get(row["transcripts"][0]["transcript"])
        candidates = predict_events(read, Allele.parse(allele), tx, motif)
        counts["with_candidate"] += bool(candidates)
        matches = [all(f in candidate for f in fields)
                   and tuple(candidate[f] for f in fields) in observe for candidate in candidates]
        counts["top1"] += bool(matches and matches[0])
        counts["top3"] += any(matches)
    return {**counts, "endpoint": "allele-level paired boundaries and strand for mapped complete exon skips"}
