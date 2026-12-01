"""Portable inference features and two-endpoint sequence model."""

from __future__ import annotations

from math import isfinite, tanh

from .genome import BASES, COMPLEMENT, FEATURES, features
from .reference import oriented_window

ALPHABET = "ACGT"
BASE_INDEX = {base: i for i, base in enumerate(ALPHABET)}
WINDOW = 10
WIDTH = len(FEATURES) + (WINDOW * 2 + 1) * 4 + 4 + 16 + 64
HEADS = ("reporter_loss", "reporter_delta", "blood_rna")
FORMAT = "masked-human-sequence-mlp-v1"


def sequence_features(read, allele, annotation):
    strand = annotation["strand"]
    ref = oriented_window(read, allele.chrom, allele.pos, strand, WINDOW, WINDOW)
    if ref is None or len(ref) != 2 * WINDOW + 1 or not set(ref) <= BASES:
        return None
    alt_base = allele.alt if strand == "+" else allele.alt.translate(COMPLEMENT)
    alt = ref[:WINDOW] + alt_base + ref[WINDOW + 1:]
    values = features(allele, annotation)
    values.extend(float(site == base) for site in ref for base in ALPHABET)
    values.extend(float(alt_base == base) for base in ALPHABET)
    for size in (2, 3):
        totals = [0.] * (4 ** size)
        for left in range(WINDOW - (size - 1), WINDOW + 1):
            r = a = 0
            for offset in range(left, left + size):
                r = r * 4 + BASE_INDEX[ref[offset]]
                a = a * 4 + BASE_INDEX[alt[offset]]
            totals[r] -= 1
            totals[a] += 1
        values.extend(totals)
    return values


def hidden_vector(model, values):
    normalized = [(x - mean) / scale for x, mean, scale in zip(
        values, model["mean"], model["scale"], strict=True
    )]
    return [
        tanh(bias + sum(weight * x for weight, x in zip(weights, normalized, strict=True)))
        for weights, bias in zip(model["hidden_weights"], model["hidden_bias"], strict=True)
    ]


def sequence_scores(model, values):
    hidden = hidden_vector(model, values)
    return {
        name: bias + sum(w * x for w, x in zip(weights, hidden, strict=True))
        for name, weights, bias in zip(HEADS, model["output_weights"], model["output_bias"], strict=True)
    }


def validate_sequence_model(model):
    def vector(values, size):
        return (
            isinstance(values, list) and len(values) == size
            and all(type(x) in (float, int) and isfinite(x) for x in values)
        )

    layers = model["hidden_weights"]
    outputs = model["output_weights"]
    if (
        model["format"] != FORMAT or model["heads"] != list(HEADS)
        or not vector(model["mean"], WIDTH) or not vector(model["scale"], WIDTH)
        or min(model["scale"]) <= 0 or len(layers) not in range(1, 129)
        or not all(vector(weights, WIDTH) for weights in layers)
        or not vector(model["hidden_bias"], len(layers))
        or len(outputs) != len(HEADS)
        or not all(vector(weights, len(layers)) for weights in outputs)
        or not vector(model["output_bias"], len(HEADS))
    ):
        raise ValueError("Invalid sequence model architecture or weights")
    if model["serving_policy"] != "research_sequence_index_v1":
        raise ValueError("Unrecognized sequence scoring policy")
