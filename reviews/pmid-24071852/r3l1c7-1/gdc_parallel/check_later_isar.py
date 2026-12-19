"""Compare two ISAR formulas with the later NCI PanCan Atlas release.

Source: https://gdc.cancer.gov/about-data/publications/pancan-aneuploidy
Run with Python 3.10+:
    python check_later_isar.py input.seg isar.seg absolute.tsv

Reads uncompressed tab-separated files. Prints aggregate JSON only. This
compares released numbers, without assuming what any earlier code did.
"""

import argparse
from collections import Counter
import hashlib
from itertools import groupby
import json
from math import isfinite, log2
from pathlib import Path


FLOOR = 0.00005
LOG_FLOOR = log2(FLOOR)
TOLERANCE = 1e-10
SEG_HEADER = b"Sample\tChromosome\tStart\tEnd\tNum_Probes\tSegment_Mean"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_absolute(path):
    calls = {}
    with path.open("rb") as src:
        header = next(src).rstrip(b"\r\n").split(b"\t")
        a, t, sample = map(header.index, (b"purity", b"ploidy", b"sample"))
        for line in src:
            fields = line.rstrip(b"\r\n").split(b"\t")
            key = fields[sample]
            assert key and key not in calls
            if fields[a] or fields[t]:
                purity, ploidy = float(fields[a]), float(fields[t])
                assert 0 < purity <= 1 and 0 < ploidy < float("inf")
                calls[key] = (purity, ploidy)
            else:
                calls[key] = None
    return calls


def sample(line):
    return line.partition(b"\t")[0]


def index_input(src):
    """Map each full barcode to its contiguous block offset and line count."""
    assert next(src).rstrip(b"\r\n") == SEG_HEADER
    position, index = src.tell(), {}
    for key, block in groupby(src, key=sample):
        assert key and key not in index
        start = position
        n = 0
        for line in block:
            n += 1
            position += len(line)
        index[key] = (start, n)
    return index


def segments(block, key):
    """Use the four segment fields verbatim within each full barcode."""
    out = {}
    for line in block:
        barcode, chrom, start, end, probes, mean = line.split(b"\t")
        coordinates = (chrom, start, end, probes)
        assert barcode == key and coordinates not in out
        out[coordinates] = float(mean)
        assert isfinite(out[coordinates])
    return out


class Formula:
    def __init__(self):
        self.exact_enough = 0
        self.looser = 0
        self.nonpositive = 0
        self.small_positive = 0
        self.raw_log_matches = 0
        self.worst = 0.0
        self.all_match = 0

    def check(self, ratio, observed):
        if ratio <= 0:
            self.nonpositive += 1
        else:
            self.small_positive += ratio < FLOOR
            self.raw_log_matches += abs(log2(ratio) - observed) <= TOLERANCE
        error = abs(log2(max(FLOOR, ratio)) - observed)
        self.worst = max(self.worst, error)
        self.looser += error <= 1e-6
        self.exact_enough += error <= TOLERANCE
        return error <= TOLERANCE

    def report(self, rows, samples):
        return {
            "nonpositive_raw_ratios": self.nonpositive,
            "positive_raw_ratios_below_floor": self.small_positive,
            "matches_without_floor_and_positive_raw_ratio": self.raw_log_matches,
            "matches_with_floor": self.exact_enough,
            "misses_with_floor": rows - self.exact_enough,
            "matches_with_floor_at_1e-6": self.looser,
            "max_absolute_log2_error_with_floor": self.worst,
            "samples_every_row_matches_with_floor": self.all_match,
            "samples_any_row_misses_with_floor": samples - self.all_match,
        }


def compare(source, output, calls):
    ix = index_input(source)
    assert next(output).rstrip(b"\r\n") == SEG_HEADER
    corrected, printed = Formula(), Formula()
    samples, counts = set(), Counter()
    lowest = float("inf")
    highest_clipped = float("-inf")
    lowest_unclipped = float("inf")
    for key, block in groupby(output, key=sample):
        assert key not in samples and key in ix and key in calls
        samples.add(key)
        offset, size = ix[key]
        source.seek(offset)
        before = segments((source.readline() for _ in range(size)), key)
        after = segments(block, key)
        counts["output_rows"] += len(after)
        counts["unmatched_keys"] += len(after.keys() - before.keys())
        assert before.keys() == after.keys()
        lowest = min(lowest, min(after.values()))
        if calls[key] is None:
            counts["without_call_samples"] += 1
            counts["without_call_rows"] += size
            counts["without_call_unchanged_rows"] += sum(
                before[k] == after[k] for k in before)
            continue

        alpha, tau = calls[key]
        normal = 2 * (1 - alpha)
        denom = alpha * tau
        mixed = denom + normal
        coincide = alpha == 1 or tau == 2
        counts["with_call_samples"] += 1
        counts["with_call_rows"] += size
        counts["purity_one_or_ploidy_two_samples"] += coincide
        counts["purity_one_or_ploidy_two_rows"] += coincide * size
        all_c = all_p = True
        for k, value in before.items():
            observed = after[k]
            R = 2 ** value
            c = (mixed * R - normal) / denom
            p = R / alpha - normal / denom
            cm = corrected.check(c, observed)
            pm = printed.check(p, observed)
            all_c &= cm
            all_p &= pm
            at_floor = abs(observed - LOG_FLOOR) <= TOLERANCE
            if at_floor:
                counts["observed_floor_with_call_rows"] += 1
                highest_clipped = max(highest_clipped, c)
            else:
                lowest_unclipped = min(lowest_unclipped, c)
            if pm and coincide:
                counts["printed_matches_identity"] += 1
            elif pm and at_floor and p < FLOOR and c < FLOOR:
                counts["printed_matches_joint_floor_outside_identity"] += 1
            elif pm:
                counts["printed_matches_other"] += 1
        corrected.all_match += all_c
        printed.all_match += all_p

    rows = counts["with_call_rows"]
    n = counts["with_call_samples"]
    absent = calls.keys() - samples
    unused = ix.keys() - samples
    same_intersection = samples == ix.keys() & calls.keys()
    assert same_intersection and counts["unmatched_keys"] == 0
    assert printed.exact_enough == sum(counts[k] for k in (
        "printed_matches_identity", "printed_matches_joint_floor_outside_identity",
        "printed_matches_other"))
    return {
        "parameters": {"ratio_floor": FLOOR, "log2_floor": LOG_FLOOR,
                       "absolute_log2_tolerance": TOLERANCE},
        "coverage": {
            "input_samples": len(ix), "input_rows": sum(v[1] for v in ix.values()),
            "output_samples": len(samples), "output_rows": counts["output_rows"],
            "output_rows_missing_exact_input_key": counts["unmatched_keys"],
            "input_samples_without_output": len(unused),
            "input_rows_without_output": sum(ix[k][1] for k in unused),
            "absolute_samples": len(calls),
            "absolute_samples_missing_both_parameters": sum(v is None for v in calls.values()),
            "absolute_samples_absent_from_input": len(absent),
            "absolute_absent_from_input_with_call": sum(calls[k] is not None for k in absent),
            "output_equals_input_and_absolute_intersection": same_intersection,
            **{k: v for k, v in counts.items() if k.startswith(("with_", "without_"))},
        },
        "observed_floor": {
            "minimum_released_log2": lowest,
            "called_rows_at_floor": counts["observed_floor_with_call_rows"],
            "highest_corrected_ratio_among_floor_rows": highest_clipped,
            "lowest_corrected_ratio_among_nonfloor_rows": lowest_unclipped,
        },
        "corrected_called_rows": corrected.report(rows, n),
        "printed_called_rows": printed.report(rows, n),
        "printed_match_breakdown": {k: counts[k] for k in (
            "purity_one_or_ploidy_two_samples", "purity_one_or_ploidy_two_rows",
            "printed_matches_identity", "printed_matches_joint_floor_outside_identity",
            "printed_matches_other")},
    }


def main():
    if not __debug__:
        raise SystemExit("Run without -O to preserve input checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("input_seg", "isar_seg", "absolute_tsv"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    calls = read_absolute(args.absolute_tsv)
    with args.input_seg.open("rb") as source, args.isar_seg.open("rb") as output:
        report = compare(source, output, calls)
    report["source_sha256"] = {k: digest(v) for k, v in vars(args).items()}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
