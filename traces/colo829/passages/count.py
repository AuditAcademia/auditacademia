"""Count fragments in the selected public COLO-829 alignments. No network access."""

import csv
import hashlib
import json
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

import pysam


def fragments(path, positions, seq):
    # One vote per read name per position. Drop discordant overlapping mates.
    counts = defaultdict(lambda: defaultdict(set))
    strict = defaultdict(lambda: defaultdict(set))
    shifts = Counter()
    pysam.index(str(path))
    with pysam.AlignmentFile(str(path), "rc", reference_filename="chr1.fa") as src:
        header = src.header.to_dict()
        assert header["SQ"][0]["SN"] == "chr1"
        assert header["SQ"][0]["M5"] == hashlib.md5(seq).hexdigest()
        (platform,) = {g["PL"] for g in header["RG"]}
        for read in src:
            # No unmapped, secondary, QC-failed, duplicate or supplementary records.
            if read.flag & 0xF04 or read.mapping_quality < 30 or read.reference_id != 0:
                continue
            a = bisect_right(positions, read.reference_start)
            b = bisect_right(positions, read.reference_end)
            for pos in positions[a:b]:
                i = next(
                    (j for j, x in read.get_aligned_pairs(matches_only=True) if x == pos - 1), None
                )
                if i is None or read.query_qualities is None or read.query_qualities[i] < 20:
                    continue
                counts[pos][read.query_name].add(read.query_sequence[i])
                if read.mapping_quality < 50:
                    shifts[pos] += 1
                if read.query_qualities[i] >= 30:
                    strict[pos][read.query_name].add(read.query_sequence[i])
    return platform, counts, strict, shifts


def run():
    with open("sites.csv", encoding="utf8") as tab:
        sites = {int(r["hg38"]): r for r in csv.DictReader(tab)}
    assert len(sites) == 13
    meta = json.loads(Path(__file__).with_name("selected.json").read_text())
    seq = b"".join(Path("chr1.fa").read_bytes().splitlines()[1:]).upper()
    pysam.faidx("chr1.fa")
    with open("support.csv", "w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            "s1_row hg38 ref alt sample platform accession library ref_n alt_n other_n n discordant strict_alt strict_n mq30_to_49_reads".split()
        )
        for acc, spec in sorted(meta.items()):
            path = Path(acc + ".cram")
            assert hashlib.sha256(path.read_bytes()).hexdigest() == spec["subset_sha256"]
            platform, obs, strict, shifts = fragments(path, sorted(sites), seq)
            for p, row in sorted(sites.items()):
                ref, alt = row["ref"], row["alt"]
                assert chr(seq[p - 1]) == ref
                c = Counter(next(iter(g)) for g in obs[p].values() if len(g) == 1)
                n = sum(c.values())
                strong = Counter(next(iter(g)) for g in strict[p].values() if len(g) == 1)
                assert n > 0
                writer.writerow(
                    [
                        row["s1_row"],
                        p,
                        ref,
                        alt,
                        spec["sample"],
                        platform,
                        acc,
                        spec["library"],
                        c[ref],
                        c[alt],
                        n - c[ref] - c[alt],
                        n,
                        len(obs[p]) - n,
                        strong[alt],
                        sum(strong.values()),
                        shifts[p],
                    ]
                )


if __name__ == "__main__":
    run()
