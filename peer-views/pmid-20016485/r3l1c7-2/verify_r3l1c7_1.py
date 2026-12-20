"""Independent clean-room rebuild and static bug audit for reviews/pmid-20016485/r3l1c7-1.

Rebuilds headline and checklist quantities directly from the 14 primary sources
(Pleasance et al. 2010 S1-S6, hg18.2bit, Ensembl 52 GTF, hg19.2bit,
hg18ToHg19.over.chain.gz, and Craig et al. 2016 srep24607-s2.xls + PMC4837349.1.pdf),
verifies stored results/* outputs without executing submitted code, and demonstrates
the inverted predicate in comparison.py's unused `raw_ref_matches_by_chr` field.

Usage:
    python verify_r3l1c7_1.py <sources_dir> <review_dir>
"""

from __future__ import annotations

import bisect
import collections
import csv
import gzip
import hashlib
import json
import math
import pathlib
import re
import struct
import sys

import numpy as np
import xlrd
from pypdf import PdfReader
from scipy.stats import binomtest, fisher_exact

EXPECTED_SOURCE_SHA256 = {
    "paper.pdf": "8a208ea6f30b14ccd584ea9e4e7ffa1e637d6e3f3348e20df4644d22870ce65b",
    "key.pdf": "73be4bce7455ba7ee13fd1cb5a02cd2c86320fd49f35f3400553f7c96260fbb4",
    "s1.xls": "9139faa2f443ca06ffda8abda72d1a954fbaed67394af6c4081bef5599d7413a",
    "s2.xls": "cfd704d2b55fd497faaa33b03bd03404318f6cf7480076e51d1e0fb15d3f3b9c",
    "s3.xls": "97f09a5fe69e25707049c65cc3470dde1ababd0f57793f44c7fe7941a0a84c03",
    "s4.xls": "49d49bd28824d432c3f59e5b7cfb2eecc866aad99710f5946ac90e164226f495",
    "s5.xls": "80eea8f86621c5f4ab4a20ca920218ca3deb16a8ed80d629dbb83d54fd179f41",
    "s6.xls": "8a2c172c1fe06132e49646f192738d043b275752fbe74fefa941161726e70684",
    "hg18.2bit": "f19620457a889d4c5bc70508d87b71381cf1536f3f736e924dd72b416858ad46",
    "ens52.gtf.gz": "ce7929ca2175f90f0594e7494056816c1d715a8424c95faa2e49db09997e47db",
    "hg19.2bit": "797bdb4391cbe23bd30268d41d0d86676fd7b36b7f8e76797b1882d585766fa3",
    "hg18ToHg19.over.chain.gz": "f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6",
    "craig2.xls": "1ae16dde9dc2815f596dfee9dfb756eaa219879e347a8b06d2a80d6145f9f580",
    "craig.pdf": "703e9a083a0cff09b5f30f485c4498c43aaa6dda4b65bba910ab209898972dbd",
}

EXPECTED_REPORT_SHA256 = "6533a4f8aadb9386de1925baaea64c97d24190423cb286de8f9102f770498d72"

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_report_sha256(rev_dir: pathlib.Path, extra=None) -> tuple[str, list[tuple[str, str]]]:
    files: list[tuple[str, str]] = []

    def visit(base: pathlib.Path, prefix: str) -> None:
        for name in sorted(p.name for p in base.iterdir()):
            full = base / name
            rel = prefix + name
            if full.is_dir():
                visit(full, rel + "/")
            else:
                lf_bytes = full.read_bytes().replace(b"\r\n", b"\n")
                files.append((rel, hashlib.sha256(lf_bytes).hexdigest()))

    visit(rev_dir, "")
    payload = json.dumps([files, extra], separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest(), files


def norm_chr(val) -> str:
    if isinstance(val, float) and val.is_integer():
        val = int(val)
    s = str(val).strip()
    if s.startswith("chr"):
        s = s[3:]
    return "X" if s == "23" else ("Y" if s == "24" else s)


def revcomp(seq: str) -> str:
    return "".join(COMP.get(b, "N") for b in reversed(seq))


def fold_sub(ref: str, mut: str) -> str:
    return f"{ref}>{mut}" if ref in ("C", "T") else f"{COMP[ref]}>{COMP[mut]}"


class StreamingTwoBit:
    """Memory-bounded UCSC .2bit decoder unpacking one chromosome at a time."""

    # 2bit encoding: 0=T, 1=C, 2=A, 3=G; we map to A=0, C=1, G=2, T=3, N=4
    TWOBIT_TO_ACGT = np.array([3, 1, 0, 2], dtype=np.uint8)
    ACGT_STR = ("A", "C", "G", "T", "N")

    def __init__(self, path: pathlib.Path):
        self.path = path
        with path.open("rb") as f:
            hdr = f.read(16)
            sig = struct.unpack_from("<I", hdr, 0)[0]
            self.endian = "<" if sig == 0x1A412743 else ">"
            _, _, seq_count, _ = struct.unpack_from(self.endian + "4I", hdr, 0)
            self.offsets: dict[str, int] = {}
            for _ in range(seq_count):
                nsz = f.read(1)[0]
                name = f.read(nsz).decode("ascii")
                off = struct.unpack(self.endian + "I", f.read(4))[0]
                self.offsets[name] = off

    def chrom_size(self, chrom: str) -> int:
        c = chrom if chrom.startswith("chr") else f"chr{chrom}"
        with self.path.open("rb") as f:
            f.seek(self.offsets[c])
            return struct.unpack(self.endian + "I", f.read(4))[0]

    def load_acgt_codes(self, chrom: str) -> np.ndarray:
        c = chrom if chrom.startswith("chr") else f"chr{chrom}"
        with self.path.open("rb") as f:
            f.seek(self.offsets[c])
            dna_size, n_count = struct.unpack(self.endian + "2I", f.read(8))
            n_starts = struct.unpack(self.endian + f"{n_count}I", f.read(4 * n_count))
            n_sizes = struct.unpack(self.endian + f"{n_count}I", f.read(4 * n_count))
            m_count = struct.unpack(self.endian + "I", f.read(4))[0]
            f.seek(8 * m_count + 4, 1)
            nbytes = (dna_size + 3) // 4
            raw = np.frombuffer(f.read(nbytes), dtype=np.uint8)
        lut = self.TWOBIT_TO_ACGT
        out = np.empty(nbytes * 4, dtype=np.uint8)
        out[0::4] = lut[(raw >> 6) & 3]
        out[1::4] = lut[(raw >> 4) & 3]
        out[2::4] = lut[(raw >> 2) & 3]
        out[3::4] = lut[raw & 3]
        out = out[:dna_size]
        for st, sz in zip(n_starts, n_sizes):
            out[st : st + sz] = 4
        return out

    @classmethod
    def slice_str(cls, codes: np.ndarray, start1: int, end1: int) -> str:
        s = cls.ACGT_STR
        return "".join(s[int(v)] for v in codes[start1 - 1 : end1])


def main() -> None:
    if len(sys.argv) < 3:
        print("Usage: python verify_r3l1c7_1.py <sources_dir> <review_dir>", file=sys.stderr)
        sys.exit(2)
    src_dir = pathlib.Path(sys.argv[1])
    rev_dir = pathlib.Path(sys.argv[2])

    print("=== 1. PRIMARY SOURCE & REPORT TREE SHA-256 VERIFICATION ===")
    for fname, expected in EXPECTED_SOURCE_SHA256.items():
        actual = sha256_file(src_dir / fname)
        assert actual == expected, f"{fname} SHA-256 mismatch: {actual} != {expected}"
    print(f"Verified 14/14 primary source files match expected SHA-256 digests.")

    report_sha, rev_files = compute_report_sha256(rev_dir, extra=None)
    assert report_sha == EXPECTED_REPORT_SHA256, f"report_sha256 mismatch: {report_sha}"
    print(f"Verified report_sha256 ({len(rev_files)} files): {report_sha}")

    # Load S1..S6
    wb1 = xlrd.open_workbook(str(src_dir / "s1.xls")).sheet_by_index(0)
    s1 = []
    s1_by_pos: dict[tuple[str, int], dict] = {}
    s1_by_chr: dict[str, list[dict]] = collections.defaultdict(list)
    for idx in range(1, wb1.nrows):
        r = wb1.row_values(idx)
        rec = {
            "row": idx + 1,
            "chr": norm_chr(r[0]),
            "pos": int(r[1]),
            "ref": r[2].strip().upper(),
            "mut": r[3].strip().upper(),
            "zyg": r[4].strip().lower(),
            "eff": r[5].strip(),
            "val": r[6].strip(),
            "val_zyg": r[7].strip().lower(),
        }
        s1.append(rec)
        s1_by_pos[(rec["chr"], rec["pos"])] = rec
        s1_by_chr[rec["chr"]].append(rec)
    for ch in s1_by_chr:
        s1_by_chr[ch].sort(key=lambda x: x["pos"])
    assert len(s1) == 33345 and len(s1_by_pos) == 33345

    # Load Ensembl 52 protein-coding gene spans and requested S4 CDS exons
    wb4 = xlrd.open_workbook(str(src_dir / "s4.xls")).sheet_by_index(0)
    s4 = [wb4.row_values(i) for i in range(1, wb4.nrows)]
    assert len(s4) == 299
    wanted_tx = {str(r[7]).strip() for r in s4 if str(r[8]).strip() != ""}

    chrom_set = {str(i) for i in range(1, 23)} | {"X"}
    gene_exons: dict[tuple[str, str, str], list[tuple[int, int]]] = collections.defaultdict(list)
    all_contig_genes: dict[str, set[str]] = collections.defaultdict(set)
    cds_by_tx: dict[str, list[tuple[str, int, int, str, int]]] = collections.defaultdict(list)

    with gzip.open(src_dir / "ens52.gtf.gz", "rt", encoding="utf-8", errors="replace") as gz:
        for line in gz:
            if not line or line.startswith("#"):
                continue
            c, source, kind, a, b, _, strand, phase, attr = line.rstrip("\n").split("\t")
            if source != "protein_coding" and kind != "CDS":
                continue
            m = re.search(r'gene_id "([^"]+)"; transcript_id "([^"]+)"', attr)
            if not m:
                continue
            gid, tid = m.groups()
            if source == "protein_coding" and kind == "exon":
                all_contig_genes[c].add(gid)
                if c in chrom_set:
                    gene_exons[(c, strand, gid)].append((int(a) - 1, int(b)))
            if kind == "CDS" and tid in wanted_tx:
                cds_by_tx[tid].append((c, int(a), int(b), strand, int(phase)))

    spans_by_chr: dict[str, list[tuple[int, int, str]]] = collections.defaultdict(list)
    for (c, strand, _), ivs in gene_exons.items():
        spans_by_chr[c].append((min(x for x, _ in ivs), max(y for _, y in ivs), strand))

    total_contig_genes = sum(len(v) for v in all_contig_genes.values())
    assert len(gene_exons) == 20818 and len(all_contig_genes["Y"]) == 89 and total_contig_genes == 21416
    print(
        f"\n=== 2. HEADLINE GENE FOOTPRINT & UV CONTEXT REBUILD (hg18 + Ensembl 52) ===\n"
        f"Ensembl 52 protein-coding gene spans: chr1-22,X = {len(gene_exons)}, "
        f"+Y = {len(gene_exons) + len(all_contig_genes['Y'])}, all contigs = {total_contig_genes}"
    )

    hg18 = StreamingTwoBit(src_dir / "hg18.2bit")
    ct_strand = collections.Counter()
    all_strand = collections.Counter()
    class_counts = collections.Counter()
    ct_5pyr = 0
    ct_cpg = 0
    adj_rows: set[int] = set()
    adj_pairs = []
    expected_ct_genic = 0.0
    expected_t = 0.0
    expected_u = 0.0
    chr2_stats = {}
    codon_ref_cache: dict[tuple[str, int], str] = {}

    # Needed hg18 single-base lookups for S4 and S2
    wb2 = xlrd.open_workbook(str(src_dir / "s2.xls")).sheet_by_index(0)
    s2 = [wb2.row_values(i) for i in range(1, wb2.nrows)]
    s4_needed_by_chr: dict[str, set[int]] = collections.defaultdict(set)
    for tx, segs in cds_by_tx.items():
        for c, lo, hi, _, _ in segs:
            for z in range(lo, hi + 1):
                s4_needed_by_chr[c].add(z)
    s2_dels_by_chr: dict[str, list[tuple[int, list]]] = collections.defaultdict(list)
    for idx, r in enumerate(s2, start=2):
        if r[3] == "Deletion":
            s2_dels_by_chr[norm_chr(r[0])].append((idx, r))

    s2_exclusive_ok = 0
    s2_inclusive_ok = 0

    for c in [str(i) for i in range(1, 23)] + ["X"]:
        codes = hg18.load_acgt_codes(c)
        mask = np.zeros(len(codes), dtype=np.uint8)
        for lo, hi, st in spans_by_chr[c]:
            mask[lo:hi] |= 1 if st == "+" else 2

        # Cache S4 CDS bases and check S2 deletions on this chromosome
        for pos1 in s4_needed_by_chr.get(c, ()):
            codon_ref_cache[(c, pos1)] = StreamingTwoBit.ACGT_STR[int(codes[pos1 - 1])]
        for idx, r in s2_dels_by_chr.get(c, ()):
            a1, b1 = int(r[1]), int(r[2])
            seq_del = StreamingTwoBit.slice_str(codes, a1, b1)
            assert len(seq_del) == int(r[5]) + 2
            if seq_del[1:-1] == r[4]:
                s2_exclusive_ok += 1
            if seq_del[:-2] == r[4]:
                s2_inclusive_ok += 1

        # Vectorized trinucleotide counts by mask state (0, 1, 2, 3) in chunks
        tri_counts = np.zeros((4, 65), dtype=np.int64)
        step = 4_000_000
        for a in range(1, len(codes) - 1, step):
            b = min(len(codes) - 1, a + step)
            b0, b1, b2 = codes[a - 1 : b - 1], codes[a:b], codes[a + 1 : b + 1]
            ambig = (b0 >= 4) | (b1 >= 4) | (b2 >= 4)
            idx64 = np.where(ambig, 64, (b0.astype(np.int16) << 4) | (b1.astype(np.int16) << 2) | b2.astype(np.int16))
            combined = idx64 + 65 * mask[a:b].astype(np.int16)
            tri_counts += np.bincount(combined, minlength=260).reshape((4, 65))

        def orient16(arr65: np.ndarray) -> list[int]:
            # j in 0..3 (5' A,C,G,T), center C=1, k in 0..3 (3' A,C,G,T) + revcomp center G=2
            return [
                int(arr65[16 * j + 4 + k] + arr65[16 * (3 - k) + 8 + (3 - j)])
                for j in range(4)
                for k in range(4)
            ]

        all_ctx = orient16(tri_counts.sum(axis=0))
        gen_ctx = orient16(tri_counts[1:].sum(axis=0))
        t_mat = np.stack([tri_counts[1].copy(), tri_counts[2].copy()])
        u_mat = t_mat[::-1].copy()
        for mat in (t_mat, u_mat):
            for j in range(64):
                if (j >> 2) & 3 == 1:
                    mat[0, j] = 0
                if (j >> 2) & 3 == 2:
                    mat[1, j] = 0
        t_ctx = orient16(t_mat.sum(axis=0))
        u_ctx = orient16(u_mat.sum(axis=0))

        if c == "2":
            tot_cg = sum(all_ctx)
            # Also verify 4-mer unambiguous CC/GG count vs 3-mer CCX count
            tet_cc = 0
            for a in range(1, len(codes) - 2, step):
                b = min(len(codes) - 2, a + step)
                q0, q1, q2, q3 = codes[a - 1 : b - 1], codes[a:b], codes[a + 1 : b + 1], codes[a + 2 : b + 2]
                valid4 = (q0 < 4) & (q1 < 4) & (q2 < 4) & (q3 < 4)
                tet_cc += int(np.count_nonzero(valid4 & (((q1 == 1) & (q2 == 1)) | ((q1 == 2) & (q2 == 2)))))
            chr2_stats = {
                "C_or_G": tot_cg,
                "preceding_Y": sum(all_ctx[i] for i in range(16) if (i // 4) in (1, 3)),
                "CpG": sum(all_ctx[2::4]),
                "CCG_3mer_num": all_ctx[6],
                "CC_3mer_den": sum(all_ctx[4:8]),
                "CC_4mer_den": tet_cc,
            }

        obs_motif = collections.Counter()
        nuc = "ACGT"
        for rec in s1_by_chr[c]:
            p = rec["pos"]
            tri = StreamingTwoBit.slice_str(codes, p - 1, p + 1)
            assert tri[1] == rec["ref"], f"hg18 ref mismatch at {c}:{p}"
            cls = fold_sub(rec["ref"], rec["mut"])
            class_counts[cls] += 1
            tri_or = revcomp(tri) if rec["ref"] in ("A", "G") else tri
            mbit = int(mask[p - 1])
            if mbit == 0:
                st_label = "outside"
            elif mbit == 3:
                st_label = "both"
            else:
                st_label = "T" if (mbit == 1) == (rec["ref"] in ("G", "A")) else "U"
            rec["strand"] = st_label
            rec["cls"] = cls
            rec["tri_or"] = tri_or
            all_strand[st_label] += 1
            if cls == "C>T":
                ct_strand[st_label] += 1
                obs_motif[tri_or] += 1
                if tri_or[0] in ("C", "T"):
                    ct_5pyr += 1
                if tri_or[2] == "G":
                    ct_cpg += 1

            nxt = s1_by_pos.get((c, p + 1))
            if nxt is not None:
                adj_rows.add(rec["row"])
                adj_rows.add(nxt["row"])
                orig = rec["ref"] + nxt["ref"]
                mut2 = rec["mut"] + nxt["mut"]
                q4 = StreamingTwoBit.slice_str(codes, p - 1, p + 2)
                if orig == "GG":
                    q4 = revcomp(q4)
                is_cctt = (orig == "CC" and mut2 == "TT") or (orig == "GG" and mut2 == "AA")
                adj_pairs.append({
                    "r1": rec["row"],
                    "r2": nxt["row"],
                    "is_cctt": is_cctt,
                    "cpg": (q4[3] == "G") if is_cctt else False,
                    "pyr5": (q4[0] in ("C", "T")) if is_cctt else False,
                })

        for j in range(16):
            motif = nuc[j // 4] + "C" + nuc[j % 4]
            n_obs = obs_motif[motif]
            expected_ct_genic += n_obs * gen_ctx[j] / all_ctx[j]
            expected_t += n_obs * t_ctx[j] / all_ctx[j]
            expected_u += n_obs * u_ctx[j] / all_ctx[j]

    ct_total = class_counts["C>T"]
    ct_genic = ct_strand["T"] + ct_strand["U"] + ct_strand["both"]
    all_genic = all_strand["T"] + all_strand["U"] + all_strand["both"]
    assert ct_total == 23438
    assert ct_strand["T"] == 2773 and ct_strand["U"] == 4058 and ct_strand["both"] == 50
    assert ct_genic == 6881 and ct_strand["outside"] == 16557
    assert all_genic == 10036
    assert round(expected_ct_genic, 2) == 9516.74
    assert ct_5pyr == 21459 and ct_cpg == 1811
    print(
        f"C>T strand partition: T={ct_strand['T']}, U={ct_strand['U']}, both={ct_strand['both']} -> "
        f"genic union={ct_genic}/{ct_total} ({100*ct_genic/ct_total:.2f}%), paper=10,004 (diff={10004-ct_genic})"
    )
    print(
        f"All-class genic union={all_genic}/33,345 ({100*all_genic/33345:.2f}%); "
        f"sequence-matched expected C>T={expected_ct_genic:.2f} (deficit={100*(1-ct_genic/expected_ct_genic):.2f}%)"
    )
    print(
        f"C>T 5'-pyrimidine={ct_5pyr}/{ct_total} ({100*ct_5pyr/ct_total:.2f}%), "
        f"CpG={ct_cpg}/{ct_total} ({100*ct_cpg/ct_total:.2f}%)"
    )

    # Doublets & exact rational binomial checks
    cctt_pairs = [p for p in adj_pairs if p["is_cctt"]]
    cctt_cpg = sum(1 for p in cctt_pairs if p["cpg"])
    cctt_pyr = sum(1 for p in cctt_pairs if p["pyr5"])
    assert len(adj_pairs) == 520 and len(adj_rows) == 1040
    assert len(cctt_pairs) == 363 and cctt_cpg == 26 and cctt_pyr == 297

    def exact_two_sided_44(k: int, n: int) -> float:
        weights = [math.comb(n, j) * (11 ** j) * (239 ** (n - j)) for j in range(n + 1)]
        return sum(w for w in weights if w <= weights[k]) / (250 ** n)

    p_36_360 = exact_two_sided_44(36, 360)
    p_26_360 = exact_two_sided_44(26, 360)
    p_26_363 = exact_two_sided_44(26, 363)
    p_ccg_bg = chr2_stats["CCG_3mer_num"] / chr2_stats["CC_3mer_den"]
    p_26_360_ccg = float(binomtest(26, 360, p_ccg_bg).pvalue)
    assert math.isclose(p_26_360, 0.013902501359176889, rel_tol=1e-12)
    assert math.isclose(p_36_360, 6.8861270779770185e-6, rel_tol=1e-12)
    print(
        f"\n=== 3. DOUBLET CpG & CHR2 BACKGROUND CHECKS ===\n"
        f"Adjacent pairs={len(adj_pairs)}, CC>TT/GG>AA={len(cctt_pairs)}, 5'pyr={cctt_pyr}, CpG={cctt_cpg}\n"
        f"Two-sided exact binomial at p0=0.044: 36/360 -> {p_36_360:.8g}; 26/360 -> {p_26_360:.8g}; 26/363 -> {p_26_363:.8g}\n"
        f"chr2 oriented C/G={chr2_stats['C_or_G']}: 5'pyr={100*chr2_stats['preceding_Y']/chr2_stats['C_or_G']:.4f}%, "
        f"CpG={100*chr2_stats['CpG']/chr2_stats['C_or_G']:.4f}%, "
        f"CCG/CC (3-mer)={chr2_stats['CCG_3mer_num']}/{chr2_stats['CC_3mer_den']} ({100*p_ccg_bg:.4f}%, 4-mer den={chr2_stats['CC_4mer_den']}), "
        f"two-sided p(26/360 | CCG/CC)={p_26_360_ccg:.5f}"
    )

    # Validation, S4 codons, S2 indels, S3 breakpoints, S5/S6 1q & X
    print("\n=== 4. VALIDATION, CODONS, INDELS, AND 1q / X CHECKS ===")
    conflicts = []
    cod_checked = 0
    for j_idx, r in enumerate(s4, start=2):
        ch, pos1 = norm_chr(r[0]), int(r[1])
        u = s1_by_pos[(ch, pos1)]
        assert (u["ref"], u["mut"]) == (r[2], r[3])
        v1 = "UNK" if "UNKNOWN" in u["val"] else u["val"]
        v4 = "UNK" if "UNKNOWN" in str(r[12]) else str(r[12]).strip()
        if v1 != v4:
            conflicts.append((u["row"], j_idx, r[6], u["val"], r[12], r[14]))
        if str(r[8]).strip() != "":
            tx = str(r[7]).strip()
            segs = sorted(cds_by_tx[tx], key=lambda x: x[1], reverse=(cds_by_tx[tx][0][3] == "-"))
            strand = segs[0][3]
            phase0 = segs[0][4]
            assert phase0 == 0
            positions = [
                z
                for _, lo, hi, _, _ in segs
                for z in (range(lo, hi + 1) if strand == "+" else range(hi, lo - 1, -1))
            ]
            idx0 = positions.index(pos1)
            aa_num = idx0 // 3 + 1
            c_start = (aa_num - 1) * 3
            wt_bases = [codon_ref_cache[(ch, z)] for z in positions[c_start : c_start + 3]]
            ref_b, mut_b = r[2], r[3]
            if strand == "-":
                wt_bases = [COMP[b] for b in wt_bases]
                ref_b, mut_b = COMP[ref_b], COMP[mut_b]
            offset = idx0 - c_start
            assert wt_bases[offset] == ref_b
            mt_bases = list(wt_bases)
            mt_bases[offset] = mut_b
            aa_wt = CODON_TABLE["".join(wt_bases)]
            aa_mt = CODON_TABLE["".join(mt_bases)]
            assert aa_num == int(r[8]) and aa_wt == r[9] and (r[10] == "" or aa_mt == r[10])
            cod_checked += 1

    assert len(conflicts) == 1 and conflicts[0][:3] == (7050, 175, "CLSTN2")
    assert cod_checked == 292
    resolved = [x for x in s1 if x["val"] in ("SOMATIC", "UNCONFIRMED")]
    somatic_n = sum(1 for x in resolved if x["val"] == "SOMATIC")
    ct_res = [x for x in resolved if x["cls"] == "C>T"]
    oth_res = [x for x in resolved if x["cls"] != "C>T"]
    ct_unc = sum(1 for x in ct_res if x["val"] == "UNCONFIRMED")
    oth_unc = sum(1 for x in oth_res if x["val"] == "UNCONFIRMED")
    p_fisher_val = float(
        fisher_exact([[oth_unc, len(oth_res) - oth_unc], [ct_unc, len(ct_res) - ct_unc]]).pvalue
    )
    dual_zyg = [x for x in s1 if x["val_zyg"]]
    zyg_changes = sum(1 for x in dual_zyg if x["zyg"] != x["val_zyg"])
    assert len(resolved) == 470 and somatic_n == 454 and ct_unc == 7 and oth_unc == 9
    assert len(dual_zyg) == 497 and zyg_changes == 61
    assert s2_exclusive_ok == 680 and s2_inclusive_ok == 328
    print(
        f"S1/S4 conflict: {conflicts[0]}; S4 codons verified: {cod_checked}/292\n"
        f"Resolved validations: {somatic_n}/{len(resolved)} ({100*somatic_n/len(resolved):.2f}%, "
        f"or 453/470 = 96.38% if S4 supersedes); unconfirmed C>T={ct_unc}/{len(ct_res)} vs "
        f"other={oth_unc}/{len(oth_res)} (Fisher p={p_fisher_val:.6f}); zygosity changes={zyg_changes}/{len(dual_zyg)}\n"
        f"S2 deletions matching interior sequence: {s2_exclusive_ok}/680 (left-inclusive: {s2_inclusive_ok}/680)"
    )

    wb5 = xlrd.open_workbook(str(src_dir / "s5.xls")).sheet_by_index(0)
    s5 = [wb5.row_values(i) for i in range(1, wb5.nrows)]
    frac_segs = [int(r[2]) - int(r[1]) + 1 for r in s5 if r[4] != int(r[4])]
    tot_s5_len = sum(int(r[2]) - int(r[1]) + 1 for r in s5)
    assert len(s5) == 198 and len(frac_segs) == 10 and sum(frac_segs) == 695573486 and tot_s5_len == 2878815228

    q1_iso = [x for x in s1_by_chr["1"] if 144101324 <= x["pos"] <= 247165315 and x["row"] not in adj_rows]
    q1_hom = [x for x in q1_iso if x["zyg"] == "hom"]
    q1_het = [x for x in q1_iso if x["zyg"] == "het"]
    q1_hom_ct = [x for x in q1_hom if x["cls"] == "C>T"]
    q1_het_ct = [x for x in q1_het if x["cls"] == "C>T"]
    assert len(q1_hom) == 427 and len(q1_hom_ct) == 352 and sum(x["tri_or"][0] in "CT" for x in q1_hom_ct) == 330
    assert len(q1_het) == 501 and len(q1_het_ct) == 266 and sum(x["tri_or"][0] in "CT" for x in q1_het_ct) == 242

    x_cn1_ivs = [(int(r[1]), int(r[2])) for r in s5 if norm_chr(r[0]) == "X" and r[4] == 1.0]
    x_het = [x for x in s1_by_chr["X"] if x["zyg"] == "het" and any(a <= x["pos"] <= b for a, b in x_cn1_ivs)]
    x_het_nonpar = [x for x in x_het if 2709520 < x["pos"] < 154584237]
    assert len(x_het) == 181 and len(x_het_nonpar) == 177
    print(
        f"1q isolated: hom C>T={len(q1_hom_ct)}/{len(q1_hom)} ({100*len(q1_hom_ct)/len(q1_hom):.2f}%), "
        f"het C>T={len(q1_het_ct)}/{len(q1_het)} ({100*len(q1_het_ct)/len(q1_het):.2f}%); "
        f"chrX CN=1 het={len(x_het)} ({len(x_het_nonpar)} non-PAR)"
    )

    # Downstream Craig 2016 hg19 + liftover + Fig. 3A 96-bar vector verification
    print("\n=== 5. CRAIG ET AL. (2016) HG19, LIFTOVER & FIG. 3A 96-BAR CHECKS ===")
    wbc = xlrd.open_workbook(str(src_dir / "craig2.xls")).sheet_by_index(0)
    craig_by_chr: dict[str, list[tuple[int, str, str]]] = collections.defaultdict(list)
    craig_set: set[tuple[str, int, str, str]] = set()
    hg18_off_contig = 0
    for i in range(7, wbc.nrows):
        if wbc.cell_value(i, 0) != "SNV":
            continue
        ch = norm_chr(wbc.cell_value(i, 1))
        pos1 = int(wbc.cell_value(i, 2))
        ref_b = str(wbc.cell_value(i, 3)).strip().upper()
        alt_b = str(wbc.cell_value(i, 4)).strip().upper()
        craig_by_chr[ch].append((pos1, ref_b, alt_b))
        craig_set.add((ch, pos1, ref_b, alt_b))
        if pos1 > hg18.chrom_size(ch):
            hg18_off_contig += 1
    tot_craig = len(craig_set)
    assert tot_craig == 35543 and hg18_off_contig == 166

    hg18_matches = 0
    for ch, items in craig_by_chr.items():
        codes18 = hg18.load_acgt_codes(ch)
        L = len(codes18)
        for pos1, ref_b, _ in items:
            if 1 < pos1 < L and StreamingTwoBit.ACGT_STR[int(codes18[pos1 - 1])] == ref_b:
                hg18_matches += 1
    assert hg18_matches == 7476

    hg19 = StreamingTwoBit(src_dir / "hg19.2bit")
    hg19_matches = 0
    craig_ct = 0
    craig_5pyr = 0
    rules_96 = {k: collections.Counter() for k in ("reverse_complement", "complement_only", "reverse_only", "unchanged_flanks")}
    for ch, items in craig_by_chr.items():
        codes19 = hg19.load_acgt_codes(ch)
        for pos1, ref_b, alt_b in items:
            tri = StreamingTwoBit.slice_str(codes19, pos1 - 1, pos1 + 1)
            if tri[1] == ref_b:
                hg19_matches += 1
            flanks = tri[0] + tri[2]
            if ref_b in ("A", "G"):
                ca, cb = COMP[ref_b], COMP[alt_b]
                cf = COMP[flanks[0]] + COMP[flanks[1]]
                flank_orders = (cf[::-1], cf, flanks[::-1], flanks)
            else:
                ca, cb = ref_b, alt_b
                flank_orders = (flanks, flanks, flanks, flanks)
            if ca == "C" and cb == "T":
                craig_ct += 1
                if flank_orders[0][0] in ("C", "T"):
                    craig_5pyr += 1
            for rname, fl in zip(rules_96, flank_orders):
                rules_96[rname][ca + cb + fl] += 1

    assert hg19_matches == 35543 and craig_ct == 25922 and craig_5pyr == 23718

    # Liftover S1 (hg18) -> hg19
    pos_by_chr = collections.defaultdict(list)
    item_by_chr_pos0 = {}
    for x in s1:
        c_full = "chr" + x["chr"]
        pos_by_chr[c_full].append(x["pos"] - 1)
        item_by_chr_pos0[(c_full, x["pos"] - 1)] = (x["chr"], x["pos"], x["ref"], x["mut"])
    for arr in pos_by_chr.values():
        arr.sort()
    hits = collections.defaultdict(set)
    with gzip.open(src_dir / "hg18ToHg19.over.chain.gz", "rt", encoding="ascii") as gz:
        for line in gz:
            z = line.strip().split()
            if not z:
                continue
            if z[0] == "chain":
                t_chr, q_chr = z[2], z[7]
                t_cur, q_cur = int(z[5]), int(z[10])
                neg = z[9] == "-"
                q_size = int(z[8])
                continue
            blk = int(z[0])
            if t_chr in pos_by_chr:
                arr = pos_by_chr[t_chr]
                for at in arr[bisect.bisect_left(arr, t_cur) : bisect.bisect_left(arr, t_cur + blk)]:
                    old = item_by_chr_pos0[(t_chr, at)]
                    _, _, u_b, v_b = old
                    new0 = q_cur + (at - t_cur)
                    if neg:
                        new0 = q_size - 1 - new0
                        u_b, v_b = COMP[u_b], COMP[v_b]
                    hits[old].add((q_chr[3:], new0 + 1, u_b, v_b))
            if len(z) > 1:
                t_cur += blk + int(z[1])
                q_cur += blk + int(z[2])
    single = {k: next(iter(v)) for k, v in hits.items() if len(v) == 1}
    q_counts = collections.Counter(single.values())
    valid_chrs = set(craig_by_chr)
    mapped = {k: q for k, q in single.items() if q_counts[q] == 1 and q[0] in valid_chrs}
    shared = {k: q for k, q in mapped.items() if q in craig_set}
    assert len(mapped) == 33340 and len(shared) == 28703

    # Independent pypdf content-stream extraction of the 96 bars on craig.pdf page 6
    pdf_reader = PdfReader(str(src_dir / "craig.pdf"))
    stream6 = pdf_reader.pages[5].get_contents().get_data().decode("latin1", errors="replace")
    rects = [
        (float(x), float(y), float(w), float(h))
        for x, y, w, h in re.findall(r"([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+re", stream6)
    ]
    bars96 = sorted([r for r in rects if abs(abs(r[2]) - 1.6) < 0.05], key=lambda r: r[0])
    assert len(bars96) == 96
    h_sum = sum(abs(r[3]) for r in bars96)
    plot_pct = np.array([100.0 * abs(r[3]) / h_sum for r in bars96], dtype=np.float64)
    keys96 = [t + b5 + b3 for t in ("CA", "CG", "CT", "TA", "TC", "TG") for b5 in "ACGT" for b3 in "ACGT"]

    # Compare using exact total-variation (0.5 * L1), Euclidean L2, and relative L2 error
    vec_rc = np.array([100.0 * rules_96["reverse_complement"][k] / tot_craig for k in keys96])
    vec_uf = np.array([100.0 * rules_96["unchanged_flanks"][k] / tot_craig for k in keys96])
    tv_rc = 0.5 * float(np.sum(np.abs(vec_rc - plot_pct)))
    tv_uf = 0.5 * float(np.sum(np.abs(vec_uf - plot_pct)))
    l2_rc = float(np.linalg.norm(vec_rc - plot_pct))
    l2_uf = float(np.linalg.norm(vec_uf - plot_pct))
    rel_l2_uf = l2_uf / float(np.linalg.norm(plot_pct))
    assert round(tv_rc, 2) == 30.21 and round(tv_uf, 2) == 1.80
    print(
        f"Craig hg19 ref matches={hg19_matches}/{tot_craig} (hg18={hg18_matches}, off_contig={hg18_off_contig}); "
        f"oriented 5'pyr C>T={craig_5pyr}/{tot_craig} ({100*craig_5pyr/tot_craig:.2f}%)\n"
        f"S1 -> hg19 mapped={len(mapped)}/33,345; exact shared with Craig={len(shared)}\n"
        f"Craig Fig. 3A 96-bar fit: reverse_complement TV={tv_rc:.2f} pp (L2={l2_rc:.2f} pp) vs "
        f"unchanged_flanks TV={tv_uf:.2f} pp (L2={l2_uf:.2f} pp, rel_L2={rel_l2_uf:.5f})"
    )

    # 6. Cross-check stored results/* files and demonstrate comparison.py bug check
    print("\n=== 6. STORED RESULTS CROSS-CHECK & BUG AUDIT PROBE ===")
    res_json = json.loads((rev_dir / "results" / "results.json").read_text(encoding="utf-8"))
    comp_json = json.loads((rev_dir / "results" / "comparison.json").read_text(encoding="utf-8"))
    fig_json = json.loads((rev_dir / "results" / "figure3.json").read_text(encoding="utf-8"))
    with (rev_dir / "results" / "figure3.csv").open(encoding="utf-8") as f:
        stored_f3 = list(csv.DictReader(f))
    stored_plot = np.array([float(r["plot_pct"]) for r in stored_f3])
    max_pdf_engine_diff = float(np.max(np.abs(stored_plot - plot_pct)))
    assert max_pdf_engine_diff < 1e-3, f"PDF bar diff too large: {max_pdf_engine_diff}"
    assert math.isclose(res_json["genes"]["expected"], expected_ct_genic, rel_tol=1e-12)
    assert math.isclose(fig_json["unchanged_flanks"]["half_sum_absolute_gap_pp"], tv_uf, abs_tol=5e-3)

    # Bug probe: comparison.py lines 84-86 `raw_ref_matches_by_chr` uses `!=` instead of `==`
    craig_as_lab = comp_json["Craig_as_labeled"]
    misnamed_sum = sum(craig_as_lab["raw_ref_matches_by_chr"].values())
    actual_mismatches = craig_as_lab["n"] - craig_as_lab["ref_matches"]
    assert misnamed_sum == actual_mismatches == 28067
    assert comp_json["Craig"]["raw_ref_matches_by_chr"] == {} and comp_json["Craig"]["ref_matches"] == 35543
    print(
        f"PyMuPDF vs pypdf max bar difference across 96 bars: {max_pdf_engine_diff:.6f} pp\n"
        f"Bug probe confirmed: comparison.json['Craig_as_labeled']['raw_ref_matches_by_chr'] sums to "
        f"{misnamed_sum} == n - ref_matches (35,543 - 7,476 = 28,067 mismatches) and is empty {{}} when "
        f"all 35,543 alleles match hg19 (non-impacting on all reported findings).\n"
        f"ALL INDEPENDENT REBUILD AND AUDIT ASSERTIONS PASSED."
    )


if __name__ == "__main__":
    main()
