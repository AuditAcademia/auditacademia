"""Reconstruct the four melanoma thresholds. Standard library, Python 3.10+.

Run python -I tools/lotz-thresholds.py results to write lotz-thresholds.csv.
No network or external files are needed. To check the coordinate transcription
against the source, supply the Manchester PDF as a second argument (optional
PyMuPDF). Its URL and SHA-256 are also in the first review's review.json.

https://pure.manchester.ac.uk/ws/files/64645075/Lotz_et_al_combined.pdf
PDF pp. 13-15: division formula, risk shares, score and printed fractions.
PDF pp. 25-26, 30, 36: caption, Figure 4 and tissue range in the methods.
"""
import csv
import hashlib
import io
import math
import sys
from pathlib import Path
from statistics import linear_regression

PDF_HASH = "5b9b84ec34f5bc3e36fe0fd9c2c49ddb1b01868d81601c63566b0f1a128bb199"
# Coordinates in points, measured from the left edge of PDF page 30.
# Tick text centers (8, 10, 12) for left and right panels respectively.
TICKS = [(129.13191, 201.11816, 273.11023), (407.71246, 480.29370, 552.86722)]
# Table S1 melanoma risk 0.0203. Lotz's approximate shares and printed f
# for d=2 are fractions, kept as strings to preserve the printed precision.
INPUTS = {
    "BRAF": (0.50, "0.003"),
    "NRAS": (0.20, "0.00007"),
    "NF1": (0.10, "0.00006"),
    "W3": (0.20, "0.00013"),
}
# Each row is a Figure 4A panel in reading order (BRAF divisions/year 1-4).
# Left and right endpoints at 1% and 100% of tissue, in INPUTS order.
BARS = [
    [(182.89542, 254.88554), (187.02736, 259.01749), (193.30499, 265.29126), (177.03973, 249.03279)],
    [(472.64389, 545.22321), (476.85556, 549.42316), (483.23236, 555.80774), (466.65500, 539.23431)],
    [(199.81111, 271.80417), (203.99945, 275.99347), (210.34901, 282.33139), (193.84068, 265.83472)],
    [(483.46765, 556.04303), (487.70651, 560.27319), (494.10181, 566.68011), (477.43695, 550.01526)],
]


def verify_pdf(path):
    import fitz  # Optional PyMuPDF, only for checking the vector measurements.
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    print("PDF SHA256", digest)
    if digest != PDF_HASH:
        raise ValueError("Unexpected PDF. Check the version before reading the coordinates.")
    with fitz.open(stream=data, filetype="pdf") as doc:
        page = doc[29]
        words = page.get_text("words")
        drawings = page.get_drawings()
        # Red, cyan, green, purple as keyed by the Figure 4A legend.
        colors = [(0.97, 0.46, 0.43), (0.00, 0.75, 0.77), (0.49, 0.68, 0.00), (0.78, 0.49, 1.00)]
        for i, bars in enumerate(BARS):
            def in_panel(x, y):
                return (x > 300) == bool(i % 2) and (y > 340) == (i >= 2) and y < 550

            ticks = sorted((w[0]+w[2])/2 for w in words
                           if w[4] in {"8", "10", "12"} and in_panel(w[0], w[1]))
            if len(ticks) != 3 or any(abs(a-b) > .01 for a, b in zip(ticks, TICKS[i % 2])):
                raise ValueError(f"Check panel {i+1} tick centers")
            for color, pair in zip(colors, bars):
                segments = {(r.x0, r.x1) for d in drawings for r in [d["rect"]]
                            if d["color"] and tuple(round(c, 2) for c in d["color"]) == color
                            and r.height < .01 and 65 < r.width < 80 and in_panel(r.x0, r.y0)}
                if len(segments) != 1 or any(abs(a-b) > .01 for a, b in zip(segments.pop(), pair)):
                    raise ValueError(f"Check panel {i+1}, color {color}")
    print("Verified 12 tick centers and 32 endpoints against Figure 4A")


def threshold(p, d):
    n = 10 ** (-18.49 / math.log10(p))
    return (n + 2) / ((2 + 80 * d) * 3.8e9)


def score(p, d, f):
    return 18.49 + math.log10(p) * math.log10(3.8e9 * (2 + 80 * d) * f - 2)


def compute():
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["BRAF_divisions_per_year", "subtype", "x8_pt", "x10_pt", "x12_pt",
                     "left_pt", "right_pt", "rate_ratio_left", "rate_ratio_right",
                     "ratio_used", "subtype_divisions_per_year", "share", "risk",
                     "f_at_subtype_rate", "f_at_common_rate", "printed_f",
                     "printed_over_subtype_f", "score_at_printed_f", "rate_for_printed_f"])
    for i, bars in enumerate(BARS):
        panel = i + 1
        ticks = TICKS[i % 2]
        scale, origin = linear_regression([8, 10, 12], ticks)
        for (name, (share, printed)), pair in zip(INPUTS.items(), bars):
            ratios = []
            for x, fraction in zip(pair, [0.01, 1]):
                n = 10 ** ((x - origin) / scale)
                d = ((n + 2) / (fraction * 3.8e9) - 2) / 80
                ratios.append(d / panel)
            ratio = round(ratios[0], 2)
            if ratio != round(ratios[1], 2):
                raise ValueError(f"Endpoints disagree for panel {panel}, {name}")
            p, rate = share * .0203, panel * ratio
            f = threshold(p, rate)
            common = threshold(p, panel)
            if abs(score(p, rate, f)) > 1e-10 or abs(score(p, panel, common)) > 1e-10:
                raise ArithmeticError("Threshold failed substitution")
            comparison = [""] * 4
            if panel == 2:
                q = float(printed)
                implied = ((10 ** (-18.49 / math.log10(p)) + 2) / (q * 3.8e9) - 2) / 80
                comparison = [printed, q / f, score(p, rate, q), implied]
                print(name, "printed, figure rate, common rate, ratio, score, implied rate",
                      printed, f, common, *comparison[1:])
            writer.writerow([panel, name, *ticks, *pair, *ratios, ratio, rate, share, p,
                             f, common, *comparison])
    return out.getvalue().encode("utf-8")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit("Usage: python -I tools/lotz-thresholds.py OUTPUT_DIR [MANCHESTER_PDF]")
    if len(sys.argv) == 3:
        verify_pdf(Path(sys.argv[2]))
    path = Path(sys.argv[1]) / "lotz-thresholds.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    data = compute()
    path.write_bytes(data)
    print(path.name, "SHA256", hashlib.sha256(data).hexdigest())
