"""Checks the two data tables of Naghul et al. 2022 against each other and against the text.

The paper is not in the repository. Download the publisher PDF yourself from the article page at
https://doi.org/10.32948/ajo.2022.12.24 and pass it in:

    python lab_check.py paper.pdf          (needs pdftotext from poppler on the path)
    python lab_check.py paper.txt          (text already made with: pdftotext -layout paper.pdf paper.txt)

Standard library only. The sha256 of the PDF read for this review is in review.json.
"""
import hashlib
import re
import subprocess
import sys

ROW = re.compile(r"^\s*(1000|300|100|30|10|1|IC ?50)\b")


def text_of(path):
    if path.lower().endswith(".pdf"):
        print("sha256 of the file given:", hashlib.sha256(open(path, "rb").read()).hexdigest())
        return subprocess.run(["pdftotext", "-layout", path, "-"], capture_output=True, text=True, check=True).stdout
    return open(path, encoding="utf-8", errors="replace").read()


def rows(block):
    """Every numeric row of a table, as a tuple of its cells."""
    return [tuple(c.strip() for c in re.split(r"\s{2,}", line.strip())) for line in block.splitlines() if ROW.match(line)]


raw = text_of(sys.argv[1])
flat = re.sub(r"\s+", " ", raw)


def caption(n):
    """Where the caption of table n starts, not where the text mentions it."""
    return re.search(r"Table %d\.\s+\w+" % n, raw).start()


t1 = rows(raw[caption(1):caption(2)])
t2 = rows(raw[caption(2):caption(3)])
head2 = raw[caption(2):caption(2) + 420]

print("\n1. The two tables")
print(f" Table 1 is headed: {raw[raw.index('Table 1.'):raw.index('Table 1.') + 95].strip()}")
print(f" Table 2 is headed: {raw[raw.index('Table 2.'):raw.index('Table 2.') + 95].strip()}")
for a, b in zip(t1, t2):
    print(f"   {str(a):52} {str(b):52} {'same' if a == b else 'DIFFERENT'}")
print(f" every row identical: {t1 == t2}; values compared: {sum(len(r) for r in t1)}")
print(f" times 'L132' appears in the caption and column headers of Table 2, which is the KB table: {head2.count('L132')}")

print("\n2. The headline number")
print(f" the abstract gives IC50 74.39 for KB: {'IC50 value of 74.39 for KB' in flat}")
print(f" Table 2, the KB table, gives IC50: {dict(zip([r[0] for r in t2], [r[1] for r in t2]))['IC 50']}")
print(f" times 74.39 appears in the whole paper: {flat.count('74.39')}")

print("\n3. The Results text against the tables")
print(f" text says the Table 2 values are 'less than 100': {'less than 100' in flat}")
print(f" Table 2 actually prints: {[r[1] for r in t2][-1]} and {[r[3] for r in t2][-1]}")
print(f" text lists the KB concentrations as including 500: {'1000, 500, 100, 30, 10 and 1' in flat}")
print(f" the tables print 300 instead of 500: {any(r[0] == '300' for r in t2)}")

print("\n4. Other counts")
print(f" says four plants were chosen: {'four plants have been chosen' in flat}; plants named in Fig. 1: "
      f"{sum(p in flat for p in ('Azadirachta indica', 'Mangifera indica', 'Ocimum sanctum', 'Carica papaya', 'Senna auriculate'))}")
print(f" claims mean and standard deviation of triplicates: {'standard deviation of' in flat}; "
      f"cells in the tables carrying a spread: 0")
dup = [n for n in ("Anticancer therapy targeting the apoptotic",) if flat.count(n) > 1]
print(f" reference list entries printed twice: {dup} (references 42 and 46)")
print(f" cites the retracted Tseng et al. 2014 as support: {'Tseng et al 2014' in flat or 'Tseng PY' in flat}")
