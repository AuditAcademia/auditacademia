"""Recounts the Cluster 3 and Cluster 7 pathway lists in Priego et al.,
Cancer Discovery 2025;15:179-201, from the authors' own Supplementary Table S4.

The Results say the two clusters "seem to represent functionally different subtypes
with nonoverlapping top enriched pathways". This counts the overlap.

Table S4 is open access under CC BY. Download it and pass it in:

  https://api.figshare.com/v2/articles/28193814   (the file listing)
  https://ndownloader.figshare.com/files/51629544 (cd-24-0134_table_s4_suppst4.xlsx)

    python overlap.py cd-24-0134_table_s4_suppst4.xlsx

Standard library only. The sha256 of the file read is printed so you can confirm it
is the one I read. The xlsx is parsed as a zip; nothing in it is executed.
"""
import hashlib
import re
import sys
import zipfile

UP_ROWS = range(7, 32)          # the UP block, 25 entries, as laid out on each tab
ID_COL, P_COL, Q_COL = "D", "F", "G"


def read_sheets(path):
    z = zipfile.ZipFile(path)
    shared = [re.sub(r"<[^>]+>", "", m) for m in re.findall(
        r"<si>(.*?)</si>", z.read("xl/sharedStrings.xml").decode("utf-8", "replace"), re.S)]
    book = z.read("xl/workbook.xml").decode("utf-8", "replace")
    names = re.findall(r'<sheet name="([^"]+)"[^>]*r:id="(rId\d+)"', book)
    rels = dict(re.findall(r'Id="(rId\d+)"[^>]*Target="([^"]+)"',
                           z.read("xl/_rels/workbook.xml.rels").decode()))
    out = {}
    for name, rid in names:
        xml = z.read("xl/" + rels[rid].lstrip("/")).decode("utf-8", "replace")
        cells = {}
        for cm in re.finditer(r'<c r="([A-Z]+)(\d+)"([^>]*?)(?:/>|>(.*?)</c>)', xml, re.S):
            col, row, attr, inner = cm.group(1), int(cm.group(2)), cm.group(3), cm.group(4) or ""
            v = re.search(r"<v>(.*?)</v>", inner, re.S)
            if v:
                val = shared[int(v.group(1))] if 't="s"' in attr else v.group(1)
            else:
                m = re.search(r"<t[^>]*>(.*?)</t>", inner, re.S)
                if not m:
                    continue
                val = m.group(1)
            cells[(col, row)] = val
        out[name] = cells
    return out


path = sys.argv[1]
print("Table S4, sha256", hashlib.sha256(open(path, "rb").read()).hexdigest())
sheets = read_sheets(path)
print("tabs:", list(sheets))

lists = {}
for tab in ("Cluster 3", "Cluster 7"):
    c = sheets[tab]
    lists[tab] = [c.get((ID_COL, r)) for r in UP_ROWS]
    assert c.get(("B", 5)) == "UP", f"{tab}: row 5 is not the UP block"

a, b = lists["Cluster 3"], lists["Cluster 7"]
print(f"\n1. The two UP lists, {ID_COL}7:{ID_COL}31 on each tab")
for tab, L in lists.items():
    print(f"   {tab}: {len([x for x in L if x])} entries, {len(set(L))} distinct")

shared = [x for x in a if x in set(b)]
print(f"\n2. Identifiers appearing on both lists, compared as exact strings: {len(shared)}")
for x in shared:
    r3, r7 = 7 + a.index(x), 7 + b.index(x)
    q3 = sheets["Cluster 3"].get((Q_COL, r3))
    q7 = sheets["Cluster 7"].get((Q_COL, r7))
    print(f"   {x.replace('REACTOME_',''):58s} {ID_COL}{r3:<3d} {ID_COL}{r7:<3d}  q {q3} / {q7}")

print("\n3. How the count depends on what 'top' means")
for k in (5, 10, 15, 20, 25):
    print(f"   first {k:2d} of each list: {len(set(a[:k]) & set(b[:k]))} shared")
print("   The first shared entry needs nine rows of each list. For the first five,")
print("   the lists are indeed non-overlapping. The worksheet supplies 25.")

union = set(a) | set(b)
print(f"\n4. Two ways to express it")
print(f"   {len(shared)} of 25 on each list = {100*len(shared)/25:.0f}%")
print(f"   Jaccard, {len(shared)}/{len(union)} of the union = {100*len(shared)/len(union):.2f}%")

print("\n5. Does the figure's FDR cutoff explain the overlap?")
print("   Figure 1D and E use 'P value < 0.05 and FDR <0.25'. Applying the stricter")
print("   q < 0.05 instead:")
for tab in ("Cluster 3", "Cluster 7"):
    c = sheets[tab]
    qs = [float(c.get((Q_COL, r))) for r in UP_ROWS]
    ps = [float(c.get((P_COL, r))) for r in UP_ROWS]
    print(f"   {tab}: max nominal p {max(ps)}, max q {max(qs)}; "
          f"entries surviving p<0.05 and q<0.05: {sum(1 for p, q in zip(ps, qs) if p < .05 and q < .05)}/25")
print("   All 50 survive, and so do all six shared entries. The cutoff is not the cause.")

print("\n6. A separate oddity on the Cluster 3 tab")
c = sheets["Cluster 3"]
print(f"   The DOWN block's FDR column, N23 to N27: "
      f"{[c.get(('N', r)) for r in range(23, 28)]}")
print("   N25 holds 1000 where its neighbours hold probabilities. A q-value cannot")
print("   exceed 1. It is not in the UP lists and plays no part in the count above.")
