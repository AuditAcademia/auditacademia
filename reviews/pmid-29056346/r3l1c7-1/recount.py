import hashlib
import sys
import fitz

file = sys.argv[1]
pdf = fitz.open(file)
print("Supplement SHA-256", hashlib.sha256(open(file, "rb").read()).hexdigest())
assert len(pdf) == 6
w = pdf[1].get_text("words")
s1 = [[int(s) for x,y,_,_,s,*_ in w if lo<x<hi and 95<y<382 and s.isnumeric()]
      for lo,hi in [(420,450),(470,500)]]
assert [len(col) for col in s1] == [29,29]
print("S1 column totals", [sum(col) for col in s1])
s2 = {}
for p in list(pdf)[2:5]:
    words = p.get_text("words")
    for v in words:
        if 81 < v[0] < 100 and v[4] in ("TRUE","FALSE"):
            row = [q[4] for q in sorted(words) if abs(q[1]-v[1]) < 1.6]
            assert len(row) == 34 and row[0] not in s2
            s2[row[0]] = row
assert len(s2) == 221
s3 = set(pdf[5].get_text().splitlines()[1:])
selected = [g for g,r in s2.items() if float(r[-1]) < .05]
print("S2 rows, Combined below .05, CGCv73 among those",len(s2),len(selected),
      sum(s2[g][1] == "TRUE" for g in selected))
print("S2 below .05 in any one of 30 columns before Combined",
      sum(min(map(float,r[3:-1])) < .05 for r in s2.values()))
print("S3 unique names, selected S2 names in S3",len(s3),len(s3.intersection(selected)))
print("S2 KMT2C/KIRP, KMT2D/STAD, MAX/PANCANCER, MAX/Combined",
      s2['KMT2C'][3+10],s2['KMT2D'][3+23],s2['MAX'][-2],s2['MAX'][-1])
print("Combined cutoff neighbors",
      max(float(s2[g][-1]) for g in selected),min(float(r[-1]) for r in s2.values() if float(r[-1])>=.05))
