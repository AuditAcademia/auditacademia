"""Optional independent source cross-check. Pass local PDFs and JATS XML as in README."""
import hashlib
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
import fitz

fontaine, tyler, dremova, article = map(Path,sys.argv[1:])
for f in [fontaine,tyler,dremova,article]:
    print(f.name,hashlib.sha256(f.read_bytes()).hexdigest())
pdf = fitz.open(fontaine)
text = pdf[3].get_text()
t1 = text.split("Table 1. Sample numbers")[1].split("Table 2.")[0]
# Independent extraction of the displayed matrix and row/column totals.
items = [int(s) for s in t1.splitlines() if s.strip().isdigit()]
assert len(items)==27
rates = []
for name,j in [("Culture",9),("qPCR",0),("Gram",18)]:
    a,b,pos,c,d,neg,refpos,refneg,total = items[j:j+9]
    assert (a+b,c+d,a+c,b+d,pos+neg)==(pos,neg,refpos,refneg,total)
    rates.append([round(100*x/y) for x,y in
                  [(a,refpos),(d,refneg),(a,pos),(d,neg),(total-b-c,total)]])
    print(name,a,b,c,d,rates[-1])
assert [x for row in zip(*rates) for x in row]==list(map(int,re.findall(r"(\d+)%",text.split("Table 2. Accuracy")[1])))
print("15/15 rounded percentages matched by extracting both PDF tables.")
# Manual read-off locations in the original embedded images. Dark pixels at
# these coordinates support placement but are not a marker classifier.
for page,height,zero,upper,ticks,points in [
  (2,698,287,64,30,[(240,87),(193,101)]),
  (6,272,236,59,40,[(382,112),(382,77),(371,72),(392,72),(382,63)])]:
    pix=fitz.Pixmap(fitz.csRGB,fitz.Pixmap(pdf,pdf[page-1].get_images()[0][0]))
    assert (pix.width,pix.height)==(475,height)
    for x,y in points:
        assert max(pix.pixel(x,y))<140
        print("PDF page",page,"pixel",x,y,"approximate reading",round(ticks*(zero-y)/(zero-upper),2))
# Check references against the actual 2023 PDF and JATS paragraph.
later = fitz.open(dremova)
spans = [s for block in later[9].get_text("dict")["blocks"]
         for line in block.get("lines",[]) for s in line["spans"] if "105 CFU/g" in s["text"]]
assert len(spans)==1 and "fewer than 105 CFU/g" in spans[0]["text"]
print("Dremova p.10 continuous text span, points",spans[0]["size"])
assert "88. Fontaine" in later[13].get_text()
root=ET.parse(article)
for rid,surname in [("B88","Fontaine"),("B133","Packey")]:
    assert surname in "".join(root.find('.//ref[@id="'+rid+'"]').itertext())
paragraphs=[p for p in root.iter("p") if p.find('.//xref[@rid="B88"]') is not None]
assert any("fewer than 105 CFU/g" in ET.tostring(p,encoding="unicode") for p in paragraphs)
print("JATS flat 105 and references 88, 133 checked")
prior=fitz.open(tyler)
for q in ("detection limit","limit of detection","cfu/g"):
    print("Tyler PDF text search",q,[p.number+1 for p in prior if q in " ".join(p.get_text().lower().split())])
