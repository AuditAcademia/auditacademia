"""Checks on the Dees et al. Supplemental Material (supplied Word file, SHA-256 e5a456d1...).
Written without reading the report's tables.py. Usage: python supp_check.py supp.docx
Covers checks 7.9, 7.13 and 7.16 and the Supplemental Figure 1 caption; extracts the embedded figure images.
"""
import sys, docx, zipfile, re

d = docx.Document(sys.argv[1])
paras = [p.text for p in d.paragraphs]
cap = [p for p in paras if p.startswith('Supplemental Figure 1.')][0]
print('Supplemental Figure 1 caption:\n ', cap)
t1, t2, t3 = d.tables
bad = []; n = 0
for r in t1.rows[1:]:
    c = [x.text.strip() for x in r.cells]
    tot, genes_, ns, s, pct = map(int, c[1:6])
    n += 1
    if ns + s != tot or round(100 * ns / tot) != pct:
        bad.append((c[0], tot, ns, s, pct, round(100 * ns / tot, 2)))
print('Supplemental Table 1 rows %d; rows where nonsyn+syn != total or rounded %% differs: %s' % (n, bad))
p53 = [x.text.strip() for x in t2.rows[1].cells]
print('Supplemental Table 2 P53 row:', p53)
txt = ' '.join(paras)
print('cases used for the domain analysis:', re.findall(r'(\d+) OV (?:cases|samples)', txt))


def secs(h):
    a, b, c = map(int, h.split(':'))
    return a * 3600 + b * 60 + c


T = {x.cells[0].text.strip(): (x.cells[1].text.strip(), x.cells[2].text.strip()) for x in t3.rows[1:]}
seq, par = secs(T['Sequential Coverage Assessment'][0]), secs(T['Parallelized Coverage Assessment'][0])
p1, p8 = secs(T['P-value Summations (1 Processor)'][0]), secs(T['P-value Summations (8 Processors)'][0])
print('Table 3: sequential/parallel coverage wall clock = %d/%d = %.2f; P-value summation 1 vs 8 processors = %d/%d = %.3f'
      % (seq, par, seq / par, p1, p8, p1 / p8))
z = zipfile.ZipFile(sys.argv[1])
for nm in z.namelist():
    if nm.startswith('word/media/'):
        open('supp_' + nm.split('/')[-1], 'wb').write(z.read(nm))
        print('extracted', nm, len(z.read(nm)))
