"""Extract text pages from the regulatory / later-report PDFs for targeted checks."""
import fitz, sys, re
jobs = {
 'PMC8324484-mmc1.pdf': [19, 33],
 'EMA-Herceptin-53.pdf': [24],
 'Perez-2014-Protocol2-B31.pdf': [34, 114],
 'nejm_romond_1673sa1.pdf': None,
 'PMC3164242-zlj3366.pdf': [3, 5],
 'PMC4226805-zlj3744.pdf': [2, 3, 4, 5],
 'FDA-2014-s5311-MedR.pdf': [7],
 'NZ-PHARMAC-75.pdf': [11],
}
with open('sources_text.txt', 'w', encoding='utf8') as f:
    for name, pages in jobs.items():
        d = fitz.open('rom05/' + name)
        pages = pages or range(1, len(d) + 1)
        for pg in pages:
            f.write(f'\n\n##### {name} PDF page {pg} of {len(d)} #####\n')
            f.write(d[pg - 1].get_text())
print('done')
