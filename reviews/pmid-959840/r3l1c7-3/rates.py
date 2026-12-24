"""Audit of the measurements supporting Nowell check 10.1. Python 3.10+.

Run without arguments for transparent manual transcriptions and arithmetic.
Optionally supply the 2008 Fig 3 jpg, Fig 4 jpg and 2019 paper PDF, in order.
This second mode also checks pixel coordinates and extracts the printed counts.
It requires Pillow and PyMuPDF. Input hashes are in review.json.
"""
from hashlib import sha256
from pathlib import Path
import json
import sys

# Thompson & Compton 2008. Top edges of bar fills, with a one-pixel allowance
# for outlines. y coordinates increase downward in the original JPEGs.
# (figure panel, bar, file, x sampled within fill, first y of fill, colour,
#  baseline y, highest tick y, percentage at highest tick)
bars = [
    ('3C', 'HT29 untreated', 'tc3', 475, 1326, 'orange', 1415, 971, 1.4),
    ('3C', 'HCT116 blue', 'tc3', 338, 1140, 'blue', 1415, 971, 1.4),
    ('4B', 'HCT116 untreated', 'tc4', 476, 184, 'orange', 252, 10, 14),
    ('4B', 'HCT116 blue 4 h', 'tc4', 510, 64, 'blue', 252, 10, 14),
    ('4B', 'HCT116 blue 8 d', 'tc4', 708, 194, 'blue', 252, 10, 14),
    ('4C', 'HT29 untreated', 'tc4', 80, 455, 'orange', 541, 298, 30),
    ('4C', 'HT29 blue 4 h', 'tc4', 114, 399, 'blue', 541, 298, 30),
    ('4C', 'HT29 blue 8 d', 'tc4', 313, 418, 'blue', 541, 298, 30),
]

# Bolhaqueiro et al. 2019, printed page 826, Fig 1c, left to right.
# Panel 1d repeats the same two rows. Count the observations only once.
organoids = [12, 13, 15, 13, 15, 18, 15, 16, 14, 17, 23, 14, 15, 14, 13, 13, 15]
divisions = [293, 154, 206, 176, 153, 180, 98, 117, 107, 148, 296, 179, 115, 107, 93, 160, 193]


def check_sources(paths):
    from PIL import Image
    import fitz
    files = dict(zip(['tc3', 'tc4', 'org2019'], paths))
    metadata = json.loads(Path(__file__).with_name('review.json').read_text('utf8'))
    hashes = {a['id']: a['sha256'] for a in metadata['materials']}
    for key, path in files.items():
        if sha256(path.read_bytes()).hexdigest() != hashes[key]:
            raise ValueError(f'Input differs from archived version: {key}')
    images = {k: Image.open(files[k]).convert('RGB') for k in ['tc3', 'tc4']}
    for panel, label, key, x, expected, color, zero, top, scale in bars:
        def filled(y):
            r, g, b = images[key].getpixel((x, y))
            if color == 'orange':
                return r > 200 and r > b + 125 and g > 80
            return b > r + 81 and b > g + 55 and b > 140
        observed = next(y for y in range(top, zero) if all(filled(y+i) for i in range(3)))
        if abs(observed - expected) > 1:
            raise ValueError(f'{panel} {label}: found edge {observed}, expected {expected}')
    with fitz.open(files['org2019']) as doc:
        page = doc[2]
        words = sorted(page.get_text('words'))
        for label, expected in [('Number of organoids', organoids), ('Number of divisions', divisions)]:
            # Select the left panel using page coordinates in PDF points.
            rect = min(page.search_for(label), key=lambda r: r.x0)
            row = [int(w[4]) for w in words if rect.x1 < w[0] < 300 and w[4].isdigit()
                   and abs((w[1]+w[3]-rect.y0-rect.y1)/2) < 2]
            if row != expected:
                raise ValueError(f'Check transcription of {label}: {row}')


if __name__ == '__main__':
    if len(sys.argv) == 4:
        check_sources(list(map(Path, sys.argv[1:])))
    elif len(sys.argv) != 1:
        raise SystemExit('Usage: python rates.py [fig3.jpg fig4.jpg organoids.pdf]')
    for panel, label, key, x, y, color, zero, top, scale in bars:
        pct = scale * (zero-y) / (zero-top)
        print(f'{panel} {label}: approx {pct:.2f}% (one pixel = {scale/(zero-top):.4f} pp)')
    for label, group in [('Adjacent colon', slice(4)), ('Tumor', slice(4, None)), ('Total', slice(None))]:
        print(label, 'lines', len(divisions[group]), 'organoids', sum(organoids[group]),
              'divisions', sum(divisions[group]))
    # Illustration only. Keep the distribution of errors fixed at the division level.
    # At the first count, 2 of 100 daughters have an altered marker.
    for relative in (0.1, 1, 10):
        pct = 100 * 2 * relative / (98 + 2 * relative)
        print(f'Illustrative relative representation {relative:g}: final marker fraction {pct:.3f}%')
