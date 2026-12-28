"""Recount Gulen et al. 2023 Supplementary Tables 3-6 and check Fig. 4f.

python check_tables.py <directory-containing-paper-and-workbooks> [Fig4_HTML.png]
Needs Python 3.10+, openpyxl, PyMuPDF, numpy and scipy. The optional
publisher PNG check also needs Pillow. Inputs are read only. No network.
Use the 28-page Nature article and MOESM5-8. Optional original 2070x1823 PNG:
https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-023-06373-1/MediaObjects/41586_2023_6373_Fig4_HTML.png
"""
from pathlib import Path
import math
import sys

import fitz
import numpy as np
import openpyxl
from scipy.ndimage import center_of_mass, label

def tables(base, i):
    path, = base.glob(f"*41586_2023_6373_MOESM{i}_ESM.xlsx")
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    out = {}
    for sheet in book:
        # Some readers stop at A1 on Table 5. Read the actual sheet XML.
        sheet.reset_dimensions()
        rows = [r for r in sheet.values if any(v is not None for v in r)]
        if i != 8:
            assert rows[0][1:] == ("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")
            rows = rows[1:]
        out[sheet.title] = rows
    book.close()
    return out

def count(base):
    genes = tables(base, 8)
    signature = {r[0] for r in genes["IFN genes"]}
    print("S6 list / entries / distinct names (no header)")
    for name, rows in genes.items():
        print(name, len(rows), len(set(rows)), sep=" | ")
    print("Table / sheet / rows / Bonferroni multiplier / adjusted P <= .05 / also log2FC >= .3 / also log2FC <= -.3 / either / either and in S6 IFN list")
    result = {}
    for i in (5, 6, 7):
        result[i] = tables(base, i)
        for name, rows in result[i].items():
            m, = {round(r[5]/r[1]) for r in rows if 0 < r[5] < 1}
            assert len(set(r[0] for r in rows)) == len(rows)
            assert all(math.isclose(q, min(1, p*m), rel_tol=1e-10)
                       for _, p, _, _, _, q in rows)
            passed = [r for r in rows if r[5] <= .05]
            up = {r[0] for r in passed if r[2] >= .3}
            down = {r[0] for r in passed if r[2] <= -.3}
            print(i-2, name, len(rows), m, len(passed), len(up), len(down),
                  len(up | down), len(signature & (up | down)), sep=" | ")
    print("S3 examples named on p. 379 (Ifits represented by Ifit1, Ifit2, Ifit3)")
    for group, examples in [
        ("IFN", "Ifit1 Ifit2 Ifit3 Oasl1 Oasl2 Isg15 Stat2"),
        ("DAM-1", "B2m Ctsb Ctsd Ctsz Cd9 Cd63"),
        ("DAM-2", "B2m Ctsb Ctsd Ctsz Cd9 Cd63"),
        ("ND", "Apbb2 Olfr111 Xylt1"),
    ]:
        hit = {r[0] for r in result[5][group] if r[5] <= .05 and r[2] >= .3}
        print(group, len(hit.intersection(examples.split())), "of", len(examples.split()))
    return result[6]

def red_centres(a):
    red = a[:, :, 0].astype(float) - a[:, :, 1] > 80
    components, n = label(red)
    dots = [center_of_mass(components == i) for i in range(1, n+1)
            if (components == i).sum() >= 4]
    return sorted(dots)

def compare(group, rows, image, x0, dx, y0, dy):
    # Tick origin and spacings are calibrated from the printed axes, not from
    # the data. The first six isolated visible points have distinct heights.
    # Compare sorted heights for those six to their matching S4 rows, skipping
    # the DAM-2 row whose expected location has no red point in the drawing.
    dots = red_centres(image)
    print(group, "S4 row | label | table x | plot x | difference | -log10(adjusted P) | plot y")
    if group == "DAM-2":
        name, _, fc, _, _, adj = rows[0]
        y = -math.log10(adj)
        xpix, ypix = x0+dx*fc, y0-dy*y
        assert 0 < xpix < image.shape[1] and 0 < ypix < image.shape[0]
        print("Expected", name, "row 2 at", f"{fc:.4f}, {y:.4f}",
              "highest visible y", f"{(y0-dots[0][0])/dy:.4f}")
    start = int(group == "DAM-2")
    for i, (py, px) in enumerate(dots[:6], start):
        name, _, fc, _, _, adj = rows[i]
        x, y = (px-x0)/dx, (y0-py)/dy
        print(i+2, name, *(f"{v:.4f}" for v in (fc, x, x-fc, -math.log10(adj), y)), sep=" | ")

def pdf_check(paper, s4):
    print("Paper page 5, Fig. 4f. PDF tick positions in coordinates scaled to 1600 page height")
    with fitz.open(paper) as doc:
        page = doc[4]
        scale = 1600/page.rect.height
        # Zero tick x and y, pixels per unit from [-2,3] and [-2,2] horizontal
        # and [0,10] and [0,30] vertical tick pairs, respectively.
        for group, left, x0, dx, y0, dy in [
            ("IFN", 673, 744.1883, (834.7746-683.7988)/5, 754.9946, (754.9946-640.7462)/10),
            ("DAM-2", 906, 993.5717, (1046.9147-940.2307)/4, 755.0027, (755.0027-608.2694)/30),
        ]:
            z = 5
            clip = fitz.Rect(left, 585, left+175, 757)/scale
            pix = page.get_pixmap(matrix=fitz.Matrix(z*scale, z*scale), clip=clip)
            rgb = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)
            compare(group, s4[group], rgb, x0*z-pix.x-.5, dx*z, y0*z-pix.y-.5, dy*z)

def png_check(path, s4):
    from PIL import Image
    print("Independent calibration on the publisher PNG. Pixel centres indexed from zero.")
    with Image.open(path) as im:
        assert im.size == (2070, 1823)
        rgb = np.array(im.convert("RGB"))[874:1476, 1076:]
    for group, left, x0, dx, dy in [
        ("IFN", 92, 239.5, (426-114.5)/5, (475.5-239.5)/10),
        ("DAM-2", 572, 753, (863-643)/4, (475.5-173)/30),
    ]:
        compare(group, s4[group], rgb[125:490, left:left+362], x0-left, dx, 475.5-125, dy)

if __name__ == "__main__":
    folder = Path(sys.argv[1])
    s4 = count(folder)
    main = folder/"article.pdf"
    if not main.exists():
        main = folder/"s41586-023-06373-1.pdf"
    pdf_check(main, s4)
    if len(sys.argv) > 2:
        png_check(sys.argv[2], s4)
