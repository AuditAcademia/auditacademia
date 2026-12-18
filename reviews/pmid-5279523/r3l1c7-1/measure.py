"""Optional offline extraction, using the specific editions listed in review.json."""
import sys, hashlib, json
from pathlib import Path

import cv2 as cv
import fitz
import numpy as np


def document(name):
    b = Path(name).read_bytes()
    print(name, hashlib.sha256(b).hexdigest(), file=sys.stderr)
    return fitz.open(stream=b, filetype='pdf')


def scan(d):
    # Page 823, native raster. Coordinates are pixel centres from the top left.
    assert d[3].get_images()[0][0] == 15
    a = cv.imdecode(np.frombuffer(d.extract_image(15)['image'], np.uint8), 0)
    assert a.shape == (6706, 5084)
    ink = (a[550:3020, 3010:4590] < 128).astype(np.uint8)
    origin = np.array([3010, 550])
    marks = dict(U=[], B=[], dashes=[])
    contours, _ = cv.findContours(ink, cv.RETR_LIST, cv.CHAIN_APPROX_SIMPLE)
    for c in contours:
        x, y, w, h = cv.boundingRect(c)
        area = cv.contourArea(c, oriented=True)
        if area > 180 and 23 <= w <= 32 and 23 <= h <= 32 and y+550 < 2350:
            key = 'U' if area/(w*h) < .77 else 'B'
            marks[key].append([3010+x+(w-1)/2, 550+y+(h-1)/2])
    n, labels, boxes, centers = cv.connectedComponentsWithStats(ink)
    for i in range(1, n):
        _, _, w, h, area = boxes[i]
        x, y = centers[i] + origin
        if 4060 < x < 4530 and 1350 < y < 2300 and 20 <= w <= 32 and 34 <= h <= 60 and 240 <= area <= 530:
            marks['dashes'].append([x, y])
        if 900 < w < 1100 and 1600 < h < 1700:
            yy, xx = np.where(labels == i)
            # Sample interior of solid line, outside overlapping symbols.
            keep = (xx+3010 >= 3790) & (xx+3010 <= 3880)
            marks['solid'] = [[int(x+3010), float(np.median(yy[xx == x])+550)]
                              for x in np.unique(xx[keep])]
    for key in marks:
        marks[key].sort()
    # Hand-read frame centre lines near corners. Affine, with small skew.
    marks.update(origin=[3100, 606], right=[4568, 602], bottom=[3068, 2982])
    return marks


def book(d):
    # Printed page 145. PyMuPDF coordinates in points from top left.
    paths = d[159].get_drawings()
    lines = paths[4]['items']
    marks = dict(U=[], B=[], solid=[list(p) for p in lines[0][1:]],
                 cubic=[list(p) for p in paths[3]['items'][0][1:]],
                 origin=list(lines[0][1]), right=[lines[13][1].x, lines[0][1].y],
                 bottom=list(lines[2][2]))
    starts = []
    for item in paths[2]['items']:
        if item[0] == 're':
            r = item[1]
            marks['B'].append([(r.x0+r.x1)/2, (r.y0+r.y1)/2])
        elif item[0] == 'c':
            starts.append(list(item[1]))
            if len(starts) == 4:
                marks['U'].append(np.mean(starts, axis=0).tolist())
                starts.clear()
    assert not starts
    for key in ['B', 'U']:
        marks[key].sort()
    return marks


if __name__ == '__main__':
    first, second = scan(document(sys.argv[1])), book(document(sys.argv[2]))
    assert len(first['U']) == len(second['U']) == 20
    assert len(first['B']) == len(second['B']) == 17
    print(json.dumps(dict(scan=first, book=second), indent=2))
