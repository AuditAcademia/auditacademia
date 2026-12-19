"""Minimal reader for the TCGA Methods S2 Word 97 file (.doc) that separates tracked insertions from deletions.
Written for this peer view; it parses the compound file, the piece table and the character-property FKPs,
and labels each text run as deleted (sprmCFRMarkDel 0x0800), inserted (sprmCFRMarkIns 0x0801) or plain.
Usage: python doc_revisions.py s2.doc   -> prints Tables S2.2a, S2.3a and S2.3b text with deleted runs dropped,
and lists every deleted/inserted run inside those tables.
Standard library only.
"""
import struct, sys, re

data = open(sys.argv[1], 'rb').read()
assert data[:8] == bytes.fromhex('D0CF11E0A1B11AE1')
sec_shift = struct.unpack_from('<H', data, 30)[0]
mini_shift = struct.unpack_from('<H', data, 32)[0]
SS = 1 << sec_shift
n_fat = struct.unpack_from('<I', data, 44)[0]
dir_start = struct.unpack_from('<I', data, 48)[0]
mini_cutoff = struct.unpack_from('<I', data, 56)[0]
minifat_start = struct.unpack_from('<I', data, 60)[0]
difat_start = struct.unpack_from('<I', data, 68)[0]
n_difat = struct.unpack_from('<I', data, 72)[0]
difat = list(struct.unpack_from('<109I', data, 76))
s = difat_start
for _ in range(n_difat):
    off = (s + 1) * SS
    vals = struct.unpack_from('<%dI' % (SS // 4), data, off)
    difat += list(vals[:-1]); s = vals[-1]
difat = [x for x in difat if x < 0xFFFFFFFA][:n_fat]


def sector(i):
    return data[(i + 1) * SS:(i + 2) * SS]


fat = []
for f in difat:
    fat += struct.unpack('<%dI' % (SS // 4), sector(f))


def chain(start):
    out = []
    while start < 0xFFFFFFFA:
        out.append(start); start = fat[start]
    return out


def read_stream(start, size):
    return b''.join(sector(i) for i in chain(start))[:size]


dirdata = b''.join(sector(i) for i in chain(dir_start))
entries = {}
for k in range(len(dirdata) // 128):
    e = dirdata[k * 128:(k + 1) * 128]
    nl = struct.unpack_from('<H', e, 64)[0]
    name = e[:max(nl - 2, 0)].decode('utf-16le')
    typ = e[66]
    start, size = struct.unpack_from('<IQ', e, 116)
    entries[name] = (typ, start, size & 0xFFFFFFFF)
root = entries['Root Entry']
ministream = read_stream(root[1], root[2])
minifat = []
for i in chain(minifat_start):
    minifat += struct.unpack('<%dI' % (SS // 4), sector(i))


def get(name):
    typ, start, size = entries[name]
    if size < mini_cutoff:
        MS = 1 << mini_shift
        out = b''
        while start < 0xFFFFFFFA:
            out += ministream[start * MS:(start + 1) * MS]; start = minifat[start]
        return out[:size]
    return read_stream(start, size)


wd = get('WordDocument')
flags = struct.unpack_from('<H', wd, 0x0A)[0]
table = get('1Table' if flags & 0x0200 else '0Table')
# FIB: csw at 32, then fibRgW, cslw, fibRgLw, cbRgFcLcb, fibRgFcLcbBlob
csw = struct.unpack_from('<H', wd, 32)[0]
p = 34 + csw * 2
cslw = struct.unpack_from('<H', wd, p)[0]
p += 2 + cslw * 4
ccpText = struct.unpack_from('<i', wd, 34 + csw * 2 + 2 + 3 * 4)[0]
cb = struct.unpack_from('<H', wd, p)[0]
fclcb = p + 2


def fcl(index):
    return struct.unpack_from('<II', wd, fclcb + index * 8)


fcClx, lcbClx = fcl(33)
fcBteChpx, lcbBteChpx = fcl(12)
# piece table
clx = table[fcClx:fcClx + lcbClx]
q = 0
while clx[q] == 1:
    q += 3 + struct.unpack_from('<H', clx, q + 1)[0]
assert clx[q] == 2
lcb = struct.unpack_from('<I', clx, q + 1)[0]
plc = clx[q + 5:q + 5 + lcb]
n = (lcb - 4) // 12
cps = struct.unpack_from('<%di' % (n + 1), plc, 0)
pcds = [plc[4 * (n + 1) + 8 * i:4 * (n + 1) + 8 * (i + 1)] for i in range(n)]
pieces = []
for i in range(n):
    fc = struct.unpack_from('<I', pcds[i], 2)[0]
    compressed = bool(fc & 0x40000000)
    fc &= 0x3FFFFFFF
    if compressed:
        fc //= 2
    pieces.append((cps[i], cps[i + 1], fc, compressed))
# CHPX bin table -> FKPs -> runs (fc ranges) with revision flags
plcb = table[fcBteChpx:fcBteChpx + lcbBteChpx]
nb = (lcbBteChpx - 4) // 8
pns = struct.unpack_from('<%dI' % nb, plcb, 4 * (nb + 1))
runs = []
for pn in pns:
    fkp = wd[pn * 512:(pn + 1) * 512]
    crun = fkp[511]
    rgfc = struct.unpack_from('<%dI' % (crun + 1), fkp, 0)
    for i in range(crun):
        bx = fkp[4 * (crun + 1) + i]
        dele = ins = False
        if bx:
            off = bx * 2; cbx = fkp[off]
            grp = fkp[off + 1:off + 1 + cbx]
            j = 0
            while j + 2 <= len(grp):
                sprm = struct.unpack_from('<H', grp, j)[0]; spra = sprm >> 13
                size = {0: 1, 1: 1, 2: 2, 3: 4, 4: 2, 5: 2, 7: 3}.get(spra)
                if spra == 6:
                    size = grp[j + 2] + 1
                val = grp[j + 2] if j + 2 < len(grp) else 0
                if sprm == 0x0800 and val:
                    dele = True
                if sprm == 0x0801 and val:
                    ins = True
                j += 2 + size
        runs.append((rgfc[i], rgfc[i + 1], dele, ins))
runs.sort()


def status(fcb):
    lo, hi = 0, len(runs) - 1
    while lo <= hi:
        m = (lo + hi) // 2
        if runs[m][0] <= fcb < runs[m][1]:
            return runs[m][2], runs[m][3]
        if fcb < runs[m][0]:
            hi = m - 1
        else:
            lo = m + 1
    return False, False


chars = []
for cp0, cp1, fc, comp in pieces:
    for k in range(cp1 - cp0):
        if comp:
            b = fc + k; ch = bytes([wd[b]]).decode('cp1252', errors='replace')
        else:
            b = fc + 2 * k; ch = wd[b:b + 2].decode('utf-16le', errors='replace')
        d, i = status(b)
        chars.append((ch, d, i))
full = ''.join(c for c, d, i in chars)
kept = ''.join(c for c, d, i in chars if not d)
print('characters', len(chars), 'deleted', sum(d for _, d, _ in chars), 'inserted', sum(i for _, _, i in chars))
for title, stop in (('Table S2.2a', 'Identification of Significantly'), ('Table S2.3a', 'The second algorithm'),
                    ('Table S2.3b', '\r\r')):
    a = full.find(title); b = full.find(stop, a + 20)
    seg = chars[a:b]
    print('\n==', title, '(deleted text removed; cells separated by |)')
    print(''.join(c for c, d, i in seg if not d).replace('\x07', '|').replace('\r', '\n'))
    # list revision runs
    out, cur = [], [None, '']
    for c, d, i in seg:
        tag = 'DEL' if d else 'INS' if i else None
        if tag != cur[0]:
            if cur[0]:
                out.append((cur[0], cur[1]))
            cur = [tag, '']
        cur[1] += c
    if cur[0]:
        out.append((cur[0], cur[1]))
    print('revision runs:', [(t, x.replace('\x07', '|')) for t, x in out])
