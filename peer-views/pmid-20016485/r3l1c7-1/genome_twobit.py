"""Minimal UCSC .2bit decoder (independent; numpy only)."""
import struct
import numpy as np


class TwoBit:
    def __init__(self, path):
        self.f = open(path, 'rb')
        sig, ver, n, _ = struct.unpack('<IIII', self.f.read(16))
        assert sig == 0x1A412743, hex(sig)
        self.idx = {}
        for _ in range(n):
            ln = self.f.read(1)[0]
            name = self.f.read(ln).decode()
            self.idx[name] = struct.unpack('<I', self.f.read(4))[0]

    def seq(self, name):
        """int8 array, 0..3 = A,C,G,T, 4 = N (soft-mask ignored)."""
        f = self.f
        f.seek(self.idx[name])
        size, nb = struct.unpack('<II', f.read(8))
        ns = np.frombuffer(f.read(4 * nb), '<u4'); nz = np.frombuffer(f.read(4 * nb), '<u4')
        mb = struct.unpack('<I', f.read(4))[0]
        f.read(8 * mb + 4)
        raw = np.frombuffer(f.read((size + 3) // 4), np.uint8)
        two = np.empty(raw.size * 4, np.uint8)
        for k in range(4):
            two[k::4] = (raw >> (6 - 2 * k)) & 3
        two = two[:size]
        # 2bit codes T=0 C=1 A=2 G=3 -> A=0 C=1 G=2 T=3
        out = np.array([3, 1, 0, 2], np.int8)[two]
        for s, z in zip(ns, nz):
            out[s:s + z] = 4
        return out
