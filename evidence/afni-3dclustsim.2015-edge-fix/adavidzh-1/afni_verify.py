"""Standalone reconstruction of the 12 May 2015 3dClustSim smoothing change.

Pinned AFNI source:
  commit 2baf57105ef0 ("deal with edge effects in 3dClustSim", 2015-05-12)
  parent   c949f5b6e04f...
  src/3dClustSim.c
  src/edt_blur.c (same commit)

This ports the two generate_image paths (old unpadded/mirror; new padded/cropped)
and FIR_blur_volume_3d's FIR Gaussian weights.  The same underlying i.i.d.
standard-normal field is used for both arms: old reads the core and mirrors at
its edges; new reads a padded field, blurs it, and crops the same core.

Run: python3 -I -B afni_verify.py
"""
import math, statistics
import numpy as np

FWHM_TO_SIGMA = 2.354820045
GRID = 11
DX = 3.0
FWHM = 9.0
SIGMA = FWHM / FWHM_TO_SIGMA
SFAC = 2.5
m = max(1, min(int(math.ceil(SFAC * SIGMA / DX)), GRID // 2))
ex_pad = int(round(1.666 * FWHM / DX))

def fir_gaussian_load(m, dx):
    # edt_blur.c fir_gaussian_load, default "newe bettere waye" NG=11
    NG = 11
    dxj = dx / (2.0 * NG)
    w = []
    for ii in range(m + 1):
        s = 0.0
        for jj in range(-NG, NG + 1):
            xx = ii * dx + jj * dxj
            ee = math.exp(-0.5 * xx * xx)
            s += 0.5 * ee if (jj == -NG or jj == NG) else ee
        w.append(s)
    fac = w[0] + 2.0 * sum(w[1:])
    return [x / fac for x in w]

w = fir_gaussian_load(m, DX / SIGMA)

def mirror_index(i, n):
    # BMIRROR: r[m-1]=r[m+1] ... ends reflect about the edge voxel
    if i < 0: return -i
    if i >= n: return 2 * n - 2 - i
    return i

def blur1(a, axis):
    out = np.zeros_like(a)
    n = a.shape[axis]
    for i in range(n):
        acc = w[0] * np.take(a, i, axis=axis)
        for k in range(1, m + 1):
            il, ir = mirror_index(i - k, n), mirror_index(i + k, n)
            acc = acc + w[k] * (np.take(a, il, axis=axis) + np.take(a, ir, axis=axis))
        sl = [slice(None)] * 3
        sl[axis] = i
        out[tuple(sl)] = acc
    return out

def blur(a):
    for ax in range(3):
        a = blur1(a, ax)
    return a

def normalize(a):
    # 3dClustSim generate_image: fix stdev back to 1
    return a * math.sqrt(a.size / float(np.sum(a * a)))

# Analytic expectation for the old path, from the mirrored 1-D coefficient sums.
def coeff_var(i, n):
    coef = {}
    def add(j, v):
        j = mirror_index(j, n)
        coef[j] = coef.get(j, 0.0) + v
    add(i, w[0])
    for k in range(1, m + 1):
        add(i - k, w[k]); add(i + k, w[k])
    assert abs(sum(coef.values()) - 1.0) < 1e-12
    return sum(c * c for c in coef.values())

v1 = [coeff_var(i, GRID) for i in range(GRID)]
global_mean = (sum(v1) / GRID) ** 3
analytic_old_corner3 = (sum(v1[:3]) / 3) ** 3 / global_mean
analytic_new_corner3 = 1.0

old_c, new_c, diffs = [], [], []
for seed in range(1, 1001):
    rng = np.random.Generator(np.random.PCG64(seed))
    padded = rng.standard_normal((GRID + 2 * ex_pad,) * 3)
    core = padded[ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID]
    old = normalize(blur(core))
    padded_blur = blur(padded)
    new = normalize(padded_blur[ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID])
    old_c.append(float(np.mean(old[:3, :3, :3] ** 2)))
    new_c.append(float(np.mean(new[:3, :3, :3] ** 2)))
    diffs.append(float(np.max(np.abs(old - new))))

print(f"AFNI commit 2baf57105ef0; grid={GRID}^3 dx={DX}mm fwhm={FWHM}mm sigma={SIGMA:.9f} m={m} pad={ex_pad}")
print("FIR weights (w0..wm):", " ".join(f"{x:.12f}" for x in w))
print(f"analytic old 3x3x3 corner mean-square = {analytic_old_corner3:.9f}")
print(f"analytic new 3x3x3 corner mean-square = {analytic_new_corner3:.9f}")
print(f"1000 paired fields: old mean={statistics.mean(old_c):.9f} sd={statistics.pstdev(old_c):.9f}")
print(f"1000 paired fields: new mean={statistics.mean(new_c):.9f} sd={statistics.pstdev(new_c):.9f}")
print(f"max |old-new| mean={statistics.mean(diffs):.9f} max={max(diffs):.9f}")
seed = 20261231
padded = np.random.Generator(np.random.PCG64(seed)).standard_normal((GRID + 2 * ex_pad,) * 3)
core = padded[ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID]
old = normalize(blur(core))
new = normalize(blur(padded)[ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID, ex_pad:ex_pad + GRID])
print(f"seed {seed}: old corner3={np.mean(old[:3,:3,:3]**2):.9f} new corner3={np.mean(new[:3,:3,:3]**2):.9f} max|diff|={np.max(np.abs(old-new)):.9f}")
