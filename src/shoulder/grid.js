// A resampled working grid (isotropic voxels, axes = the volume's own axes) with fast index-space sampling.
import { prepareVolume } from '../core/resample.js';

export class Grid {
  /** work: { dims, hu, voxel, origin, stepX, stepY, stepZ } */
  constructor(work, field = null) {
    this.dims = work.dims;
    this.voxel = work.voxel;
    this.origin = work.origin;
    this.stepX = work.stepX; this.stepY = work.stepY; this.stepZ = work.stepZ;
    this.hu = work.hu;
    this.S = field || work.hu;
    this.labels = null;
    const sx = this.stepX, sy = this.stepY, sz = this.stepZ;
    const m = [sx[0], sy[0], sz[0], sx[1], sy[1], sz[1], sx[2], sy[2], sz[2]];
    const det = m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) + m[2] * (m[3] * m[7] - m[4] * m[6]);
    this.inv = [
      (m[4] * m[8] - m[5] * m[7]) / det, (m[2] * m[7] - m[1] * m[8]) / det, (m[1] * m[5] - m[2] * m[4]) / det,
      (m[5] * m[6] - m[3] * m[8]) / det, (m[0] * m[8] - m[2] * m[6]) / det, (m[2] * m[3] - m[0] * m[5]) / det,
      (m[3] * m[7] - m[4] * m[6]) / det, (m[1] * m[6] - m[0] * m[7]) / det, (m[0] * m[4] - m[1] * m[3]) / det];
  }
  toIdx(p) {
    const o = this.origin, v = this.inv;
    const dx = p[0] - o[0], dy = p[1] - o[1], dz = p[2] - o[2];
    return [v[0] * dx + v[1] * dy + v[2] * dz, v[3] * dx + v[4] * dy + v[5] * dz, v[6] * dx + v[7] * dy + v[8] * dz];
  }
  toWorld(i, j, k) {
    const o = this.origin, a = this.stepX, b = this.stepY, c = this.stepZ;
    return [o[0] + i * a[0] + j * b[0] + k * c[0], o[1] + i * a[1] + j * b[1] + k * c[1], o[2] + i * a[2] + j * b[2] + k * c[2]];
  }
  /** Direction (world, unit) -> index-space step for 1 mm. */
  dirIdx(d) {
    const v = this.inv;
    return [v[0] * d[0] + v[1] * d[1] + v[2] * d[2], v[3] * d[0] + v[4] * d[1] + v[5] * d[2], v[6] * d[0] + v[7] * d[1] + v[8] * d[2]];
  }
  /** Trilinear sample of field F (default S) at continuous index; -1024 outside. */
  sample(fi, fj, fk, F = this.S) {
    const [nx, ny, nz] = this.dims;
    if (fi < 0 || fj < 0 || fk < 0 || fi > nx - 1 || fj > ny - 1 || fk > nz - 1) return -1024;
    const i = fi | 0, j = fj | 0, k = fk | 0;
    const i1 = i < nx - 1 ? 1 : 0, j1 = j < ny - 1 ? nx : 0, k1 = k < nz - 1 ? nx * ny : 0;
    const tx = fi - i, ty = fj - j, tz = fk - k;
    const b = i + nx * (j + ny * k);
    const c00 = F[b] + (F[b + i1] - F[b]) * tx;
    const c10 = F[b + j1] + (F[b + j1 + i1] - F[b + j1]) * tx;
    const c01 = F[b + k1] + (F[b + k1 + i1] - F[b + k1]) * tx;
    const c11 = F[b + j1 + k1] + (F[b + j1 + k1 + i1] - F[b + j1 + k1]) * tx;
    const c0 = c00 + (c10 - c00) * ty, c1 = c01 + (c11 - c01) * ty;
    return c0 + (c1 - c0) * tz;
  }
  sampleW(p, F = this.S) { const q = this.toIdx(p); return this.sample(q[0], q[1], q[2], F); }
  /** Nearest-voxel label at continuous index (0 outside). */
  label(fi, fj, fk) {
    const [nx, ny, nz] = this.dims;
    const i = Math.round(fi), j = Math.round(fj), k = Math.round(fk);
    if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return 0;
    return this.labels[i + nx * (j + ny * k)];
  }
  /** World-space gradient of F at world point p (central differences, h mm). */
  gradW(p, h = 0.5, F = this.S) {
    const g = [0, 0, 0];
    for (let a = 0; a < 3; a++) {
      const e = [0, 0, 0]; e[a] = h;
      g[a] = (this.sampleW([p[0] + e[0], p[1] + e[1], p[2] + e[2]], F) - this.sampleW([p[0] - e[0], p[1] - e[1], p[2] - e[2]], F)) / (2 * h);
    }
    return g;
  }
}

/** Resample a world-space box of the volume to an isotropic grid. box: {min:[x,y,z], max:[x,y,z]} (world). */
export function workGrid(volume, box, { voxel = null, maxVoxels = 14e6 } = {}) {
  const sp = [Math.hypot(...volume.stepX), Math.hypot(...volume.stepY), Math.hypot(...volume.stepZ)];
  const ext = [0, 1, 2].map((a) => box.max[a] - box.min[a]);
  let v = voxel || Math.max(0.5, Math.min(sp[0], sp[1]) * 0.95);
  while ((ext[0] / v) * (ext[1] / v) * (ext[2] / v) > maxVoxels) v += 0.05;
  v = Math.round(v * 100) / 100;
  const work = prepareVolume(volume, {
    voxelSize: v, crop: box, focusResult: { active: false }, marginMm: 0, roiThresholdHU: -2000,
  });
  return work;
}
