// Independent finite-head forward and analytic-gradient check; no training.
const { execFileSync } = require("node:child_process");
const path = require("node:path");
const root = path.resolve(__dirname, "..");
const moon = (process.env.MOON_BIN || require("node:path").join(require("node:os").homedir(), ".moon", "bin", "moon"));
const samples = [
  [[1, 0.2], [0.3, 1.1]],
  [[0.8, -0.1], [-0.2, 0.9]],
];
const spec = {
  initialization: { family: "gaussian", independent: true, scaling: "fan_in" },
  limit: { channel_width: "infinite", attention_heads: "infinite", head_dimension: 2 },
  samples,
  train_count: 1,
  labels: [1],
  times: [0],
  layers: [{
    kind: "masked_attention", qvar: 0.7, kvar: 0.9, vvar: 1.1, ovar: 1.3,
    qbias: 0.2, kbias: 0.3, vbias: 0.1, obias: 0.05,
    mask: [[true, false], [true, true]],
  }],
  readout: { wvar: 1, bvar: 0 },
  integration: { tolerance: 0.08, max_points: 4096 },
  critical: { low: 0.5, high: 1.5, steps: 2, epsilon: 0.1 },
};
const report = JSON.parse(execFileSync(
  moon, ["run", "--target", "js", "cmd/main", "--", JSON.stringify(spec)],
  { cwd: root, encoding: "utf8" },
));
const predicted = report.layer_trace[0];
const tokens = samples.flat();
const m = tokens.length, din = 2, axes = 2, heads = 80000;
const scales = {
  q: Math.sqrt(0.7 / din), k: Math.sqrt(0.9 / din),
  v: Math.sqrt(1.1 / din), o: Math.sqrt(1.3),
  qb: Math.sqrt(0.2), kb: Math.sqrt(0.3), vb: Math.sqrt(0.1),
};
let seed = 0x892f1a34;
function uniform() {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  return (seed + 0.5) / 4294967296;
}
function normal() {
  return Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());
}
const cov = Array.from({ length: m }, () => Array(m).fill(0));
const ntk = Array.from({ length: m }, () => Array(m).fill(0));
for (let h = 0; h < heads; h++) {
  const wq = Array.from({ length: axes }, () => Array.from({ length: din }, normal));
  const wk = Array.from({ length: axes }, () => Array.from({ length: din }, normal));
  const wv = Array.from({ length: din }, normal);
  const qb = Array.from({ length: axes }, normal);
  const kb = Array.from({ length: axes }, normal);
  const vb = normal(), ow = normal();
  const q = tokens.map(x => wq.map((row, a) => scales.q * row.reduce((z, w, c) => z + w * x[c], 0) + scales.qb * qb[a]));
  const k = tokens.map(x => wk.map((row, a) => scales.k * row.reduce((z, w, c) => z + w * x[c], 0) + scales.kb * kb[a]));
  const v = tokens.map(x => scales.v * wv.reduce((z, w, c) => z + w * x[c], 0) + scales.vb * vb);
  const output = Array(m).fill(0);
  const grads = Array.from({ length: m }, () => []);
  for (let u = 0; u < m; u++) {
    const base = Math.floor(u / 2) * 2;
    const keys = u % 2 === 0 ? [base] : [base, base + 1];
    const logits = keys.map(i => q[u].reduce((z, zq, a) => z + zq * k[i][a], 0) / Math.sqrt(axes));
    const top = Math.max(...logits);
    const exp = logits.map(z => Math.exp(z - top));
    const weights = exp.map(z => z / exp.reduce((s, e) => s + e, 0));
    const pooled = keys.reduce((z, i, j) => z + weights[j] * v[i], 0);
    output[u] = scales.o * ow * pooled;
    const grad = [scales.o * pooled]; // Output projection.
    for (let a = 0; a < axes; a++) {
      const meanK = keys.reduce((z, i, j) => z + weights[j] * k[i][a], 0);
      const dq = keys.reduce((z, i, j) => z + weights[j] * (k[i][a] - meanK) * v[i], 0) / Math.sqrt(axes);
      for (let c = 0; c < din; c++) grad.push(scales.o * ow * scales.q * dq * tokens[u][c]);
      grad.push(scales.o * ow * scales.qb * dq);
    }
    for (let a = 0; a < axes; a++) {
      for (let c = 0; c < din; c++) {
        const dk = keys.reduce((z, i, j) => z + weights[j] * q[u][a] * (v[i] - pooled) * tokens[i][c], 0) / Math.sqrt(axes);
        grad.push(scales.o * ow * scales.k * dk);
      }
      grad.push(0); // Shared key bias cancels row-wise softmax.
    }
    for (let c = 0; c < din; c++) {
      grad.push(scales.o * ow * scales.v * keys.reduce((z, i, j) => z + weights[j] * tokens[i][c], 0));
    }
    grad.push(scales.o * ow * scales.vb);
    grads[u] = grad;
  }
  for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
    cov[i][j] += output[i] * output[j] / heads;
    ntk[i][j] += grads[i].reduce((z, g, c) => z + g * grads[j][c], 0) / heads;
  }
}
let maxCov = 0, maxNtk = 0;
for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
  maxCov = Math.max(maxCov, Math.abs(cov[i][j] + 0.05 - predicted.nngp[i][j]));
  maxNtk = Math.max(maxNtk, Math.abs(ntk[i][j] + 0.05 - predicted.ntk[i][j]));
}
console.log(JSON.stringify({ heads, maxCov, maxNtk, integrationDelta: report.attention_integration_delta }, null, 2));
if (maxCov > 0.07 || maxNtk > 0.12) process.exit(1);
