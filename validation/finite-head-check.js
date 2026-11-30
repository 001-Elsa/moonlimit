// Independent finite-head forward/gradient check. No optimization or training.
const { execFileSync } = require("node:child_process");
const path = require("node:path");
const root = path.resolve(__dirname, "..");
const samples = [
  [[1, 0], [0, 1]],
  [[0.7, 0.3], [-0.2, 0.8]],
];
const tokens = samples.flat();
const spec = {
  initialization: { family: "gaussian", independent: true, scaling: "fan_in" },
  limit: { channel_width: "infinite", attention_heads: "infinite", head_dimension: 1 },
  samples,
  train_count: 1,
  labels: [1],
  times: [0, 1],
  layers: [{ kind: "attention", qvar: 0.7, kvar: 0.9, vvar: 1.1, ovar: 1.3 }],
  readout: { wvar: 1, bvar: 0 },
  integration: { tolerance: 0.02, max_points: 4096 },
  critical: { low: 0.5, high: 1.5, steps: 3, epsilon: 0.1 },
};
const moon = (process.env.MOON_BIN || require("node:path").join(require("node:os").homedir(), ".moon", "bin", "moon"));
const report = JSON.parse(
  execFileSync(moon, ["run", "--target", "js", "cmd/main", "--", JSON.stringify(spec)], {
    cwd: root,
    encoding: "utf8",
  }),
);
const predicted = report.layer_trace[0];
let seed = 0x12345678;
function uniform() {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  return (seed + 0.5) / 4294967296;
}
function normal() {
  return Math.sqrt(-2 * Math.log(uniform())) * Math.cos(2 * Math.PI * uniform());
}
const m = tokens.length;
const d = tokens[0].length;
const heads = 50000;
const cov = Array.from({ length: m }, () => Array(m).fill(0));
const ntk = Array.from({ length: m }, () => Array(m).fill(0));
const qscale = Math.sqrt(0.7 / d);
const kscale = Math.sqrt(0.9 / d);
const vscale = Math.sqrt(1.1 / d);
const oscale = Math.sqrt(1.3);
for (let head = 0; head < heads; head++) {
  const wq = Array.from({ length: d }, normal);
  const wk = Array.from({ length: d }, normal);
  const wv = Array.from({ length: d }, normal);
  const outputWeight = normal();
  const q = tokens.map((x) => qscale * x.reduce((sum, z, i) => sum + z * wq[i], 0));
  const k = tokens.map((x) => kscale * x.reduce((sum, z, i) => sum + z * wk[i], 0));
  const v = tokens.map((x) => vscale * x.reduce((sum, z, i) => sum + z * wv[i], 0));
  const out = Array(m).fill(0);
  const gradient = Array.from({ length: m }, () => Array(1 + 3 * d).fill(0));
  for (let p = 0; p < m; p++) {
    const base = Math.floor(p / 2) * 2;
    const logits = [q[p] * k[base], q[p] * k[base + 1]];
    const top = Math.max(...logits);
    const exps = logits.map((z) => Math.exp(z - top));
    const weight = exps.map((z) => z / (exps[0] + exps[1]));
    out[p] = weight[0] * v[base] + weight[1] * v[base + 1];
    gradient[p][0] = oscale * out[p];
    const meanKey = weight[0] * k[base] + weight[1] * k[base + 1];
    const queryDerivative = weight.reduce(
      (sum, a, local) => sum + a * (k[base + local] - meanKey) * v[base + local],
      0,
    );
    for (let c = 0; c < d; c++) {
      gradient[p][1 + c] = oscale * outputWeight * qscale * queryDerivative * tokens[p][c];
      let keyDerivative = 0;
      let valueDerivative = 0;
      for (let local = 0; local < 2; local++) {
        const i = base + local;
        keyDerivative += weight[local] * q[p] * (v[i] - out[p]) * tokens[i][c];
        valueDerivative += weight[local] * tokens[i][c];
      }
      gradient[p][1 + d + c] = oscale * outputWeight * kscale * keyDerivative;
      gradient[p][1 + 2 * d + c] = oscale * outputWeight * vscale * valueDerivative;
    }
  }
  for (let p = 0; p < m; p++) {
    for (let r = 0; r < m; r++) {
      cov[p][r] += (oscale * oscale * out[p] * out[r]) / heads;
      ntk[p][r] += gradient[p].reduce((sum, z, i) => sum + z * gradient[r][i], 0) / heads;
    }
  }
}
let maxCov = 0;
let maxNtk = 0;
for (let p = 0; p < m; p++) {
  for (let r = 0; r < m; r++) {
    maxCov = Math.max(maxCov, Math.abs(cov[p][r] - predicted.nngp[p][r]));
    maxNtk = Math.max(maxNtk, Math.abs(ntk[p][r] - predicted.ntk[p][r]));
  }
}
console.log(JSON.stringify({ heads, maxCov, maxNtk, integrationDelta: report.attention_integration_delta }, null, 2));
if (maxCov > 0.04 || maxNtk > 0.07) process.exit(1);
