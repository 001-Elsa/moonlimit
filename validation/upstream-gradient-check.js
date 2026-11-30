// Finite channel/head reference for a trainable linear input layer followed by attention.
// It computes exact parameter gradients of the finite network; it never trains.
const { execFileSync } = require("node:child_process");
const path = require("node:path");
const root = path.resolve(__dirname, "..");
const tokens = [[1, 0], [0, 1], [0.7, 0.3], [-0.2, 0.8]];
const spec = {
  initialization: { family: "gaussian", independent: true, scaling: "fan_in" },
  limit: { channel_width: "infinite", attention_heads: "infinite", head_dimension: 1 },
  samples: [[tokens[0], tokens[1]], [tokens[2], tokens[3]]],
  train_count: 1,
  labels: [1],
  times: [0],
  layers: [
    { kind: "conv1d", radius: 0, wvar: 0.9, bvar: 0 },
    { kind: "attention", qvar: 0.6, kvar: 0.8, vvar: 1.1, ovar: 1.2 },
  ],
  readout: { wvar: 1, bvar: 0 },
  integration: { tolerance: 0.02, max_points: 4096 },
  critical: { low: 0.4, high: 1.2, steps: 3, epsilon: 0.1 },
};
const moon = (process.env.MOON_BIN || require("node:path").join(require("node:os").homedir(), ".moon", "bin", "moon"));
const prediction = JSON.parse(
  execFileSync(moon, ["run", "--target", "js", "cmd/main", "--", JSON.stringify(spec)], {
    cwd: root,
    encoding: "utf8",
  }),
).layer_trace[1];
let seed = 0x4b1d32a7;
function uniform() {
  seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
  return (seed + 0.5) / 4294967296;
}
let spare = null;
function normal() {
  if (spare !== null) {
    const result = spare;
    spare = null;
    return result;
  }
  const radius = Math.sqrt(-2 * Math.log(uniform()));
  const angle = 2 * Math.PI * uniform();
  spare = radius * Math.sin(angle);
  return radius * Math.cos(angle);
}
function randomArray(size) {
  return Float64Array.from({ length: size }, normal);
}
const m = 4;
const d = 2;
const width = 96;
const heads = 192;
const trials = 240;
const w0scale = Math.sqrt(0.9 / d);
const qscale = Math.sqrt(0.6 / width);
const kscale = Math.sqrt(0.8 / width);
const vscale = Math.sqrt(1.1 / width);
const oscale = Math.sqrt(1.2 / heads);
const offset0 = 0;
const offsetQ = width * d;
const offsetK = offsetQ + heads * width;
const offsetV = offsetK + heads * width;
const offsetA = offsetV + heads * width;
const parameterCount = offsetA + heads;
const covariance = Array.from({ length: m }, () => Array(m).fill(0));
const tangent = Array.from({ length: m }, () => Array(m).fill(0));
for (let trial = 0; trial < trials; trial++) {
  const w0 = randomArray(width * d);
  const wq = randomArray(heads * width);
  const wk = randomArray(heads * width);
  const wv = randomArray(heads * width);
  const output = randomArray(heads);
  const hidden = new Float64Array(m * width);
  for (let i = 0; i < m; i++) {
    for (let c = 0; c < width; c++) {
      hidden[i * width + c] = w0scale *
        (w0[c * d] * tokens[i][0] + w0[c * d + 1] * tokens[i][1]);
    }
  }
  const q = new Float64Array(heads * m);
  const k = new Float64Array(heads * m);
  const v = new Float64Array(heads * m);
  for (let head = 0; head < heads; head++) {
    for (let i = 0; i < m; i++) {
      for (let c = 0; c < width; c++) {
        const z = hidden[i * width + c];
        q[head * m + i] += qscale * wq[head * width + c] * z;
        k[head * m + i] += kscale * wk[head * width + c] * z;
        v[head * m + i] += vscale * wv[head * width + c] * z;
      }
    }
  }
  const weights = new Float64Array(heads * m * 2);
  const headOutput = new Float64Array(heads * m);
  for (let head = 0; head < heads; head++) {
    for (let p = 0; p < m; p++) {
      const base = Math.floor(p / 2) * 2;
      const s0 = q[head * m + p] * k[head * m + base];
      const s1 = q[head * m + p] * k[head * m + base + 1];
      const top = Math.max(s0, s1);
      const e0 = Math.exp(s0 - top);
      const e1 = Math.exp(s1 - top);
      const a0 = e0 / (e0 + e1);
      const a1 = e1 / (e0 + e1);
      weights[(head * m + p) * 2] = a0;
      weights[(head * m + p) * 2 + 1] = a1;
      headOutput[head * m + p] =
        a0 * v[head * m + base] + a1 * v[head * m + base + 1];
    }
  }
  const gradients = Array.from({ length: m }, () => new Float64Array(parameterCount));
  for (let p = 0; p < m; p++) {
    const base = Math.floor(p / 2) * 2;
    const dHidden = new Float64Array(m * width);
    for (let head = 0; head < heads; head++) {
      const a0 = weights[(head * m + p) * 2];
      const a1 = weights[(head * m + p) * 2 + 1];
      const o = headOutput[head * m + p];
      const qp = q[head * m + p];
      const k0 = k[head * m + base];
      const k1 = k[head * m + base + 1];
      const v0 = v[head * m + base];
      const v1 = v[head * m + base + 1];
      const upstream = oscale * output[head];
      gradients[p][offsetA + head] = oscale * o;
      const meanKey = a0 * k0 + a1 * k1;
      const dq = upstream * (a0 * (k0 - meanKey) * v0 + a1 * (k1 - meanKey) * v1);
      const dk0 = upstream * a0 * qp * (v0 - o);
      const dk1 = upstream * a1 * qp * (v1 - o);
      const dv0 = upstream * a0;
      const dv1 = upstream * a1;
      for (let c = 0; c < width; c++) {
        const h0 = hidden[base * width + c];
        const h1 = hidden[(base + 1) * width + c];
        const hp = hidden[p * width + c];
        const index = head * width + c;
        gradients[p][offsetQ + index] = dq * qscale * hp;
        gradients[p][offsetK + index] = kscale * (dk0 * h0 + dk1 * h1);
        gradients[p][offsetV + index] = vscale * (dv0 * h0 + dv1 * h1);
        dHidden[p * width + c] += dq * qscale * wq[index];
        dHidden[base * width + c] +=
          dk0 * kscale * wk[index] + dv0 * vscale * wv[index];
        dHidden[(base + 1) * width + c] +=
          dk1 * kscale * wk[index] + dv1 * vscale * wv[index];
      }
    }
    for (let c = 0; c < width; c++) {
      for (let j = 0; j < d; j++) {
        let value = 0;
        for (let i = 0; i < m; i++) {
          value += dHidden[i * width + c] * w0scale * tokens[i][j];
        }
        gradients[p][offset0 + c * d + j] = value;
      }
    }
  }
  for (let p = 0; p < m; p++) {
    for (let r = 0; r < m; r++) {
      let c = 0;
      for (let head = 0; head < heads; head++) {
        c += oscale * oscale *
          headOutput[head * m + p] * headOutput[head * m + r];
      }
      covariance[p][r] += c / trials;
      let g = 0;
      for (let i = 0; i < parameterCount; i++) {
        g += gradients[p][i] * gradients[r][i];
      }
      tangent[p][r] += g / trials;
    }
  }
}
let maxCov = 0;
let maxNtk = 0;
for (let p = 0; p < m; p++) {
  for (let r = 0; r < m; r++) {
    maxCov = Math.max(maxCov, Math.abs(covariance[p][r] - prediction.nngp[p][r]));
    maxNtk = Math.max(maxNtk, Math.abs(tangent[p][r] - prediction.ntk[p][r]));
  }
}
console.log(JSON.stringify({ width, heads, trials, maxCov, maxNtk }, null, 2));
if (maxCov > 0.05 || maxNtk > 0.12) process.exit(1);
