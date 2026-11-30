// Independent finite-width forward/gradient check for a nonzero residual branch.
const { execFileSync } = require("node:child_process");
const path = require("node:path");
const root = path.resolve(__dirname, "..");
const samples = [
  [[1, 0], [0, 1]],
  [[0.7, 0.3], [-0.2, 0.8]],
];
const spec = {
  initialization: { family: "gaussian", independent: true, scaling: "fan_in" },
  limit: { channel_width: "infinite", attention_heads: "infinite", head_dimension: 1 },
  samples,
  train_count: 1,
  labels: [1],
  times: [0],
  layers: [
    { kind: "conv1d", radius: 0, wvar: 0.9, bvar: 0.1 },
    { kind: "relu" },
    { kind: "residual", radius: 0, wvar1: 0.7, bvar1: 0.05, wvar2: 0.8, alpha: 0.5 },
  ],
  readout: { wvar: 1, bvar: 0 },
  integration: { tolerance: 0.01, max_points: 256 },
  critical: { low: 0.4, high: 1.3, steps: 3, epsilon: 0.1 },
};
const moon = (process.env.MOON_BIN || require("node:path").join(require("node:os").homedir(), ".moon", "bin", "moon"));
const predicted = JSON.parse(
  execFileSync(moon, ["run", "--target", "js", "cmd/main", "--", JSON.stringify(spec)], {
    cwd: root,
    encoding: "utf8",
  }),
).output_kernels;
let seed = 0xabc21d98;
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
const randomArray = (n) => Float64Array.from({ length: n }, normal);
const width = 128;
const trials = 350;
const d = 2;
const t = 2;
const w0scale = Math.sqrt(0.9 / d);
const b0scale = Math.sqrt(0.1);
const w1scale = Math.sqrt(0.7 / width);
const b1scale = Math.sqrt(0.05);
const w2scale = Math.sqrt(0.8 / width);
const readscale = 1 / Math.sqrt(width);
const alpha = 0.5;
const norm = Math.sqrt(1 + alpha * alpha);
const off0 = 0;
const offB0 = off0 + width * d;
const off1 = offB0 + width;
const offB1 = off1 + width * width;
const off2 = offB1 + width;
const offRead = off2 + width * width;
const parameterCount = offRead + width;
const covariance = [[0, 0], [0, 0]];
const tangent = [[0, 0], [0, 0]];
for (let trial = 0; trial < trials; trial++) {
  const w0 = randomArray(width * d);
  const b0 = randomArray(width);
  const w1 = randomArray(width * width);
  const b1 = randomArray(width);
  const w2 = randomArray(width * width);
  const wr = randomArray(width);
  const outputs = [];
  const gradients = [];
  for (const sample of samples) {
    const pre0 = new Float64Array(t * width);
    const h0 = new Float64Array(t * width);
    const pre1 = new Float64Array(t * width);
    const h1 = new Float64Array(t * width);
    const branch = new Float64Array(t * width);
    const y = new Float64Array(t * width);
    for (let p = 0; p < t; p++) {
      for (let c = 0; c < width; c++) {
        const ix = p * width + c;
        pre0[ix] = w0scale *
          (w0[c * d] * sample[p][0] + w0[c * d + 1] * sample[p][1]) +
          b0scale * b0[c];
        h0[ix] = Math.max(0, pre0[ix]);
      }
      for (let c = 0; c < width; c++) {
        const ix = p * width + c;
        let z = b1scale * b1[c];
        for (let j = 0; j < width; j++) {
          z += w1scale * w1[c * width + j] * h0[p * width + j];
        }
        pre1[ix] = z;
        h1[ix] = Math.max(0, z);
      }
      for (let c = 0; c < width; c++) {
        let z = 0;
        for (let j = 0; j < width; j++) {
          z += w2scale * w2[c * width + j] * h1[p * width + j];
        }
        branch[p * width + c] = z;
        y[p * width + c] = (h0[p * width + c] + alpha * z) / norm;
      }
    }
    const pool = new Float64Array(width);
    let output = 0;
    for (let c = 0; c < width; c++) {
      pool[c] = (y[c] + y[width + c]) / t;
      output += readscale * wr[c] * pool[c];
    }
    outputs.push(output);
    const grad = new Float64Array(parameterCount);
    const dH0 = new Float64Array(t * width);
    const dBranch = new Float64Array(t * width);
    for (let c = 0; c < width; c++) {
      grad[offRead + c] = readscale * pool[c];
      for (let p = 0; p < t; p++) {
        const ix = p * width + c;
        const dy = readscale * wr[c] / t;
        dH0[ix] += dy / norm;
        dBranch[ix] = alpha * dy / norm;
      }
    }
    const dH1 = new Float64Array(t * width);
    for (let p = 0; p < t; p++) {
      for (let c = 0; c < width; c++) {
        const dz = dBranch[p * width + c];
        for (let j = 0; j < width; j++) {
          grad[off2 + c * width + j] += dz * w2scale * h1[p * width + j];
          dH1[p * width + j] += dz * w2scale * w2[c * width + j];
        }
      }
    }
    for (let p = 0; p < t; p++) {
      for (let c = 0; c < width; c++) {
        const dz = pre1[p * width + c] > 0 ? dH1[p * width + c] : 0;
        grad[offB1 + c] += dz * b1scale;
        for (let j = 0; j < width; j++) {
          grad[off1 + c * width + j] += dz * w1scale * h0[p * width + j];
          dH0[p * width + j] += dz * w1scale * w1[c * width + j];
        }
      }
    }
    for (let p = 0; p < t; p++) {
      for (let c = 0; c < width; c++) {
        const dz = pre0[p * width + c] > 0 ? dH0[p * width + c] : 0;
        grad[offB0 + c] += dz * b0scale;
        for (let j = 0; j < d; j++) {
          grad[off0 + c * d + j] += dz * w0scale * sample[p][j];
        }
      }
    }
    gradients.push(grad);
  }
  for (let a = 0; a < 2; a++) {
    for (let b = 0; b < 2; b++) {
      covariance[a][b] += outputs[a] * outputs[b] / trials;
      let dot = 0;
      for (let i = 0; i < parameterCount; i++) {
        dot += gradients[a][i] * gradients[b][i];
      }
      tangent[a][b] += dot / trials;
    }
  }
}
let maxCov = 0;
let maxNtk = 0;
for (let a = 0; a < 2; a++) {
  for (let b = 0; b < 2; b++) {
    maxCov = Math.max(maxCov, Math.abs(covariance[a][b] - predicted.nngp[a][b]));
    maxNtk = Math.max(maxNtk, Math.abs(tangent[a][b] - predicted.ntk[a][b]));
  }
}
console.log(JSON.stringify({ width, trials, maxCov, maxNtk }, null, 2));
if (maxCov > 0.08 || maxNtk > 0.16) process.exit(1);
