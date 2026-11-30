const { spawnSync } = require("node:child_process");
const fs = require("node:fs");
const path = require("node:path");
const root = path.resolve(__dirname, "..");
const base = JSON.parse(fs.readFileSync(path.join(root, "examples/mixed.json"), "utf8"));
const moon = (process.env.MOON_BIN || require("node:path").join(require("node:os").homedir(), ".moon", "bin", "moon"));
function invoke(spec) {
  return spawnSync(moon, ["run", "--target", "js", "cmd/main", "--", JSON.stringify(spec)], {
    cwd: root, encoding: "utf8",
  });
}
function clone() { return structuredClone(base); }
const reference = JSON.parse(invoke(base).stdout).output_kernels;
const bounded = clone();
bounded.layers[2].family = "rademacher";
bounded.layers[2].bvar1 = 0;
const boundedGaussian = clone();
boundedGaussian.layers[2].bvar1 = 0;
const r1 = invoke(bounded), r2 = invoke(boundedGaussian);
if (r1.status !== 0 || r2.status !== 0) throw new Error("bounded hidden layer failed");
const a = JSON.parse(r1.stdout).output_kernels, b = JSON.parse(r2.stdout).output_kernels;
for (const key of ["nngp", "ntk"]) {
  for (let i = 0; i < a[key].length; i++) for (let j = 0; j < a[key][i].length; j++) {
    if (Math.abs(a[key][i][j] - b[key][i][j]) > 1e-12) {
      throw new Error(`bounded universality recurrence mismatch in ${key}`);
    }
  }
}
const invalid = [
  ["fixed head count", s => { s.limit.attention_heads = "fixed"; }, "supported limit"],
  ["bounded finite fan-in first layer", s => { s.layers[0].family = "uniform"; }, "finite fan-in"],
  ["dependent initialization", s => { s.initialization.independent = false; }, "independent"],
  ["wrong scaling", s => { s.initialization.scaling = "unscaled"; }, "fan-in"],
  ["infinite variance", s => { s.layers[0].wvar = 1e999; }, "expected JSON number"],
  ["fractional head dimension", s => { s.limit.head_dimension = 1.5; }, "must be an integer"],
  ["empty attention mask row", s => {
    s.layers[3].kind = "masked_attention";
    s.layers[3].mask = [[false, false], [true, true]];
  }, "must allow at least one key"],
  ["negative error budget", s => { s.error_budget = { attention_delta: -1 }; }, "error budgets"],
];
for (const [name, mutate, expected] of invalid) {
  const s = clone(); mutate(s);
  const result = invoke(s);
  const output = result.stdout + result.stderr;
  if (result.status === 0 || !output.includes(expected)) {
    throw new Error(`${name}: expected rejection with ${expected}, got ${output}`);
  }
}
console.log(JSON.stringify({ boundedHiddenMatchesGaussianRecurrence: true, invalidCasesRejected: invalid.length,
  referenceNngp00: reference.nngp[0][0] }, null, 2));
