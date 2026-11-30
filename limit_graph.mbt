///|
priv struct LGNode {
  id : String
  kind : String
  parents : Array[Int32]
  coefficients : Array[LI]
  radius : Int32
  wvar : LI
  bvar : LI
  group : String
  attention : AttentionSpec
  family : String
  positions : Int32
  gaussian : Bool
  infinite : Bool
  ancestors : Array[String]
}

///|
priv struct LGPair {
  rows : Int32
  cols : Int32
  cov : Array[LI]
  tangent : Array[Array[LI]]
}

///|
priv struct LGCompiler {
  nodes : Array[LGNode]
  groups : Array[String]
  n : Int32
  input : Array[LI]
  memo : Map[String, LGPair]
  homogeneous : Bool
  quadrature_budget : Int32
  kernel_tolerance : Double
  quadrature_log : Map[String, @json.Json]
}

///|
fn lgzero(rows : Int32, cols : Int32, groups : Int32) -> LGPair {
  let tangent : Array[Array[LI]] = []
  for g = 0; g < groups; g = g + 1 {
    tangent.push(Array::make(rows * cols, lint(0)))
  }
  { rows, cols, cov: Array::make(rows * cols, lint(0)), tangent, }
}

///|
fn lghas(xs : Array[String], x : String) -> Bool {
  for value in xs {
    if value == x {
      return true
    }
  }
  false
}

///|
fn lgempty_attention() -> AttentionSpec {
  {
    qvar: 0.0,
    kvar: 0.0,
    vvar: 0.0,
    ovar: 0.0,
    qbias: 0.0,
    kbias: 0.0,
    vbias: 0.0,
    obias: 0.0,
    head_dim: 1,
    mask: [],
  }
}

///|
fn lgnonnegative(j : @json.Json, key : String, default : Double) -> LI {
  let value = optional_number(j, key, default)
  if !value.is_finite() || value < 0.0 {
    abort("variance must be finite and nonnegative: " + key)
  }
  li(value)
}

///|
fn lgint(j : @json.Json, key : String, default : Int32) -> Int32 {
  let value = optional_number(j, key, Double::from_int(default))
  if !value.is_finite() || value != Double::from_int(value.to_int()) {
    abort("integer required for " + key)
  }
  value.to_int()
}

///|
fn lgparse(
  spec : @json.Json,
  samples : Array[Array[Array[Double]]],
) -> LGCompiler {
  let limit = field_json(spec, "limit")
  let dimension = lgint(limit, "head_dimension", 1)
  if optional_string(limit, "channel_width", "") != "infinite" ||
    optional_string(limit, "attention_heads", "") != "infinite" ||
    optional_string(limit, "order", "") != "topological" ||
    dimension < 1 ||
    dimension > 16 ||
    optional_number(limit, "head_dimension", 1.0) != Double::from_int(dimension) {
    abort(
      "limit requires infinite channels, infinite heads, fixed integer head dimension 1..16, and topological order",
    )
  }
  let init = field_json(spec, "initialization")
  if optional_field(init, "independent") != Some(@json.Json::boolean(true)) ||
    optional_field(init, "zero_mean") != Some(@json.Json::boolean(true)) ||
    optional_string(init, "scaling", "") != "fan_in" {
    abort(
      "initialization requires explicit independent=true, zero_mean=true, fan_in scaling",
    )
  }
  let family = optional_string(init, "family", "gaussian")
  let n = samples.length()
  let t = samples[0].length()
  let input_state = input_kernel(samples)
  let input = Array::make(input_state.cov.length(), lint(0))
  let d = samples[0][0].length()
  // Recompute from input numbers with directed rounding; no binary64 dot product.
  for i = 0; i < n * t; i = i + 1 {
    for j = 0; j < n * t; j = j + 1 {
      let mut sum = lint(0)
      for c = 0; c < d; c = c + 1 {
        sum = ladd(
          sum,
          lmul(li(samples[i / t][i % t][c]), li(samples[j / t][j % t][c])),
        )
      }
      input[i * n * t + j] = ldiv(sum, lint(d))
    }
  }
  let nodes : Array[LGNode] = [
    {
      id: "input",
      kind: "input",
      parents: [],
      coefficients: [],
      radius: 0,
      wvar: lint(0),
      bvar: lint(0),
      group: "",
      attention: lgempty_attention(),
      family: "deterministic",
      positions: t,
      gaussian: false,
      infinite: false,
      ancestors: [],
    },
  ]
  let names : Map[String, Int32] = Map([("input", 0)])
  let groups : Array[String] = []
  let source = array(field_json(spec, "graph"))
  if source.is_empty() || source.length() > 64 {
    abort("graph requires 1..64 nodes")
  }
  for item in source {
    let id = string(field_json(item, "id"))
    if names.get(id) != None {
      abort("duplicate graph node id: " + id)
    }
    let kind = string(field_json(item, "kind"))
    let parent_names : Array[String] = if kind == "add" {
      try! @json.from_json(field_json(item, "inputs"))
    } else {
      [string(field_json(item, "input"))]
    }
    if parent_names.is_empty() {
      abort("graph operation needs an input")
    }
    let parents : Array[Int32] = []
    let ancestors : Array[String] = []
    for parent_name in parent_names {
      let parent = match names.get(parent_name) {
        Some(index) => index
        None =>
          abort("graph input must refer to an earlier node: " + parent_name)
      }
      parents.push(parent)
      for group in nodes[parent].ancestors {
        if !lghas(ancestors, group) {
          ancestors.push(group)
        }
      }
    }
    let p = nodes[parents[0]]
    let mut positions = p.positions
    let mut gaussian = false
    let mut infinite = p.infinite
    let mut group = ""
    let mut wvar = lint(0)
    let mut bvar = lint(0)
    let radius = lgint(item, "radius", 0)
    if radius < 0 || radius > 8 {
      abort("convolution radius must be 0..8")
    }
    let coefficients : Array[LI] = []
    let mut attention = lgempty_attention()
    let distribution = optional_string(item, "family", family)
    if optional_string(item, "scaling", "fan_in") != "fan_in" ||
      (
        optional_field(item, "independent") != None &&
        optional_field(item, "independent") != Some(@json.Json::boolean(true))
      ) ||
      (
        optional_field(item, "zero_mean") != None &&
        optional_field(item, "zero_mean") != Some(@json.Json::boolean(true))
      ) {
      abort("layer violates centered independent fan-in scaling")
    }
    if kind == "linear" && radius != 0 {
      abort("pointwise linear radius must be zero")
    }
    if kind == "conv1d" || kind == "linear" {
      if distribution != "gaussian" &&
        distribution != "rademacher" &&
        distribution != "uniform" {
        abort(
          "unsupported or infinite-variance weight distribution: " +
          distribution,
        )
      }
      if distribution != "gaussian" && !p.infinite {
        abort("finite fan-in first projection requires Gaussian weights")
      }
      if optional_string(item, "scaling", "fan_in") != "fan_in" ||
        optional_field(item, "independent") == Some(@json.Json::boolean(false)) ||
        optional_field(item, "zero_mean") == Some(@json.Json::boolean(false)) {
        abort("layer violates centered independent fan-in scaling")
      }
      if optional_string(item, "bias_family", "gaussian") != "gaussian" {
        abort(
          "unaveraged non-Gaussian biases invalidate Gaussian preactivation closure",
        )
      }
      group = optional_string(item, "parameters", id)
      if lghas(ancestors, group) {
        abort(
          "reusing a projection on its own descendants requires a different tensor-program rule",
        )
      }
      wvar = lgnonnegative(item, "wvar", 1.0)
      bvar = lgnonnegative(item, "bvar", 0.0)
      for other in nodes {
        if other.kind == "attention" &&
          lghas(
            [other.id + "/Q", other.id + "/K", other.id + "/V", other.id + "/O"],
            group,
          ) {
          abort("projection cannot reuse an attention parameter group")
        }
        if other.group == group {
          if (other.kind != "conv1d" && other.kind != "linear") ||
            other.radius != radius ||
            other.wvar != wvar ||
            other.bvar != bvar ||
            other.family != distribution ||
            nodes[other.parents[0]].infinite != p.infinite {
            abort(
              "shared projection parameters must have identical operator, variance, and distribution",
            )
          }
        }
      }
      if !lghas(groups, group) {
        groups.push(group)
      }
      ancestors.push(group)
      gaussian = true
      infinite = true
    } else if kind == "relu" {
      if !p.gaussian {
        abort(
          "ReLU needs a jointly Gaussian preactivation in this limit calculus",
        )
      }
    } else if kind == "add" {
      let factors : Array[Double] = try! @json.from_json(
        field_json(item, "coefficients"),
      )
      if factors.length() != parents.length() {
        abort("add coefficient count mismatch")
      }
      gaussian = true
      for i = 0; i < parents.length(); i = i + 1 {
        let other = nodes[parents[i]]
        if other.positions != positions || other.infinite != p.infinite {
          abort("add branches must have equal position and channel limits")
        }
        if !other.gaussian {
          gaussian = false
        }
        coefficients.push(li(factors[i]))
      }
    } else if kind == "mean_pool" {
      positions = 1
      gaussian = p.gaussian
    } else if kind == "attention" {
      if optional_field(item, "parameters") != None {
        abort(
          "shared attention projections need joint-head rules; use shared graph nodes",
        )
      }
      if optional_string(item, "bias_family", "gaussian") != "gaussian" {
        abort("attention biases must be Gaussian")
      }
      if !p.infinite && distribution != "gaussian" {
        abort("finite-input attention requires Gaussian Q/K/V projections")
      }
      if distribution != "gaussian" &&
        distribution != "rademacher" &&
        distribution != "uniform" {
        abort("unsupported attention initialization distribution")
      }
      let mask : Array[Array[Bool]] = match optional_field(item, "mask") {
        Some(value) => try! @json.from_json(value)
        None => []
      }
      if !mask.is_empty() {
        if mask.length() != positions {
          abort("mask shape mismatch")
        }
        for row in mask {
          let mut allowed = false
          if row.length() != positions {
            abort("mask shape mismatch")
          }
          for entry in row {
            if entry {
              allowed = true
            }
          }
          if !allowed {
            abort("empty softmax mask row")
          }
        }
      }
      attention = {
        qvar: lmid(lgnonnegative(item, "qvar", 1.0)),
        kvar: lmid(lgnonnegative(item, "kvar", 1.0)),
        vvar: lmid(lgnonnegative(item, "vvar", 1.0)),
        ovar: lmid(lgnonnegative(item, "ovar", 1.0)),
        qbias: lmid(lgnonnegative(item, "qbias", 0.0)),
        kbias: lmid(lgnonnegative(item, "kbias", 0.0)),
        vbias: lmid(lgnonnegative(item, "vbias", 0.0)),
        obias: lmid(lgnonnegative(item, "obias", 0.0)),
        head_dim: dimension,
        mask,
      }
      group = id
      for suffix in ["/Q", "/K", "/V", "/O"] {
        let name = id + suffix
        if lghas(groups, name) {
          abort("attention parameter group collision")
        }
        groups.push(name)
        ancestors.push(name)
      }
      gaussian = true
      infinite = true
    } else {
      abort("unsupported graph operator: " + kind)
    }
    nodes.push({
      id,
      kind,
      parents,
      coefficients,
      radius,
      wvar,
      bvar,
      group,
      attention,
      family: distribution,
      positions,
      gaussian,
      infinite,
      ancestors,
    })
    names.set(id, nodes.length() - 1)
  }
  let budget = field_json(spec, "error_budget")
  let quadrature_budget = lgint(budget, "attention_cells", 32)
  if quadrature_budget < 0 || quadrature_budget > 1024 {
    abort("attention cell budget must be 0..1024")
  }
  {
    nodes,
    groups,
    n,
    input,
    memo: Map([]),
    homogeneous: false,
    quadrature_budget,
    kernel_tolerance: optional_number(budget, "kernels", 0.1),
    quadrature_log: Map([]),
  }
}

///|
fn lgtranspose(pair : LGPair) -> LGPair {
  let out = lgzero(pair.cols, pair.rows, pair.tangent.length())
  for i = 0; i < pair.rows; i = i + 1 {
    for j = 0; j < pair.cols; j = j + 1 {
      out.cov[j * pair.rows + i] = pair.cov[i * pair.cols + j]
      for g = 0; g < pair.tangent.length(); g = g + 1 {
        out.tangent[g][j * pair.rows + i] = pair.tangent[g][i * pair.cols + j]
      }
    }
  }
  out
}

///|
fn lgpair(c : LGCompiler, a : Int32, b : Int32) -> LGPair {
  if a < b {
    return lgtranspose(lgpair(c, b, a))
  }
  let key = a.to_string() + ":" + b.to_string()
  match c.memo.get(key) {
    Some(value) => return value
    None => ()
  }
  let x = c.nodes[a]
  let y = c.nodes[b]
  let rows = c.n * x.positions
  let cols = c.n * y.positions
  let count = c.groups.length()
  let out = lgzero(rows, cols, count)
  if x.kind == "input" && y.kind == "input" {
    for i = 0; i < out.cov.length(); i = i + 1 {
      out.cov[i] = c.input[i]
    }
  } else if x.kind == "add" {
    for p = 0; p < x.parents.length(); p = p + 1 {
      let term = lgpair(c, x.parents[p], b)
      for i = 0; i < out.cov.length(); i = i + 1 {
        out.cov[i] = ladd(out.cov[i], lmul(x.coefficients[p], term.cov[i]))
        for g = 0; g < count; g = g + 1 {
          out.tangent[g][i] = ladd(
            out.tangent[g][i],
            lmul(x.coefficients[p], term.tangent[g][i]),
          )
        }
      }
    }
  } else if y.kind == "add" {
    for p = 0; p < y.parents.length(); p = p + 1 {
      let term = lgpair(c, a, y.parents[p])
      for i = 0; i < out.cov.length(); i = i + 1 {
        out.cov[i] = ladd(out.cov[i], lmul(y.coefficients[p], term.cov[i]))
        for g = 0; g < count; g = g + 1 {
          out.tangent[g][i] = ladd(
            out.tangent[g][i],
            lmul(y.coefficients[p], term.tangent[g][i]),
          )
        }
      }
    }
  } else if x.kind == "mean_pool" {
    let term = lgpair(c, x.parents[0], b)
    let old_t = c.nodes[x.parents[0]].positions
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        let index = i * cols + j
        for p = 0; p < old_t; p = p + 1 {
          let old_index = (i * old_t + p) * cols + j
          out.cov[index] = ladd(
            out.cov[index],
            ldiv(term.cov[old_index], lint(old_t)),
          )
          for g = 0; g < count; g = g + 1 {
            out.tangent[g][index] = ladd(
              out.tangent[g][index],
              ldiv(term.tangent[g][old_index], lint(old_t)),
            )
          }
        }
      }
    }
  } else if y.kind == "mean_pool" {
    let term = lgpair(c, a, y.parents[0])
    let old_t = c.nodes[y.parents[0]].positions
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        let index = i * cols + j
        for p = 0; p < old_t; p = p + 1 {
          let old_index = i * term.cols + j * old_t + p
          out.cov[index] = ladd(
            out.cov[index],
            ldiv(term.cov[old_index], lint(old_t)),
          )
          for g = 0; g < count; g = g + 1 {
            out.tangent[g][index] = ladd(
              out.tangent[g][index],
              ldiv(term.tangent[g][old_index], lint(old_t)),
            )
          }
        }
      }
    }
  } else if x.kind == "relu" && y.kind == "relu" {
    let cross = lgpair(c, x.parents[0], y.parents[0])
    let xx = lgpair(c, x.parents[0], x.parents[0])
    let yy = lgpair(c, y.parents[0], y.parents[0])
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        let ix = i * cols + j
        let (cov, dot) = if a == b && i == j {
          (ldiv(xx.cov[i * rows + i], lint(2)), li(0.5))
        } else {
          lrelu_pair(xx.cov[i * rows + i], yy.cov[j * cols + j], cross.cov[ix])
        }
        out.cov[ix] = cov
        for g = 0; g < count; g = g + 1 {
          out.tangent[g][ix] = lmul(dot, cross.tangent[g][ix])
        }
      }
    }
  } else if x.kind == "relu" {
    let cross = lgpair(c, x.parents[0], b)
    if !y.gaussian && y.kind != "input" {
      abort("unclosed mixed Gaussian moment")
    }
    for i = 0; i < out.cov.length(); i = i + 1 {
      out.cov[i] = ldiv(cross.cov[i], lint(2))
      for g = 0; g < count; g = g + 1 {
        out.tangent[g][i] = ldiv(cross.tangent[g][i], lint(2))
      }
    }
  } else if y.kind == "relu" {
    let cross = lgpair(c, a, y.parents[0])
    if !x.gaussian {
      abort("unclosed mixed Gaussian moment")
    }
    for i = 0; i < out.cov.length(); i = i + 1 {
      out.cov[i] = ldiv(cross.cov[i], lint(2))
      for g = 0; g < count; g = g + 1 {
        out.tangent[g][i] = ldiv(cross.tangent[g][i], lint(2))
      }
    }
  } else if x.kind == "attention" && a == b {
    let certified = lgattention(c, x, lgpair(c, x.parents[0], x.parents[0]))
    c.memo.set(key, certified)
    return certified
  } else if (x.kind == "linear" || x.kind == "conv1d") &&
    (y.kind == "linear" || y.kind == "conv1d") &&
    x.group == y.group {
    let parent = lgpair(c, x.parents[0], y.parents[0])
    let width = 2 * x.radius + 1
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        let index = i * cols + j
        let mut cov = lint(0)
        for r = -x.radius; r <= x.radius; r = r + 1 {
          let p = i / x.positions * x.positions +
            (i % x.positions + r + 16 * x.positions) % x.positions
          let q = j / y.positions * y.positions +
            (j % y.positions + r + 16 * y.positions) % y.positions
          cov = ladd(cov, ldiv(parent.cov[p * cols + q], lint(width)))
          for g = 0; g < count; g = g + 1 {
            out.tangent[g][index] = ladd(
              out.tangent[g][index],
              ldiv(lmul(x.wvar, parent.tangent[g][p * cols + q]), lint(width)),
            )
          }
        }
        out.cov[index] = ladd(lmul(x.wvar, cov), x.bvar)
        for g = 0; g < count; g = g + 1 {
          if c.groups[g] == x.group {
            out.tangent[g][index] = ladd(out.tangent[g][index], out.cov[index])
          }
        }
      }
    }
  }
  // Fresh centered projection families have zero cross moments with older
  // channel coordinates and zero cross tangent: condition on all earlier groups.
  c.memo.set(key, out)
  out
}

///|
fn lgtotal(pair : LGPair) -> Array[LI] {
  let out = Array::make(pair.cov.length(), lint(0))
  for group in pair.tangent {
    for i = 0; i < out.length(); i = i + 1 {
      out[i] = ladd(out[i], group[i])
    }
  }
  out
}
