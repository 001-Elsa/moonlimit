///|
fn lgfind(c : LGCompiler, name : String) -> Int32 {
  for i = 0; i < c.nodes.length(); i = i + 1 {
    if c.nodes[i].id == name {
      return i
    }
  }
  abort("unknown graph output: " + name)
}

///|
fn lghomogeneous(
  c : LGCompiler,
  q : LI,
  feature : LI,
  attention : LI,
) -> LGCompiler {
  let nodes : Array[LGNode] = []
  for node in c.nodes {
    let config = node.attention
    // Variance interval boxes are kept as LI for projection parameters. Attention
    // scales enter V and O through extra fields in the homogeneous rule below.
    let updated = {
      id: node.id,
      kind: node.kind,
      parents: node.parents,
      coefficients: node.coefficients,
      radius: node.radius,
      wvar: if node.kind == "attention" {
        attention
      } else {
        lmul(node.wvar, feature)
      },
      bvar: node.bvar,
      group: node.group,
      attention: config,
      family: node.family,
      positions: node.positions,
      gaussian: node.gaussian,
      infinite: node.infinite,
      ancestors: node.ancestors,
    }
    nodes.push(updated)
  }
  let t = nodes[0].positions
  {
    nodes,
    groups: [],
    n: 1,
    input: Array::make(t * t, q),
    memo: Map([]),
    homogeneous: true,
    quadrature_budget: 0,
    kernel_tolerance: c.kernel_tolerance,
    quadrature_log: Map([]),
  }
}

///|
fn lgdc(
  c : LGCompiler,
  a : Int32,
  b : Int32,
  basis : Array[LI],
  memo : Map[String, Array[LI]],
) -> Array[LI] {
  if a < b {
    let transposed = lgdc(c, b, a, basis, memo)
    let rows = c.nodes[a].positions
    let cols = c.nodes[b].positions
    let out = Array::make(rows * cols, lint(0))
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        out[i * cols + j] = transposed[j * rows + i]
      }
    }
    return out
  }
  let key = a.to_string() + ":" + b.to_string()
  match memo.get(key) {
    Some(value) => return value
    None => ()
  }
  let x = c.nodes[a]
  let y = c.nodes[b]
  let rows = x.positions
  let cols = y.positions
  let out = Array::make(rows * cols, lint(0))
  if a == 0 && b == 0 {
    for i = 0; i < out.length(); i = i + 1 {
      out[i] = basis[i]
    }
  } else if x.kind == "add" || y.kind == "add" {
    let expand_x = x.kind == "add"
    let branch = if expand_x { x } else { y }
    for p = 0; p < branch.parents.length(); p = p + 1 {
      let term = if expand_x {
        lgdc(c, branch.parents[p], b, basis, memo)
      } else {
        lgdc(c, a, branch.parents[p], basis, memo)
      }
      for i = 0; i < out.length(); i = i + 1 {
        out[i] = ladd(out[i], lmul(branch.coefficients[p], term[i]))
      }
    }
  } else if x.kind == "mean_pool" {
    let t = c.nodes[x.parents[0]].positions
    let term = lgdc(c, x.parents[0], b, basis, memo)
    for j = 0; j < cols; j = j + 1 {
      for p = 0; p < t; p = p + 1 {
        out[j] = ladd(out[j], ldiv(term[p * cols + j], lint(t)))
      }
    }
  } else if y.kind == "mean_pool" {
    let t = c.nodes[y.parents[0]].positions
    let term = lgdc(c, a, y.parents[0], basis, memo)
    for i = 0; i < rows; i = i + 1 {
      for p = 0; p < t; p = p + 1 {
        out[i] = ladd(out[i], ldiv(term[i * t + p], lint(t)))
      }
    }
  } else if x.kind == "relu" && y.kind == "relu" {
    let parent = lgdc(c, x.parents[0], y.parents[0], basis, memo)
    if x.parents[0] == y.parents[0] {
      for i = 0; i < out.length(); i = i + 1 {
        out[i] = ldiv(parent[i], lint(2))
      }
    } else {
      let cross = lgpair(c, x.parents[0], y.parents[0])
      let xx = lgpair(c, x.parents[0], x.parents[0])
      let yy = lgpair(c, y.parents[0], y.parents[0])
      let dx = lgdc(c, x.parents[0], x.parents[0], basis, memo)
      let dy = lgdc(c, y.parents[0], y.parents[0], basis, memo)
      let pi = @mpi.mpi_pi(96)
      for i = 0; i < rows; i = i + 1 {
        for j = 0; j < cols; j = j + 1 {
          let ix = i * cols + j
          let qx = xx.cov[i * rows + i]
          let qy = yy.cov[j * cols + j]
          if @mpf.mpf_le(qx.lo, @mpf.fzero) || @mpf.mpf_le(qy.lo, @mpf.fzero) {
            // At a zero-variance boundary differentiability is not certified.
            out[ix] = lball(lint(0), li(1.0e100))
          } else {
            let rho = lclamp(
              ldiv(cross.cov[ix], lsqrt(lmul(qx, qy))),
              lint(-1),
              lint(1),
            )
            let (_, dot) = lrelu_pair(qx, qy, cross.cov[ix])
            let sin = lsqrt(lsub(lint(1), lsquare(rho)))
            let dqx = ldiv(lmul(lsqrt(ldiv(qy, qx)), sin), lmul(lint(4), pi))
            let dqy = ldiv(lmul(lsqrt(ldiv(qx, qy)), sin), lmul(lint(4), pi))
            out[ix] = ladd(
              lmul(dot, parent[ix]),
              ladd(lmul(dqx, dx[i * rows + i]), lmul(dqy, dy[j * cols + j])),
            )
          }
        }
      }
    }
  } else if x.kind == "relu" || y.kind == "relu" {
    let parent = if x.kind == "relu" {
      lgdc(c, x.parents[0], b, basis, memo)
    } else {
      lgdc(c, a, y.parents[0], basis, memo)
    }
    for i = 0; i < out.length(); i = i + 1 {
      out[i] = ldiv(parent[i], lint(2))
    }
  } else if x.kind == "attention" && a == b {
    let parent = lgdc(c, x.parents[0], x.parents[0], basis, memo)
    let weights = lguniform(x.attention, rows)
    let gain = lmul(
      lmul(li(x.attention.vvar), li(x.attention.ovar)),
      lsquare(x.wvar),
    )
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < rows; j = j + 1 {
        out[i * rows + j] = lmul(
          gain,
          lgweighted(parent, weights, 1, rows, i, j),
        )
      }
    }
  } else if (x.kind == "conv1d" || x.kind == "linear") &&
    (y.kind == "conv1d" || y.kind == "linear") &&
    x.group == y.group {
    let parent = lgdc(c, x.parents[0], y.parents[0], basis, memo)
    let width = 2 * x.radius + 1
    for i = 0; i < rows; i = i + 1 {
      for j = 0; j < cols; j = j + 1 {
        for r = -x.radius; r <= x.radius; r = r + 1 {
          let p = (i + r + 16 * rows) % rows
          let q = (j + r + 16 * cols) % cols
          out[i * cols + j] = ladd(
            out[i * cols + j],
            ldiv(lmul(x.wvar, parent[p * cols + q]), lint(width)),
          )
        }
      }
    }
  }
  memo.set(key, out)
  out
}

///|
fn lgjacobian(c : LGCompiler, output : Int32) -> (Array[LI], LI, LI) {
  let t = c.nodes[0].positions
  let basis = symmetric_basis(t)
  let dim = basis.length()
  let jac = Array::make(dim * dim, lint(0))
  for col = 0; col < dim; col = col + 1 {
    let perturbation = Array::make(t * t, lint(0))
    let (p, q) = basis[col]
    perturbation[p * t + q] = lint(1)
    perturbation[q * t + p] = lint(1)
    let derivative = lgdc(c, output, output, perturbation, Map([]))
    for row = 0; row < dim; row = row + 1 {
      let (i, j) = basis[row]
      jac[row * dim + col] = derivative[i * t + j]
    }
  }
  let mut norm = lint(0)
  let mut slope = lint(0)
  for row = 0; row < dim; row = row + 1 {
    let mut sum = lint(0)
    let mut absolute = lint(0)
    for col = 0; col < dim; col = col + 1 {
      sum = ladd(sum, jac[row * dim + col])
      absolute = ladd(absolute, labs(jac[row * dim + col]))
    }
    if row == 0 {
      slope = sum
    }
    norm = @mpi.mpi_make(@mpf.fzero, lmax(norm.hi, absolute.hi))
  }
  // The homogeneous direction 11 is an exact eigenvector. Induced max-entry
  // norm is a certified upper bound on all spatial eigenvalue magnitudes.
  let radius = @mpi.mpi_make(labs(slope).lo, norm.hi)
  (jac, slope, radius)
}

///|
fn lgcritical_cell(
  c : LGCompiler,
  output : Int32,
  qlow : Double,
  qhigh : Double,
  feature : LI,
  attention : LI,
  epsilon : Double,
) -> @json.Json {
  let mut low = li(qlow)
  let mut high = li(qhigh)
  let left_compiler = lghomogeneous(c, low, feature, attention)
  let right_compiler = lghomogeneous(c, high, feature, attention)
  let left = lsub(lgpair(left_compiler, output, output).cov[0], low)
  let right = lsub(lgpair(right_compiler, output, output).cov[0], high)
  let exists = @mpf.mpf_ge(left.lo, @mpf.fzero) &&
    @mpf.mpf_le(right.hi, @mpf.fzero)
  if exists {
    for iteration = 0; iteration < 40; iteration = iteration + 1 {
      let middle = ldiv(ladd(low, high), lint(2))
      let cm = lghomogeneous(c, middle, feature, attention)
      let residual = lsub(lgpair(cm, output, output).cov[0], middle)
      if @mpf.mpf_gt(residual.lo, @mpf.fzero) {
        low = llower(middle)
      } else if @mpf.mpf_lt(residual.hi, @mpf.fzero) {
        high = lupper(middle)
      } else {
        break
      }
    }
  }
  let qbox = @mpi.mpi_make(low.lo, high.hi)
  let cc = lghomogeneous(c, qbox, feature, attention)
  let (jac, slope, radius) = lgjacobian(cc, output)
  let threshold_low = lsub(lint(1), li(epsilon))
  let threshold_high = ladd(lint(1), li(epsilon))
  let status = if exists && @mpf.mpf_lt(radius.hi, threshold_low.lo) {
    "stable_unique_fixed_point"
  } else if @mpf.mpf_gt(radius.lo, threshold_high.hi) {
    "amplifying_on_variance_domain"
  } else if exists &&
    @mpf.mpf_ge(radius.lo, threshold_low.hi) &&
    @mpf.mpf_le(radius.hi, threshold_high.lo) {
    "critical_fixed_point_cover"
  } else {
    "budget_undetermined"
  }
  let dim = symmetric_basis(c.nodes[0].positions).length()
  @json.Json::object(
    Map([
      ("feature_scale", lj(feature)),
      ("attention_scale", lj(attention)),
      (
        "fixed_point_enclosure",
        if exists {
          lj(qbox)
        } else {
          @json.Json::null()
        },
      ),
      (
        "fixed_point_exists_for_entire_parameter_box",
        @json.Json::boolean(exists),
      ),
      ("variance_domain", lj(@mpi.mpi_make(li(qlow).lo, li(qhigh).hi))),
      ("spatial_jacobian", ljmatrix(jac, dim, dim)),
      ("homogeneous_eigenvalue", lj(slope)),
      ("full_spatial_spectral_radius", lj(radius)),
      ("status", @json.Json::string(status)),
      (
        "certificate",
        @json.Json::string(
          "analytic covariance differentiation; homogeneous eigenvector lower bound and induced norm upper bound; directed 96-bit intervals",
        ),
      ),
    ]),
  )
}

///|
fn lgcritical_refine(
  c : LGCompiler,
  output : Int32,
  qlow : Double,
  qhigh : Double,
  feature : LI,
  attention : LI,
  epsilon : Double,
  depth : Int32,
  diagonal : Bool,
  cells : Array[@json.Json],
) -> Unit {
  let cell = lgcritical_cell(
    c, output, qlow, qhigh, feature, attention, epsilon,
  )
  if depth == 0 || string(field_json(cell, "status")) != "budget_undetermined" {
    cells.push(cell)
    return
  }
  let split_feature = diagonal ||
    @mpf.mpf_ge(
      lsub(lupper(feature), llower(feature)).hi,
      lsub(lupper(attention), llower(attention)).hi,
    )
  let axis = if split_feature { feature } else { attention }
  let mid = @mpi.mpi_mid(axis, 96)
  let left = @mpi.mpi_make(axis.lo, mid)
  let right = @mpi.mpi_make(mid, axis.hi)
  if diagonal {
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      left,
      left,
      epsilon,
      depth - 1,
      true,
      cells,
    )
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      right,
      right,
      epsilon,
      depth - 1,
      true,
      cells,
    )
  } else if split_feature {
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      left,
      attention,
      epsilon,
      depth - 1,
      false,
      cells,
    )
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      right,
      attention,
      epsilon,
      depth - 1,
      false,
      cells,
    )
  } else {
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      feature,
      left,
      epsilon,
      depth - 1,
      false,
      cells,
    )
    lgcritical_refine(
      c,
      output,
      qlow,
      qhigh,
      feature,
      right,
      epsilon,
      depth - 1,
      false,
      cells,
    )
  }
}
