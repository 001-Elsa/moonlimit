///|
priv struct LQCell {
  domain : Array[LI]
  mass : LI
  integral : LGPair
}

///|
fn lcholesky(values : Array[LI], n : Int32) -> Array[LI]? {
  let lower = Array::make(n * n, lint(0))
  for i = 0; i < n; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut value = values[i * n + j]
      for k = 0; k < j; k = k + 1 {
        value = lsub(value, lmul(lower[i * n + k], lower[j * n + k]))
      }
      if i == j {
        if @mpf.mpf_le(value.lo, @mpf.fzero) {
          return None
        }
        lower[i * n + j] = lsqrt(value)
      } else {
        lower[i * n + j] = ldiv(value, lower[j * n + j])
      }
    }
  }
  Some(lower)
}

///|
fn lq_integrand(
  c : LGCompiler,
  node : LGNode,
  parent : LGPair,
  chol : Array[LI],
  z : Array[LI],
) -> LGPair {
  let t = node.positions
  let m = c.n * t
  let d = node.attention.head_dim
  let config = node.attention
  let q = Array::make(d * m, lint(0))
  let k = Array::make(d * m, lint(0))
  let qs = lsqrt(li(config.qvar))
  let ks = lsqrt(li(config.kvar))
  let qbs = lsqrt(li(config.qbias))
  for axis = 0; axis < d; axis = axis + 1 {
    for i = 0; i < m; i = i + 1 {
      for j = 0; j <= i; j = j + 1 {
        q[axis * m + i] = ladd(
          q[axis * m + i],
          lmul(qs, lmul(chol[i * m + j], z[axis * (m + 1) + j])),
        )
        k[axis * m + i] = ladd(
          k[axis * m + i],
          lmul(ks, lmul(chol[i * m + j], z[d * (m + 1) + axis * m + j])),
        )
      }
      q[axis * m + i] = ladd(q[axis * m + i], lmul(qbs, z[axis * (m + 1) + m]))
    }
  }
  let weights = Array::make(m * t, lint(0))
  let query_derivatives : Array[Array[LI]] = []
  let scale = ldiv(lint(1), lsqrt(lint(d)))
  for axis = 0; axis < d; axis = axis + 1 {
    query_derivatives.push(Array::make(m * t, lint(0)))
  }
  for u = 0; u < m; u = u + 1 {
    let logits = Array::make(t, lint(0))
    for i = 0; i < t; i = i + 1 {
      for axis = 0; axis < d; axis = axis + 1 {
        logits[i] = ladd(
          logits[i],
          lmul(scale, lmul(q[axis * m + u], k[axis * m + u / t * t + i])),
        )
      }
    }
    for i = 0; i < t; i = i + 1 {
      if mask_allows(config, u % t, i) {
        let mut denominator = lint(1)
        for j = 0; j < t; j = j + 1 {
          if i != j && mask_allows(config, u % t, j) {
            denominator = ladd(denominator, lexp(lsub(logits[j], logits[i])))
          }
        }
        weights[u * t + i] = lclamp(
          ldiv(lint(1), denominator),
          lint(0),
          lint(1),
        )
      }
    }
    for axis = 0; axis < d; axis = axis + 1 {
      let mut mean = lint(0)
      for i = 0; i < t; i = i + 1 {
        mean = ladd(mean, lmul(weights[u * t + i], k[axis * m + u / t * t + i]))
      }
      for i = 0; i < t; i = i + 1 {
        query_derivatives[axis][u * t + i] = lmul(
          scale,
          lmul(weights[u * t + i], lsub(k[axis * m + u / t * t + i], mean)),
        )
      }
    }
  }
  let out = lgzero(m, m, c.groups.length())
  let vv = li(config.vvar)
  let ov = li(config.ovar)
  let vb = li(config.vbias)
  let ob = li(config.obias)
  for u = 0; u < m; u = u + 1 {
    for v = 0; v < m; v = v + 1 {
      let ix = u * m + v
      let mut value_c = lint(0)
      let qpart = Array::make(d, lint(0))
      let kpart = Array::make(c.groups.length() + 1, lint(0))
      let value_transport = Array::make(c.groups.length(), lint(0))
      for i = 0; i < t; i = i + 1 {
        let pi = u / t * t + i
        for j = 0; j < t; j = j + 1 {
          let pj = v / t * t + j
          let aij = lmul(weights[u * t + i], weights[v * t + j])
          value_c = ladd(value_c, lmul(aij, parent.cov[pi * m + pj]))
          for g = 0; g < c.groups.length(); g = g + 1 {
            value_transport[g] = ladd(
              value_transport[g],
              lmul(aij, parent.tangent[g][pi * m + pj]),
            )
          }
          for axis = 0; axis < d; axis = axis + 1 {
            qpart[axis] = ladd(
              qpart[axis],
              lmul(
                lmul(
                  query_derivatives[axis][u * t + i],
                  query_derivatives[axis][v * t + j],
                ),
                parent.cov[pi * m + pj],
              ),
            )
          }
          let mut centered = parent.cov[pi * m + pj]
          for h = 0; h < t; h = h + 1 {
            centered = lsub(
              centered,
              lmul(weights[v * t + h], parent.cov[pi * m + v / t * t + h]),
            )
            centered = lsub(
              centered,
              lmul(weights[u * t + h], parent.cov[(u / t * t + h) * m + pj]),
            )
            for l = 0; l < t; l = l + 1 {
              centered = ladd(
                centered,
                lmul(
                  lmul(weights[u * t + h], weights[v * t + l]),
                  parent.cov[(u / t * t + h) * m + v / t * t + l],
                ),
              )
            }
          }
          let mut qproduct = lint(0)
          for axis = 0; axis < d; axis = axis + 1 {
            qproduct = ladd(
              qproduct,
              ldiv(lmul(q[axis * m + u], q[axis * m + v]), lint(d)),
            )
          }
          let derivative_product = lmul(qproduct, lmul(aij, centered))
          kpart[0] = ladd(
            kpart[0],
            lmul(parent.cov[pi * m + pj], derivative_product),
          )
          for g = 0; g < c.groups.length(); g = g + 1 {
            kpart[g + 1] = ladd(
              kpart[g + 1],
              lmul(parent.tangent[g][pi * m + pj], derivative_product),
            )
          }
        }
      }
      let mut qinner = lint(0)
      for term in qpart {
        qinner = ladd(qinner, lmul(vv, term))
      }
      let value = lmul(ov, ladd(lmul(vv, value_c), vb))
      out.cov[ix] = ladd(value, ob)
      for g = 0; g < c.groups.length(); g = g + 1 {
        let mut theta = lmul(
          ov,
          ladd(
            lmul(vv, value_transport[g]),
            ladd(
              lmul(li(config.qvar), lmul(parent.tangent[g][ix], qinner)),
              lmul(li(config.kvar), lmul(vv, kpart[g + 1])),
            ),
          ),
        )
        let group = c.groups[g]
        if group == node.id + "/O" {
          theta = ladd(theta, ladd(value, ob))
        }
        if group == node.id + "/V" {
          theta = ladd(theta, value)
        }
        if group == node.id + "/Q" {
          theta = ladd(
            theta,
            lmul(
              ov,
              lmul(
                ladd(lmul(li(config.qvar), parent.cov[ix]), li(config.qbias)),
                qinner,
              ),
            ),
          )
        }
        if group == node.id + "/K" {
          theta = ladd(
            theta,
            lmul(ov, lmul(li(config.kvar), lmul(vv, kpart[0]))),
          )
        }
        out.tangent[g][ix] = theta
      }
    }
  }
  out
}

///|
fn lqcell(
  c : LGCompiler,
  node : LGNode,
  parent : LGPair,
  chol : Array[LI],
  domain : Array[LI],
) -> LQCell {
  let mut mass = lint(1)
  for axis in domain {
    mass = lmul(
      mass,
      lnonnegative(lsub(lnormal_cdf(lupper(axis)), lnormal_cdf(llower(axis)))),
    )
  }
  { domain, mass, integral: lq_integrand(c, node, parent, chol, domain), }
}

///|
fn lintersect(a : LI, b : LI) -> LI {
  let lower = lmax(a.lo, b.lo)
  let upper = lmin(a.hi, b.hi)
  if @mpf.mpf_gt(lower, upper) {
    abort(
      "disjoint certified enclosures: internal formula or interval backend failure",
    )
  }
  @mpi.mpi_make(lower, upper)
}

///|
fn lgattention_refine(
  c : LGCompiler,
  node : LGNode,
  parent : LGPair,
  analytic : LGPair,
) -> LGPair {
  let analytic_precise = lgall_widths(analytic.cov, c.kernel_tolerance) &&
    lgall_widths(lgtotal(analytic), c.kernel_tolerance)
  if analytic_precise || c.quadrature_budget == 0 {
    c.quadrature_log.set(
      node.id,
      @json.Json::object(
        Map([
          ("method", @json.Json::string("analytic Gaussian moment enclosure")),
          ("cells", @json.Json::number(0)),
          ("error_is_bound", @json.Json::boolean(true)),
        ]),
      ),
    )
    return analytic
  }
  let m = parent.rows
  let chol = match lcholesky(parent.cov, m) {
    Some(value) => value
    None => {
      c.quadrature_log.set(
        node.id,
        @json.Json::object(
          Map([
            (
              "method",
              @json.Json::string(
                "analytic moment enclosure; interval Cholesky not certified positive, cubature skipped",
              ),
            ),
            ("cells", @json.Json::number(0)),
            ("error_is_bound", @json.Json::boolean(true)),
          ]),
        ),
      )
      return analytic
    }
  }
  let d = node.attention.head_dim
  let dimension = d * (2 * m + 1)
  // An analytic moment enclosure is always available. Cubature is a tightening
  // step, never a reason to replace a bound by a successive-sample difference.
  let radius = lint(6)
  let domain = Array::make(dimension, @mpi.mpi_make(lneg(radius).lo, radius.hi))
  let cells : Array[LQCell] = [lqcell(c, node, parent, chol, domain)]
  while cells.length() < c.quadrature_budget {
    let mut selected = 0
    let mut score = -1.0
    for i = 0; i < cells.length(); i = i + 1 {
      let candidate = lfloat(cells[i].mass.hi) *
        lwidth(lgmaxabs(cells[i].integral.cov))
      let mut span = 0.0
      for value in cells[i].domain {
        if lwidth(value) > span {
          span = lwidth(value)
        }
      }
      let weighted = candidate + lfloat(cells[i].mass.hi) * span
      if weighted > score {
        score = weighted
        selected = i
      }
    }
    let old = cells[selected]
    let mut split = 0
    for axis = 1; axis < dimension; axis = axis + 1 {
      if lwidth(old.domain[axis]) > lwidth(old.domain[split]) {
        split = axis
      }
    }
    let middle = @mpi.mpi_mid(old.domain[split], 96)
    let left = old.domain.copy()
    let right = old.domain.copy()
    left[split] = @mpi.mpi_make(old.domain[split].lo, middle)
    right[split] = @mpi.mpi_make(middle, old.domain[split].hi)
    cells[selected] = lqcell(c, node, parent, chol, left)
    cells.push(lqcell(c, node, parent, chol, right))
  }
  let tail_probability = lupper(
    lclamp(
      lmul(lint(2 * dimension), lnormal_cdf(lneg(radius))),
      lint(0),
      lint(1),
    ),
  )
  let tail_quadratic = lsqrt(lmul(lint(3), tail_probability))
  let config = node.attention
  let cm = lgmaxabs(parent.cov)
  let qm = ladd(lmul(li(config.qvar), cm), li(config.qbias))
  let km = lmul(li(config.kvar), cm)
  let ov = li(config.ovar)
  let vv = li(config.vvar)
  let cov_tail = lmul(
    ladd(lmul(ov, ladd(lmul(vv, cm), li(config.vbias))), li(config.obias)),
    tail_probability,
  )
  let query_tail = lmul(
    lmul(lint(4 * node.positions), lmul(ov, lmul(vv, lmul(cm, lmul(qm, km))))),
    tail_quadratic,
  )
  let key_tail = lmul(
    lmul(
      lint(4),
      lmul(ov, lmul(li(config.kvar), lmul(vv, lmul(lsquare(cm), qm)))),
    ),
    tail_quadratic,
  )
  let out = lgzero(m, m, c.groups.length())
  for ix = 0; ix < m * m; ix = ix + 1 {
    for cell in cells {
      out.cov[ix] = ladd(out.cov[ix], lmul(cell.mass, cell.integral.cov[ix]))
    }
    out.cov[ix] = lintersect(analytic.cov[ix], lball(out.cov[ix], cov_tail))
    for g = 0; g < c.groups.length(); g = g + 1 {
      for cell in cells {
        out.tangent[g][ix] = ladd(
          out.tangent[g][ix],
          lmul(cell.mass, cell.integral.tangent[g][ix]),
        )
      }
      let hm = lgmaxabs(parent.tangent[g])
      let mut tail = ladd(
        lmul(ov, lmul(vv, lmul(hm, tail_probability))),
        lmul(
          tail_quadratic,
          ladd(
            lmul(
              lint(4 * node.positions),
              lmul(ov, lmul(li(config.qvar), lmul(hm, lmul(vv, lmul(cm, km))))),
            ),
            lmul(
              lint(4),
              lmul(ov, lmul(li(config.kvar), lmul(vv, lmul(hm, lmul(cm, qm))))),
            ),
          ),
        ),
      )
      let group = c.groups[g]
      if group == node.id + "/O" || group == node.id + "/V" {
        tail = ladd(tail, cov_tail)
      }
      if group == node.id + "/Q" {
        tail = ladd(tail, query_tail)
      }
      if group == node.id + "/K" {
        tail = ladd(tail, key_tail)
      }
      out.tangent[g][ix] = lintersect(
        analytic.tangent[g][ix],
        lball(out.tangent[g][ix], tail),
      )
    }
  }
  c.quadrature_log.set(
    node.id,
    @json.Json::object(
      Map([
        (
          "method",
          @json.Json::string(
            "adaptive Gaussian box integration intersected with analytic moment enclosure",
          ),
        ),
        ("cells", @json.Json::number(Double::from_int(cells.length()))),
        (
          "standard_normal_dimension",
          @json.Json::number(Double::from_int(dimension)),
        ),
        ("tail_probability_upper", lj(tail_probability)),
        ("error_is_bound", @json.Json::boolean(true)),
      ]),
    ),
  )
  out
}
