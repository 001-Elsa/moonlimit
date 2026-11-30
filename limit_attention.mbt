///|
fn lgmaxabs(values : Array[LI]) -> LI {
  let mut top = @mpf.fzero
  for value in values {
    top = lmax(top, labs(value).hi)
  }
  @mpi.mpi_from_mpf(top)
}

///|
fn lguniform(config : AttentionSpec, t : Int32) -> Array[LI] {
  let out = Array::make(t * t, lint(0))
  for p = 0; p < t; p = p + 1 {
    let mut keys = 0
    for i = 0; i < t; i = i + 1 {
      if mask_allows(config, p, i) {
        keys = keys + 1
      }
    }
    for i = 0; i < t; i = i + 1 {
      if mask_allows(config, p, i) {
        out[p * t + i] = ldiv(lint(1), lint(keys))
      }
    }
  }
  out
}

///|
fn lgweighted(
  values : Array[LI],
  a : Array[LI],
  n : Int32,
  t : Int32,
  u : Int32,
  v : Int32,
) -> LI {
  let mut sum = lint(0)
  let size = n * t
  for i = 0; i < t; i = i + 1 {
    for j = 0; j < t; j = j + 1 {
      let index = (u / t * t + i) * size + v / t * t + j
      sum = ladd(
        sum,
        lmul(lmul(a[u % t * t + i], a[v % t * t + j]), values[index]),
      )
    }
  }
  sum
}

///|
/// Deterministic Gaussian moment enclosure, valid in every fixed head dimension.
/// Softmax is 2-Lipschitz from logits in infinity norm to weights in one norm.
/// E||A-A0||_1 <= min(2,2 sqrt(T Qmax Kmax)). Gaussian Q/K independence
/// and fourth moments bound the query/key Jacobian contractions. See MATH.md.
fn lgattention(c : LGCompiler, node : LGNode, parent : LGPair) -> LGPair {
  let t = node.positions
  let size = c.n * t
  let config = node.attention
  let mut singleton_rows = true
  for p = 0; p < t; p = p + 1 {
    let mut keys = 0
    for i = 0; i < t; i = i + 1 {
      if mask_allows(config, p, i) {
        keys = keys + 1
      }
    }
    if keys != 1 {
      singleton_rows = false
    }
  }
  let exact_weights = c.homogeneous ||
    singleton_rows ||
    (config.qvar == 0.0 && config.qbias == 0.0) ||
    config.kvar == 0.0
  let a = lguniform(config, t)
  let qv = li(config.qvar)
  let kv = li(config.kvar)
  let vv = if c.homogeneous {
    lmul(li(config.vvar), node.wvar)
  } else {
    li(config.vvar)
  }
  let ov = if c.homogeneous {
    lmul(li(config.ovar), node.wvar)
  } else {
    li(config.ovar)
  }
  let vb = li(config.vbias)
  let ob = li(config.obias)
  let cmax = lgmaxabs(parent.cov)
  let qmax = ladd(lmul(qv, cmax), li(config.qbias))
  // A shared key bias cancels exactly and need not enlarge the envelope.
  let kmax = lmul(kv, cmax)
  let weight_error = if exact_weights {
    lint(0)
  } else {
    lupper(
      lclamp(
        lmul(lint(4), lsqrt(lmul(lint(t), lmul(qmax, kmax)))),
        lint(0),
        lint(2),
      ),
    )
  }
  let q_parameter = if exact_weights {
    lint(0)
  } else {
    lmul(lint(4 * t), lmul(ov, lmul(vv, lmul(cmax, lmul(qmax, kmax)))))
  }
  let k_parameter = if exact_weights {
    lint(0)
  } else {
    lmul(lint(4), lmul(ov, lmul(kv, lmul(vv, lmul(lsquare(cmax), qmax)))))
  }
  let out = lgzero(size, size, c.groups.length())
  for u = 0; u < size; u = u + 1 {
    for v = 0; v < size; v = v + 1 {
      let index = u * size + v
      let uniform = lgweighted(parent.cov, a, c.n, t, u, v)
      let value = lmul(ov, ladd(lmul(vv, uniform), vb))
      let value_error = lmul(ov, lmul(vv, lmul(cmax, weight_error)))
      out.cov[index] = lball(ladd(value, ob), value_error)
      if u == v {
        out.cov[index] = lnonnegative(out.cov[index])
      }
      for g = 0; g < c.groups.length(); g = g + 1 {
        let name = c.groups[g]
        let theta = parent.tangent[g]
        let hmax = lgmaxabs(theta)
        let transported = lmul(ov, lmul(vv, lgweighted(theta, a, c.n, t, u, v)))
        let value_transport_error = lmul(ov, lmul(vv, lmul(hmax, weight_error)))
        let query_transport = if exact_weights {
          lint(0)
        } else {
          lmul(
            lint(4 * t),
            lmul(ov, lmul(qv, lmul(hmax, lmul(vv, lmul(cmax, kmax))))),
          )
        }
        let key_transport = if exact_weights {
          lint(0)
        } else {
          lmul(
            lint(4),
            lmul(ov, lmul(kv, lmul(vv, lmul(hmax, lmul(cmax, qmax))))),
          )
        }
        let mut contribution = lball(
          transported,
          ladd(value_transport_error, ladd(query_transport, key_transport)),
        )
        if name == node.id + "/O" {
          contribution = ladd(contribution, lball(ladd(value, ob), value_error))
        } else if name == node.id + "/V" {
          contribution = ladd(contribution, lball(value, value_error))
        } else if name == node.id + "/Q" {
          contribution = ladd(contribution, lball(lint(0), q_parameter))
        } else if name == node.id + "/K" {
          contribution = ladd(contribution, lball(lint(0), k_parameter))
        }
        out.tangent[g][index] = if u == v {
          lnonnegative(contribution)
        } else {
          contribution
        }
      }
    }
  }
  if !c.homogeneous {
    return lgattention_refine(c, node, parent, out)
  }
  out
}
