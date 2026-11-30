///|
fn mask_allows(config : AttentionSpec, query : Int32, key : Int32) -> Bool {
  if config.mask.is_empty() {
    true
  } else {
    config.mask[query][key]
  }
}

///|
fn integrate_masked_attention(
  state : KernelState,
  config : AttentionSpec,
  points : Int32,
) -> KernelState {
  let m = state.n * state.t
  let d = config.head_dim
  let out = KernelState::new(state.n, state.t)
  let l = psd_cholesky(state)
  let qscale = Double::sqrt(config.qvar)
  let kscale = Double::sqrt(config.kvar)
  let qbscale = Double::sqrt(config.qbias)
  let kbscale = Double::sqrt(config.kbias)
  let head_scale = 1.0 / Double::sqrt(Double::from_int(d))
  for sample = 1; sample <= points; sample = sample + 1 {
    let q = Array::make(d * m, 0.0)
    let k = Array::make(d * m, 0.0)
    for head_axis = 0; head_axis < d; head_axis = head_axis + 1 {
      let qbase = head_axis * (m + 1)
      let kbase = d * (m + 1) + head_axis * (m + 1)
      let qb = qbscale * normal_coordinate(sample, qbase + m)
      let kb = kbscale * normal_coordinate(sample, kbase + m)
      for i = 0; i < m; i = i + 1 {
        q[head_axis * m + i] = qb
        k[head_axis * m + i] = kb
        for j = 0; j <= i; j = j + 1 {
          q[head_axis * m + i] = q[head_axis * m + i] +
            qscale * l[i * m + j] * normal_coordinate(sample, qbase + j)
          k[head_axis * m + i] = k[head_axis * m + i] +
            kscale * l[i * m + j] * normal_coordinate(sample, kbase + j)
        }
      }
    }
    let a = Array::make(m * m, 0.0)
    let bqs : Array[Array[Double]] = []
    let bks : Array[Array[Double]] = []
    for axis = 0; axis < d; axis = axis + 1 {
      bqs.push(Array::make(m * m, 0.0))
      bks.push(Array::make(m * m * m, 0.0))
    }
    for u = 0; u < m; u = u + 1 {
      let base = u / state.t * state.t
      let query_position = u % state.t
      let mut top = -1.0e300
      for x = 0; x < state.t; x = x + 1 {
        if mask_allows(config, query_position, x) {
          let mut score = 0.0
          for axis = 0; axis < d; axis = axis + 1 {
            score = score + q[axis * m + u] * k[axis * m + base + x]
          }
          score = score * head_scale
          if score > top {
            top = score
          }
        }
      }
      let mut denominator = 0.0
      for x = 0; x < state.t; x = x + 1 {
        if mask_allows(config, query_position, x) {
          let i = base + x
          let mut score = 0.0
          for axis = 0; axis < d; axis = axis + 1 {
            score = score + q[axis * m + u] * k[axis * m + i]
          }
          let e = @math.exp(score * head_scale - top)
          a[u * m + i] = e
          denominator = denominator + e
        }
      }
      for x = 0; x < state.t; x = x + 1 {
        let i = base + x
        a[u * m + i] = a[u * m + i] / denominator
      }
      for axis = 0; axis < d; axis = axis + 1 {
        let bq = bqs[axis]
        let bk = bks[axis]
        let mut mean_key = 0.0
        for x = 0; x < state.t; x = x + 1 {
          let i = base + x
          mean_key = mean_key + a[u * m + i] * k[axis * m + i]
        }
        for x = 0; x < state.t; x = x + 1 {
          let i = base + x
          bq[u * m + i] = a[u * m + i] *
            (k[axis * m + i] - mean_key) *
            head_scale
          for y = 0; y < state.t; y = y + 1 {
            let j = base + y
            let delta = if i == j { 1.0 } else { 0.0 }
            bk[(u * m + j) * m + i] = q[axis * m + u] *
              head_scale *
              a[u * m + j] *
              (delta - a[u * m + i])
          }
        }
      }
    }
    for u = 0; u < m; u = u + 1 {
      for v = u; v < m; v = v + 1 {
        let value_cov = config.vvar * weighted(state, a, a, state.cov, u, v) +
          config.vbias
        let value_transport = config.vvar *
          weighted(state, a, a, state.ntk, u, v)
        let mut query_param = 0.0
        let mut query_transport = 0.0
        let mut key_param = 0.0
        let mut key_transport = 0.0
        for axis = 0; axis < d; axis = axis + 1 {
          let query_inner = config.vvar *
            weighted(state, bqs[axis], bqs[axis], state.cov, u, v)
          query_param = query_param +
            (config.qvar * at(state, state.cov, u, v) + config.qbias) *
            query_inner
          query_transport = query_transport +
            config.qvar * at(state, state.ntk, u, v) * query_inner
          key_param = key_param +
            config.kvar *
            config.vvar *
            key_weighted(state, bks[axis], u, v, state.cov)
          key_transport = key_transport +
            config.kvar *
            config.vvar *
            key_weighted(state, bks[axis], u, v, state.ntk)
        }
        let ix = u * m + v
        out.cov[ix] = out.cov[ix] + config.ovar * value_cov + config.obias
        out.ntk[ix] = out.ntk[ix] +
          config.ovar *
          (
            2.0 * value_cov +
            value_transport +
            query_param +
            query_transport +
            key_param +
            key_transport
          ) +
          config.obias
      }
    }
  }
  let factor = 1.0 / Double::from_int(points)
  for u = 0; u < m; u = u + 1 {
    for v = u; v < m; v = v + 1 {
      let ix = u * m + v
      out.cov[ix] = out.cov[ix] * factor
      out.ntk[ix] = out.ntk[ix] * factor
      if u != v {
        out.cov[v * m + u] = out.cov[ix]
        out.ntk[v * m + u] = out.ntk[ix]
      }
    }
  }
  out
}

///|
pub fn masked_attention(
  state : KernelState,
  config : AttentionSpec,
  tolerance : Double,
  max_points : Int32,
) -> AttentionResult {
  let mut points = 128
  let mut previous = integrate_masked_attention(state, config, points)
  let mut delta = 1.0e300
  while points * 2 <= max_points {
    points = points * 2
    let next = integrate_masked_attention(state, config, points)
    delta = 0.0
    for i = 0; i < next.cov.length(); i = i + 1 {
      let c = absd(next.cov[i] - previous.cov[i])
      let h = absd(next.ntk[i] - previous.ntk[i])
      if c > delta {
        delta = c
      }
      if h > delta {
        delta = h
      }
    }
    previous = next
    if delta <= tolerance {
      break
    }
  }
  {
    state: previous,
    error_estimate: delta,
    points,
    converged: delta <= tolerance,
  }
}
