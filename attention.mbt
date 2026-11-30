///|
pub struct AttentionResult {
  state : KernelState
  error_estimate : Double
  points : Int32
  converged : Bool
}

///|
pub struct AttentionSpec {
  qvar : Double
  kvar : Double
  vvar : Double
  ovar : Double
  qbias : Double
  kbias : Double
  vbias : Double
  obias : Double
  head_dim : Int32
  mask : Array[Array[Bool]]
}

///|
fn absd(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
fn radical_inverse(index : Int32, base : Int32) -> Double {
  let mut x = index
  let mut factor = 1.0 / Double::from_int(base)
  let mut out = 0.0
  while x > 0 {
    out = out + factor * Double::from_int(x % base)
    x = x / base
    factor = factor / Double::from_int(base)
  }
  out
}

///|
fn nth_prime(index : Int32) -> Int32 {
  let mut found = -1
  let mut candidate = 1
  while found < index {
    candidate = candidate + 1
    let mut prime = true
    let mut divisor = 2
    while divisor * divisor <= candidate {
      if candidate % divisor == 0 {
        prime = false
        break
      }
      divisor = divisor + 1
    }
    if prime {
      found = found + 1
    }
  }
  candidate
}

///|
fn normal_coordinate(index : Int32, dimension : Int32) -> Double {
  let u = radical_inverse(index, nth_prime(2 * dimension))
  let v = radical_inverse(index, nth_prime(2 * dimension + 1))
  Double::sqrt(-2.0 * @math.ln(u)) * @math.cos(2.0 * @math.PI * v)
}

///|
fn psd_cholesky(s : KernelState) -> Array[Double] {
  let m = s.n * s.t
  let l = Array::make(m * m, 0.0)
  for i = 0; i < m; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut v = at(s, s.cov, i, j)
      for k = 0; k < j; k = k + 1 {
        v = v - l[i * m + k] * l[j * m + k]
      }
      if i == j {
        if v > 0.0 {
          l[i * m + j] = Double::sqrt(v)
        }
      } else if l[j * m + j] > 1.0e-14 {
        l[i * m + j] = v / l[j * m + j]
      }
    }
  }
  l
}

///|
fn weighted(
  s : KernelState,
  left : Array[Double],
  right : Array[Double],
  kernel : Array[Double],
  u : Int32,
  v : Int32,
) -> Double {
  let m = s.n * s.t
  let mut out = 0.0
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < m; j = j + 1 {
      out = out + left[u * m + i] * right[v * m + j] * at(s, kernel, i, j)
    }
  }
  out
}

///|
fn key_weighted(
  s : KernelState,
  bk : Array[Double],
  u : Int32,
  v : Int32,
  outer : Array[Double],
) -> Double {
  let m = s.n * s.t
  let mut out = 0.0
  for j = 0; j < m; j = j + 1 {
    for l = 0; l < m; l = l + 1 {
      let mut inner = 0.0
      for i = 0; i < m; i = i + 1 {
        for h = 0; h < m; h = h + 1 {
          inner = inner +
            bk[(u * m + j) * m + i] *
            bk[(v * m + l) * m + h] *
            at(s, s.cov, i, h)
        }
      }
      out = out + at(s, outer, j, l) * inner
    }
  }
  out
}

///|
fn attention_integrate(
  s : KernelState,
  qvar : Double,
  kvar : Double,
  vvar : Double,
  points : Int32,
) -> KernelState {
  let m = s.n * s.t
  let out = KernelState::new(s.n, s.t)
  let l = psd_cholesky(s)
  let qs = Double::sqrt(qvar)
  let ks = Double::sqrt(kvar)
  for sample = 1; sample <= points; sample = sample + 1 {
    let q = Array::make(m, 0.0)
    let k = Array::make(m, 0.0)
    for i = 0; i < m; i = i + 1 {
      for j = 0; j <= i; j = j + 1 {
        q[i] = q[i] + qs * l[i * m + j] * normal_coordinate(sample, j)
        k[i] = k[i] + ks * l[i * m + j] * normal_coordinate(sample, m + j)
      }
    }
    let a = Array::make(m * m, 0.0)
    let bq = Array::make(m * m, 0.0)
    let bk = Array::make(m * m * m, 0.0)
    for u = 0; u < m; u = u + 1 {
      let base = u / s.t * s.t
      let mut top = -1.0e300
      for x = 0; x < s.t; x = x + 1 {
        let score = q[u] * k[base + x]
        if score > top {
          top = score
        }
      }
      let mut den = 0.0
      for x = 0; x < s.t; x = x + 1 {
        let i = base + x
        let e = @math.exp(q[u] * k[i] - top)
        a[u * m + i] = e
        den = den + e
      }
      let mut mean_k = 0.0
      for x = 0; x < s.t; x = x + 1 {
        let i = base + x
        a[u * m + i] = a[u * m + i] / den
        mean_k = mean_k + a[u * m + i] * k[i]
      }
      for x = 0; x < s.t; x = x + 1 {
        let i = base + x
        bq[u * m + i] = a[u * m + i] * (k[i] - mean_k)
        for y = 0; y < s.t; y = y + 1 {
          let j = base + y
          let delta = if i == j { 1.0 } else { 0.0 }
          bk[(u * m + j) * m + i] = q[u] * a[u * m + j] * (delta - a[u * m + i])
        }
      }
    }
    for u = 0; u < m; u = u + 1 {
      for v = u; v < m; v = v + 1 {
        let value_c = vvar * weighted(s, a, a, s.cov, u, v)
        let value_h = vvar * weighted(s, a, a, s.ntk, u, v)
        let query_inner = vvar * weighted(s, bq, bq, s.cov, u, v)
        let query_param = qvar * at(s, s.cov, u, v) * query_inner
        let query_transport = qvar * at(s, s.ntk, u, v) * query_inner
        let key_param = kvar * vvar * key_weighted(s, bk, u, v, s.cov)
        let key_transport = kvar * vvar * key_weighted(s, bk, u, v, s.ntk)
        let h = 2.0 * value_c +
          value_h +
          query_param +
          query_transport +
          key_param +
          key_transport
        let ix = u * m + v
        out.cov[ix] = out.cov[ix] + value_c
        out.ntk[ix] = out.ntk[ix] + h
      }
    }
  }
  let scale = 1.0 / Double::from_int(points)
  for u = 0; u < m; u = u + 1 {
    for v = u; v < m; v = v + 1 {
      let ix = u * m + v
      out.cov[ix] = out.cov[ix] * scale
      out.ntk[ix] = out.ntk[ix] * scale
      if u != v {
        out.cov[v * m + u] = out.cov[ix]
        out.ntk[v * m + u] = out.ntk[ix]
      }
    }
  }
  out
}

///|
pub fn attention(
  s : KernelState,
  qvar : Double,
  kvar : Double,
  vvar : Double,
  tolerance : Double,
  max_points : Int32,
) -> AttentionResult {
  let mut points = 128
  let mut old = attention_integrate(s, qvar, kvar, vvar, points)
  let mut err = 1.0e300
  while points * 2 <= max_points {
    points = points * 2
    let next = attention_integrate(s, qvar, kvar, vvar, points)
    err = 0.0
    for i = 0; i < next.cov.length(); i = i + 1 {
      let dc = absd(next.cov[i] - old.cov[i])
      let dh = absd(next.ntk[i] - old.ntk[i])
      if dc > err {
        err = dc
      }
      if dh > err {
        err = dh
      }
    }
    old = next
    if err <= tolerance {
      break
    }
  }
  { state: old, error_estimate: err, points, converged: err <= tolerance, }
}

///|
pub fn attention_with_outvar(
  s : KernelState,
  qvar : Double,
  kvar : Double,
  vvar : Double,
  ovar : Double,
  tolerance : Double,
  max_points : Int32,
) -> AttentionResult {
  let factor = if ovar > 1.0 { ovar } else { 1.0 }
  let base = attention(s, qvar, kvar, vvar, tolerance / factor, max_points)
  let state = base.state
  for i = 0; i < state.cov.length(); i = i + 1 {
    state.cov[i] = state.cov[i] * ovar
    state.ntk[i] = state.ntk[i] * ovar
  }
  let err = base.error_estimate * ovar
  {
    state,
    error_estimate: err,
    points: base.points,
    converged: err <= tolerance,
  }
}
