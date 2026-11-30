///|
pub struct KernelState {
  n : Int32
  t : Int32
  cov : Array[Double]
  ntk : Array[Double]
}

///|
pub fn KernelState::new(n : Int32, t : Int32) -> KernelState {
  let m = n * t
  { n, t, cov: Array::make(m * m, 0.0), ntk: Array::make(m * m, 0.0), }
}

///|
fn idx(s : KernelState, a : Int32, p : Int32) -> Int32 {
  a * s.t + p
}

///|
fn at(s : KernelState, x : Array[Double], i : Int32, j : Int32) -> Double {
  x[i * s.n * s.t + j]
}

///|
fn put(
  s : KernelState,
  x : Array[Double],
  i : Int32,
  j : Int32,
  value : Double,
) -> Unit {
  x[i * s.n * s.t + j] = value
}

///|
pub fn input_kernel(samples : Array[Array[Array[Double]]]) -> KernelState {
  let n = samples.length()
  let t = samples[0].length()
  let d = samples[0][0].length()
  let s = KernelState::new(n, t)
  for a = 0; a < n; a = a + 1 {
    for p = 0; p < t; p = p + 1 {
      for b = 0; b < n; b = b + 1 {
        for q = 0; q < t; q = q + 1 {
          let mut v = 0.0
          for c = 0; c < d; c = c + 1 {
            v = v + samples[a][p][c] * samples[b][q][c]
          }
          put(s, s.cov, idx(s, a, p), idx(s, b, q), v / Double::from_int(d))
        }
      }
    }
  }
  s
}

///|
pub fn conv1d(
  s : KernelState,
  radius : Int32,
  wvar : Double,
  bvar : Double,
) -> KernelState {
  let out = KernelState::new(s.n, s.t)
  let width = 2 * radius + 1
  for a = 0; a < s.n; a = a + 1 {
    for p = 0; p < s.t; p = p + 1 {
      for b = 0; b < s.n; b = b + 1 {
        for q = 0; q < s.t; q = q + 1 {
          let mut c = 0.0
          let mut h = 0.0
          for r = -radius; r <= radius; r = r + 1 {
            let pp = (p + r + s.t) % s.t
            let qq = (q + r + s.t) % s.t
            let i = idx(s, a, pp)
            let j = idx(s, b, qq)
            c = c + at(s, s.cov, i, j)
            h = h + at(s, s.ntk, i, j)
          }
          let i = idx(s, a, p)
          let j = idx(s, b, q)
          let v = wvar * c / Double::from_int(width) + bvar
          put(out, out.cov, i, j, v)
          put(out, out.ntk, i, j, v + wvar * h / Double::from_int(width))
        }
      }
    }
  }
  out
}

///|
pub fn relu(s : KernelState) -> KernelState {
  let out = KernelState::new(s.n, s.t)
  let m = s.n * s.t
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < m; j = j + 1 {
      let qi = at(s, s.cov, i, i)
      let qj = at(s, s.cov, j, j)
      let denom = Double::sqrt(qi * qj)
      if denom > 0.0 {
        let mut rho = at(s, s.cov, i, j) / denom
        if rho > 1.0 {
          rho = 1.0
        }
        if rho < -1.0 {
          rho = -1.0
        }
        let theta = @math.acos(rho)
        let v = denom *
          (@math.sin(theta) + (@math.PI - theta) * rho) /
          (2.0 * @math.PI)
        let dot = (@math.PI - theta) / (2.0 * @math.PI)
        put(out, out.cov, i, j, v)
        put(out, out.ntk, i, j, dot * at(s, s.ntk, i, j))
      }
    }
  }
  out
}

///|
pub fn residual(
  s : KernelState,
  radius : Int32,
  wvar1 : Double,
  bvar1 : Double,
  wvar2 : Double,
  alpha : Double,
) -> KernelState {
  let branch = conv1d(relu(conv1d(s, radius, wvar1, bvar1)), radius, wvar2, 0.0)
  let out = KernelState::new(s.n, s.t)
  let scale = 1.0 / (1.0 + alpha * alpha)
  for i = 0; i < s.cov.length(); i = i + 1 {
    out.cov[i] = (s.cov[i] + alpha * alpha * branch.cov[i]) * scale
    out.ntk[i] = (s.ntk[i] + alpha * alpha * branch.ntk[i]) * scale
  }
  out
}

///|
pub fn mean_pool(s : KernelState) -> KernelState {
  let out = KernelState::new(s.n, 1)
  let denom = Double::from_int(s.t * s.t)
  for a = 0; a < s.n; a = a + 1 {
    for b = 0; b < s.n; b = b + 1 {
      let mut c = 0.0
      let mut h = 0.0
      for p = 0; p < s.t; p = p + 1 {
        for q = 0; q < s.t; q = q + 1 {
          let i = idx(s, a, p)
          let j = idx(s, b, q)
          c = c + at(s, s.cov, i, j)
          h = h + at(s, s.ntk, i, j)
        }
      }
      put(out, out.cov, a, b, c / denom)
      put(out, out.ntk, a, b, h / denom)
    }
  }
  out
}

///|
pub fn readout(s : KernelState, wvar : Double, bvar : Double) -> KernelState {
  conv1d(s, 0, wvar, bvar)
}
