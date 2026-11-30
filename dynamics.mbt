///|
pub struct FlowPoint {
  time : Double
  train_mean : Array[Double]
  train_variance : Array[Double]
  train_loss : Array[Double]
  test_mean : Array[Double]
  test_variance : Array[Double]
}

///|
pub struct FlowResult {
  points : Array[FlowPoint]
  eigenvalues : Array[Double]
  min_raw_variance : Double
}

///|
fn sym_eigen(a0 : Array[Double], n : Int32) -> (Array[Double], Array[Double]) {
  let a = a0.copy()
  let v = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    v[i * n + i] = 1.0
  }
  for _step = 0; _step < 50 * n * n; _step = _step + 1 {
    let mut p = 0
    let mut q = 0
    let mut largest = 0.0
    for i = 0; i < n; i = i + 1 {
      for j = i + 1; j < n; j = j + 1 {
        let x = absd(a[i * n + j])
        if x > largest {
          largest = x
          p = i
          q = j
        }
      }
    }
    if largest < 1.0e-12 {
      break
    }
    let apq = a[p * n + q]
    let tau = (a[q * n + q] - a[p * n + p]) / (2.0 * apq)
    let sign = if tau >= 0.0 { 1.0 } else { -1.0 }
    let t = sign / (absd(tau) + Double::sqrt(1.0 + tau * tau))
    let c = 1.0 / Double::sqrt(1.0 + t * t)
    let s = t * c
    let app = a[p * n + p]
    let aqq = a[q * n + q]
    a[p * n + p] = app - t * apq
    a[q * n + q] = aqq + t * apq
    a[p * n + q] = 0.0
    a[q * n + p] = 0.0
    for k = 0; k < n; k = k + 1 {
      if k != p && k != q {
        let x = a[k * n + p]
        let y = a[k * n + q]
        a[k * n + p] = c * x - s * y
        a[p * n + k] = a[k * n + p]
        a[k * n + q] = s * x + c * y
        a[q * n + k] = a[k * n + q]
      }
      let x = v[k * n + p]
      let y = v[k * n + q]
      v[k * n + p] = c * x - s * y
      v[k * n + q] = s * x + c * y
    }
  }
  let vals = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    vals[i] = a[i * n + i]
  }
  (vals, v)
}

///|
fn spectral_matrix(
  vals : Array[Double],
  vecs : Array[Double],
  n : Int32,
  time : Double,
  integral : Bool,
) -> Array[Double] {
  let out = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut v = 0.0
      for k = 0; k < n; k = k + 1 {
        let lam = if vals[k] > 0.0 { vals[k] } else { 0.0 }
        let e = @math.exp(-lam * time)
        let factor = if integral {
          if lam < 1.0e-12 {
            time
          } else {
            -@math.expm1(-lam * time) / lam
          }
        } else {
          e
        }
        v = v + vecs[i * n + k] * factor * vecs[j * n + k]
      }
      out[i * n + j] = v
    }
  }
  out
}

///|
pub fn gradient_flow(
  s : KernelState,
  train_count : Int32,
  labels : Array[Double],
  times : Array[Double],
) -> FlowResult {
  let n = train_count
  let k = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      k[i * n + j] = s.ntk[i * s.n + j]
    }
  }
  let (vals, vecs) = sym_eigen(k, n)
  let points : Array[FlowPoint] = []
  let mut min_raw_variance = 1.0e300
  for time in times {
    let e = spectral_matrix(vals, vecs, n, time, false)
    let g = spectral_matrix(vals, vecs, n, time, true)
    let train_mean = Array::make(n, 0.0)
    let train_variance = Array::make(n, 0.0)
    let train_loss = Array::make(n, 0.0)
    let test_count = s.n - n
    let test_mean = Array::make(test_count, 0.0)
    let test_variance = Array::make(test_count, 0.0)
    for i = 0; i < n; i = i + 1 {
      let mut v = labels[i]
      for j = 0; j < n; j = j + 1 {
        v = v - e[i * n + j] * labels[j]
      }
      train_mean[i] = v
      let mut variance = 0.0
      for j = 0; j < n; j = j + 1 {
        for h = 0; h < n; h = h + 1 {
          variance = variance + e[i * n + j] * s.cov[j * s.n + h] * e[i * n + h]
        }
      }
      train_variance[i] = variance
      train_loss[i] = (variance + (v - labels[i]) * (v - labels[i])) / 2.0
      if variance < min_raw_variance {
        min_raw_variance = variance
      }
    }
    for x = 0; x < test_count; x = x + 1 {
      let test_index = n + x
      let coeff = Array::make(n, 0.0)
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          coeff[i] = coeff[i] + s.ntk[test_index * s.n + j] * g[j * n + i]
        }
      }
      let mut mean = 0.0
      let mut variance = s.cov[test_index * s.n + test_index]
      for i = 0; i < n; i = i + 1 {
        mean = mean + coeff[i] * labels[i]
        variance = variance - 2.0 * coeff[i] * s.cov[test_index * s.n + i]
        for j = 0; j < n; j = j + 1 {
          variance = variance + coeff[i] * s.cov[i * s.n + j] * coeff[j]
        }
      }
      test_mean[x] = mean
      if variance < min_raw_variance {
        min_raw_variance = variance
      }
      test_variance[x] = if variance > 0.0 { variance } else { 0.0 }
    }
    points.push({
      time,
      train_mean,
      train_variance,
      train_loss,
      test_mean,
      test_variance,
    })
  }
  { points, eigenvalues: vals, min_raw_variance, }
}

///|
pub fn min_eigenvalue(matrix : Array[Double], n : Int32) -> Double {
  let (vals, _) = sym_eigen(matrix, n)
  let mut v = vals[0]
  for x in vals {
    if x < v {
      v = x
    }
  }
  v
}
