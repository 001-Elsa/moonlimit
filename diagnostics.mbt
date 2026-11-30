///|
pub fn max_asymmetry(matrix : Array[Double], n : Int32) -> Double {
  let mut delta = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let x = absd(matrix[i * n + j] - matrix[j * n + i])
      if x > delta {
        delta = x
      }
    }
  }
  delta
}

///|
pub fn eigen_decomposition_residual(
  matrix : Array[Double],
  n : Int32,
) -> Double {
  let (values, vectors) = sym_eigen(matrix, n)
  let mut error = 0.0
  for i = 0; i < n; i = i + 1 {
    for k = 0; k < n; k = k + 1 {
      let mut left = 0.0
      for j = 0; j < n; j = j + 1 {
        left = left + matrix[i * n + j] * vectors[j * n + k]
      }
      let residual = absd(left - values[k] * vectors[i * n + k])
      if residual > error {
        error = residual
      }
    }
  }
  error
}

///|
fn squared_mean_derivative(
  values : Array[Double],
  ntk : Array[Double],
  train_count : Int32,
  labels : Array[Double],
) -> Array[Double] {
  let size = values.length()
  let out = Array::make(size, 0.0)
  for i = 0; i < size; i = i + 1 {
    for j = 0; j < train_count; j = j + 1 {
      out[i] = out[i] - ntk[i * size + j] * (values[j] - labels[j])
    }
  }
  out
}

///|
fn squared_mean_trajectory(
  s : KernelState,
  train_count : Int32,
  labels : Array[Double],
  time : Double,
  steps : Int32,
) -> Array[Double] {
  let size = s.n
  let state = Array::make(size, 0.0)
  let dt = time / Double::from_int(steps)
  for step_index = 0; step_index < steps; step_index = step_index + 1 {
    let k1 = squared_mean_derivative(state, s.ntk, train_count, labels)
    let v2 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      v2[i] = state[i] + dt * k1[i] / 2.0
    }
    let k2 = squared_mean_derivative(v2, s.ntk, train_count, labels)
    let v3 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      v3[i] = state[i] + dt * k2[i] / 2.0
    }
    let k3 = squared_mean_derivative(v3, s.ntk, train_count, labels)
    let v4 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      v4[i] = state[i] + dt * k3[i]
    }
    let k4 = squared_mean_derivative(v4, s.ntk, train_count, labels)
    for i = 0; i < size; i = i + 1 {
      state[i] = state[i] +
        dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0
    }
  }
  state
}

///|
pub fn squared_flow_ode_delta(
  s : KernelState,
  train_count : Int32,
  labels : Array[Double],
  flow : FlowResult,
) -> Double {
  let mut delta = 0.0
  for point in flow.points {
    let numerical = squared_mean_trajectory(
      s,
      train_count,
      labels,
      point.time,
      1024,
    )
    for i = 0; i < s.n; i = i + 1 {
      let analytic = if i < train_count {
        point.train_mean[i]
      } else {
        point.test_mean[i - train_count]
      }
      let error = absd(numerical[i] - analytic)
      if error > delta {
        delta = error
      }
    }
  }
  delta
}
