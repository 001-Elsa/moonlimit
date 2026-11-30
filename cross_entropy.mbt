///|
pub struct CrossEntropyResult {
  flow : FlowResult
  ode_step_delta : Double
  quadrature_delta : Double
  ode_steps : Int32
  quadrature_points : Int32
  converged_heuristically : Bool
}

///|
fn logistic(x : Double) -> Double {
  if x >= 0.0 {
    1.0 / (1.0 + @math.exp(-x))
  } else {
    let e = @math.exp(x)
    e / (1.0 + e)
  }
}

///|
fn binary_log_loss(logit : Double, label : Double) -> Double {
  let positive = if logit > 0.0 { logit } else { 0.0 }
  positive + @math.ln(1.0 + @math.exp(-absd(logit))) - label * logit
}

///|
fn cross_entropy_derivative(
  logits : Array[Double],
  ntk : Array[Double],
  train_count : Int32,
  labels : Array[Double],
) -> Array[Double] {
  let count = logits.length()
  let out = Array::make(count, 0.0)
  for i = 0; i < count; i = i + 1 {
    for j = 0; j < train_count; j = j + 1 {
      out[i] = out[i] - ntk[i * count + j] * (logistic(logits[j]) - labels[j])
    }
  }
  out
}

///|
fn cross_entropy_trajectory(
  initial : Array[Double],
  ntk : Array[Double],
  train_count : Int32,
  labels : Array[Double],
  time : Double,
  steps : Int32,
) -> Array[Double] {
  let state = initial.copy()
  let size = state.length()
  let dt = time / Double::from_int(steps)
  for step_index = 0; step_index < steps; step_index = step_index + 1 {
    let k1 = cross_entropy_derivative(state, ntk, train_count, labels)
    let s2 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      s2[i] = state[i] + dt * k1[i] / 2.0
    }
    let k2 = cross_entropy_derivative(s2, ntk, train_count, labels)
    let s3 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      s3[i] = state[i] + dt * k2[i] / 2.0
    }
    let k3 = cross_entropy_derivative(s3, ntk, train_count, labels)
    let s4 = Array::make(size, 0.0)
    for i = 0; i < size; i = i + 1 {
      s4[i] = state[i] + dt * k3[i]
    }
    let k4 = cross_entropy_derivative(s4, ntk, train_count, labels)
    for i = 0; i < size; i = i + 1 {
      state[i] = state[i] +
        dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0
    }
  }
  state
}

///|
fn cross_entropy_ensemble(
  s : KernelState,
  train_count : Int32,
  labels : Array[Double],
  times : Array[Double],
  sample_count : Int32,
  steps : Int32,
) -> FlowResult {
  let size = s.n
  let chol = psd_cholesky(s)
  let points : Array[FlowPoint] = []
  let train_kernel = Array::make(train_count * train_count, 0.0)
  for i = 0; i < train_count; i = i + 1 {
    for j = 0; j < train_count; j = j + 1 {
      train_kernel[i * train_count + j] = s.ntk[i * size + j]
    }
  }
  let (eigenvalues, _) = sym_eigen(train_kernel, train_count)
  let mut min_raw_variance = 1.0e300
  for time in times {
    let mean = Array::make(size, 0.0)
    let second = Array::make(size, 0.0)
    let loss_sum = Array::make(train_count, 0.0)
    for sample = 1; sample <= sample_count; sample = sample + 1 {
      let initial = Array::make(size, 0.0)
      for i = 0; i < size; i = i + 1 {
        for j = 0; j <= i; j = j + 1 {
          initial[i] = initial[i] +
            chol[i * size + j] * normal_coordinate(sample, j)
        }
      }
      let f = cross_entropy_trajectory(
        initial,
        s.ntk,
        train_count,
        labels,
        time,
        steps,
      )
      for i = 0; i < size; i = i + 1 {
        mean[i] = mean[i] + f[i]
        second[i] = second[i] + f[i] * f[i]
        if i < train_count {
          loss_sum[i] = loss_sum[i] + binary_log_loss(f[i], labels[i])
        }
      }
    }
    let train_mean = Array::make(train_count, 0.0)
    let train_variance = Array::make(train_count, 0.0)
    let train_loss = Array::make(train_count, 0.0)
    let test_mean = Array::make(size - train_count, 0.0)
    let test_variance = Array::make(size - train_count, 0.0)
    for i = 0; i < size; i = i + 1 {
      let m = if time == 0.0 {
        0.0
      } else {
        mean[i] / Double::from_int(sample_count)
      }
      let raw = if time == 0.0 {
        s.cov[i * size + i]
      } else {
        second[i] / Double::from_int(sample_count) - m * m
      }
      if raw < min_raw_variance {
        min_raw_variance = raw
      }
      if i < train_count {
        train_mean[i] = m
        train_variance[i] = if raw > 0.0 { raw } else { 0.0 }
        train_loss[i] = loss_sum[i] / Double::from_int(sample_count)
      } else {
        test_mean[i - train_count] = m
        test_variance[i - train_count] = if raw > 0.0 { raw } else { 0.0 }
      }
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
  { points, eigenvalues, min_raw_variance, }
}

///|
fn flow_distance(a : FlowResult, b : FlowResult) -> Double {
  let mut delta = 0.0
  for i = 0; i < a.points.length(); i = i + 1 {
    let ap = a.points[i]
    let bp = b.points[i]
    let groups_a = [
      ap.train_mean,
      ap.train_variance,
      ap.train_loss,
      ap.test_mean,
      ap.test_variance,
    ]
    let groups_b = [
      bp.train_mean,
      bp.train_variance,
      bp.train_loss,
      bp.test_mean,
      bp.test_variance,
    ]
    for group = 0; group < 5; group = group + 1 {
      for j = 0; j < groups_a[group].length(); j = j + 1 {
        let d = absd(groups_a[group][j] - groups_b[group][j])
        if d > delta {
          delta = d
        }
      }
    }
  }
  delta
}

///|
pub fn cross_entropy_flow(
  s : KernelState,
  train_count : Int32,
  labels : Array[Double],
  times : Array[Double],
  tolerance : Double,
) -> CrossEntropyResult {
  let mut ode_steps = 32
  let sample_count = 256
  let coarse = cross_entropy_ensemble(
    s, train_count, labels, times, 128, ode_steps,
  )
  let mut current = cross_entropy_ensemble(
    s, train_count, labels, times, sample_count, ode_steps,
  )
  let quadrature_delta = flow_distance(coarse, current)
  let mut ode_step_delta = 1.0e300
  while ode_steps < 512 {
    ode_steps = ode_steps * 2
    let finer = cross_entropy_ensemble(
      s, train_count, labels, times, sample_count, ode_steps,
    )
    ode_step_delta = flow_distance(current, finer)
    current = finer
    if ode_step_delta <= tolerance {
      break
    }
  }
  {
    flow: current,
    ode_step_delta,
    quadrature_delta,
    ode_steps,
    quadrature_points: sample_count,
    converged_heuristically: ode_step_delta <= tolerance &&
    quadrature_delta <= tolerance,
  }
}
