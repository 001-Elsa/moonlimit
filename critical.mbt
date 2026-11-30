///|
pub struct CriticalPoint {
  scale : Double
  spectral_radius : Double
  fixed_residual : Double
  integration_delta : Double
  jacobian_step_delta : Double
  fixed_point_found : Bool
  status : String
}

///|
pub struct CriticalInterval {
  left : Double
  right : Double
  reason : String
}

///|
pub struct CriticalReport {
  points : Array[CriticalPoint]
  intervals : Array[CriticalInterval]
  homogeneous : HomogeneousCritical
  scan_resolution : Double
  criterion : String
}

///|
pub struct HomogeneousCritical {
  lower_gain : Double
  upper_gain : Double
  bracket : CriticalInterval?
  status : String
}

///|
fn homogeneous_map(
  q0 : Double,
  steps : Array[FeatureStep],
  scale : Double,
) -> Double {
  let mut q = q0
  for step in steps {
    for rep = 0; rep < step.repeat; rep = rep + 1 {
      match step.layer {
        Conv1D(_, wvar, bvar) => q = wvar * scale * q + bvar
        Linear(wvar, bvar) => q = wvar * scale * q + bvar
        Relu => q = q / 2.0
        MeanPool => ()
        Residual(_, wvar1, bvar1, wvar2, alpha) => {
          let branch = wvar2 * scale * (wvar1 * scale * q + bvar1) / 2.0
          q = (q + alpha * alpha * branch) / (1.0 + alpha * alpha)
        }
        Attention(_, _, vvar, ovar) => q = vvar * ovar * scale * scale * q
        MaskedAttention(config) =>
          q = (config.vvar * scale * q + config.vbias) * config.ovar * scale +
            config.obias
      }
    }
  }
  q
}

///|
fn homogeneous_gain(steps : Array[FeatureStep], scale : Double) -> Double {
  let mut gain = 1.0
  for step in steps {
    for rep = 0; rep < step.repeat; rep = rep + 1 {
      match step.layer {
        Conv1D(_, wvar, _) | Linear(wvar, _) => gain = gain * wvar * scale
        Relu => gain = gain / 2.0
        MeanPool => ()
        Residual(_, wvar1, _, wvar2, alpha) =>
          gain = gain *
            (1.0 + alpha * alpha * wvar1 * wvar2 * scale * scale / 2.0) /
            (1.0 + alpha * alpha)
        Attention(_, _, vvar, ovar) => gain = gain * vvar * ovar * scale * scale
        MaskedAttention(config) =>
          gain = gain * config.vvar * config.ovar * scale * scale
      }
    }
  }
  gain
}

///|
fn homogeneous_critical(
  steps : Array[FeatureStep],
  low : Double,
  high : Double,
) -> HomogeneousCritical {
  let lower_gain = homogeneous_gain(steps, low)
  let upper_gain = homogeneous_gain(steps, high)
  if lower_gain > 1.0 {
    return {
      lower_gain,
      upper_gain,
      bracket: None,
      status: "all_supercritical_on_scan",
    }
  }
  if upper_gain < 1.0 {
    return {
      lower_gain,
      upper_gain,
      bracket: None,
      status: "all_subcritical_on_scan",
    }
  }
  let mut left = low
  let mut right = high
  for iter = 0; iter < 60; iter = iter + 1 {
    let middle = (left + right) / 2.0
    if homogeneous_gain(steps, middle) < 1.0 {
      left = middle
    } else {
      right = middle
    }
    if right - left < 1.0e-8 {
      break
    }
  }
  {
    lower_gain,
    upper_gain,
    bracket: Some({
      left,
      right,
      reason: "homogeneous_covariance_gain_equals_one",
    }),
    status: "numerical_bracket",
  }
}

///|
fn covariance_difference(a : KernelState, b : KernelState) -> Double {
  let mut d = 0.0
  for i = 0; i < a.cov.length(); i = i + 1 {
    let x = absd(a.cov[i] - b.cov[i])
    if x > d {
      d = x
    }
  }
  d
}

///|
fn covariance_size(s : KernelState) -> Double {
  let mut d = 0.0
  for x in s.cov {
    let y = absd(x)
    if y > d {
      d = y
    }
  }
  d
}

///|
fn covariance_only(s : KernelState) -> KernelState {
  let out = KernelState::new(s.n, s.t)
  for i = 0; i < s.cov.length(); i = i + 1 {
    out.cov[i] = s.cov[i]
  }
  out
}

///|
fn symmetric_basis(t : Int32) -> Array[(Int32, Int32)] {
  let basis : Array[(Int32, Int32)] = []
  for i = 0; i < t; i = i + 1 {
    for j = i; j < t; j = j + 1 {
      basis.push((i, j))
    }
  }
  basis
}

///|
fn dominant_radius(jac : Array[Double], n : Int32) -> Double {
  let v = Array::make(n, 1.0)
  let mut radius = 0.0
  for iter = 0; iter < 150; iter = iter + 1 {
    let w = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      for k = 0; k < n; k = k + 1 {
        w[i] = w[i] + jac[i * n + k] * v[k]
      }
    }
    radius = 0.0
    for x in w {
      let y = absd(x)
      if y > radius {
        radius = y
      }
    }
    if radius < 1.0e-14 {
      return 0.0
    }
    for i = 0; i < n; i = i + 1 {
      v[i] = w[i] / radius
    }
  }
  radius
}

///|
fn spatial_radius_at_step(
  current : KernelState,
  steps : Array[FeatureStep],
  scale : Double,
  attention_tolerance : Double,
  max_points : Int32,
  h : Double,
) -> (Double, Double, Bool) {
  let basis = symmetric_basis(current.t)
  let d = basis.length()
  let jac = Array::make(d * d, 0.0)
  let interior = covariance_only(current)
  let mut integration_delta = 0.0
  for i = 0; i < current.t; i = i + 1 {
    interior.cov[i * current.t + i] = interior.cov[i * current.t + i] + 3.0 * h
  }
  for col = 0; col < d; col = col + 1 {
    let (i, j) = basis[col]
    let plus = covariance_only(interior)
    let minus = covariance_only(interior)
    plus.cov[i * current.t + j] = plus.cov[i * current.t + j] + h
    minus.cov[i * current.t + j] = minus.cov[i * current.t + j] - h
    if i != j {
      plus.cov[j * current.t + i] = plus.cov[j * current.t + i] + h
      minus.cov[j * current.t + i] = minus.cov[j * current.t + i] - h
    }
    if min_eigenvalue(plus.cov, current.t) < -1.0e-8 ||
      min_eigenvalue(minus.cov, current.t) < -1.0e-8 {
      return (0.0, integration_delta, false)
    }
    let fp = run_features(plus, steps, scale, attention_tolerance, max_points)
    let fm = run_features(minus, steps, scale, attention_tolerance, max_points)
    if fp.max_integration_delta > integration_delta {
      integration_delta = fp.max_integration_delta
    }
    if fm.max_integration_delta > integration_delta {
      integration_delta = fm.max_integration_delta
    }
    for row = 0; row < d; row = row + 1 {
      let (r, c) = basis[row]
      jac[row * d + col] = (
          fp.state.cov[r * current.t + c] - fm.state.cov[r * current.t + c]
        ) /
        (2.0 * h)
    }
  }
  (dominant_radius(jac, d), integration_delta, true)
}

///|
fn fixed_point_and_radius(
  initial : KernelState,
  steps : Array[FeatureStep],
  scale : Double,
  attention_tolerance : Double,
  max_points : Int32,
) -> CriticalPoint {
  if initial.t > 1 {
    for step in steps {
      match step.layer {
        MeanPool =>
          return {
            scale,
            spectral_radius: 0.0,
            fixed_residual: 0.0,
            integration_delta: 0.0,
            jacobian_step_delta: 0.0,
            fixed_point_found: false,
            status: "pooling_changes_shape_so_no_repeated_block_fixed_point",
          }
        _ => ()
      }
    }
  }
  let gain = homogeneous_gain(steps, scale)
  let offset = homogeneous_map(0.0, steps, scale)
  if gain >= 1.0 || offset <= 0.0 {
    return {
      scale,
      spectral_radius: 0.0,
      fixed_residual: 0.0,
      integration_delta: 0.0,
      jacobian_step_delta: 0.0,
      fixed_point_found: false,
      status: "no_finite_positive_homogeneous_fixed_point",
    }
  }
  let qstar = offset / (1.0 - gain)
  let current = KernelState::new(1, initial.t)
  for i = 0; i < current.cov.length(); i = i + 1 {
    current.cov[i] = qstar
  }
  let fixed_eval = run_features(
    current, steps, scale, attention_tolerance, max_points,
  )
  let residual = covariance_difference(current, fixed_eval.state)
  let mut integration_delta = 0.0
  if fixed_eval.max_integration_delta > integration_delta {
    integration_delta = fixed_eval.max_integration_delta
  }
  let h = 1.0e-4 * (1.0 + covariance_size(current))
  let (radius, delta_a, valid_a) = spatial_radius_at_step(
    current, steps, scale, attention_tolerance, max_points, h,
  )
  let (radius_half, delta_b, valid_b) = spatial_radius_at_step(
    current,
    steps,
    scale,
    attention_tolerance,
    max_points,
    h / 2.0,
  )
  if delta_a > integration_delta {
    integration_delta = delta_a
  }
  if delta_b > integration_delta {
    integration_delta = delta_b
  }
  if !valid_a || !valid_b {
    return {
      scale,
      spectral_radius: 0.0,
      fixed_residual: residual,
      integration_delta,
      jacobian_step_delta: 0.0,
      fixed_point_found: false,
      status: "jacobian_not_evaluable",
    }
  }
  {
    scale,
    spectral_radius: radius_half,
    fixed_residual: residual,
    integration_delta,
    jacobian_step_delta: absd(radius - radius_half),
    fixed_point_found: true,
    status: "fixed_point_jacobian_estimated",
  }
}

///|
pub fn scan_critical(
  initial : KernelState,
  steps : Array[FeatureStep],
  low : Double,
  high : Double,
  count : Int32,
  epsilon : Double,
  attention_tolerance : Double,
  max_points : Int32,
) -> CriticalReport {
  if initial.t > 1 {
    for step in steps {
      match step.layer {
        MeanPool =>
          return {
            points: [],
            intervals: [],
            homogeneous: {
              lower_gain: 0.0,
              upper_gain: 0.0,
              bracket: None,
              status: "pooling_changes_shape_so_no_repeated_block_fixed_point",
            },
            scan_resolution: 0.0,
            criterion: "undefined: repeated block changes sequence length",
          }
        _ => ()
      }
    }
  }
  let points : Array[CriticalPoint] = []
  let intervals : Array[CriticalInterval] = []
  let spacing = (high - low) / Double::from_int(count - 1)
  for i = 0; i < count; i = i + 1 {
    let scale = low + Double::from_int(i) * spacing
    points.push(
      fixed_point_and_radius(
        initial, steps, scale, attention_tolerance, max_points,
      ),
    )
  }
  for i = 0; i + 1 < count; i = i + 1 {
    let a = points[i]
    let b = points[i + 1]
    let a_precise = a.fixed_point_found &&
      a.integration_delta <= attention_tolerance &&
      a.jacobian_step_delta <= epsilon / 2.0 &&
      a.fixed_residual <= epsilon / 2.0
    let b_precise = b.fixed_point_found &&
      b.integration_delta <= attention_tolerance &&
      b.jacobian_step_delta <= epsilon / 2.0 &&
      b.fixed_residual <= epsilon / 2.0
    if a_precise && b_precise {
      if (a.spectral_radius - 1.0) * (b.spectral_radius - 1.0) <= 0.0 ||
        absd(a.spectral_radius - 1.0) <= epsilon ||
        absd(b.spectral_radius - 1.0) <= epsilon {
        intervals.push({
          left: a.scale,
          right: b.scale,
          reason: "spectral_radius_near_one",
        })
      }
    } else if (
        a_precise && b.status == "no_finite_positive_homogeneous_fixed_point"
      ) ||
      (b_precise && a.status == "no_finite_positive_homogeneous_fixed_point") {
      intervals.push({
        left: a.scale,
        right: b.scale,
        reason: "fixed_point_boundary",
      })
    }
  }
  {
    points,
    intervals,
    homogeneous: homogeneous_critical(steps, low, high),
    scan_resolution: spacing,
    criterion: "full spatial covariance-map Jacobian is estimated near finite fixed points; exact one-dimensional homogeneous covariance mode is reported separately",
  }
}
