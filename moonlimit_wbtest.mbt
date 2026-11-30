///|
test "shared convolution keeps cross-position covariance" {
  let s = input_kernel([[[1.0], [2.0]]])
  let c = conv1d(s, 1, 1.0, 0.0)
  assert_true(absd(c.cov[0] - 3.0) < 1.0e-12)
  assert_true(absd(c.cov[1] - 2.0) < 1.0e-12)
  assert_true(absd(c.cov[3] - 2.0) < 1.0e-12)
}

///|
test "ReLU diagonal NNGP and NTK have known values" {
  let s = KernelState::new(1, 1)
  s.cov[0] = 2.0
  s.ntk[0] = 3.0
  let r = relu(s)
  assert_true(absd(r.cov[0] - 1.0) < 1.0e-12)
  assert_true(absd(r.ntk[0] - 1.5) < 1.0e-12)
}

///|
test "zero residual strength is identity" {
  let s = input_kernel([[[1.0], [2.0]]])
  let r = residual(s, 0, 0.7, 0.1, 0.9, 0.0)
  assert_eq(r.cov, s.cov)
  assert_eq(r.ntk, s.ntk)
}

///|
test "one-token attention reduces to two linear maps" {
  let s = KernelState::new(1, 1)
  s.cov[0] = 2.0
  s.ntk[0] = 3.0
  let a = attention(s, 0.5, 0.7, 0.8, 1.0e-9, 256)
  assert_true(a.converged)
  assert_true(absd(a.state.cov[0] - 1.6) < 1.0e-9)
  assert_true(absd(a.state.ntk[0] - 5.6) < 1.0e-9)
}

///|
test "kernel gradient flow gives analytic train and test moments" {
  let s = KernelState::new(2, 1)
  s.cov[0] = 1.0
  s.cov[1] = 0.5
  s.cov[2] = 0.5
  s.cov[3] = 1.0
  s.ntk[0] = 1.0
  s.ntk[1] = 0.5
  s.ntk[2] = 0.5
  s.ntk[3] = 1.0
  let flow = gradient_flow(s, 1, [1.0], [@math.ln(2.0)])
  let p = flow.points[0]
  assert_true(absd(p.train_mean[0] - 0.5) < 1.0e-12)
  assert_true(absd(p.train_variance[0] - 0.25) < 1.0e-12)
  assert_true(absd(p.train_loss[0] - 0.25) < 1.0e-12)
  assert_true(absd(p.test_mean[0] - 0.25) < 1.0e-12)
  assert_true(absd(p.test_variance[0] - 0.8125) < 1.0e-12)
}

///|
test "homogeneous critical threshold is bracketed" {
  let steps = [
    { layer: Layer::Conv1D(0, 2.0, 0.1), repeat: 1, },
    { layer: Layer::Relu, repeat: 1, },
  ]
  let c = homogeneous_critical(steps, 0.5, 1.5)
  assert_eq(c.status, "numerical_bracket")
  let b = c.bracket.unwrap()
  assert_true(b.left <= 1.0 && b.right >= 1.0)
  assert_true(b.right - b.left < 1.0e-6)
}

///|
test "masked two-dimensional one-token attention has exact linear limit" {
  let s = KernelState::new(1, 1)
  s.cov[0] = 2.0
  s.ntk[0] = 3.0
  let config : AttentionSpec = {
    qvar: 0.7,
    kvar: 0.8,
    vvar: 0.6,
    ovar: 1.2,
    qbias: 0.3,
    kbias: 0.4,
    vbias: 0.2,
    obias: 0.1,
    head_dim: 2,
    mask: [[true]],
  }
  let a = masked_attention(s, config, 1.0e-9, 256)
  assert_true(a.converged)
  assert_true(absd(a.state.cov[0] - 1.78) < 1.0e-9)
  assert_true(absd(a.state.ntk[0] - 5.62) < 1.0e-9)
}

///|
test "causal first token ignores future token values" {
  let s = input_kernel([[[1.0], [2.0]]])
  let config : AttentionSpec = {
    qvar: 0.5,
    kvar: 0.5,
    vvar: 0.8,
    ovar: 1.0,
    qbias: 0.0,
    kbias: 0.0,
    vbias: 0.0,
    obias: 0.0,
    head_dim: 1,
    mask: [[true, false], [true, true]],
  }
  let a = masked_attention(s, config, 1.0e-9, 256)
  assert_true(absd(a.state.cov[0] - 0.8) < 1.0e-9)
  assert_true(absd(a.state.ntk[0] - 1.6) < 1.0e-9)
}

///|
test "binary cross entropy kernel ODE matches scalar implicit solution" {
  let f = cross_entropy_trajectory([0.0], [1.0], 1, [1.0], 0.5, 64)
  assert_true(absd(f[0] + @math.exp(f[0]) - 1.5) < 1.0e-10)
}

///|
test "binary cross entropy expected loss falls under positive self kernel" {
  let s = KernelState::new(2, 1)
  s.cov[0] = 1.0
  s.cov[3] = 1.0
  s.ntk[0] = 1.0
  s.ntk[3] = 1.0
  let flow = cross_entropy_flow(s, 1, [1.0], [0.0, 1.0], 0.01)
  assert_true(
    flow.flow.points[1].train_loss[0] < flow.flow.points[0].train_loss[0],
  )
  assert_true(flow.flow.points[1].train_variance[0] >= 0.0)
}

///|
test "two-parameter homogeneous critical cover encloses known threshold" {
  let steps = [
    { layer: Layer::Conv1D(0, 2.0, 0.1), repeat: 1, },
    { layer: Layer::Relu, repeat: 1, },
  ]
  let surface = scan_critical_surface(steps, 0.5, 1.5, 0.5, 1.5, 2, 1, 1.0e-8)
  assert_eq(surface.cells.length(), 2)
  assert_eq(surface.cells[0].status, "critical_cover_or_undetermined")
  assert_eq(surface.cells[1].status, "critical_cover_or_undetermined")
}

///|
test "pointwise linear and explicit pool compose with readout" {
  let s = input_kernel([[[1.0], [2.0]], [[2.0], [3.0]]])
  let steps = [
    { layer: Layer::Linear(1.0, 0.0), repeat: 1, },
    { layer: Layer::MeanPool, repeat: 1, },
  ]
  let run = run_features(s, steps, 1.0, 0.1, 256)
  assert_eq(run.state.t, 1)
  assert_true(absd(run.state.cov[0] - 2.25) < 1.0e-12)
  let critical = scan_critical(s, steps, 0.5, 1.5, 2, 0.1, 0.1, 256)
  assert_eq(
    critical.homogeneous.status,
    "pooling_changes_shape_so_no_repeated_block_fixed_point",
  )
}
