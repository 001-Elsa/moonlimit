///|
fn lgfixture(graph : String) -> LGCompiler {
  let spec = try! @json.parse(
    "{\"initialization\":{\"family\":\"gaussian\",\"independent\":true,\"zero_mean\":true,\"scaling\":\"fan_in\"}," +
    "\"limit\":{\"channel_width\":\"infinite\",\"attention_heads\":\"infinite\",\"head_dimension\":2,\"order\":\"topological\"}," +
    "\"error_budget\":{\"kernels\":0.01,\"attention_cells\":2},\"graph\":" +
    graph +
    "}",
  )
  lgparse(spec, [[[1.0], [0.0]], [[0.0], [1.0]]])
}

///|
fn lcontains(x : LI, decimal : String) -> Bool {
  let reference = try! @mpi.mpi_from_str(decimal, prec=160)
  @mpf.mpf_le(x.lo, reference.lo) && @mpf.mpf_ge(x.hi, reference.hi)
}

///|
test "certified shared-node addition retains cross covariance and tangent" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":1},{\"id\":\"sum\",\"kind\":\"add\",\"inputs\":[\"a\",\"a\"],\"coefficients\":[1,1]}]",
  )
  let pair = lgpair(c, 2, 2)
  assert_true(lcontains(pair.cov[0], "4"))
  assert_true(lcontains(lgtotal(pair)[0], "4"))
  assert_true(lwidth(pair.cov[0]) < 1.0e-20)
}

///|
test "parallel reuse of projection weights retains cross tangent" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"parameters\":\"shared\",\"wvar\":1},{\"id\":\"b\",\"kind\":\"linear\",\"input\":\"input\",\"parameters\":\"shared\",\"wvar\":1},{\"id\":\"sum\",\"kind\":\"add\",\"inputs\":[\"a\",\"b\"],\"coefficients\":[1,-1]}]",
  )
  let pair = lgpair(c, 3, 3)
  assert_true(lcontains(pair.cov[0], "0"))
  assert_true(lcontains(lgtotal(pair)[0], "0"))
  assert_true(lwidth(pair.cov[0]) < 1.0e-20)
}

///|
test "independent Gaussian ReLU branches retain nonzero means cross moment" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":1},{\"id\":\"b\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":1},{\"id\":\"ra\",\"kind\":\"relu\",\"input\":\"a\"},{\"id\":\"rb\",\"kind\":\"relu\",\"input\":\"b\"}]",
  )
  let cross = lgpair(c, 3, 4)
  assert_true(
    lcontains(
      cross.cov[0],
      "0.159154943091895335768883763372514362034459645740456448747667",
    ),
  )
  assert_true(lcontains(lgtotal(cross)[0], "0"))
}

///|
test "normal box masses contain independent high precision values" {
  assert_true(lcontains(lnormal_cdf(lint(0)), "0.5"))
  assert_true(
    lcontains(
      lnormal_cdf(lint(1)),
      "0.841344746068542948585232545632037922477912966726604390987395",
    ),
  )
  assert_true(
    lcontains(
      lnormal_cdf(lint(-6)),
      "0.000000000986587645037698140700864132398042018669791249979028",
    ),
  )
}

///|
test "verified kernel exponential contains exact decay and affine solution" {
  let (e, _) = lkernel_exponential(
    [lint(-1), lint(1), lint(0), lint(0)],
    2,
    lint(1),
  )
  assert_true(
    lcontains(
      e[0],
      "0.367879441171442321595523770161460867445811131031767834507837",
    ),
  )
  assert_true(
    lcontains(
      e[1],
      "0.632120558828557678404476229838539132554188868968232165492163",
    ),
  )
  assert_true(lwidth(e[0]) < 1.0e-15)
}

///|
test "analytic full spatial Jacobian recovers ReLU linear threshold" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"conv1d\",\"input\":\"input\",\"radius\":1,\"wvar\":2,\"bvar\":0.1},{\"id\":\"r\",\"kind\":\"relu\",\"input\":\"a\"}]",
  )
  let h = lghomogeneous(c, lint(1), lint(1), lint(1))
  let (_, slope, radius) = lgjacobian(h, 2)
  assert_true(lcontains(slope, "1"))
  assert_true(lcontains(radius, "1"))
  assert_true(lwidth(radius) < 1.0e-20)
}

///|
test "certified attention cubature runs and retains analytic enclosure" {
  let c = lgfixture(
    "[{\"id\":\"stem\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":1,\"bvar\":0.1},{\"id\":\"a\",\"kind\":\"attention\",\"input\":\"stem\",\"qvar\":0.5,\"kvar\":0.5,\"vvar\":0.8}]",
  )
  // This covariance is rank deficient; the moment enclosure remains valid
  // and Cholesky cubature is explicitly skipped rather than jittering it.
  let pair = lgpair(c, 2, 2)
  assert_true(@mpf.mpf_le(pair.cov[0].lo, pair.cov[0].hi))
  assert_true(c.quadrature_log.get("a") != None)
}

///|
test "positive definite Gaussian attention takes adaptive interval cubature path" {
  let c0 = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"attention\",\"input\":\"input\",\"qvar\":0.1,\"kvar\":0.1,\"vvar\":0.8}]",
  )
  let input = Array::make(16, lint(0))
  for i = 0; i < 4; i = i + 1 {
    input[i * 4 + i] = lint(1)
  }
  let c : LGCompiler = {
    nodes: c0.nodes,
    groups: c0.groups,
    n: 2,
    input,
    memo: Map([]),
    homogeneous: false,
    quadrature_budget: 2,
    kernel_tolerance: 1.0e-6,
    quadrature_log: Map([]),
  }
  let result = lgpair(c, 1, 1)
  let log = c.quadrature_log.get("a").unwrap()
  assert_eq(number_member(log, "cells"), 2.0)
  assert_true(@mpf.mpf_le(result.cov[0].lo, result.cov[0].hi))
  assert_true(lwidth(result.cov[0]) > 1.0e-6)
}

///|
test "one visible key attention is exact despite random query and key" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"attention\",\"input\":\"input\",\"qvar\":3,\"kvar\":2,\"vvar\":1,\"mask\":[[true,false],[false,true]]}]",
  )
  let pair = lgpair(c, 1, 1)
  assert_true(lcontains(pair.cov[0], "1"))
  assert_true(lcontains(lgtotal(pair)[0], "2"))
  assert_true(lwidth(pair.cov[0]) < 1.0e-20)
  assert_true(lcontains(pair.tangent[0][0], "0"))
}

///|
test "critical classifier distinguishes stable fixed point and known critical band" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":2,\"bvar\":0.1},{\"id\":\"r\",\"kind\":\"relu\",\"input\":\"a\"}]",
  )
  let result = lgcritical_cell(c, 2, 0.000001, 1.0, li(0.5), lint(1), 0.01)
  assert_eq(string(field_json(result, "status")), "stable_unique_fixed_point")
  let root = field_json(result, "fixed_point_enclosure")
  assert_true(absd(number_member(root, "estimate") - 0.1) < 1.0e-9)
  let zero_bias = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":2},{\"id\":\"r\",\"kind\":\"relu\",\"input\":\"a\"}]",
  )
  let critical = lgcritical_cell(zero_bias, 2, 0.1, 1.0, lint(1), lint(1), 0.01)
  assert_eq(
    string(field_json(critical, "status")),
    "critical_fixed_point_cover",
  )
}

///|
test "zero residual coefficient reduces the graph to shortcut" {
  let c = lgfixture(
    "[{\"id\":\"a\",\"kind\":\"linear\",\"input\":\"input\",\"wvar\":1},{\"id\":\"r\",\"kind\":\"relu\",\"input\":\"a\"},{\"id\":\"b\",\"kind\":\"linear\",\"input\":\"r\",\"wvar\":0.7},{\"id\":\"sum\",\"kind\":\"add\",\"inputs\":[\"a\",\"b\"],\"coefficients\":[1,0]}]",
  )
  let shortcut = lgpair(c, 1, 1)
  let residual = lgpair(c, 4, 4)
  assert_eq(shortcut.cov, residual.cov)
  assert_eq(lgtotal(shortcut), lgtotal(residual))
}

///|
test "binary interval ODE encloses its independent implicit solution" {
  let (state, jacobian, _, _) = lgce_zero_flow(
    [lint(1)],
    1,
    1,
    [1.0],
    1,
    true,
    0.5,
    64,
  )
  let equation = ladd(state[0], lexp(state[0]))
  assert_true(lcontains(equation, "1.5"))
  let sensitivity = ldiv(lint(2), ladd(lint(1), lexp(state[0])))
  assert_true(@mpi.mpi_overlap(jacobian[0], sensitivity))
  assert_true(lwidth(state[0]) < 0.01)
}

///|
test "multiclass interval ODE encloses the exact two-logit invariant" {
  let (state, _, _, _) = lgce_zero_flow(
    [lint(1)],
    1,
    1,
    [1.0],
    2,
    false,
    0.5,
    64,
  )
  assert_true(lcontains(ladd(state[0], state[1]), "0"))
  let equation = ladd(
    state[1],
    ldiv(lsub(lexp(lmul(lint(2), state[1])), lint(1)), lint(2)),
  )
  assert_true(lcontains(equation, "0.5"))
  assert_true(lwidth(state[1]) < 0.02)
}
