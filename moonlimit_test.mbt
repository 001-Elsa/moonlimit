///|
test "public kernel flow agrees with the scalar analytic solution" {
  let input = @moonlimit.input_kernel([[[1.0]], [[2.0]]])
  let kernel = @moonlimit.readout(input, 1.0, 0.0)
  let flow = @moonlimit.gradient_flow(kernel, 1, [1.0], [0.0, 1.0])
  assert_eq(flow.points[0].train_mean[0], 0.0)
  assert_eq(flow.points[0].test_variance[0], 4.0)
  // f_train(t)=1-exp(-t), f_test(t)=2*f_train(t), Var=exp(-2t).
  let expected = 1.0 - @math.exp(-1.0)
  assert_true((flow.points[1].train_mean[0] - expected).abs() < 1.0e-12)
  assert_true((flow.points[1].test_mean[0] - 2.0 * expected).abs() < 1.0e-12)
  assert_true(
    (flow.points[1].train_variance[0] - @math.exp(-2.0)).abs() < 1.0e-12,
  )
}
