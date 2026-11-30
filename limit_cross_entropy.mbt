///|
fn lgprobabilities(
  values : Array[LI],
  classes : Int32,
  binary : Bool,
) -> Array[LI] {
  let probabilities = Array::make(values.length(), lint(0))
  if binary {
    for i = 0; i < values.length(); i = i + 1 {
      probabilities[i] = ldiv(lint(1), ladd(lint(1), lexp(lneg(values[i]))))
    }
  } else {
    for sample = 0; sample < values.length() / classes; sample = sample + 1 {
      let mut shift = @mpf.fninf
      for a = 0; a < classes; a = a + 1 {
        shift = lmax(shift, values[sample * classes + a].hi)
      }
      let s = @mpi.mpi_from_mpf(shift)
      let mut denominator = lint(0)
      for a = 0; a < classes; a = a + 1 {
        probabilities[sample * classes + a] = lexp(
          lsub(values[sample * classes + a], s),
        )
        denominator = ladd(denominator, probabilities[sample * classes + a])
      }
      for a = 0; a < classes; a = a + 1 {
        probabilities[sample * classes + a] = lclamp(
          ldiv(probabilities[sample * classes + a], denominator),
          lint(0),
          lint(1),
        )
      }
    }
  }
  probabilities
}

///|
fn lgce_zero_flow(
  k : Array[LI],
  samples : Int32,
  train : Int32,
  labels : Array[Double],
  classes : Int32,
  binary : Bool,
  time : Double,
  steps : Int32,
) -> (Array[LI], Array[LI], LI, LI) {
  let dim = samples * classes
  let state = Array::make(dim, lint(0))
  let jacobian = lmatrix_identity(dim)
  let h = ldiv(li(time), lint(steps))
  let mut b = lint(0)
  for i = 0; i < samples; i = i + 1 {
    let mut row = lint(0)
    for j = 0; j < train; j = j + 1 {
      row = ladd(row, labs(k[i * samples + j]))
    }
    b = @mpi.mpi_make(@mpf.fzero, lmax(b.hi, row.hi))
  }
  let lipschitz = lmul(b, if binary { li(0.25) } else { li(0.5) })
  let second = lmul(b, if binary { li(0.25) } else { lint(2) })
  let propagation = lexp(lmul(lipschitz, li(time)))
  let local_state = ldiv(lmul(lsquare(h), lmul(lipschitz, b)), lint(2))
  let local_jacobian = ldiv(
    lmul(
      lsquare(h),
      lmul(ladd(lmul(second, b), lsquare(lipschitz)), propagation),
    ),
    lint(2),
  )
  for step = 0; step < steps; step = step + 1 {
    let probabilities = lgprobabilities(state, classes, binary)
    let derivative = Array::make(dim, lint(0))
    let d_jacobian = Array::make(dim * dim, lint(0))
    for i = 0; i < samples; i = i + 1 {
      for a = 0; a < classes; a = a + 1 {
        let row = i * classes + a
        for j = 0; j < train; j = j + 1 {
          let p = probabilities[j * classes + a]
          let target = if binary {
            li(labels[j])
          } else if labels[j] == Double::from_int(a) {
            lint(1)
          } else {
            lint(0)
          }
          let weight = k[i * samples + j]
          derivative[row] = lsub(derivative[row], lmul(weight, lsub(p, target)))
          for axis = 0; axis < classes; axis = axis + 1 {
            let probability_derivative = if binary {
              lmul(p, lsub(lint(1), p))
            } else {
              lmul(
                p,
                lsub(
                  if a == axis {
                    lint(1)
                  } else {
                    lint(0)
                  },
                  probabilities[j * classes + axis],
                ),
              )
            }
            for col = 0; col < dim; col = col + 1 {
              d_jacobian[row * dim + col] = lsub(
                d_jacobian[row * dim + col],
                lmul(
                  weight,
                  lmul(
                    probability_derivative,
                    jacobian[(j * classes + axis) * dim + col],
                  ),
                ),
              )
            }
          }
        }
      }
    }
    for i = 0; i < dim; i = i + 1 {
      state[i] = lball(ladd(state[i], lmul(h, derivative[i])), local_state)
    }
    for i = 0; i < dim * dim; i = i + 1 {
      jacobian[i] = lball(
        ladd(jacobian[i], lmul(h, d_jacobian[i])),
        local_jacobian,
      )
    }
  }
  let hessian = lmul(
    if binary {
      lint(1)
    } else {
      lint(4)
    },
    lmul(propagation, lsub(propagation, lint(1))),
  )
  (state, jacobian, hessian, local_state)
}

///|
fn lgce_flow(
  pair : LGPair,
  train : Int32,
  labels : Array[Double],
  times : Array[Double],
  classes : Int32,
  binary : Bool,
  max_steps : Int32,
  tolerance : Double,
) -> @json.Json {
  let n = pair.rows
  let dim = n * classes
  let k = lgtotal(pair)
  let covariance = Array::make(dim * dim, lint(0))
  let mut trace = lint(0)
  let mut trace_square = lint(0)
  for i = 0; i < n; i = i + 1 {
    trace = ladd(trace, lmul(lint(classes), pair.cov[i * n + i]))
    for j = 0; j < n; j = j + 1 {
      trace_square = ladd(
        trace_square,
        lmul(lint(classes), lsquare(pair.cov[i * n + j])),
      )
      for a = 0; a < classes; a = a + 1 {
        covariance[(i * classes + a) * dim + j * classes + a] = pair.cov[i * n +
          j]
      }
    }
  }
  trace = lupper(trace)
  let fourth_moment = lupper(ladd(lsquare(trace), lmul(lint(2), trace_square)))
  let points : Array[@json.Json] = []
  for time in times {
    let mut steps = 16
    let mut solution = lgce_zero_flow(
      k, n, train, labels, classes, binary, time, steps,
    )
    while steps < max_steps {
      let (_, _, _, local_error) = solution
      if @mpf.mpf_le(lmul(local_error, lint(steps)).hi, li(tolerance / 16.0).lo) {
        break
      }
      steps = if steps * 2 <= max_steps { steps * 2 } else { max_steps }
      solution = lgce_zero_flow(
        k, n, train, labels, classes, binary, time, steps,
      )
    }
    let (nominal, jacobian, hessian, local_error) = solution
    let mean_error = ldiv(lmul(hessian, trace), lint(2))
    let remainder_second = ldiv(lmul(lsquare(hessian), fourth_moment), lint(4))
    let mean = Array::make(dim, lint(0))
    let variance = Array::make(dim, lint(0))
    let linear_covariance = lmatrix_mul(jacobian, covariance, dim, dim, dim)
    let transpose = Array::make(dim * dim, lint(0))
    for i = 0; i < dim; i = i + 1 {
      for j = 0; j < dim; j = j + 1 {
        transpose[i * dim + j] = jacobian[j * dim + i]
      }
    }
    let propagated = lmatrix_mul(linear_covariance, transpose, dim, dim, dim)
    for i = 0; i < dim; i = i + 1 {
      mean[i] = lball(nominal[i], mean_error)
      let linear_variance = lnonnegative(propagated[i * dim + i])
      let error = ladd(
        lmul(lint(2), lsqrt(lmul(linear_variance, remainder_second))),
        remainder_second,
      )
      variance[i] = lnonnegative(lball(linear_variance, error))
    }
    let losses = Array::make(train, lint(0))
    let probabilities = lgprobabilities(nominal, classes, binary)
    let mut kernel_bound = lint(0)
    for i = 0; i < n; i = i + 1 {
      let mut row = lint(0)
      for j = 0; j < train; j = j + 1 {
        row = ladd(row, labs(k[i * n + j]))
      }
      kernel_bound = @mpi.mpi_make(@mpf.fzero, lmax(kernel_bound.hi, row.hi))
    }
    let lipschitz = lmul(kernel_bound, if binary { li(0.25) } else { li(0.5) })
    let loss_hessian = ladd(
      lmul(
        if binary {
          li(0.25)
        } else {
          lint(1)
        },
        lexp(lmul(lint(2), lmul(lipschitz, li(time)))),
      ),
      lmul(if binary { lint(1) } else { lint(2) }, hessian),
    )
    let loss_error = ldiv(lmul(loss_hessian, trace), lint(2))
    for i = 0; i < train; i = i + 1 {
      let value = if binary {
        lsub(
          llog(ladd(lint(1), lexp(nominal[i]))),
          lmul(li(labels[i]), nominal[i]),
        )
      } else {
        lneg(llog(probabilities[i * classes + labels[i].to_int()]))
      }
      losses[i] = lnonnegative(lball(value, loss_error))
    }
    let mut attained = true
    for value in mean {
      if !lsmall(value, li(tolerance)) {
        attained = false
      }
    }
    for value in variance {
      if !lsmall(value, li(tolerance)) {
        attained = false
      }
    }
    for value in losses {
      if !lsmall(value, li(tolerance)) {
        attained = false
      }
    }
    points.push(
      @json.Json::object(
        Map([
          ("time", @json.Json::number(time)),
          ("mean", ljarray(mean)),
          ("variance", ljarray(variance)),
          ("train_expected_loss", ljarray(losses)),
          ("ode_steps", @json.Json::number(Double::from_int(steps))),
          ("one_step_local_error_bound", lj(local_error)),
          ("initialization_mean_remainder_bound", lj(mean_error)),
          ("initialization_second_remainder_bound", lj(remainder_second)),
          (
            "status",
            @json.Json::string(
              if attained {
                "precision_attained"
              } else {
                "budget_undetermined"
              },
            ),
          ),
        ]),
      ),
    )
  }
  @json.Json::object(
    Map([
      (
        "loss",
        @json.Json::string(
          if binary {
            "binary_cross_entropy"
          } else {
            "multiclass_cross_entropy"
          },
        ),
      ),
      ("classes", @json.Json::number(Double::from_int(classes))),
      ("points", @json.Json::array(points)),
      (
        "certificate",
        @json.Json::string(
          "interval Euler with analytic local truncation; Gaussian zero-mean cancellation and Hessian/fourth-moment enclosures propagate initialization randomness",
        ),
      ),
    ]),
  )
}
