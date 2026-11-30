///|
fn lmatrix_identity(n : Int32) -> Array[LI] {
  let out = Array::make(n * n, lint(0))
  for i = 0; i < n; i = i + 1 {
    out[i * n + i] = lint(1)
  }
  out
}

///|
fn lmatrix_mul(
  a : Array[LI],
  b : Array[LI],
  rows : Int32,
  inner : Int32,
  cols : Int32,
) -> Array[LI] {
  let out = Array::make(rows * cols, lint(0))
  for i = 0; i < rows; i = i + 1 {
    for j = 0; j < cols; j = j + 1 {
      for k = 0; k < inner; k = k + 1 {
        out[i * cols + j] = ladd(
          out[i * cols + j],
          lmul(a[i * inner + k], b[k * cols + j]),
        )
      }
    }
  }
  out
}

///|
fn lmatrix_norm(a : Array[LI], rows : Int32, cols : Int32) -> LI {
  let mut largest = @mpf.fzero
  for i = 0; i < rows; i = i + 1 {
    let mut sum = lint(0)
    for j = 0; j < cols; j = j + 1 {
      sum = ladd(sum, labs(a[i * cols + j]))
    }
    largest = lmax(largest, sum.hi)
  }
  @mpi.mpi_from_mpf(largest)
}

///|
/// Kernel-space exponential using scaling, a finite Taylor polynomial, and
/// the analytic norm tail exp(r) r^(p+1)/(p+1)!. All arithmetic is outward.
fn lkernel_exponential(
  generator : Array[LI],
  n : Int32,
  time : LI,
) -> (Array[LI], LI) {
  let mut scaled_time = time
  let norm = lmatrix_norm(generator, n, n)
  let mut squarings = 0
  while @mpf.mpf_gt(lmul(norm, scaled_time).hi, li(0.25).lo) {
    scaled_time = ldiv(scaled_time, lint(2))
    squarings = squarings + 1
    if squarings > 40 {
      abort("kernel flow magnitude exceeds exponential computation budget")
    }
  }
  let a = Array::make(n * n, lint(0))
  for i = 0; i < a.length(); i = i + 1 {
    a[i] = lmul(generator[i], scaled_time)
  }
  let out = lmatrix_identity(n)
  let mut term = lmatrix_identity(n)
  for degree = 1; degree <= 20; degree = degree + 1 {
    let product = lmatrix_mul(term, a, n, n, n)
    for i = 0; i < term.length(); i = i + 1 {
      product[i] = ldiv(product[i], lint(degree))
      out[i] = ladd(out[i], product[i])
    }
    term = product
  }
  let radius = lmul(norm, scaled_time)
  let mut tail = lexp(radius)
  for degree = 1; degree <= 21; degree = degree + 1 {
    tail = ldiv(lmul(tail, radius), lint(degree))
  }
  for i = 0; i < out.length(); i = i + 1 {
    out[i] = lball(out[i], tail)
  }
  let mut result = out
  for i = 0; i < squarings; i = i + 1 {
    result = lmatrix_mul(result, result, n, n, n)
  }
  (result, tail)
}

///|
fn lkernel_spectrum(k : Array[LI], n : Int32) -> @json.Json {
  let nominal = k.map(lmid)
  let (values, vectors) = sym_eigen(nominal, n)
  // Verify an approximate orthogonal diagonalization by reconstruction and
  // orthogonality residuals. Polar correction converts it into a Weyl bound.
  let q = vectors.map(li)
  let d = values.map(li)
  let residual = Array::make(n * n, lint(0))
  let orthogonal = Array::make(n * n, lint(0))
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut reconstructed = lint(0)
      let mut inner = lint(0)
      for h = 0; h < n; h = h + 1 {
        reconstructed = ladd(
          reconstructed,
          lmul(q[i * n + h], lmul(d[h], q[j * n + h])),
        )
        inner = ladd(inner, lmul(q[h * n + i], q[h * n + j]))
      }
      residual[i * n + j] = lsub(k[i * n + j], reconstructed)
      orthogonal[i * n + j] = lsub(
        inner,
        if i == j {
          lint(1)
        } else {
          lint(0)
        },
      )
    }
  }
  let epsilon = lmatrix_norm(orthogonal, n, n)
  let eigen_intervals : Array[LI] = []
  let mut bound = lmatrix_norm(residual, n, n)
  if @mpf.mpf_lt(epsilon.hi, lint(1).lo) {
    let delta = ldiv(epsilon, ladd(lint(1), lsqrt(lsub(lint(1), epsilon))))
    let correction = lmul(
      lgmaxabs(d),
      ladd(
        lmul(lint(2), lmul(lsqrt(ladd(lint(1), epsilon)), delta)),
        lsquare(delta),
      ),
    )
    bound = ladd(bound, correction)
    for value in d {
      eigen_intervals.push(lball(value, bound))
    }
  } else {
    let norm = lmatrix_norm(k, n, n)
    for _value in d {
      eigen_intervals.push(lball(lint(0), norm))
    }
  }
  @json.Json::object(
    Map([
      ("eigenvalues", ljarray(eigen_intervals)),
      ("reconstruction_error_bound", lj(bound)),
      ("orthogonality_error_bound", lj(epsilon)),
      (
        "method",
        @json.Json::string(
          "verified reconstruction, polar correction, Weyl eigenvalue enclosure",
        ),
      ),
    ]),
  )
}

///|
fn lgsquared_flow(
  pair : LGPair,
  train : Int32,
  labels : Array[Double],
  times : Array[Double],
  tolerance : Double,
) -> @json.Json {
  let n = pair.rows
  let k = lgtotal(pair)
  let dim = n + 1
  let generator = Array::make(dim * dim, lint(0))
  let train_k = Array::make(train * train, lint(0))
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < train; j = j + 1 {
      generator[i * dim + j] = lneg(k[i * n + j])
      generator[i * dim + n] = ladd(
        generator[i * dim + n],
        lmul(k[i * n + j], li(labels[j])),
      )
      if i < train {
        train_k[i * train + j] = k[i * n + j]
      }
    }
  }
  let points : Array[@json.Json] = []
  for time in times {
    let (exponential, tail) = lkernel_exponential(generator, dim, li(time))
    let mean = Array::make(n, lint(0))
    let covariance = Array::make(n * n, lint(0))
    let train_error = Array::make(train, lint(0))
    let loss = Array::make(train, lint(0))
    for i = 0; i < n; i = i + 1 {
      mean[i] = exponential[i * dim + n]
      for j = 0; j < n; j = j + 1 {
        for p = 0; p < n; p = p + 1 {
          for q = 0; q < n; q = q + 1 {
            covariance[i * n + j] = ladd(
              covariance[i * n + j],
              lmul(
                exponential[i * dim + p],
                lmul(pair.cov[p * n + q], exponential[j * dim + q]),
              ),
            )
          }
        }
        if i == j {
          covariance[i * n + j] = lnonnegative(covariance[i * n + j])
        }
      }
      if i < train {
        train_error[i] = lsub(mean[i], li(labels[i]))
        loss[i] = ldiv(
          ladd(lsquare(train_error[i]), covariance[i * n + i]),
          lint(2),
        )
      }
    }
    points.push(
      @json.Json::object(
        Map([
          (
            "status",
            @json.Json::string(
              if lgall_widths(mean, tolerance) &&
                lgall_widths(covariance, tolerance) &&
                lgall_widths(loss, tolerance) {
                "precision_attained"
              } else {
                "budget_undetermined"
              },
            ),
          ),
          ("time", @json.Json::number(time)),
          ("mean", ljarray(mean)),
          ("covariance", ljmatrix(covariance, n, n)),
          ("train_mean_error", ljarray(train_error)),
          ("train_expected_loss", ljarray(loss)),
          ("local_exponential_tail_bound", lj(tail)),
        ]),
      ),
    )
  }
  @json.Json::object(
    Map([
      ("loss", @json.Json::string("squared")),
      ("points", @json.Json::array(points)),
      ("train_ntk_spectrum", lkernel_spectrum(train_k, train)),
      (
        "certificate",
        @json.Json::string(
          "matrix exponential norm remainder; initialization covariance P C0 P^T; all input kernel enclosures propagated",
        ),
      ),
    ]),
  )
}
