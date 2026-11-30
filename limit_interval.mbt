///|
/// All certified values use moon_floating's directed-rounding intervals.
type LI = @mpi.RawMpi

///|
fn li(x : Double) -> LI {
  if !x.is_finite() {
    abort("nonfinite real in limit compiler")
  }
  let bits = x.reinterpret_as_uint64()
  let exponent = ((bits >> 52) & 0x7ffUL).to_int()
  let fraction = bits & 0xfffffffffffffUL
  let mantissa = if exponent == 0 {
    fraction
  } else {
    fraction | 0x10000000000000UL
  }
  let exact_integer = try! @mpf.from_str(mantissa.to_string(), prec=96)
  let raw = @mpf.mpf_shift(
    exact_integer,
    if exponent == 0 {
      -1074
    } else {
      exponent - 1075
    },
  )
  @mpi.mpi_from_mpf(
    if bits >> 63 != 0UL {
      @mpf.mpf_neg(raw, 96, @mpf.round_nearest)
    } else {
      raw
    },
  )
}

///|
fn lint(x : Int32) -> LI {
  @mpi.mpi_from_mpf(@mpf.from_int(x))
}

///|
fn ladd(a : LI, b : LI) -> LI {
  @mpi.mpi_add(a, b, prec=96)
}

///|
fn lsub(a : LI, b : LI) -> LI {
  @mpi.mpi_sub(a, b, prec=96)
}

///|
fn lmul(a : LI, b : LI) -> LI {
  try! @mpi.mpi_mul(a, b, prec=96)
}

///|
fn ldiv(a : LI, b : LI) -> LI {
  try! @mpi.mpi_div(a, b, 96)
}

///|
fn lneg(a : LI) -> LI {
  @mpi.mpi_neg(a, prec=96)
}

///|
fn lsquare(a : LI) -> LI {
  try! @mpi.mpi_square(a, prec=96)
}

///|
fn lexp(a : LI) -> LI {
  @mpi.mpi_exp(a, 96)
}

///|
fn llog(a : LI) -> LI {
  try! @mpi.mpi_log(a, 96)
}

///|
fn lmax(a : @mpf.RawMpf, b : @mpf.RawMpf) -> @mpf.RawMpf {
  if @mpf.mpf_gt(a, b) {
    a
  } else {
    b
  }
}

///|
fn lmin(a : @mpf.RawMpf, b : @mpf.RawMpf) -> @mpf.RawMpf {
  if @mpf.mpf_lt(a, b) {
    a
  } else {
    b
  }
}

///|
fn lnonnegative(a : LI) -> LI {
  @mpi.mpi_make(lmax(a.lo, @mpf.fzero), lmax(a.hi, @mpf.fzero))
}

///|
fn lsqrt(a : LI) -> LI {
  try! @mpi.mpi_sqrt(lnonnegative(a), 96)
}

///|
fn labs(a : LI) -> LI {
  @mpi.mpi_abs(a, prec=96)
}

///|
fn lupper(a : LI) -> LI {
  @mpi.mpi_from_mpf(a.hi)
}

///|
fn llower(a : LI) -> LI {
  @mpi.mpi_from_mpf(a.lo)
}

///|
fn lclamp(a : LI, low : LI, high : LI) -> LI {
  @mpi.mpi_make(
    lmax(low.lo, lmin(a.lo, high.hi)),
    lmax(low.lo, lmin(a.hi, high.hi)),
  )
}

///|
fn lball(center : LI, radius : LI) -> LI {
  @mpi.mpi_make(
    lsub(center, lupper(labs(radius))).lo,
    ladd(center, lupper(labs(radius))).hi,
  )
}

///|
fn lfloat(x : @mpf.RawMpf) -> Double {
  number(try! @json.parse(try! @mpf.to_str_opts(x, dps=18)))
}

///|
fn lmid(x : LI) -> Double {
  lfloat(@mpi.mpi_mid(x, 96))
}

///|
fn lwidth(x : LI) -> Double {
  lfloat(lsub(lupper(x), llower(x)).hi)
}

///|
fn lsmall(x : LI, tolerance : LI) -> Bool {
  @mpf.mpf_le(lsub(lupper(x), llower(x)).hi, tolerance.lo)
}

///|
fn ldyadic(x : @mpf.RawMpf) -> @json.Json {
  @json.Json::object(
    Map([
      ("sign", @json.Json::number(Double::from_int(x.sign))),
      ("mantissa", @json.Json::string(x.man.to_string())),
      ("exponent2", @json.Json::number(Double::from_int(x.exp))),
    ]),
  )
}

///|
fn lj(x : LI) -> @json.Json {
  @json.Json::object(
    Map([
      ("estimate", @json.Json::number(lmid(x))),
      ("lower_exact", ldyadic(x.lo)),
      ("upper_exact", ldyadic(x.hi)),
      ("width_estimate", @json.Json::number(lwidth(x))),
    ]),
  )
}

///|
fn ljarray(xs : Array[LI]) -> @json.Json {
  let out : Array[@json.Json] = []
  for x in xs {
    out.push(lj(x))
  }
  @json.Json::array(out)
}

///|
fn ljmatrix(xs : Array[LI], rows : Int32, cols : Int32) -> @json.Json {
  let out : Array[@json.Json] = []
  for i = 0; i < rows; i = i + 1 {
    let row : Array[LI] = []
    for j = 0; j < cols; j = j + 1 {
      row.push(xs[i * cols + j])
    }
    out.push(ljarray(row))
  }
  @json.Json::array(out)
}

///|
fn lrelu_pair(x : LI, y : LI, cross : LI) -> (LI, LI) {
  let norm = lsqrt(lmul(x, y))
  if @mpf.is_zero(norm.hi) {
    return (lint(0), lint(0))
  }
  if @mpf.mpf_le(norm.lo, @mpf.fzero) {
    return (
      @mpi.mpi_make(@mpf.fzero, ldiv(norm, lint(2)).hi),
      @mpi.mpi_make(@mpf.fzero, li(0.5).hi),
    )
  }
  let rho = lclamp(ldiv(cross, norm), lint(-1), lint(1))
  let pi = @mpi.mpi_pi(96)
  // atan2(sqrt(1-rho^2),rho) avoids unsupported interval acos.
  let angle = @mpi.mpi_atan2(lsqrt(lsub(lint(1), lsquare(rho))), rho, 96)
  let slope = ldiv(lsub(pi, angle), lmul(lint(2), pi))
  let value = lmul(
    norm,
    ldiv(
      ladd(lsqrt(lsub(lint(1), lsquare(rho))), lmul(lsub(pi, angle), rho)),
      lmul(lint(2), pi),
    ),
  )
  (lnonnegative(value), lclamp(slope, lint(0), li(0.5)))
}

///|
fn lnormal_cdf(x : LI) -> LI {
  // Integrate the exp(-u^2/2) series with an explicit alternating remainder.
  // Cubature endpoints lie in [-6,6]; do not use an erf last-term heuristic.
  if @mpf.mpf_gt(labs(x).hi, lint(6).hi) {
    abort("Gaussian mass series domain exceeds six standard deviations")
  }
  let xx = ldiv(lsquare(x), lint(2))
  let mut term = x
  let mut sum = x
  for k = 0; k < 160; k = k + 1 {
    term = lneg(
      ldiv(lmul(term, lmul(xx, lint(2 * k + 1))), lint((k + 1) * (2 * k + 3))),
    )
    sum = ladd(sum, term)
  }
  let next = ldiv(lmul(labs(term), lmul(xx, lint(321))), lint(161 * 323))
  let integral = ldiv(lball(sum, next), lsqrt(lmul(lint(2), @mpi.mpi_pi(96))))
  lclamp(ladd(li(0.5), integral), lint(0), lint(1))
}
