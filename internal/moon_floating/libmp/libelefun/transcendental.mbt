///|
fn work_prec(prec : Int32) -> Int32 {
  if prec > 0 {
    prec + 24
  } else {
    80
  }
}

///|
fn tiny_enough(x : @mpf.RawMpf, bits : Int32) -> Bool {
  if @mpf.is_zero(x) {
    true
  } else if !@mpf.is_finite(x) {
    false
  } else {
    x.exp + x.bc <= -bits
  }
}

///|
fn abs_mpf(x : @mpf.RawMpf, prec : Int32) -> @mpf.RawMpf {
  @mpf.mpf_abs(x, prec, @mpf.round_nearest)
}

///|
// Internal series denominators and radicands are validated by their callers.
// Return NaN if an invariant is ever violated instead of aborting the process.
fn div_or_nan(
  x : @mpf.RawMpf,
  y : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  @mpf.mpf_div(x, y, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn rdiv_int_or_nan(
  n : Int32,
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  @mpf.mpf_rdiv_int(n, x, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn sqrt_or_nan(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  @mpf.mpf_sqrt(x, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn hypot_or_nan(
  x : @mpf.RawMpf,
  y : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  @mpf.mpf_hypot(x, y, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn ln_positive_or_nan(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  mpf_ln(x, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn log_positive_or_nan(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  mpf_log(x, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn nthroot_or_nan(
  x : @mpf.RawMpf,
  n : Int32,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  mpf_nthroot(x, n, prec, rnd) catch {
    _ => @mpf.fnan
  }
}

///|
fn atan_series_small(x : @mpf.RawMpf, wp : Int32) -> @mpf.RawMpf {
  let x2 = @mpf.mpf_mul(x, x, wp, @mpf.round_nearest)
  let mut term = x
  let mut sum = x
  let mut k = 0
  while k < 20000 {
    let num = 2 * k + 1
    let den = num + 2
    term = @mpf.mpf_mul(term, x2, wp, @mpf.round_nearest)
    term = @mpf.mpf_mul_int(term, -num, wp, @mpf.round_nearest)
    term = div_or_nan(term, @mpf.from_int(den), wp, @mpf.round_nearest)
    sum = @mpf.mpf_add(sum, term, wp, @mpf.round_nearest)
    if tiny_enough(abs_mpf(term, wp), wp + 8) {
      break
    }
    k += 1
  }
  sum
}

///|
fn ln_series_near_one(y : @mpf.RawMpf, wp : Int32) -> @mpf.RawMpf {
  let one = @mpf.fone
  let t = div_or_nan(
    @mpf.mpf_sub(y, one, wp, @mpf.round_nearest),
    @mpf.mpf_add(y, one, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  let t2 = @mpf.mpf_mul(t, t, wp, @mpf.round_nearest)
  let mut term = t
  let mut sum = t
  let mut n = 1
  while n < 50000 {
    term = @mpf.mpf_mul(term, t2, wp, @mpf.round_nearest)
    let frac = div_or_nan(
      term,
      @mpf.from_int(2 * n + 1),
      wp,
      @mpf.round_nearest,
    )
    sum = @mpf.mpf_add(sum, frac, wp, @mpf.round_nearest)
    if tiny_enough(abs_mpf(frac, wp), wp + 10) {
      break
    }
    n += 1
  }
  @mpf.mpf_mul_int(sum, 2, wp, @mpf.round_nearest)
}

///|
fn exp_series_small(x : @mpf.RawMpf, wp : Int32) -> @mpf.RawMpf {
  let mut term = @mpf.fone
  let mut sum = @mpf.fone
  let mut n = 1
  while n < 50000 {
    term = @mpf.mpf_mul(term, x, wp, @mpf.round_nearest)
    term = div_or_nan(term, @mpf.from_int(n), wp, @mpf.round_nearest)
    sum = @mpf.mpf_add(sum, term, wp, @mpf.round_nearest)
    if tiny_enough(abs_mpf(term, wp), wp + 10) {
      break
    }
    n += 1
  }
  sum
}

///|
pub fn mpf_atan(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_zero(x) {
    return @mpf.fzero
  }
  let wp = work_prec(prec)
  if @mpf.is_inf(x) {
    let half_pi = @mpf.mpf_shift(mpf_pi(wp, @mpf.round_nearest), -1)
    if x.sign == 1 {
      return @mpf.mpf_neg(half_pi, prec, rnd)
    } else {
      return @mpf.mpf_pos(half_pi, prec, rnd)
    }
  }
  let mut y = abs_mpf(x, wp)
  let half = @mpf.from_man_exp(1N, -1, 0, @mpf.round_down)
  let mut scale = 1
  while @mpf.mpf_gt(y, half) && scale < 1 << 16 {
    let y2 = @mpf.mpf_mul(y, y, wp, @mpf.round_nearest)
    let root = sqrt_or_nan(
      @mpf.mpf_add(@mpf.fone, y2, wp, @mpf.round_nearest),
      wp,
      @mpf.round_nearest,
    )
    y = div_or_nan(
      y,
      @mpf.mpf_add(@mpf.fone, root, wp, @mpf.round_nearest),
      wp,
      @mpf.round_nearest,
    )
    scale *= 2
  }
  let mut res = atan_series_small(y, wp)
  if scale != 1 {
    res = @mpf.mpf_mul_int(res, scale, wp, @mpf.round_nearest)
  }
  if x.sign == 1 {
    res = @mpf.mpf_neg(res, wp, @mpf.round_nearest)
  }
  @mpf.mpf_pos(res, prec, rnd)
}

///|
pub fn mpf_pi(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  let wp = work_prec(prec)
  let a = div_or_nan(@mpf.fone, @mpf.from_int(5), wp, @mpf.round_nearest)
  let b = div_or_nan(@mpf.fone, @mpf.from_int(239), wp, @mpf.round_nearest)
  let t1 = mpf_atan(a, wp, @mpf.round_nearest)
  let t2 = mpf_atan(b, wp, @mpf.round_nearest)
  let p = @mpf.mpf_sub(
    @mpf.mpf_mul_int(t1, 16, wp, @mpf.round_nearest),
    @mpf.mpf_mul_int(t2, 4, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  @mpf.mpf_pos(p, prec, rnd)
}

///|
pub fn mpf_atan2(
  y : @mpf.RawMpf,
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(y) || @mpf.is_nan(x) {
    return @mpf.fnan
  }
  let wp = work_prec(prec)
  let sx = @mpf.mpf_sign(x)
  let sy = @mpf.mpf_sign(y)
  if sx == 0 {
    if sy > 0 {
      return @mpf.mpf_shift(mpf_pi(prec, rnd), -1)
    }
    if sy < 0 {
      return @mpf.mpf_neg(@mpf.mpf_shift(mpf_pi(prec, rnd), -1), prec, rnd)
    }
    return @mpf.fzero
  }
  let q = div_or_nan(y, x, wp, @mpf.round_nearest)
  let a = mpf_atan(q, wp, @mpf.round_nearest)
  if sx > 0 {
    return @mpf.mpf_pos(a, prec, rnd)
  }
  let p = mpf_pi(wp, @mpf.round_nearest)
  if sy >= 0 {
    @mpf.mpf_pos(@mpf.mpf_add(a, p, wp, @mpf.round_nearest), prec, rnd)
  } else {
    @mpf.mpf_pos(@mpf.mpf_sub(a, p, wp, @mpf.round_nearest), prec, rnd)
  }
}

///|
pub fn mpf_exp(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      return @mpf.fzero
    } else {
      return @mpf.finf
    }
  }
  if @mpf.is_zero(x) {
    return @mpf.fone
  }
  let wp = work_prec(prec)
  let half = @mpf.from_man_exp(1N, -1, 0, @mpf.round_down)
  let mut r = @mpf.mpf_pos(x, wp, @mpf.round_nearest)
  let mut k = 0
  while @mpf.mpf_gt(abs_mpf(r, wp), half) && k < 2048 {
    r = @mpf.mpf_shift(r, -1)
    k += 1
  }
  let mut y = exp_series_small(r, wp)
  for _ in 0..<k {
    y = @mpf.mpf_mul(y, y, wp, @mpf.round_nearest)
  }
  @mpf.mpf_pos(y, prec, rnd)
}

///|
pub fn mpf_ln(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      raise DomainError("mpf_ln: non-positive input")
    } else {
      return @mpf.finf
    }
  }
  if @mpf.is_zero(x) {
    return @mpf.fninf
  }
  if x.sign == 1 {
    raise DomainError("mpf_ln: non-positive input")
  }
  if x == @mpf.fone {
    return @mpf.fzero
  }
  let wp = work_prec(prec)
  let k = x.exp + x.bc - 1
  let m = @mpf.mpf_shift(x, -k)
  let ln_m = ln_series_near_one(m, wp)
  let ln2 = ln_series_near_one(@mpf.from_int(2), wp)
  let kln2 = @mpf.mpf_mul_int(ln2, k, wp, @mpf.round_nearest)
  let v = @mpf.mpf_add(ln_m, kln2, wp, @mpf.round_nearest)
  @mpf.mpf_pos(v, prec, rnd)
}

///|
fn maybe_integer(x : @mpf.RawMpf) -> Int32? {
  if !@mpf.is_finite(x) || @mpf.is_zero(x) || x.exp < 0 {
    return None
  }
  let v = x.man << x.exp
  if v.bit_length() > 60 {
    return None
  }
  let n = v.to_int()
  let signed_n = if x.sign == 1 { -n } else { n }
  if @mpf.mpf_eq(x, @mpf.from_int(signed_n)) {
    Some(signed_n)
  } else {
    None
  }
}

///|
fn sin_cos_series_small(
  x : @mpf.RawMpf,
  wp : Int32,
) -> (@mpf.RawMpf, @mpf.RawMpf) {
  let x2 = @mpf.mpf_mul(x, x, wp, @mpf.round_nearest)
  let mut sin_term = x
  let mut sin_sum = x
  let mut cos_term = @mpf.fone
  let mut cos_sum = @mpf.fone
  let mut k = 1
  while k < 50000 {
    sin_term = @mpf.mpf_mul(sin_term, x2, wp, @mpf.round_nearest)
    sin_term = @mpf.mpf_mul_int(sin_term, -1, wp, @mpf.round_nearest)
    sin_term = div_or_nan(
      sin_term,
      @mpf.from_int(2 * k),
      wp,
      @mpf.round_nearest,
    )
    sin_term = div_or_nan(
      sin_term,
      @mpf.from_int(2 * k + 1),
      wp,
      @mpf.round_nearest,
    )
    sin_sum = @mpf.mpf_add(sin_sum, sin_term, wp, @mpf.round_nearest)
    cos_term = @mpf.mpf_mul(cos_term, x2, wp, @mpf.round_nearest)
    cos_term = @mpf.mpf_mul_int(cos_term, -1, wp, @mpf.round_nearest)
    cos_term = div_or_nan(
      cos_term,
      @mpf.from_int(2 * k - 1),
      wp,
      @mpf.round_nearest,
    )
    cos_term = div_or_nan(
      cos_term,
      @mpf.from_int(2 * k),
      wp,
      @mpf.round_nearest,
    )
    cos_sum = @mpf.mpf_add(cos_sum, cos_term, wp, @mpf.round_nearest)
    if tiny_enough(abs_mpf(sin_term, wp), wp + 10) &&
      tiny_enough(abs_mpf(cos_term, wp), wp + 10) {
      break
    }
    k += 1
  }
  (sin_sum, cos_sum)
}

///|
fn sin_cos_reduced(x : @mpf.RawMpf, wp : Int32) -> (@mpf.RawMpf, @mpf.RawMpf) {
  let pi = mpf_pi(wp, @mpf.round_nearest)
  let two_pi = @mpf.mpf_mul_int(pi, 2, wp, @mpf.round_nearest)
  let half_pi = @mpf.mpf_shift(pi, -1)
  let quarter_pi = @mpf.mpf_shift(pi, -2)
  let neg_half_pi = @mpf.mpf_neg(half_pi, 0, @mpf.round_down)
  let neg_quarter_pi = @mpf.mpf_neg(quarter_pi, 0, @mpf.round_down)
  let mut y = @mpf.mpf_pos(x, wp, @mpf.round_nearest)
  let turns = @mpf.mpf_nint(
    div_or_nan(y, two_pi, wp, @mpf.round_nearest),
    0,
    @mpf.round_nearest,
  )
  y = @mpf.mpf_sub(
    y,
    @mpf.mpf_mul(turns, two_pi, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  let mut cos_sign = 1
  if @mpf.mpf_gt(y, half_pi) {
    y = @mpf.mpf_sub(pi, y, wp, @mpf.round_nearest)
    cos_sign = -1
  } else if @mpf.mpf_lt(y, neg_half_pi) {
    y = @mpf.mpf_neg(
      @mpf.mpf_add(pi, y, wp, @mpf.round_nearest),
      wp,
      @mpf.round_nearest,
    )
    cos_sign = -1
  }
  let (s0, c0) = if @mpf.mpf_gt(y, quarter_pi) {
    let t = @mpf.mpf_sub(half_pi, y, wp, @mpf.round_nearest)
    let (s, c) = sin_cos_series_small(t, wp)
    (c, s)
  } else if @mpf.mpf_lt(y, neg_quarter_pi) {
    let t = @mpf.mpf_add(half_pi, y, wp, @mpf.round_nearest)
    let (s, c) = sin_cos_series_small(t, wp)
    (@mpf.mpf_neg(c, wp, @mpf.round_nearest), s)
  } else {
    sin_cos_series_small(y, wp)
  }
  let s = s0
  let mut c = c0
  if cos_sign == -1 {
    c = @mpf.mpf_neg(c, wp, @mpf.round_nearest)
  }
  (s, c)
}

///|
pub fn mpf_log(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  mpf_ln(x, prec, rnd)
}

///|
pub fn mpf_log1p(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      raise DomainError("mpf_log1p: x must be >= -1")
    } else {
      return @mpf.finf
    }
  }
  if @mpf.is_zero(x) {
    return @mpf.fzero
  }
  if @mpf.mpf_eq(x, @mpf.fnone) {
    return @mpf.fninf
  }
  if x.sign == 1 && @mpf.mpf_gt(@mpf.mpf_neg(x, 0, @mpf.round_down), @mpf.fone) {
    raise DomainError("mpf_log1p: x must be >= -1")
  }
  let wp = work_prec(prec) + 10
  let u = @mpf.mpf_add(@mpf.fone, x, wp * 2, @mpf.round_nearest)
  if @mpf.is_zero(u) {
    return @mpf.fninf
  }
  if u.sign == 1 {
    raise DomainError("mpf_log1p: x must be >= -1")
  }
  let lnu = ln_positive_or_nan(u, wp, @mpf.round_nearest)
  let den = @mpf.mpf_sub(u, @mpf.fone, wp, @mpf.round_nearest)
  let corr = if @mpf.is_zero(den) {
    @mpf.fone
  } else {
    div_or_nan(x, den, wp, @mpf.round_nearest)
  }
  @mpf.mpf_pos(@mpf.mpf_mul(lnu, corr, wp, @mpf.round_nearest), prec, rnd)
}

///|
pub fn mpf_sin(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) || @mpf.is_inf(x) {
    return @mpf.fnan
  }
  if @mpf.is_zero(x) {
    return @mpf.fzero
  }
  let wp = work_prec(prec) + 8
  let (s, _) = sin_cos_reduced(x, wp)
  @mpf.mpf_pos(s, prec, rnd)
}

///|
pub fn mpf_cos(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) || @mpf.is_inf(x) {
    return @mpf.fnan
  }
  if @mpf.is_zero(x) {
    return @mpf.fone
  }
  let wp = work_prec(prec) + 8
  let (_, c) = sin_cos_reduced(x, wp)
  @mpf.mpf_pos(c, prec, rnd)
}

///|
pub fn mpf_tan(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) || @mpf.is_inf(x) {
    return @mpf.fnan
  }
  let wp = work_prec(prec) + 8
  let (s, c) = sin_cos_reduced(x, wp)
  @mpf.mpf_pos(div_or_nan(s, c, wp, @mpf.round_nearest), prec, rnd)
}

///|
pub fn mpf_sinh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    return x
  }
  let wp = work_prec(prec) + 8
  let ex = mpf_exp(x, wp, @mpf.round_nearest)
  let enx = mpf_exp(
    @mpf.mpf_neg(x, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  @mpf.mpf_pos(
    @mpf.mpf_shift(@mpf.mpf_sub(ex, enx, wp, @mpf.round_nearest), -1),
    prec,
    rnd,
  )
}

///|
pub fn mpf_cosh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    return @mpf.finf
  }
  let wp = work_prec(prec) + 8
  let ex = mpf_exp(x, wp, @mpf.round_nearest)
  let enx = mpf_exp(
    @mpf.mpf_neg(x, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  @mpf.mpf_pos(
    @mpf.mpf_shift(@mpf.mpf_add(ex, enx, wp, @mpf.round_nearest), -1),
    prec,
    rnd,
  )
}

///|
pub fn mpf_tanh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      return @mpf.fnone
    } else {
      return @mpf.fone
    }
  }
  let wp = work_prec(prec) + 8
  let sh = mpf_sinh(x, wp, @mpf.round_nearest)
  let ch = mpf_cosh(x, wp, @mpf.round_nearest)
  @mpf.mpf_pos(div_or_nan(sh, ch, wp, @mpf.round_nearest), prec, rnd)
}

///|
pub fn mpf_asin(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    raise DomainError("mpf_asin: |x| must be <= 1")
  }
  let wp = work_prec(prec) + 8
  let ax = @mpf.mpf_abs(x, wp, @mpf.round_nearest)
  if @mpf.mpf_gt(ax, @mpf.fone) {
    raise DomainError("mpf_asin: |x| must be <= 1")
  }
  let t = @mpf.mpf_sub(
    @mpf.fone,
    @mpf.mpf_mul(x, x, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  let root = sqrt_or_nan(t, wp, @mpf.round_nearest)
  mpf_atan2(x, root, prec, rnd)
}

///|
pub fn mpf_acos(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    raise DomainError("mpf_acos: |x| must be <= 1")
  }
  let wp = work_prec(prec) + 8
  let ax = @mpf.mpf_abs(x, wp, @mpf.round_nearest)
  if @mpf.mpf_gt(ax, @mpf.fone) {
    raise DomainError("mpf_acos: |x| must be <= 1")
  }
  let t = @mpf.mpf_sub(
    @mpf.fone,
    @mpf.mpf_mul(x, x, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  let root = sqrt_or_nan(t, wp, @mpf.round_nearest)
  mpf_atan2(root, x, prec, rnd)
}

///|
pub fn mpf_asinh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    return x
  }
  let wp = work_prec(prec) + 8
  let x2 = @mpf.mpf_mul(x, x, wp, @mpf.round_nearest)
  let root = sqrt_or_nan(
    @mpf.mpf_add(x2, @mpf.fone, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  ln_positive_or_nan(@mpf.mpf_add(x, root, wp, @mpf.round_nearest), prec, rnd)
}

///|
pub fn mpf_acosh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      raise DomainError("mpf_acosh: x must be >= 1")
    }
    return @mpf.finf
  }
  if @mpf.mpf_lt(x, @mpf.fone) {
    raise DomainError("mpf_acosh: x must be >= 1")
  }
  if @mpf.mpf_eq(x, @mpf.fone) {
    return @mpf.fzero
  }
  let wp = work_prec(prec) + 8
  let xm1 = @mpf.mpf_sub(x, @mpf.fone, wp, @mpf.round_nearest)
  let xp1 = @mpf.mpf_add(x, @mpf.fone, wp, @mpf.round_nearest)
  let root = @mpf.mpf_mul(
    sqrt_or_nan(xm1, wp, @mpf.round_nearest),
    sqrt_or_nan(xp1, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  ln_positive_or_nan(@mpf.mpf_add(x, root, wp, @mpf.round_nearest), prec, rnd)
}

///|
pub fn mpf_atanh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if @mpf.is_inf(x) {
    raise DomainError("mpf_atanh: |x| must be <= 1")
  }
  if @mpf.mpf_eq(x, @mpf.fone) {
    return @mpf.finf
  }
  if @mpf.mpf_eq(x, @mpf.fnone) {
    return @mpf.fninf
  }
  let wp = work_prec(prec) + 8
  let ax = @mpf.mpf_abs(x, wp, @mpf.round_nearest)
  if @mpf.mpf_gt(ax, @mpf.fone) {
    raise DomainError("mpf_atanh: |x| must be <= 1")
  }
  let ratio = div_or_nan(
    @mpf.mpf_add(@mpf.fone, x, wp, @mpf.round_nearest),
    @mpf.mpf_sub(@mpf.fone, x, wp, @mpf.round_nearest),
    wp,
    @mpf.round_nearest,
  )
  @mpf.mpf_pos(
    @mpf.mpf_shift(ln_positive_or_nan(ratio, wp, @mpf.round_nearest), -1),
    prec,
    rnd,
  )
}

///|
pub fn mpf_pow(
  x : @mpf.RawMpf,
  y : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise {
  if @mpf.is_nan(y) {
    return @mpf.fnan
  }
  if @mpf.is_zero(y) {
    return @mpf.fone
  }
  match maybe_integer(y) {
    Some(n) => @mpf.mpf_pow_int(x, n, prec, rnd)
    None => {
      if @mpf.is_nan(x) {
        return @mpf.fnan
      }
      if @mpf.is_zero(x) {
        if @mpf.mpf_sign(y) > 0 {
          return @mpf.fzero
        } else {
          return @mpf.finf
        }
      }
      if x.sign == 1 {
        raise LibElefunError::DomainError(
          "mpf_pow: negative base with non-integer exponent",
        )
      }
      let wp = work_prec(prec) + 8
      let t = @mpf.mpf_mul(
        y,
        ln_positive_or_nan(x, wp, @mpf.round_nearest),
        wp,
        @mpf.round_nearest,
      )
      @mpf.mpf_pos(mpf_exp(t, wp, @mpf.round_nearest), prec, rnd)
    }
  }
}

///|
pub fn mpf_nthroot(
  x : @mpf.RawMpf,
  n : Int32,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise {
  if n == 0 {
    raise LibElefunError::ValueError("mpf_nthroot: n must be non-zero")
  }
  if @mpf.is_nan(x) {
    return @mpf.fnan
  }
  if n < 0 {
    let wp = work_prec(prec) + 8
    let y = mpf_nthroot(x, -n, wp, @mpf.round_nearest)
    return div_or_nan(@mpf.fone, y, prec, rnd)
  }
  if @mpf.is_inf(x) {
    if x.sign == 1 {
      if (n & 1) == 0 {
        raise LibElefunError::DomainError(
          "mpf_nthroot: even root of negative value",
        )
      }
      return @mpf.fninf
    }
    return @mpf.finf
  }
  if @mpf.is_zero(x) {
    return @mpf.fzero
  }
  if x.sign == 1 && (n & 1) == 0 {
    raise LibElefunError::DomainError(
      "mpf_nthroot: even root of negative value",
    )
  }
  let wp = work_prec(prec) + 8
  let inv_n = rdiv_int_or_nan(1, @mpf.from_int(n), wp, @mpf.round_nearest)
  if x.sign == 1 {
    let ax = @mpf.mpf_abs(x, wp, @mpf.round_nearest)
    @mpf.mpf_neg(mpf_pow(ax, inv_n, prec, rnd), prec, rnd)
  } else {
    mpf_pow(x, inv_n, prec, rnd)
  }
}

///|
pub fn mpf_cbrt(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  nthroot_or_nan(x, 3, prec, rnd)
}

///|
pub fn mpf_e(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  mpf_exp(@mpf.fone, prec, rnd)
}

///|
pub fn mpf_ln2(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  ln_positive_or_nan(@mpf.from_int(2), prec, rnd)
}

///|
pub fn mpf_ln10(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  ln_positive_or_nan(@mpf.from_int(10), prec, rnd)
}

///|
pub fn mpf_sqrtpi(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  let wp = work_prec(prec) + 8
  @mpf.mpf_pos(
    sqrt_or_nan(mpf_pi(wp, @mpf.round_nearest), wp, @mpf.round_nearest),
    prec,
    rnd,
  )
}

///|
pub fn mpf_ln_sqrt2pi(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  let wp = work_prec(prec) + 8
  let two_pi = @mpf.mpf_mul_int(
    mpf_pi(wp, @mpf.round_nearest),
    2,
    wp,
    @mpf.round_nearest,
  )
  @mpf.mpf_pos(
    @mpf.mpf_shift(ln_positive_or_nan(two_pi, wp, @mpf.round_nearest), -1),
    prec,
    rnd,
  )
}

///|
pub fn mpf_phi(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  let wp = work_prec(prec) + 8
  let root5 = sqrt_or_nan(@mpf.from_int(5), wp, @mpf.round_nearest)
  let t = @mpf.mpf_shift(
    @mpf.mpf_add(@mpf.fone, root5, wp, @mpf.round_nearest),
    -1,
  )
  @mpf.mpf_pos(t, prec, rnd)
}

///|
pub fn mpf_degree(prec : Int32, rnd : @mpf.RoundMode) -> @mpf.RawMpf {
  let wp = work_prec(prec) + 8
  @mpf.mpf_pos(
    div_or_nan(
      mpf_pi(wp, @mpf.round_nearest),
      @mpf.from_int(180),
      wp,
      @mpf.round_nearest,
    ),
    prec,
    rnd,
  )
}

///|
pub fn mpf_cos_sin(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
  which~ : Int32 = 0,
  pi~ : Bool = false,
) -> (@mpf.RawMpf, @mpf.RawMpf) {
  let wp = work_prec(prec) + 8
  let arg = if pi {
    @mpf.mpf_mul(mpf_pi(wp, @mpf.round_nearest), x, wp, @mpf.round_nearest)
  } else {
    @mpf.mpf_pos(x, wp, @mpf.round_nearest)
  }
  let (s, c) = sin_cos_reduced(arg, wp)
  let cos_v = @mpf.mpf_pos(c, prec, rnd)
  let sin_v = @mpf.mpf_pos(s, prec, rnd)
  if which == 1 {
    (cos_v, @mpf.fzero)
  } else if which == 2 {
    (sin_v, @mpf.fzero)
  } else if which == 3 {
    (div_or_nan(sin_v, cos_v, prec, rnd), @mpf.fzero)
  } else {
    (cos_v, sin_v)
  }
}

///|
pub fn mpf_cos_sin_pi(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> (@mpf.RawMpf, @mpf.RawMpf) {
  mpf_cos_sin(x, prec, rnd, pi=true)
}

///|
pub fn mpf_sin_pi(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  let (_, s) = mpf_cos_sin(x, prec, rnd, pi=true)
  s
}

///|
pub fn mpf_cos_pi(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  let (c, _) = mpf_cos_sin(x, prec, rnd, pi=true)
  c
}

///|
pub fn mpf_cosh_sinh(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
  tanh~ : Bool = false,
) -> (@mpf.RawMpf, @mpf.RawMpf) {
  if tanh {
    (mpf_tanh(x, prec, rnd), @mpf.fzero)
  } else {
    (mpf_cosh(x, prec, rnd), mpf_sinh(x, prec, rnd))
  }
}

///|
pub fn mpf_log_hypot(
  a : @mpf.RawMpf,
  b : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf {
  if @mpf.is_nan(a) || @mpf.is_nan(b) {
    return @mpf.fnan
  }
  if @mpf.is_zero(a) && @mpf.is_zero(b) {
    return @mpf.fninf
  }
  let wp = work_prec(prec) + 8
  let h = hypot_or_nan(a, b, wp, @mpf.round_nearest)
  log_positive_or_nan(h, prec, rnd)
}

///|
pub fn mpf_expj(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  let _ = (x, prec, rnd)
  raise ComplexResult("mpf_expj: complex result")
}

///|
pub fn mpf_expjpi(
  x : @mpf.RawMpf,
  prec : Int32,
  rnd : @mpf.RoundMode,
) -> @mpf.RawMpf raise LibElefunError {
  let _ = (x, prec, rnd)
  raise ComplexResult("mpf_expjpi: complex result")
}
