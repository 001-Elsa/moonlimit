///|
fn lgpair_json(pair : LGPair, groups : Array[String]) -> @json.Json {
  let contributions : Array[@json.Json] = []
  for g = 0; g < groups.length(); g = g + 1 {
    contributions.push(
      @json.Json::object(
        Map([
          ("parameters", @json.Json::string(groups[g])),
          ("ntk", ljmatrix(pair.tangent[g], pair.rows, pair.cols)),
        ]),
      ),
    )
  }
  @json.Json::object(
    Map([
      ("nngp", ljmatrix(pair.cov, pair.rows, pair.cols)),
      ("ntk", ljmatrix(lgtotal(pair), pair.rows, pair.cols)),
      ("parameter_contributions", @json.Json::array(contributions)),
    ]),
  )
}

///|
fn lgdiagnostics(values : Array[LI], n : Int32) -> @json.Json {
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < i; j = j + 1 {
      ignore(lintersect(values[i * n + j], values[j * n + i]))
    }
  }
  let spectrum = lkernel_spectrum(values, n)
  let eigenvalues = array(field_json(spectrum, "eigenvalues"))
  let mut positive = true
  for value in eigenvalues {
    let lower = field_json(value, "lower_exact")
    let upper = field_json(value, "upper_exact")
    if number_member(upper, "sign") == 1.0 &&
      string(field_json(upper, "mantissa")) != "0" {
      abort("kernel spectrum contradicts positive semidefinite Gram limit")
    }
    if number_member(lower, "sign") == 1.0 &&
      string(field_json(lower, "mantissa")) != "0" {
      positive = false
    }
  }
  @json.Json::object(
    Map([
      ("symmetry", @json.Json::string("all transposed interval pairs overlap")),
      (
        "psd_numeric_status",
        @json.Json::string(
          if positive {
            "nonnegative_spectrum_certified"
          } else {
            "interval_spectrum_straddles_zero; PSD follows from Gram construction"
          },
        ),
      ),
      ("spectrum", spectrum),
    ]),
  )
}

///|
fn lgderivation(node : LGNode) -> @json.Json {
  let rule = match node.kind {
    "input" =>
      "C[a,p;b,q]=dot(x[a,p],x[b,q])/input_channels; no parameter tangent"
    "conv1d" | "linear" =>
      "C_xy=sigma_w^2 average_r C_parent(x),parent(y)+sigma_b^2 for a shared projection family; different centered projection families have zero cross covariance/tangent; Theta_g=sigma_w^2 average_r Theta_parent,g+1[group=g] C_xy"
    "relu" =>
      "Gaussian arc-cosine moment for every parent pair; Gaussian/ReLU cross moment C/2; ReLU/ReLU tangent is quadrant probability times parent tangent; no independence assumption for branches"
    "add" =>
      "C=sum_ij alpha_i alpha_j C_branch_i,branch_j; Theta_g=sum_ij alpha_i alpha_j Theta_branch_i,branch_j; reused nodes and shared parameters retain all cross terms"
    "mean_pool" =>
      "average every spatial covariance and tangent entry across both axes"
    "attention" =>
      "infinite independent heads with fixed d: E[A(QK^T/sqrt(d)) C_V A^T]; NTK Q,K,V,O parameter groups and all upstream groups; Gaussian moment enclosure and adaptive certified quadrature; key bias cancels softmax"
    _ => "unsupported"
  }
  let proof = if node.family == "rademacher" || node.family == "uniform" {
    "bounded centered independent weights; infinite fan-in and finite fourth moments; graph induction preserves jointly iid channel rows; no reuse on parameter descendants; conditional Lindeberg CLT and law of large numbers give the same Gaussian/Tangent rule"
  } else {
    "Gaussian row projections are conditionally Gaussian; finite-depth topological limits make empirical covariances deterministic; Gaussian independent biases preserve closure"
  }
  @json.Json::object(
    Map([
      ("node", @json.Json::string(node.id)),
      ("operator", @json.Json::string(node.kind)),
      ("initialization_family", @json.Json::string(node.family)),
      ("rule", @json.Json::string(rule)),
      ("applicability_proof", @json.Json::string(proof)),
      ("joint_gaussian_coordinates", @json.Json::boolean(node.gaussian)),
      ("positions", @json.Json::number(Double::from_int(node.positions))),
    ]),
  )
}

///|
fn lgcritical_grid(c : LGCompiler, config : @json.Json) -> @json.Json {
  let output = lgfind(c, string(field_json(config, "output")))
  if c.nodes[output].positions != c.nodes[0].positions {
    abort("critical repeated block must preserve spatial shape")
  }
  let low = optional_number(config, "low", 0.25)
  let high = optional_number(config, "high", 2.0)
  let count = lgint(config, "cells", 4)
  let epsilon = optional_number(config, "epsilon", 0.01)
  let refinement = lgint(config, "refinement_depth", 4)
  if refinement < 0 || refinement > 8 {
    abort("critical refinement depth must be 0..8")
  }
  let qlow = optional_number(config, "q_low", 0.000001)
  let qhigh = optional_number(config, "q_high", 100.0)
  if low <= 0.0 ||
    high <= low ||
    count < 1 ||
    count > 32 ||
    epsilon <= 0.0 ||
    qlow <= 0.0 ||
    qhigh <= qlow ||
    !low.is_finite() ||
    !high.is_finite() ||
    !qhigh.is_finite() ||
    !qlow.is_finite() ||
    !epsilon.is_finite() {
    abort("invalid critical parameter or variance domain")
  }
  let singles : Array[@json.Json] = []
  for i = 0; i < count; i = i + 1 {
    let left = ladd(
      li(low),
      ldiv(lmul(lsub(li(high), li(low)), lint(i)), lint(count)),
    )
    let right = ladd(
      li(low),
      ldiv(lmul(lsub(li(high), li(low)), lint(i + 1)), lint(count)),
    )
    let box = @mpi.mpi_make(left.lo, right.hi)
    lgcritical_refine(
      c, output, qlow, qhigh, box, box, epsilon, refinement, true, singles,
    )
  }
  let grid : Array[@json.Json] = []
  let surface = optional_field(config, "surface")
  match surface {
    Some(s) => {
      let fl = optional_number(s, "feature_low", low)
      let fh = optional_number(s, "feature_high", high)
      let al = optional_number(s, "attention_low", low)
      let ah = optional_number(s, "attention_high", high)
      let steps = lgint(s, "cells", count)
      if fl <= 0.0 ||
        fh <= fl ||
        al <= 0.0 ||
        ah <= al ||
        steps < 1 ||
        steps > 16 ||
        !fl.is_finite() ||
        !fh.is_finite() ||
        !al.is_finite() ||
        !ah.is_finite() {
        abort("invalid critical surface domain")
      }
      for i = 0; i < steps; i = i + 1 {
        let left = ladd(
          li(fl),
          ldiv(lmul(lsub(li(fh), li(fl)), lint(i)), lint(steps)),
        )
        let right = ladd(
          li(fl),
          ldiv(lmul(lsub(li(fh), li(fl)), lint(i + 1)), lint(steps)),
        )
        for j = 0; j < steps; j = j + 1 {
          let bottom = ladd(
            li(al),
            ldiv(lmul(lsub(li(ah), li(al)), lint(j)), lint(steps)),
          )
          let top = ladd(
            li(al),
            ldiv(lmul(lsub(li(ah), li(al)), lint(j + 1)), lint(steps)),
          )
          lgcritical_refine(
            c,
            output,
            qlow,
            qhigh,
            @mpi.mpi_make(left.lo, right.hi),
            @mpi.mpi_make(bottom.lo, top.hi),
            epsilon,
            refinement,
            false,
            grid,
          )
        }
      }
    }
    None => ()
  }
  @json.Json::object(
    Map([
      ("repeated_block_output", @json.Json::string(c.nodes[output].id)),
      (
        "criterion",
        @json.Json::string(
          "full spatial covariance-map Jacobian spectral radius relative to 1 +/- epsilon; fixed point on the declared positive variance domain",
        ),
      ),
      ("single_parameter_cover", @json.Json::array(singles)),
      ("two_parameter_surface_cover", @json.Json::array(grid)),
      ("no_coverage_gaps", @json.Json::boolean(true)),
      ("refinement_depth", @json.Json::number(Double::from_int(refinement))),
      ("epsilon", @json.Json::number(epsilon)),
      (
        "scope",
        @json.Json::string(
          "all spatial symmetric perturbations at the homogeneous fixed-point branch; no claim that other fixed-point branches do not exist outside the specified variance domain",
        ),
      ),
    ]),
  )
}

///|
fn lgall_widths(xs : Array[LI], tolerance : Double) -> Bool {
  for value in xs {
    if !lsmall(value, li(tolerance)) {
      return false
    }
  }
  true
}

///|
pub fn compile_final_json(input : String) -> String {
  let spec = try! @json.parse(input)
  let samples : Array[Array[Array[Double]]] = try! @json.from_json(
    field_json(spec, "samples"),
  )
  if samples.length() < 2 || samples.length() > 16 {
    abort("sample resource budget: 2..16")
  }
  let t = samples[0].length()
  if t < 1 || t > 8 {
    abort("sequence resource budget: 1..8")
  }
  let d = samples[0][0].length()
  if d < 1 || d > 64 {
    abort("input-channel resource budget: 1..64")
  }
  for sample in samples {
    if sample.length() != t {
      abort("samples must have equal sequence length")
    }
    for token in sample {
      if token.length() != d {
        abort("tokens must have equal input-channel count")
      }
      for value in token {
        if !value.is_finite() {
          abort("sample contains nonfinite values")
        }
      }
    }
  }
  let c = lgparse(spec, samples)
  let output = lgfind(c, string(field_json(spec, "output")))
  if c.nodes[output].positions != 1 || !c.nodes[output].gaussian {
    abort("output must be a Gaussian scalar readout after spatial pooling")
  }
  let pair = lgpair(c, output, output)
  let labels : Array[Double] = try! @json.from_json(field_json(spec, "labels"))
  let train = labels.length()
  if train < 1 || train >= c.n {
    abort("labels must cover training samples and leave test samples")
  }
  for value in labels {
    if !value.is_finite() {
      abort("nonfinite label")
    }
  }
  let times : Array[Double] = try! @json.from_json(field_json(spec, "times"))
  if times.is_empty() || times.length() > 64 {
    abort("need 1..64 time points")
  }
  for time in times {
    if !time.is_finite() || time < 0.0 {
      abort("invalid flow time")
    }
  }
  let budget = field_json(spec, "error_budget")
  let kernel_tolerance = optional_number(budget, "kernels", 0.1)
  let flow_tolerance = optional_number(budget, "dynamics", 0.1)
  let max_steps = lgint(budget, "max_ode_steps", 256)
  if kernel_tolerance <= 0.0 ||
    flow_tolerance <= 0.0 ||
    max_steps < 16 ||
    max_steps > 4096 ||
    !kernel_tolerance.is_finite() ||
    !flow_tolerance.is_finite() {
    abort("invalid certified error budget")
  }
  let trace : Array[@json.Json] = []
  let derivation : Array[@json.Json] = []
  let ledger : Array[@json.Json] = []
  let cross : Array[@json.Json] = []
  let mut all_kernels_precise = true
  for i = 0; i < c.nodes.length(); i = i + 1 {
    let node = c.nodes[i]
    let state = lgpair(c, i, i)
    let precise = lgall_widths(state.cov, kernel_tolerance) &&
      lgall_widths(lgtotal(state), kernel_tolerance)
    if !precise {
      all_kernels_precise = false
    }
    trace.push(
      @json.Json::object(
        Map([
          ("node", @json.Json::string(node.id)),
          ("kernels", lgpair_json(state, c.groups)),
          ("nngp_diagnostics", lgdiagnostics(state.cov, state.rows)),
          ("ntk_diagnostics", lgdiagnostics(lgtotal(state), state.rows)),
          (
            "status",
            @json.Json::string(
              if precise {
                "precision_attained"
              } else {
                "budget_undetermined"
              },
            ),
          ),
        ]),
      ),
    )
    derivation.push(lgderivation(node))
    let mut width = 0.0
    for value in state.cov {
      if lwidth(value) > width {
        width = lwidth(value)
      }
    }
    for value in lgtotal(state) {
      if lwidth(value) > width {
        width = lwidth(value)
      }
    }
    ledger.push(
      @json.Json::object(
        Map([
          ("node", @json.Json::string(node.id)),
          ("max_enclosure_width", @json.Json::number(width)),
          (
            "error_sources",
            @json.Json::string(
              if node.kind == "attention" {
                "inherited kernel intervals + Gaussian expectation remainder + directed rounding"
              } else {
                "inherited intervals + directed rounding"
              },
            ),
          ),
          (
            "attention_integration",
            match c.quadrature_log.get(node.id) {
              Some(report) => report
              None => @json.Json::null()
            },
          ),
        ]),
      ),
    )
    for j = 0; j < i; j = j + 1 {
      if c.nodes[j].infinite != node.infinite {
        continue
      }
      let p = lgpair(c, i, j)
      cross.push(
        @json.Json::object(
          Map([
            ("left", @json.Json::string(node.id)),
            ("right", @json.Json::string(c.nodes[j].id)),
            ("nngp_cross", ljmatrix(p.cov, p.rows, p.cols)),
            ("ntk_cross", ljmatrix(lgtotal(p), p.rows, p.cols)),
          ]),
        ),
      )
    }
  }
  let loss = optional_string(spec, "loss", "squared")
  let dynamics = if loss == "squared" {
    lgsquared_flow(pair, train, labels, times, flow_tolerance)
  } else {
    let binary = loss == "binary_cross_entropy"
    if !binary && loss != "multiclass_cross_entropy" {
      abort("unknown kernel-space loss")
    }
    let classes = if binary { 1 } else { lgint(spec, "classes", 2) }
    if classes < 1 || classes > 8 || classes * c.n > 48 {
      abort("class dimension exceeds flow resource budget")
    }
    for label in labels {
      if binary && label != 0.0 && label != 1.0 {
        abort("binary labels must be 0 or 1")
      }
      if !binary &&
        (
          label < 0.0 ||
          label >= Double::from_int(classes) ||
          label != Double::from_int(label.to_int())
        ) {
        abort("multiclass labels must be class indices")
      }
    }
    lgce_flow(
      pair, train, labels, times, classes, binary, max_steps, flow_tolerance,
    )
  }
  let mut dynamics_precise = true
  for point in array(field_json(dynamics, "points")) {
    if string(field_json(point, "status")) != "precision_attained" {
      dynamics_precise = false
    }
  }
  let result = @json.Json::object(
    Map([
      ("schema", @json.Json::string("moonlimit/final-1")),
      (
        "status",
        @json.Json::string(
          if all_kernels_precise && dynamics_precise {
            "requested_kernel_and_dynamics_precision_attained"
          } else {
            "budget_undetermined"
          },
        ),
      ),
      ("kernel_precision_attained", @json.Json::boolean(all_kernels_precise)),
      ("dynamics_precision_attained", @json.Json::boolean(dynamics_precise)),
      ("certified_enclosures", @json.Json::boolean(true)),
      (
        "applicability",
        @json.Json::object(
          Map([
            ("accepted", @json.Json::boolean(true)),
            (
              "limit_order",
              @json.Json::string(
                "topological channel limits; attention head-count limit with fixed per-head dimension",
              ),
            ),
            (
              "bounded_initialization",
              @json.Json::string(
                "sufficient iid-channel/finite-moment/Lindeberg conditions checked by graph induction; finite fan-in non-Gaussian projections rejected",
              ),
            ),
            (
              "shared_parameters",
              @json.Json::string(
                "parallel projection reuse accepted; descendant reuse rejected with failed hypothesis",
              ),
            ),
          ]),
        ),
      ),
      ("output_kernels", lgpair_json(pair, c.groups)),
      ("layer_trace", @json.Json::array(trace)),
      ("cross_trace", @json.Json::array(cross)),
      ("derivation", @json.Json::array(derivation)),
      ("dynamics", dynamics),
      ("critical", lgcritical_grid(c, field_json(spec, "critical"))),
      (
        "error_ledger",
        @json.Json::object(
          Map([
            (
              "arithmetic",
              @json.Json::string(
                "CAIMEOX/moon_floating 0.3.1, directed rounding, 96 bits",
              ),
            ),
            (
              "endpoints",
              @json.Json::string(
                "exact dyadics (-1)^sign * mantissa * 2^exponent2; decimal estimates are display only",
              ),
            ),
            (
              "input_semantics",
              @json.Json::string(
                "JSON numbers are accepted as IEEE binary64 values; their exact bit patterns are lifted to 96-bit intervals without a decimal roundtrip",
              ),
            ),
            ("kernel_tolerance", @json.Json::number(kernel_tolerance)),
            ("dynamics_tolerance", @json.Json::number(flow_tolerance)),
            ("stages", @json.Json::array(ledger)),
            (
              "psd",
              @json.Json::string(
                "exact kernels are Gram limits; no projection or eigenvalue clipping is applied; entrywise enclosures need not make every selected matrix PSD",
              ),
            ),
          ]),
        ),
      ),
    ]),
  )
  result.stringify(indent=2)
}
