///|
fn field_json(j : @json.Json, key : String) -> @json.Json {
  match j {
    @json.Json::Object(m) => m.get(key).unwrap()
    _ => abort("expected JSON object")
  }
}

///|
fn number(j : @json.Json) -> Double {
  match j {
    @json.Json::Number(x, ..) => x
    _ => abort("expected JSON number")
  }
}

///|
fn number_member(j : @json.Json, key : String) -> Double {
  number(field_json(j, key))
}

///|
fn optional_number(j : @json.Json, key : String, default : Double) -> Double {
  match j {
    @json.Json::Object(m) =>
      match m.get(key) {
        Some(x) => number(x)
        None => default
      }
    _ => default
  }
}

///|
fn optional_int(j : @json.Json, key : String, default : Int32) -> Int32 {
  optional_number(j, key, Double::from_int(default)).to_int()
}

///|
fn optional_string(j : @json.Json, key : String, default : String) -> String {
  match j {
    @json.Json::Object(m) =>
      match m.get(key) {
        Some(x) => string(x)
        None => default
      }
    _ => default
  }
}

///|
fn string(j : @json.Json) -> String {
  match j {
    @json.Json::String(x) => x
    _ => abort("expected JSON string")
  }
}

///|
fn array(j : @json.Json) -> Array[@json.Json] {
  match j {
    @json.Json::Array(x) => x
    _ => abort("expected JSON array")
  }
}

///|
fn optional_field(j : @json.Json, key : String) -> @json.Json? {
  match j {
    @json.Json::Object(m) => m.get(key)
    _ => None
  }
}

///|
fn parse_steps(
  j : @json.Json,
  head_dim : Int32,
  default_family : String,
) -> Array[FeatureStep] {
  let out : Array[FeatureStep] = []
  let mut infinite_input = false
  for entry in array(j) {
    let kind = string(field_json(entry, "kind"))
    let family = optional_string(entry, "family", default_family)
    if optional_string(entry, "scaling", "fan_in") != "fan_in" ||
      optional_field(entry, "independent") == Some(@json.Json::boolean(false)) ||
      optional_field(entry, "zero_mean") == Some(@json.Json::boolean(false)) {
      abort("each layer requires independent zero-mean fan-in initialization")
    }
    if family != "gaussian" && family != "rademacher" && family != "uniform" {
      abort("unknown independent initialization family")
    }
    if family != "gaussian" &&
      !infinite_input &&
      kind != "relu" &&
      kind != "mean_pool" {
      abort(
        "bounded first-layer weights with finite fan-in need a different limit rule",
      )
    }
    let repeat = optional_int(entry, "repeat", 1)
    if repeat < 1 || repeat > 8 {
      abort("repeat must be between 1 and 8")
    }
    let layer = match kind {
      "conv1d" =>
        Layer::Conv1D(
          optional_int(entry, "radius", 0),
          number_member(entry, "wvar"),
          optional_number(entry, "bvar", 0.0),
        )
      "linear" =>
        Layer::Linear(
          number_member(entry, "wvar"),
          optional_number(entry, "bvar", 0.0),
        )
      "relu" => Layer::Relu
      "mean_pool" => Layer::MeanPool
      "residual" =>
        Layer::Residual(
          optional_int(entry, "radius", 0),
          number_member(entry, "wvar1"),
          optional_number(entry, "bvar1", 0.0),
          number_member(entry, "wvar2"),
          number_member(entry, "alpha"),
        )
      "attention" =>
        Layer::Attention(
          number_member(entry, "qvar"),
          number_member(entry, "kvar"),
          number_member(entry, "vvar"),
          optional_number(entry, "ovar", 1.0),
        )
      "masked_attention" => {
        let mask : Array[Array[Bool]] = match entry {
          @json.Json::Object(fields) =>
            match fields.get("mask") {
              Some(value) => try! @json.from_json(value)
              None => []
            }
          _ => []
        }
        Layer::MaskedAttention({
          qvar: number_member(entry, "qvar"),
          kvar: number_member(entry, "kvar"),
          vvar: number_member(entry, "vvar"),
          ovar: optional_number(entry, "ovar", 1.0),
          qbias: optional_number(entry, "qbias", 0.0),
          kbias: optional_number(entry, "kbias", 0.0),
          vbias: optional_number(entry, "vbias", 0.0),
          obias: optional_number(entry, "obias", 0.0),
          head_dim,
          mask,
        })
      }
      _ => abort("unknown layer kind")
    }
    match layer {
      Conv1D(radius, wvar, bvar) =>
        if radius < 0 ||
          radius > 2 ||
          !wvar.is_finite() ||
          !bvar.is_finite() ||
          wvar < 0.0 ||
          bvar < 0.0 {
          abort("invalid convolution radius or variance")
        }
      Linear(wvar, bvar) =>
        if !wvar.is_finite() || !bvar.is_finite() || wvar < 0.0 || bvar < 0.0 {
          abort("invalid linear variance")
        }
      Residual(radius, wvar1, bvar1, wvar2, alpha) =>
        if radius < 0 ||
          radius > 2 ||
          !wvar1.is_finite() ||
          !bvar1.is_finite() ||
          !wvar2.is_finite() ||
          !alpha.is_finite() ||
          wvar1 < 0.0 ||
          bvar1 < 0.0 ||
          wvar2 < 0.0 ||
          alpha < 0.0 {
          abort("invalid residual parameters")
        }
      Attention(qvar, kvar, vvar, ovar) =>
        if !qvar.is_finite() ||
          !kvar.is_finite() ||
          !vvar.is_finite() ||
          !ovar.is_finite() ||
          qvar < 0.0 ||
          kvar < 0.0 ||
          vvar < 0.0 ||
          ovar < 0.0 {
          abort("attention variances must be nonnegative")
        }
      MaskedAttention(config) => {
        let variances = [
          config.qvar,
          config.kvar,
          config.vvar,
          config.ovar,
          config.qbias,
          config.kbias,
          config.vbias,
          config.obias,
        ]
        for variance in variances {
          if !variance.is_finite() || variance < 0.0 {
            abort("masked attention variances must be finite and nonnegative")
          }
        }
      }
      Relu => ()
      MeanPool => ()
    }
    if family != "gaussian" {
      match layer {
        Conv1D(_, _, bvar) | Linear(_, bvar) =>
          if bvar != 0.0 {
            abort("bounded weight family currently requires zero bias variance")
          }
        Residual(_, _, bvar1, _, _) =>
          if bvar1 != 0.0 {
            abort("bounded residual weights require zero bias variance")
          }
        MaskedAttention(config) =>
          if config.qbias != 0.0 ||
            config.kbias != 0.0 ||
            config.vbias != 0.0 ||
            config.obias != 0.0 {
            abort("bounded attention weights require zero bias variance")
          }
        _ => ()
      }
    }
    match layer {
      Conv1D(_, _, _)
      | Linear(_, _)
      | Residual(_, _, _, _, _)
      | Attention(_, _, _, _)
      | MaskedAttention(_) => infinite_input = true
      _ => ()
    }
    out.push({ layer, repeat, })
  }
  out
}

///|
fn validate_layer_sequence(steps : Array[FeatureStep]) -> Unit {
  if steps.is_empty() {
    abort("at least one feature layer is required")
  }
  let mut infinite_channels = false
  let mut gaussian_coordinates = false
  for step in steps {
    for rep = 0; rep < step.repeat; rep = rep + 1 {
      match step.layer {
        Conv1D(_, _, _) => {
          infinite_channels = true
          gaussian_coordinates = true
        }
        Linear(_, _) => {
          infinite_channels = true
          gaussian_coordinates = true
        }
        Attention(_, _, _, _) => {
          infinite_channels = true
          gaussian_coordinates = true
        }
        MaskedAttention(_) => {
          infinite_channels = true
          gaussian_coordinates = true
        }
        Relu => {
          if !gaussian_coordinates {
            abort(
              "ReLU requires Gaussian preactivations; add a linear layer first",
            )
          }
          gaussian_coordinates = false
        }
        MeanPool => ()
        Residual(_, _, _, _, _) =>
          if !infinite_channels {
            abort("residual shortcut requires infinite-width input channels")
          }
      }
    }
  }
}

///|
fn jnumbers(xs : Array[Double]) -> @json.Json {
  let out : Array[@json.Json] = []
  for x in xs {
    out.push(@json.Json::number(x))
  }
  @json.Json::array(out)
}

///|
fn jmatrix(flat : Array[Double], n : Int32) -> @json.Json {
  let rows : Array[@json.Json] = []
  for i = 0; i < n; i = i + 1 {
    let row = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      row[j] = flat[i * n + j]
    }
    rows.push(jnumbers(row))
  }
  @json.Json::array(rows)
}

///|
fn jstate(s : KernelState) -> @json.Json {
  let m = s.n * s.t
  @json.Json::object(
    Map([
      ("samples", @json.Json::number(Double::from_int(s.n))),
      ("positions", @json.Json::number(Double::from_int(s.t))),
      ("nngp", jmatrix(s.cov, m)),
      ("ntk", jmatrix(s.ntk, m)),
    ]),
  )
}

///|
fn jflow(p : FlowPoint) -> @json.Json {
  @json.Json::object(
    Map([
      ("time", @json.Json::number(p.time)),
      ("train_mean", jnumbers(p.train_mean)),
      ("train_variance", jnumbers(p.train_variance)),
      ("train_expected_loss", jnumbers(p.train_loss)),
      ("test_mean", jnumbers(p.test_mean)),
      ("test_variance", jnumbers(p.test_variance)),
    ]),
  )
}

///|
fn jcritical_point(p : CriticalPoint) -> @json.Json {
  @json.Json::object(
    Map([
      ("scale", @json.Json::number(p.scale)),
      ("fixed_point_found", @json.Json::boolean(p.fixed_point_found)),
      ("status", @json.Json::string(p.status)),
      (
        "spectral_radius",
        if p.fixed_point_found {
          @json.Json::number(p.spectral_radius)
        } else {
          @json.Json::null()
        },
      ),
      ("fixed_residual", @json.Json::number(p.fixed_residual)),
      ("integration_delta", @json.Json::number(p.integration_delta)),
      ("jacobian_step_delta", @json.Json::number(p.jacobian_step_delta)),
    ]),
  )
}

///|
fn jcritical_interval(x : CriticalInterval) -> @json.Json {
  @json.Json::object(
    Map([
      ("left", @json.Json::number(x.left)),
      ("right", @json.Json::number(x.right)),
      ("reason", @json.Json::string(x.reason)),
    ]),
  )
}

///|
fn jcritical_surface_cell(x : CriticalSurfaceCell) -> @json.Json {
  @json.Json::object(
    Map([
      ("feature_low", @json.Json::number(x.feature_low)),
      ("feature_high", @json.Json::number(x.feature_high)),
      ("attention_low", @json.Json::number(x.attention_low)),
      ("attention_high", @json.Json::number(x.attention_high)),
      ("gain_low", @json.Json::number(x.gain_low)),
      ("gain_high", @json.Json::number(x.gain_high)),
      ("status", @json.Json::string(x.status)),
    ]),
  )
}

///|
fn jderivation(kind : String, family : String, index : Int32) -> @json.Json {
  let (covariance, tangent, condition) = match kind {
    "conv1d" =>
      (
        "C'[ap,bq]=sigma_w^2/|R| sum_r C[a,p+r;b,q+r]+sigma_b^2; circular padding and shared filter",
        "Theta'=C'+sigma_w^2/|R| sum_r Theta[a,p+r;b,q+r]", "infinite output channels; independent centered fan-in-scaled filter",
      )
    "linear" =>
      (
        "C'=sigma_w^2 C+sigma_b^2 at each position pair", "Theta'=C'+sigma_w^2 Theta",
        "infinite output channels; pointwise shared linear map",
      )
    "relu" =>
      (
        "C'=sqrt(q_i q_j)[sin(theta)+(pi-theta)cos(theta)]/(2pi)", "Theta'=Theta (pi-theta)/(2pi)",
        "joint Gaussian preactivations required",
      )
    "residual" =>
      (
        "C'=(C+alpha^2 C_branch)/(1+alpha^2); cross term vanishes by centered independent final branch projection",
        "Theta'=(Theta+alpha^2 Theta_branch)/(1+alpha^2); branch shares and transports upstream tangent",
        "branch is Conv1D-ReLU-Conv1D with independent zero-mean final projection",
      )
    "attention" | "masked_attention" =>
      (
        "C'=sigma_o^2 E[softmax(QK^T/sqrt(d)) C_V softmax(QK^T/sqrt(d))^T]+sigma_ob^2",
        "Theta' sums output, value, query, key and upstream Jacobian contributions; key bias cancels under row softmax",
        "head count tends to infinity; fixed head dimension; independent Q/K/V projections; mask rows nonempty",
      )
    "mean_pool" =>
      (
        "C' is the average of all position-pair entries", "Theta' is the same linear averaging of tangent entries",
        "pooling changes sequence length to one",
      )
    _ => ("unsupported", "unsupported", "unsupported")
  }
  @json.Json::object(
    Map([
      ("index", @json.Json::number(Double::from_int(index))),
      ("operator", @json.Json::string(kind)),
      ("weight_family", @json.Json::string(family)),
      ("covariance_rule", @json.Json::string(covariance)),
      ("tangent_rule", @json.Json::string(tangent)),
      ("condition", @json.Json::string(condition)),
    ]),
  )
}

///|
pub fn run_json(input : String) -> String {
  let spec = try! @json.parse(input)
  if optional_string(spec, "schema", "") == "moonlimit/final-1" {
    return compile_final_json(input)
  }
  let initialization = field_json(spec, "initialization")
  let limit = field_json(spec, "limit")
  let default_family = string(field_json(initialization, "family"))
  if (
      default_family != "gaussian" &&
      default_family != "rademacher" &&
      default_family != "uniform"
    ) ||
    string(field_json(initialization, "scaling")) != "fan_in" ||
    field_json(initialization, "independent") != @json.Json::boolean(true) {
    abort(
      "requires independent zero-mean fan-in-scaled Gaussian or bounded weights",
    )
  }
  if optional_field(initialization, "zero_mean") ==
    Some(@json.Json::boolean(false)) {
    abort("initialization must have zero mean")
  }
  let head_dim = optional_int(limit, "head_dimension", 0)
  if string(field_json(limit, "channel_width")) != "infinite" ||
    string(field_json(limit, "attention_heads")) != "infinite" ||
    head_dim < 1 ||
    head_dim > 2 {
    abort(
      "supported limit is infinite channels and heads with head dimension one or two",
    )
  }
  if number_member(limit, "head_dimension") != Double::from_int(head_dim) {
    abort("head_dimension must be an integer")
  }
  let samples : Array[Array[Array[Double]]] = try! @json.from_json(
    field_json(spec, "samples"),
  )
  let labels : Array[Double] = try! @json.from_json(field_json(spec, "labels"))
  let loss = optional_string(spec, "loss", "squared")
  if loss != "squared" && loss != "binary_cross_entropy" {
    abort("loss must be squared or binary_cross_entropy")
  }
  let times : Array[Double] = try! @json.from_json(field_json(spec, "times"))
  let train_count = optional_int(spec, "train_count", labels.length())
  let steps = parse_steps(field_json(spec, "layers"), head_dim, default_family)
  validate_layer_sequence(steps)
  for step in steps {
    match step.layer {
      Attention(_, _, _, _) =>
        if head_dim != 1 {
          abort(
            "legacy attention requires head dimension one; use masked_attention",
          )
        }
      _ => ()
    }
  }
  let attn = field_json(spec, "integration")
  let tolerance = number_member(attn, "tolerance")
  let max_points = optional_int(attn, "max_points", 1024)
  let critical = field_json(spec, "critical")
  let read = field_json(spec, "readout")
  let budget = match optional_field(spec, "error_budget") {
    Some(value) => value
    None => @json.Json::object(Map([]))
  }
  let attention_budget = optional_number(budget, "attention_delta", tolerance)
  let eigen_budget = optional_number(budget, "eigen_residual", 1.0e-7)
  let psd_budget = optional_number(budget, "psd_tolerance", 1.0e-7)
  let dynamics_budget = optional_number(
    budget,
    "dynamics_delta",
    if loss == "squared" {
      1.0e-6
    } else {
      tolerance
    },
  )
  if !attention_budget.is_finite() ||
    !eigen_budget.is_finite() ||
    !psd_budget.is_finite() ||
    !dynamics_budget.is_finite() ||
    attention_budget <= 0.0 ||
    eigen_budget <= 0.0 ||
    psd_budget <= 0.0 ||
    dynamics_budget <= 0.0 {
    abort("error budgets must be finite and positive")
  }
  if samples.length() < 2 || samples.length() > 4 {
    abort("sample count must be 2..4")
  }
  if train_count < 1 ||
    train_count >= samples.length() ||
    labels.length() != train_count {
    abort(
      "labels length must equal train_count, and at least one test sample is required",
    )
  }
  let t = samples[0].length()
  if t < 1 || t > 3 {
    abort("sequence length must be 1..3")
  }
  let mut current_t = t
  for step in steps {
    match step.layer {
      MaskedAttention(config) =>
        if !config.mask.is_empty() {
          if config.mask.length() != current_t {
            abort("attention mask must have one row per token")
          }
          for row in config.mask {
            if row.length() != current_t {
              abort("attention mask must be square")
            }
            let mut nonempty = false
            for allowed in row {
              if allowed {
                nonempty = true
              }
            }
            if !nonempty {
              abort("every attention mask row must allow at least one key")
            }
          }
        }
      MeanPool => current_t = 1
      _ => ()
    }
  }
  let d = samples[0][0].length()
  if d < 1 || d > 8 || samples.length() * t > 8 {
    abort("input shape exceeds supported bound")
  }
  for sample in samples {
    if sample.length() != t {
      abort("all samples must have same sequence length")
    }
    for token in sample {
      if token.length() != d {
        abort("all tokens must have same input width")
      }
      for value in token {
        if !value.is_finite() || absd(value) > 1.0e6 {
          abort("invalid sample value")
        }
      }
    }
  }
  if !tolerance.is_finite() ||
    tolerance <= 0.0 ||
    max_points < 256 ||
    max_points > 8192 {
    abort("invalid integration settings")
  }
  if optional_int(critical, "steps", 7) < 2 ||
    optional_int(critical, "steps", 7) > 32 ||
    number_member(critical, "low") <= 0.0 ||
    number_member(critical, "high") <= number_member(critical, "low") ||
    number_member(critical, "epsilon") <= 0.0 ||
    !number_member(critical, "low").is_finite() ||
    !number_member(critical, "high").is_finite() ||
    !number_member(critical, "epsilon").is_finite() {
    abort("invalid critical scan settings")
  }
  if number_member(read, "wvar") < 0.0 ||
    optional_number(read, "bvar", 0.0) < 0.0 ||
    !number_member(read, "wvar").is_finite() ||
    !optional_number(read, "bvar", 0.0).is_finite() {
    abort("readout variances must be nonnegative")
  }
  let readout_family = optional_string(read, "family", default_family)
  if (
      readout_family != "gaussian" &&
      readout_family != "rademacher" &&
      readout_family != "uniform"
    ) ||
    optional_string(read, "scaling", "fan_in") != "fan_in" ||
    optional_field(read, "independent") == Some(@json.Json::boolean(false)) ||
    optional_field(read, "zero_mean") == Some(@json.Json::boolean(false)) {
    abort("invalid readout initialization")
  }
  if readout_family != "gaussian" && optional_number(read, "bvar", 0.0) != 0.0 {
    abort("bounded readout weights require zero bias variance")
  }
  for time in times {
    if !time.is_finite() || time < 0.0 {
      abort("times must be finite and nonnegative")
    }
  }
  for label in labels {
    if !label.is_finite() {
      abort("labels must be finite")
    }
    if loss == "binary_cross_entropy" && label != 0.0 && label != 1.0 {
      abort("binary cross entropy labels must be zero or one")
    }
  }
  if times.length() > 64 || steps.length() > 16 {
    abort("too many time points or layers")
  }
  let start = input_kernel(samples)
  let feature = run_features(start, steps, 1.0, attention_budget, max_points)
  let final_state = readout(
    mean_pool(feature.state),
    number_member(read, "wvar"),
    optional_number(read, "bvar", 0.0),
  )
  let ce = if loss == "binary_cross_entropy" {
    Some(
      cross_entropy_flow(
        final_state, train_count, labels, times, dynamics_budget,
      ),
    )
  } else {
    None
  }
  let flow = match ce {
    Some(result) => result.flow
    None => gradient_flow(final_state, train_count, labels, times)
  }
  let first_sample = input_kernel([samples[0]])
  let critical_report = scan_critical(
    first_sample,
    steps,
    number_member(critical, "low"),
    number_member(critical, "high"),
    optional_int(critical, "steps", 7),
    number_member(critical, "epsilon"),
    attention_budget,
    max_points,
  )
  let surface_json = match optional_field(spec, "critical_surface") {
    Some(config) => {
      let feature_low = number_member(config, "feature_low")
      let feature_high = number_member(config, "feature_high")
      let attention_low = number_member(config, "attention_low")
      let attention_high = number_member(config, "attention_high")
      let feature_cells = optional_int(config, "feature_cells", 4)
      let attention_cells = optional_int(config, "attention_cells", 4)
      if !feature_low.is_finite() ||
        !feature_high.is_finite() ||
        !attention_low.is_finite() ||
        !attention_high.is_finite() ||
        feature_low <= 0.0 ||
        feature_high <= feature_low ||
        attention_low <= 0.0 ||
        attention_high <= attention_low ||
        feature_cells < 1 ||
        feature_cells > 16 ||
        attention_cells < 1 ||
        attention_cells > 16 {
        abort("invalid two-parameter critical surface grid")
      }
      let mut changes_shape = false
      if t > 1 {
        for step in steps {
          match step.layer {
            MeanPool => changes_shape = true
            _ => ()
          }
        }
      }
      if changes_shape {
        @json.Json::object(
          Map([
            (
              "criterion",
              @json.Json::string(
                "undefined for a shape-changing repeated block",
              ),
            ),
            (
              "scope",
              @json.Json::string(
                "pooling changes the covariance state dimension",
              ),
            ),
            ("cells", @json.Json::array([])),
          ]),
        )
      } else {
        let surface = scan_critical_surface(
          steps,
          feature_low,
          feature_high,
          attention_low,
          attention_high,
          feature_cells,
          attention_cells,
          number_member(critical, "epsilon"),
        )
        let cells : Array[@json.Json] = []
        let spatial_midpoints : Array[@json.Json] = []
        for cell in surface.cells {
          cells.push(jcritical_surface_cell(cell))
          let feature_mid = (cell.feature_low + cell.feature_high) / 2.0
          let attention_mid = (cell.attention_low + cell.attention_high) / 2.0
          let estimate = fixed_point_and_radius(
            first_sample,
            two_scale_steps(steps, feature_mid, attention_mid),
            1.0,
            attention_budget,
            max_points,
          )
          spatial_midpoints.push(
            @json.Json::object(
              Map([
                ("feature_scale", @json.Json::number(feature_mid)),
                ("attention_scale", @json.Json::number(attention_mid)),
                ("estimate", jcritical_point(estimate)),
              ]),
            ),
          )
        }
        @json.Json::object(
          Map([
            ("criterion", @json.Json::string(surface.criterion)),
            ("scope", @json.Json::string(surface.scope)),
            ("cells", @json.Json::array(cells)),
            ("spatial_midpoint_estimates", @json.Json::array(spatial_midpoints)),
            (
              "spatial_midpoint_status",
              @json.Json::string(
                "exploratory point estimates only; not a spectral-radius enclosure over each cell",
              ),
            ),
          ]),
        )
      }
    }
    None => @json.Json::null()
  }
  let trace : Array[@json.Json] = []
  for stage in feature.trace {
    trace.push(jstate(stage))
  }
  let derivation : Array[@json.Json] = []
  let mut derivation_index = 0
  let mut bounded_family_used = readout_family != "gaussian"
  for entry in array(field_json(spec, "layers")) {
    let kind = string(field_json(entry, "kind"))
    let family = optional_string(entry, "family", default_family)
    if family != "gaussian" {
      bounded_family_used = true
    }
    for rep = 0; rep < optional_int(entry, "repeat", 1); rep = rep + 1 {
      derivation.push(jderivation(kind, family, derivation_index))
      derivation_index = derivation_index + 1
    }
  }
  derivation.push(jderivation("mean_pool", "none", derivation_index))
  derivation.push(jderivation("linear", readout_family, derivation_index + 1))
  let flow_points : Array[@json.Json] = []
  for point in flow.points {
    flow_points.push(jflow(point))
  }
  let critical_points : Array[@json.Json] = []
  for point in critical_report.points {
    critical_points.push(jcritical_point(point))
  }
  let critical_intervals : Array[@json.Json] = []
  for interval in critical_report.intervals {
    critical_intervals.push(jcritical_interval(interval))
  }
  let hcritical = critical_report.homogeneous
  let hbracket = match hcritical.bracket {
    Some(interval) => jcritical_interval(interval)
    None => @json.Json::null()
  }
  let min_nngp = min_eigenvalue(final_state.cov, final_state.n)
  let min_ntk = min_eigenvalue(final_state.ntk, final_state.n)
  let max_kernel_asymmetry = if max_asymmetry(final_state.cov, final_state.n) >
    max_asymmetry(final_state.ntk, final_state.n) {
    max_asymmetry(final_state.cov, final_state.n)
  } else {
    max_asymmetry(final_state.ntk, final_state.n)
  }
  let nngp_eigen_residual = eigen_decomposition_residual(
    final_state.cov,
    final_state.n,
  )
  let ntk_eigen_residual = eigen_decomposition_residual(
    final_state.ntk,
    final_state.n,
  )
  let square_ode_delta = if loss == "squared" {
    Some(squared_flow_ode_delta(final_state, train_count, labels, flow))
  } else {
    None
  }
  let mut all_stages_psd = true
  for stage in feature.trace {
    let size = stage.n * stage.t
    if min_eigenvalue(stage.cov, size) < -psd_budget ||
      min_eigenvalue(stage.ntk, size) < -psd_budget {
      all_stages_psd = false
    }
  }
  let ce_ok = match ce {
    Some(result) => result.converged_heuristically
    None => true
  }
  let square_ok = match square_ode_delta {
    Some(delta) => delta.is_finite() && delta <= dynamics_budget
    None => true
  }
  let precision_ok = feature.integration_converged &&
    all_stages_psd &&
    min_nngp > -psd_budget &&
    min_ntk > -psd_budget &&
    flow.min_raw_variance > -psd_budget &&
    max_kernel_asymmetry <= eigen_budget &&
    nngp_eigen_residual <= eigen_budget &&
    ntk_eigen_residual <= eigen_budget &&
    ce_ok &&
    square_ok
  let ledger = @json.Json::object(
    Map([
      ("certified_global_error_bound", @json.Json::boolean(false)),
      (
        "diagnostic_budgets",
        @json.Json::object(
          Map([
            ("attention_delta", @json.Json::number(attention_budget)),
            ("eigen_residual", @json.Json::number(eigen_budget)),
            ("psd_tolerance", @json.Json::number(psd_budget)),
            ("dynamics_delta", @json.Json::number(dynamics_budget)),
            (
              "critical_epsilon",
              @json.Json::number(number_member(critical, "epsilon")),
            ),
          ]),
        ),
      ),
      (
        "attention_quadrature_delta",
        @json.Json::number(feature.max_integration_delta),
      ),
      ("attention_delta_is_bound", @json.Json::boolean(false)),
      ("max_kernel_asymmetry", @json.Json::number(max_kernel_asymmetry)),
      ("nngp_eigen_residual", @json.Json::number(nngp_eigen_residual)),
      ("ntk_eigen_residual", @json.Json::number(ntk_eigen_residual)),
      (
        "squared_flow_closed_vs_rk4_delta",
        match square_ode_delta {
          Some(delta) => @json.Json::number(delta)
          None => @json.Json::null()
        },
      ),
      (
        "cross_entropy_ode_step_delta",
        match ce {
          Some(result) => @json.Json::number(result.ode_step_delta)
          None => @json.Json::null()
        },
      ),
      (
        "cross_entropy_quadrature_delta",
        match ce {
          Some(result) => @json.Json::number(result.quadrature_delta)
          None => @json.Json::null()
        },
      ),
      (
        "critical_spatial_status",
        @json.Json::string(
          "finite-difference estimate only; no certified enclosure",
        ),
      ),
    ]),
  )
  let ce_diagnostics = match ce {
    Some(result) =>
      @json.Json::object(
        Map([
          ("ode_steps", @json.Json::number(Double::from_int(result.ode_steps))),
          (
            "quadrature_points",
            @json.Json::number(Double::from_int(result.quadrature_points)),
          ),
          ("ode_step_delta", @json.Json::number(result.ode_step_delta)),
          ("quadrature_delta", @json.Json::number(result.quadrature_delta)),
          (
            "converged_heuristically",
            @json.Json::boolean(result.converged_heuristically),
          ),
          (
            "error_bound_kind",
            @json.Json::string(
              "successive-resolution indicator, not a certified bound",
            ),
          ),
        ]),
      )
    None => @json.Json::null()
  }
  let output = @json.Json::object(
    Map([
      (
        "status",
        @json.Json::string(
          if bounded_family_used {
            "bounded_universality_condition_unverified"
          } else if precision_ok {
            "within_convergence_budget_uncertified"
          } else {
            "budget_not_met_or_unresolved"
          },
        ),
      ),
      (
        "assumptions",
        @json.Json::array([
          @json.Json::string("channel width tends to infinity"),
          @json.Json::string(
            "attention head count tends to infinity with fixed head dimension " +
            head_dim.to_string(),
          ),
          @json.Json::string(
            "independent zero-mean fan-in-scaled Gaussian or bounded symmetric weights; bounded weights only after infinite fan-in and with zero bias",
          ),
          @json.Json::string(
            if loss == "squared" {
              "full-batch squared-loss continuous-time gradient flow"
            } else {
              "full-batch binary-cross-entropy continuous-time kernel gradient flow"
            },
          ),
          @json.Json::string(
            "attention integration delta is a convergence indicator, not a rigorous error bound",
          ),
        ]),
      ),
      ("output_kernels", jstate(final_state)),
      (
        "applicability",
        @json.Json::object(
          Map([
            ("accepted", @json.Json::boolean(true)),
            (
              "limit",
              @json.Json::string(
                "infinite hidden channels and attention heads, fixed per-head dimension",
              ),
            ),
            (
              "initialization",
              @json.Json::string(
                "independent centered fan-in-scaled weights; bounded weights require infinite input fan-in and zero bias",
              ),
            ),
            (
              "scope",
              @json.Json::string(
                "short fixed-length sequences, scalar output, specified sequential operators and residual block",
              ),
            ),
            (
              "bounded_universality_condition",
              @json.Json::string(
                if bounded_family_used {
                  "infinite fan-in Lindeberg and channel decorrelation are assumed, not automatically proved"
                } else {
                  "not used"
                },
              ),
            ),
          ]),
        ),
      ),
      ("error_ledger", ledger),
      ("loss", @json.Json::string(loss)),
      ("cross_entropy_diagnostics", ce_diagnostics),
      ("layer_trace", @json.Json::array(trace)),
      ("derivation", @json.Json::array(derivation)),
      ("flow_eigenvalues", jnumbers(flow.eigenvalues)),
      ("flow", @json.Json::array(flow_points)),
      ("critical_surface", surface_json),
      (
        "attention_integration_delta",
        @json.Json::number(feature.max_integration_delta),
      ),
      ("all_stage_kernels_psd", @json.Json::boolean(all_stages_psd)),
      ("min_nngp_eigenvalue", @json.Json::number(min_nngp)),
      ("min_ntk_eigenvalue", @json.Json::number(min_ntk)),
      (
        "min_flow_variance_before_clamp",
        @json.Json::number(flow.min_raw_variance),
      ),
      (
        "critical",
        @json.Json::object(
          Map([
            ("criterion", @json.Json::string(critical_report.criterion)),
            (
              "scan_resolution",
              @json.Json::number(critical_report.scan_resolution),
            ),
            ("points", @json.Json::array(critical_points)),
            ("spatial_scan_brackets", @json.Json::array(critical_intervals)),
            (
              "spatial_scan_status",
              @json.Json::string(
                "exploratory finite-difference estimate; brackets are scan resolution only",
              ),
            ),
            (
              "homogeneous_mode",
              @json.Json::object(
                Map([
                  ("status", @json.Json::string(hcritical.status)),
                  ("lower_gain", @json.Json::number(hcritical.lower_gain)),
                  ("upper_gain", @json.Json::number(hcritical.upper_gain)),
                  ("critical_interval", hbracket),
                ]),
              ),
            ),
          ]),
        ),
      ),
    ]),
  )
  output.stringify(indent=2)
}
