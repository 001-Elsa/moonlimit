///|
pub struct CriticalSurfaceCell {
  feature_low : Double
  feature_high : Double
  attention_low : Double
  attention_high : Double
  gain_low : Double
  gain_high : Double
  status : String
}

///|
pub struct CriticalSurface {
  cells : Array[CriticalSurfaceCell]
  criterion : String
  scope : String
}

///|
fn two_scale_steps(
  steps : Array[FeatureStep],
  feature_scale : Double,
  attention_scale : Double,
) -> Array[FeatureStep] {
  let out : Array[FeatureStep] = []
  for step in steps {
    let layer = match step.layer {
      Conv1D(radius, wvar, bvar) =>
        Layer::Conv1D(radius, wvar * feature_scale, bvar)
      Linear(wvar, bvar) => Layer::Linear(wvar * feature_scale, bvar)
      Relu => Layer::Relu
      MeanPool => Layer::MeanPool
      Residual(radius, wvar1, bvar1, wvar2, alpha) =>
        Layer::Residual(
          radius,
          wvar1 * feature_scale,
          bvar1,
          wvar2 * feature_scale,
          alpha,
        )
      Attention(qvar, kvar, vvar, ovar) =>
        Layer::Attention(
          qvar * attention_scale,
          kvar * attention_scale,
          vvar * attention_scale,
          ovar * attention_scale,
        )
      MaskedAttention(config) =>
        Layer::MaskedAttention({
          qvar: config.qvar * attention_scale,
          kvar: config.kvar * attention_scale,
          vvar: config.vvar * attention_scale,
          ovar: config.ovar * attention_scale,
          qbias: config.qbias,
          kbias: config.kbias,
          vbias: config.vbias,
          obias: config.obias,
          head_dim: config.head_dim,
          mask: config.mask,
        })
    }
    out.push({ layer, repeat: step.repeat, })
  }
  out
}

///|
pub fn scan_critical_surface(
  steps : Array[FeatureStep],
  feature_low : Double,
  feature_high : Double,
  attention_low : Double,
  attention_high : Double,
  feature_cells : Int32,
  attention_cells : Int32,
  epsilon : Double,
) -> CriticalSurface {
  let cells : Array[CriticalSurfaceCell] = []
  let feature_step = (feature_high - feature_low) /
    Double::from_int(feature_cells)
  let attention_step = (attention_high - attention_low) /
    Double::from_int(attention_cells)
  for i = 0; i < feature_cells; i = i + 1 {
    let fl = feature_low + Double::from_int(i) * feature_step
    let fh = feature_low + Double::from_int(i + 1) * feature_step
    for j = 0; j < attention_cells; j = j + 1 {
      let al = attention_low + Double::from_int(j) * attention_step
      let ah = attention_low + Double::from_int(j + 1) * attention_step
      let lower = homogeneous_gain(two_scale_steps(steps, fl, al), 1.0)
      let upper = homogeneous_gain(two_scale_steps(steps, fh, ah), 1.0)
      let margin = epsilon + 1.0e-12 * (1.0 + absd(upper))
      let status = if !lower.is_finite() || !upper.is_finite() {
        "undetermined_nonfinite"
      } else if upper < 1.0 - margin {
        "stable_homogeneous_mode"
      } else if lower > 1.0 + margin {
        "amplifying_homogeneous_mode"
      } else {
        "critical_cover_or_undetermined"
      }
      cells.push({
        feature_low: fl,
        feature_high: fh,
        attention_low: al,
        attention_high: ah,
        gain_low: lower,
        gain_high: upper,
        status,
      })
    }
  }
  {
    cells,
    criterion: "homogeneous covariance gain crosses one; monotone corner enclosure with numerical margin",
    scope: "rank-one homogeneous covariance mode only; does not certify full spatial Jacobian stability",
  }
}
