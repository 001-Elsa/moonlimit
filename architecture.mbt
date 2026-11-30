///|
pub enum Layer {
  Conv1D(Int32, Double, Double)
  Linear(Double, Double)
  Relu
  MeanPool
  Residual(Int32, Double, Double, Double, Double)
  Attention(Double, Double, Double, Double)
  MaskedAttention(AttentionSpec)
}

///|
pub struct FeatureStep {
  layer : Layer
  repeat : Int32
}

///|
pub struct FeatureRun {
  state : KernelState
  max_integration_delta : Double
  integration_converged : Bool
  trace : Array[KernelState]
}

///|
pub fn run_features(
  initial : KernelState,
  steps : Array[FeatureStep],
  scale : Double,
  attention_tolerance : Double,
  max_points : Int32,
) -> FeatureRun {
  let mut current = initial
  let mut max_delta = 0.0
  let mut converged = true
  let trace : Array[KernelState] = []
  for step in steps {
    for rep = 0; rep < step.repeat; rep = rep + 1 {
      match step.layer {
        Conv1D(radius, wvar, bvar) =>
          current = conv1d(current, radius, wvar * scale, bvar)
        Linear(wvar, bvar) => current = conv1d(current, 0, wvar * scale, bvar)
        Relu => current = relu(current)
        MeanPool => current = mean_pool(current)
        Residual(radius, wvar1, bvar1, wvar2, alpha) =>
          current = residual(
            current,
            radius,
            wvar1 * scale,
            bvar1,
            wvar2 * scale,
            alpha,
          )
        Attention(qvar, kvar, vvar, ovar) => {
          if min_eigenvalue(current.cov, current.n * current.t) < -1.0e-7 {
            converged = false
          }
          let result = attention_with_outvar(
            current,
            qvar * scale,
            kvar * scale,
            vvar * scale,
            ovar * scale,
            attention_tolerance,
            max_points,
          )
          current = result.state
          if result.error_estimate > max_delta {
            max_delta = result.error_estimate
          }
          if !result.converged {
            converged = false
          }
        }
        MaskedAttention(config) => {
          if min_eigenvalue(current.cov, current.n * current.t) < -1.0e-7 {
            converged = false
          }
          let result = masked_attention(
            current,
            {
              qvar: config.qvar * scale,
              kvar: config.kvar * scale,
              vvar: config.vvar * scale,
              ovar: config.ovar * scale,
              qbias: config.qbias,
              kbias: config.kbias,
              vbias: config.vbias,
              obias: config.obias,
              head_dim: config.head_dim,
              mask: config.mask,
            },
            attention_tolerance,
            max_points,
          )
          current = result.state
          if result.error_estimate > max_delta {
            max_delta = result.error_estimate
          }
          if !result.converged {
            converged = false
          }
        }
      }
      trace.push(current)
    }
  }
  {
    state: current,
    max_integration_delta: max_delta,
    integration_converged: converged,
    trace,
  }
}
