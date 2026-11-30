///|
/// Arbitrary-precision complex value represented by real and imaginary `mpf` parts.
#derive(Debug, Eq)
pub struct RawMpc {
  real : @mpf.RawMpf
  imag : @mpf.RawMpf
}

///|
pub impl Show for RawMpc with fn output(self, logger) {
  logger.write_object(@debug.Debug::to_repr(self))
}

///|
#derive(Debug, Eq)
pub(all) suberror MpcError {
  ValueError(String)
  DomainError(String)
  PoleError(String)
}

///|
pub impl Show for MpcError with fn output(self, logger) {
  logger.write_object(@debug.Debug::to_repr(self))
}

///|
/// Additive identity `0 + 0j`.
pub fn zero() -> RawMpc {
  { real: @mpf.fzero, imag: @mpf.fzero, }
}
