///|
#derive(Debug, Eq)
pub(all) suberror GammaZetaError {
  ValueError(String)
  DomainError(String)
  PoleError(String)
}

///|
pub impl Show for GammaZetaError with fn output(self, logger) {
  logger.write_object(@debug.Debug::to_repr(self))
}
