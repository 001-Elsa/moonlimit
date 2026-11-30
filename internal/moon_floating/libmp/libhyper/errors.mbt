///|
#derive(Debug, Eq)
pub(all) suberror LibHyperError {
  ValueError(String)
  DomainError(String)
  PoleError(String)
  ComplexResult(String)
}

///|
pub impl Show for LibHyperError with fn output(self, logger) {
  logger.write_object(@debug.Debug::to_repr(self))
}
