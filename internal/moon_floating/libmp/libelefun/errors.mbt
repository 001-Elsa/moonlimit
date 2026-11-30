///|
#derive(Debug, Eq)
pub(all) suberror LibElefunError {
  ValueError(String)
  DomainError(String)
  ComplexResult(String)
}

///|
pub impl Show for LibElefunError with fn output(self, logger) {
  logger.write_object(@debug.Debug::to_repr(self))
}
