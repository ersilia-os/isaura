class IsauraError(RuntimeError):
  """An error isaura reports to its user: library callers catch it, the CLI prints it and exits 1.

  R1: library code raises this instead of calling sys.exit, so a host program (ersilia) keeps running.
  When another error caused it, that error is kept as __cause__."""
