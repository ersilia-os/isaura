import contextlib

from loguru import logger
from rich.logging import RichHandler
from rich.console import Console

# R8: remove only loguru's untouched default stderr handler (else every message prints twice);
# handlers the host program added stay. Hosts can silence isaura with logger.disable("isaura").
with contextlib.suppress(ValueError):
  logger.remove(0)
console = Console()  # colours only on a terminal (FORCE_COLOR=1 forces them)
logger.level("DEBUG", color="<cyan><bold>")
logger.level("INFO", color="<blue><bold>")
logger.level("WARNING", color="<white><bold><bg yellow>")
logger.level("ERROR", color="<white><bold><bg red>")
logger.level("CRITICAL", color="<white><bold><bg red>")
logger.level("SUCCESS", color="<black><bold><bg green>")


class Logger:
  """Thin wrapper around loguru that routes output through a Rich console handler.

  Provides the standard log levels (debug, info, warning, error, critical,
  success) and exposes the underlying Rich Console so other parts of the
  codebase can render Rich widgets (progress bars, tables) to the same output.
  Console output can be toggled on/off via set_verbosity().
  """

  def __init__(self):
    self.logger = logger.bind(isaura=True)  # our console sink shows only isaura's records
    self._verbose = False
    self._console = None
    self._file = None
    self._log_to_console()

  def _log_to_console(self, level="INFO"):
    if self._console is not None:
      try:
        logger.remove(self._console)
      except Exception:
        pass
      self._console = None
    rich_handler = RichHandler(
      rich_tracebacks=True, markup=False, log_time_format="%H:%M:%S", show_path=False
    )
    self._rich_console = rich_handler.console
    self._console = logger.add(
      rich_handler, format="{message}", level=level, filter=lambda r: r["extra"].get("isaura", False)
    )

  @property
  def console(self):
    return self._rich_console

  def _unlog_from_console(self):
    if self._console is not None:
      try:
        logger.remove(self._console)
      except Exception:
        pass
      self._console = None

  def set_verbosity(self, verbose):
    """Set console log level: DEBUG when verbose=True, INFO otherwise."""
    self._verbose = bool(verbose)
    self._log_to_console(level="DEBUG" if verbose else "INFO")

  @property
  def verbose(self):
    return self._verbose

  def debug(self, text):
    self.logger.debug(text)

  def info(self, text):
    self.logger.info(text)

  def warning(self, text):
    self.logger.warning(text)

  def error(self, text):
    self.logger.error(text)

  def exception(self, text):
    """Log an error with the traceback of the exception being handled (R8)."""
    self.logger.opt(exception=True).error(text)

  def critical(self, text):
    self.logger.critical(text)

  def success(self, text):
    self.logger.success(text)


logger = Logger()
