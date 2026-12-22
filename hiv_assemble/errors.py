class SampleError(Exception):
    """A single sample cannot be processed."""


class BatchError(Exception):
    """The whole batch cannot start."""


class CancelledError(Exception):
    """The user cancelled the running batch."""
