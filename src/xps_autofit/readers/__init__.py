"""File readers.  :func:`read_spectra` dispatches on extension (or content)."""

from .csv_reader import inherited_header_note
from .reader_registry import read_spectra, register_reader, supported_extensions

__all__ = ["inherited_header_note", "read_spectra", "register_reader", "supported_extensions"]
