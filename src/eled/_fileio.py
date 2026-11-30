"""Atomic file replacement shared by report and feature-archive writers."""
from __future__ import annotations

from collections.abc import Callable
import os
from pathlib import Path
import tempfile
from typing import IO, Any


def _atomic_write(path: Path, write: Callable[[IO[Any]], None], *, binary: bool = False, suffix: str = '') -> None:
    """Write through a sibling temporary file, then replace ``path`` in one step."""
    mode = {'mode': 'wb'} if binary else {'mode': 'w', 'encoding': 'utf-8', 'newline': ''}
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=suffix, delete=False, **mode) as handle:
        temporary = Path(handle.name)
        try:
            write(handle)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
