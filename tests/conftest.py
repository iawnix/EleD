"""Pytest path setup: avoid shadowing an installed compiled ``eled`` wheel.

When ``eled`` is already installed in the active Python environment (e.g.
``.eled/runtime`` built by ``tools/install_native.py`` with compiled
``rdXTBTools``), keep the installed package on ``sys.path`` rather than
shadowing it with the pure-Python ``src/`` tree. In bare source-checkout
environments (e.g. ``.runtime-env`` without editable install), fall back to
adding ``src/`` to ``sys.path``.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

if importlib.util.find_spec("eled") is None:
    _SRC = str(Path(__file__).resolve().parents[1] / "src")
    if _SRC not in sys.path:
        sys.path.insert(0, _SRC)
