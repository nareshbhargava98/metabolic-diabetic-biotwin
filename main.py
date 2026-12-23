"""Convenience entry point: ``python main.py`` runs the full report.

Works from a source checkout without installation.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from metabolic_diabetic_biotwin.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
