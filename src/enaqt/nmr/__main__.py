"""Entry point for ``python -m enaqt.nmr``."""

import sys

from .cli import main

if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
