"""Allow `python -m analysis` (PPD-17)."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
