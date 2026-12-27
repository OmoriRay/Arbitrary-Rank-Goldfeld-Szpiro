"""Compatibility entry point for the original manuscript checker."""

from pathlib import Path
from runpy import run_path


if __name__ == "__main__":
    run_path(str(Path(__file__).with_name("verify_certificates.py")), run_name="__main__")
