# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0
"""Entry point for python -m amplifyp."""

import sys
import traceback

from amplifyp.main import cli

if __name__ == "__main__":  # pragma: no cover
    try:
        cli()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
