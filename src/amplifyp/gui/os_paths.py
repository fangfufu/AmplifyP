# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""OS-specific user data paths shared across the GUI modules.

This module depends only on the standard library so it can be imported
early (for example by :mod:`amplifyp.gui.logger`) without pulling in Flet
or the rest of the GUI package.
"""

from __future__ import annotations

from amplifyp.os_paths import (
    get_app_config_dir,
    get_default_log_file_path,
    get_last_state_path,
    get_settings_yaml_path,
)

__all__ = [
    "get_app_config_dir",
    "get_default_log_file_path",
    "get_last_state_path",
    "get_settings_yaml_path",
]
