# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""Update controller for background version checking."""

import logging
import time
from typing import Any

logger = logging.getLogger(__name__)


class UpdateManager:
    """Checks for newer application versions in the background."""

    def __init__(self, controller: Any) -> None:
        """Initialize UpdateManager with a reference to the main controller."""
        self.controller = controller

    def on_update_found(self, latest_version: str) -> None:
        """Update header version text when a new version is found."""
        ctrl = self.controller
        if hasattr(ctrl, "header") and ctrl.header:
            ctrl.header.set_update_available(latest_version)

    async def check_updates_async(self) -> None:
        """Run update checking asynchronously without blocking main thread."""
        from amplifyp import __version__ as current_version
        from amplifyp.gui.utils.system import (
            fetch_latest_release_version_async,
            is_newer_version,
            should_check_for_updates,
        )

        ctrl = self.controller
        frequency = ctrl.settings.get(
            "version_checking_frequency", "Once per Day"
        )
        try:
            last_check = float(
                ctrl.settings.get("last_version_check_timestamp", 0.0)
            )
        except (TypeError, ValueError):
            last_check = 0.0
        current_time = float(time.time())

        if not should_check_for_updates(frequency, last_check, current_time):
            return

        latest_tag = await fetch_latest_release_version_async()

        if latest_tag is not None:
            # Update last check timestamp
            ctrl.settings["last_version_check_timestamp"] = current_time
            ctrl.settings.save_to_local(ctrl.page)

            if is_newer_version(latest_tag, current_version):
                self.on_update_found(latest_tag)
