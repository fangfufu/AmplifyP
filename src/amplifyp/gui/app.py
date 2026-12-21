# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""Main Flet application logic."""

import logging

import flet as ft

from amplifyp.gui.controller import GUIController
from amplifyp.gui.logger import initialise_logging
from amplifyp.gui.settings import GUISettings

logger = logging.getLogger(__name__)


def main(
    page: ft.Page,
    state_file: str | None = None,
    auto_close: bool = False,
    export_screenshots: bool = False,
    screenshots_dir: str | None = None,
    window_width: int | None = None,
    window_height: int | None = None,
) -> None:
    """Main entry point for the Flet application.

    Args:
        page: The Flet page instance.
        state_file: Optional path to a YAML state file to load on startup.
        auto_close: If True, quit automatically after rendering is complete.
        export_screenshots: Save PNG screenshots of views.
        screenshots_dir: Optional target directory for saved PNG screenshots.
        window_width: Optional application window width in pixels.
        window_height: Optional application window height in pixels.
    """
    gui_settings = GUISettings()

    def _initialise_app(load_settings_in_controller: bool) -> None:
        initialise_logging(
            is_web=page.web,
            log_level_amplifyp=gui_settings.get("log_level_amplifyp", "INFO"),
            log_level_flet=gui_settings.get("log_level_flet", "INFO"),
            log_console_enabled=gui_settings.get("log_console_enabled", True),
            log_file_enabled=gui_settings.get("log_file_enabled", not page.web),
            log_file_path=gui_settings.get("log_file_path", "(Default)"),
            log_rotation_enabled=gui_settings.get("log_rotation_enabled", True),
            log_rotation_max_bytes=gui_settings.get(
                "log_rotation_max_bytes", 5242880
            ),
        )
        logger.info("Starting AmplifyP GUI application")
        controller = GUIController(
            page,
            state_file=state_file,
            auto_close=auto_close,
            export_screenshots=export_screenshots,
            screenshots_dir=screenshots_dir,
            window_width=window_width,
            window_height=window_height,
            settings=gui_settings,
        )
        controller.initialise(load_settings=load_settings_in_controller)

    if getattr(page, "web", False) and hasattr(page, "run_task"):

        async def _start_web() -> None:
            try:
                await gui_settings.load_from_local_async(page)
            except (RuntimeError, OSError, ValueError) as exc:
                logger.warning(
                    "Failed to load web preferences, using defaults: %s", exc
                )
            _initialise_app(load_settings_in_controller=False)

        page.run_task(_start_web)
        return

    gui_settings.load_from_local(page)
    _initialise_app(load_settings_in_controller=True)
