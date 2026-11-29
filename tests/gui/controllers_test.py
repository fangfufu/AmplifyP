# Copyright (C) 2026 AmplifyP Contributors
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Tests for GUI controllers and app lifecycle."""

import asyncio
from pathlib import Path
from unittest.mock import AsyncMock, MagicMock, patch

import flet as ft
import pytest
from flet.messaging.session import Session

from amplifyp.gui.app import main as app_main
from amplifyp.gui.colours import GUIColours
from amplifyp.gui.controller import GUIController
from amplifyp.gui.controllers.navigation import NavigationManager
from amplifyp.gui.controllers.theme import ThemeManager
from amplifyp.gui.controllers.updater import UpdateManager
from amplifyp.gui.settings import GUISettings
from amplifyp.gui.user_data import GUIInput


def test_navigation_manager_flow() -> None:
    """Test NavigationManager setup, view switching, and action handlers."""
    mock_ctrl = MagicMock()
    mock_ctrl.settings = GUISettings()
    mock_ctrl.page = MagicMock(spec=ft.Page)
    mock_ctrl.page.controls = []
    mock_ctrl.pcr_button_ref = ft.Ref[ft.FilledButton]()
    mock_ctrl.dimers_button_ref = ft.Ref[ft.FilledButton]()
    mock_ctrl.input_view = MagicMock()
    mock_ctrl.settings_view = MagicMock()
    mock_ctrl.about_view = MagicMock()
    mock_ctrl.designer_view = MagicMock()
    mock_ctrl.designer_2d_view = MagicMock()
    mock_ctrl.pcr_view = MagicMock()
    mock_ctrl.dimers_view = MagicMock()
    mock_ctrl.view_container = MagicMock()
    mock_ctrl.input_view_dirty = True
    mock_ctrl.designer_view_dirty = True
    mock_ctrl.designer_2d_view_dirty = True

    nav_manager = NavigationManager(mock_ctrl)
    nav_manager.setup_navigation_controls()

    assert mock_ctrl.header is not None
    assert mock_ctrl.header_container is not None
    assert mock_ctrl.header.active_button == mock_ctrl.header.input_button
    assert isinstance(mock_ctrl.save_btn_control, ft.OutlinedButton)
    assert isinstance(mock_ctrl.clear_btn_control, ft.OutlinedButton)
    assert isinstance(mock_ctrl.load_btn_control, ft.OutlinedButton)

    # Switch to dirty input_view
    nav_manager.switch_view(MagicMock(), mock_ctrl.input_view)
    assert mock_ctrl.input_view_dirty is False
    mock_ctrl.input_view.update_ui.assert_called()
    assert mock_ctrl.page.on_resize == mock_ctrl.input_view._handle_resize
    assert mock_ctrl.header.active_button == mock_ctrl.header.input_button

    # Switch to pcr_view
    nav_manager.switch_view(MagicMock(), mock_ctrl.pcr_view)
    assert mock_ctrl.page.on_resize == mock_ctrl.pcr_view._handle_resize
    assert mock_ctrl.header.active_button == mock_ctrl.header.pcr_button

    # Switch to settings_view
    nav_manager.switch_view(MagicMock(), mock_ctrl.settings_view)
    assert mock_ctrl.page.on_resize is None
    assert mock_ctrl.header.active_button == mock_ctrl.header.settings_button

    # Switch to dirty designer_view: page.update() mounts view before update_ui
    mock_ctrl.page.reset_mock()
    mock_ctrl.designer_view.reset_mock()
    call_order: list[str] = []
    mock_ctrl.page.update.side_effect = lambda: call_order.append("page_update")
    mock_ctrl.designer_view.update_ui.side_effect = lambda: call_order.append(
        "designer_update_ui"
    )
    nav_manager.switch_view(MagicMock(), mock_ctrl.designer_view)
    assert mock_ctrl.designer_view_dirty is False
    assert mock_ctrl.page.on_resize == mock_ctrl.designer_view._handle_resize
    mock_ctrl.designer_view._apply_top_left_height.assert_called_once()
    assert call_order == ["page_update", "designer_update_ui"]

    # Switch to dirty designer_2d_view
    mock_ctrl.page.reset_mock()
    mock_ctrl.designer_2d_view.reset_mock()
    call_order_2d: list[str] = []
    mock_ctrl.page.update.side_effect = lambda: call_order_2d.append(
        "page_update"
    )
    mock_ctrl.designer_2d_view.update_ui.side_effect = lambda: (
        call_order_2d.append("designer_2d_update_ui")
    )
    nav_manager.switch_view(MagicMock(), mock_ctrl.designer_2d_view)
    assert mock_ctrl.designer_2d_view_dirty is False
    assert call_order_2d == ["page_update", "designer_2d_update_ui"]
    mock_ctrl.page.update.side_effect = None
    mock_ctrl.designer_view.update_ui.side_effect = None
    mock_ctrl.designer_2d_view.update_ui.side_effect = None

    mock_ctrl.input_data = GUIInput()
    mock_ctrl.input_data.template = "ATGCATGC"
    mock_ctrl.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True}
    ]
    mock_ctrl.input_view.primer_input.validation_errors = [
        {"name": None, "seq": None}
    ]
    mock_ctrl.input_view.primer_input.validate_for_run.return_value = True

    # on_pcr_click when run_pcr returns False -> reverts to input_view
    mock_ctrl.pcr_view.run_pcr.return_value = False
    nav_manager.on_pcr_click(MagicMock())
    assert mock_ctrl.view_container.content == mock_ctrl.input_view
    assert mock_ctrl.header.active_button == mock_ctrl.header.input_button

    # on_pcr_click when run_pcr returns True -> stays on pcr_view
    mock_ctrl.pcr_view.run_pcr.return_value = True
    nav_manager.on_pcr_click(MagicMock())
    assert mock_ctrl.view_container.content == mock_ctrl.pcr_view
    assert mock_ctrl.header.active_button == mock_ctrl.header.pcr_button

    # on_dimers_click when run_analysis returns False -> reverts to input_view
    mock_ctrl.dimers_view.run_analysis.return_value = False
    nav_manager.on_dimers_click(MagicMock())
    assert mock_ctrl.view_container.content == mock_ctrl.input_view
    assert mock_ctrl.header.active_button == mock_ctrl.header.input_button

    # on_dimers_click when run_analysis returns True -> stays on dimers_view
    mock_ctrl.dimers_view.run_analysis.return_value = True
    nav_manager.on_dimers_click(MagicMock())
    assert mock_ctrl.view_container.content == mock_ctrl.dimers_view
    assert mock_ctrl.header.active_button == mock_ctrl.header.dimers_button


def test_navigation_manager_validation_blocks_transition() -> None:
    """Test PCR/Dimer click handlers block transitions on invalid state."""
    from amplifyp.gui.controllers.navigation import NavigationManager

    mock_ctrl = MagicMock()
    mock_ctrl.settings = GUISettings()
    mock_ctrl.page = MagicMock(spec=ft.Page)
    mock_ctrl.pcr_button_ref = ft.Ref[ft.FilledButton]()
    mock_ctrl.dimers_button_ref = ft.Ref[ft.FilledButton]()
    mock_ctrl.input_view = MagicMock()
    mock_ctrl.pcr_view = MagicMock()
    mock_ctrl.dimers_view = MagicMock()
    mock_ctrl.view_container = MagicMock()
    mock_ctrl.view_container.content = mock_ctrl.input_view
    mock_ctrl.header = MagicMock()
    mock_ctrl.header.active_button = mock_ctrl.header.input_button
    mock_ctrl.input_data = GUIInput()

    nav_manager = NavigationManager(mock_ctrl)

    # 1. on_pcr_click with missing template
    mock_ctrl.input_data.template = ""
    mock_ctrl.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True}
    ]
    mock_ctrl.input_view.primer_input.validation_errors = [
        {"name": None, "seq": None}
    ]
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_pcr_click(MagicMock())
        mock_err.assert_called_once_with(
            mock_ctrl.page,
            "Template Required",
            "Please enter a DNA template in the Input view before running PCR.",
        )
        assert mock_ctrl.view_container.content == mock_ctrl.input_view
        mock_ctrl.pcr_view.run_pcr.assert_not_called()

    # 2. on_pcr_click with no active primers
    mock_ctrl.input_data.template = "ATGC"
    mock_ctrl.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": False}
    ]
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_pcr_click(MagicMock())
        mock_err.assert_called_once_with(
            mock_ctrl.page,
            "Primers Required",
            "Please select at least one primer before running PCR.",
        )
        assert mock_ctrl.view_container.content == mock_ctrl.input_view
        mock_ctrl.pcr_view.run_pcr.assert_not_called()

    # 3. on_pcr_click with invalid active primer (e.g. empty name)
    mock_ctrl.input_data.template = "ATGC"
    mock_ctrl.input_data.primers = [{"name": "", "seq": "ATGC", "active": True}]
    mock_ctrl.input_view.primer_input.validate_for_run.return_value = False
    mock_ctrl.input_view.primer_input.validation_errors = [
        {"name": "Name cannot be empty", "seq": None}
    ]
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_pcr_click(MagicMock())
        mock_err.assert_called_once_with(
            mock_ctrl.page,
            "Invalid Primers",
            "One or more selected primers are invalid, have empty "
            "names/sequences, or have duplicate names/sequences.",
        )
        assert mock_ctrl.view_container.content == mock_ctrl.input_view
        mock_ctrl.pcr_view.run_pcr.assert_not_called()

    # 4. on_dimers_click with no active primers
    mock_ctrl.input_data.primers = []
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_dimers_click(MagicMock())
        mock_err.assert_called_once_with(
            mock_ctrl.page,
            "Primers Required",
            "Please select at least one primer before running primer "
            "dimer analysis.",
        )
        assert mock_ctrl.view_container.content == mock_ctrl.input_view
        mock_ctrl.dimers_view.run_analysis.assert_not_called()

    # 5. on_dimers_click with invalid primer (validation_errors fallback)
    mock_ctrl.input_data.primers = [{"name": "P1", "seq": "", "active": True}]
    mock_ctrl.input_view.primer_input.validate_for_run.return_value = None
    mock_ctrl.input_view.primer_input.validation_errors = [
        {"name": None, "seq": "Sequence cannot be empty"}
    ]
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_dimers_click(MagicMock())
        mock_err.assert_called_once_with(
            mock_ctrl.page,
            "Invalid Primers",
            "One or more selected primers are invalid, have empty "
            "names/sequences, or have duplicate names/sequences.",
        )
        assert mock_ctrl.view_container.content == mock_ctrl.input_view
        mock_ctrl.dimers_view.run_analysis.assert_not_called()

    # 6. on_pcr_click with error outside input_view switches back
    mock_ctrl.view_container.content = mock_ctrl.settings_view
    mock_ctrl.input_data.template = "ATGC"
    mock_ctrl.input_data.primers = [{"name": "", "seq": "ATGC", "active": True}]
    mock_ctrl.input_view.primer_input.validate_for_run.return_value = False
    mock_ctrl.input_view.primer_input.validation_errors = [
        {"name": "Name cannot be empty", "seq": None}
    ]
    with patch(
        "amplifyp.gui.controllers.navigation.show_error_dialog"
    ) as mock_err:
        nav_manager.on_pcr_click(MagicMock())
        mock_err.assert_called_once()
        assert mock_ctrl.view_container.content == mock_ctrl.input_view

    # 7. on_pcr_click with valid primers resets validation mode
    mock_ctrl.input_data.template = "ATGC"
    mock_ctrl.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True}
    ]
    mock_ctrl.input_view.primer_input.validate_for_run.return_value = True
    mock_ctrl.pcr_view.run_pcr.return_value = True
    nav_manager.on_pcr_click(MagicMock())
    mock_ctrl.input_view.primer_input.reset_validation_mode.assert_called()


def test_app_header_active_view_highlighting() -> None:
    """Test AppHeader active navigation button highlighting."""
    from amplifyp.gui.views.header import AppHeader

    settings = GUISettings()
    pcr_ref = ft.Ref[ft.FilledButton]()
    dimers_ref = ft.Ref[ft.FilledButton]()
    header = AppHeader(
        settings=settings,
        on_switch_input=MagicMock(),
        on_switch_settings=MagicMock(),
        on_switch_about=MagicMock(),
        on_pcr_click=MagicMock(),
        on_dimers_click=MagicMock(),
        on_save=MagicMock(),
        on_load=MagicMock(),
        pcr_button_ref=pcr_ref,
        dimers_button_ref=dimers_ref,
    )

    # Initially, input_button is active
    assert header.active_button == header.input_button
    assert header.input_button.style == header.active_style
    assert header.settings_button.style == header.inactive_style

    # Switch by button
    header.set_active_button(header.settings_button)
    assert header.active_button == header.settings_button
    assert header.settings_button.style == header.active_style
    assert header.input_button.style == header.inactive_style

    # Switch by name string
    header.set_active_view("designer_2d")
    assert header.active_button == header.designer_2d_button

    header.set_active_view("about")
    assert header.active_button == header.about_button

    # Switch by registered view object
    mock_custom_view = MagicMock()
    header.register_view_buttons({mock_custom_view: header.designer_button})
    header.set_active_view(mock_custom_view)
    assert header.active_button == header.designer_button

    # Switch by button directly via set_active_view
    header.set_active_view(header.input_button)
    assert header.active_button == header.input_button


def test_theme_manager_and_brightness_changes() -> None:
    """Test ThemeManager theme mode resolution and brightness changes."""

    mock_ctrl = MagicMock()
    mock_ctrl.settings = GUISettings()
    mock_ctrl.page = MagicMock(spec=ft.Page)
    mock_ctrl.header_container = MagicMock()
    mock_ctrl.view_container = MagicMock()
    mock_ctrl.input_view = MagicMock()
    mock_ctrl.settings_view = MagicMock()
    mock_ctrl.pcr_view = MagicMock()
    mock_ctrl.dimers_view = MagicMock()
    mock_ctrl.designer_view = MagicMock()
    mock_ctrl.designer_2d_view = MagicMock()

    theme_manager = ThemeManager(mock_ctrl)

    # 1. System dark mode with dark platform brightness
    mock_ctrl.settings["dark_mode"] = "system"
    mock_ctrl.page.platform_brightness = "dark"
    theme_manager.apply_theme()
    assert mock_ctrl.page.theme_mode == ft.ThemeMode.SYSTEM
    assert GUIColours.dark_mode is True

    # 2. System dark mode with light platform brightness
    mock_ctrl.page.platform_brightness = "light"
    theme_manager.apply_theme()
    assert GUIColours.dark_mode is False

    # 3. Explicit dark mode
    mock_ctrl.settings["dark_mode"] = True
    theme_manager.apply_theme()
    assert mock_ctrl.page.theme_mode == ft.ThemeMode.DARK
    assert GUIColours.dark_mode is True

    # 4. Explicit light mode
    mock_ctrl.settings["dark_mode"] = False
    theme_manager.apply_theme()
    assert mock_ctrl.page.theme_mode == ft.ThemeMode.LIGHT
    assert GUIColours.dark_mode is False

    # 5. on_platform_brightness_change across various views
    mock_ctrl.view_container.content = mock_ctrl.input_view
    theme_manager.on_platform_brightness_change()
    mock_ctrl.input_view.update_ui.assert_called()

    mock_ctrl.view_container.content = mock_ctrl.settings_view
    theme_manager.on_platform_brightness_change()
    assert mock_ctrl.input_view_dirty is True
    mock_ctrl.settings_view.update_ui.assert_called()

    mock_ctrl.view_container.content = mock_ctrl.pcr_view
    theme_manager.on_platform_brightness_change()
    mock_ctrl.pcr_view.run_pcr.assert_called_with(
        keep_cards=True, refresh_cards=True
    )

    mock_ctrl.view_container.content = mock_ctrl.dimers_view
    theme_manager.on_platform_brightness_change()
    mock_ctrl.dimers_view.run_analysis.assert_called()

    mock_ctrl.view_container.content = mock_ctrl.designer_view
    mock_ctrl.designer_view_dirty = False
    mock_ctrl.designer_2d_view_dirty = False
    theme_manager.on_platform_brightness_change()
    mock_ctrl.designer_view.update_ui.assert_called()
    assert mock_ctrl.designer_view_dirty is False
    assert mock_ctrl.designer_2d_view_dirty is True

    mock_ctrl.view_container.content = mock_ctrl.designer_2d_view
    mock_ctrl.designer_view_dirty = False
    mock_ctrl.designer_2d_view_dirty = False
    theme_manager.on_platform_brightness_change()
    mock_ctrl.designer_2d_view.update_ui.assert_called()
    assert mock_ctrl.designer_view_dirty is True
    assert mock_ctrl.designer_2d_view_dirty is False


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_update_manager_async() -> None:
    """Test UpdateManager version check scheduling and update notification."""
    mock_ctrl = MagicMock()
    mock_ctrl.settings = GUISettings()
    mock_ctrl.header = MagicMock()
    mock_ctrl.page = MagicMock()
    update_manager = UpdateManager(mock_ctrl)

    # on_update_found
    update_manager.on_update_found("v2.1.0")
    mock_ctrl.header.set_update_available.assert_called_with("v2.1.0")

    # check_updates_async skipped if frequency is Never
    mock_ctrl.settings["version_checking_frequency"] = "Never"
    await update_manager.check_updates_async()

    # check_updates_async with update found
    mock_ctrl.settings["version_checking_frequency"] = "Once per Month"
    mock_ctrl.settings["last_version_check_timestamp"] = "invalid_timestamp"
    with patch(
        "amplifyp.gui.utils.system.fetch_latest_release_version",
        return_value="v99.0.0",
    ):
        await update_manager.check_updates_async()
        mock_ctrl.header.set_update_available.assert_called_with("v99.0.0")

    # check_updates_async runs without executor when threads are unavailable
    mock_ctrl.settings["last_version_check_timestamp"] = 0.0
    mock_ctrl.header.set_update_available.reset_mock()
    loop = asyncio.get_running_loop()
    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch.object(
            loop,
            "run_in_executor",
            side_effect=AssertionError("executor should not be called"),
        ),
        patch(
            "amplifyp.gui.utils.system.fetch_latest_release_version",
            return_value="v100.0.0",
        ),
    ):
        await update_manager.check_updates_async()
        mock_ctrl.header.set_update_available.assert_called_with("v100.0.0")


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_flet_session_invoke_method_results_edge_cases() -> None:
    """Verify Flet Session handles invoke results for unregistered controls."""
    assert not hasattr(Session, "_amplifyp_patched")

    loop = asyncio.get_running_loop()
    session = MagicMock(spec=Session)
    setattr(session, f"_{Session.__name__}__index", {10: "control_10"})

    fut_registered: asyncio.Future[object] = loop.create_future()
    fut_unregistered: asyncio.Future[object] = loop.create_future()
    fut_error: asyncio.Future[object] = loop.create_future()
    fut_done: asyncio.Future[object] = loop.create_future()
    fut_done.set_result("already_done")

    method_calls = {
        "call_1": fut_registered,
        "call_2": fut_unregistered,
        "call_3": fut_error,
        "call_4": fut_done,
    }
    setattr(session, f"_{Session.__name__}__method_calls", method_calls)

    # 1. Invoke method result for registered control
    Session.handle_invoke_method_results(
        session, 10, "call_1", "result_ok", None
    )
    assert fut_registered.done()
    assert fut_registered.result() == "result_ok"

    # 2. Invoke method result for unregistered control resolves its future
    Session.handle_invoke_method_results(
        session, 999, "call_2", "result_orphan", None
    )
    assert fut_unregistered.done()
    assert fut_unregistered.result() == "result_orphan"

    # 3. Error result for unregistered control fails the future
    Session.handle_invoke_method_results(
        session, 999, "call_3", None, "client error"
    )
    assert fut_error.done()
    with pytest.raises(RuntimeError, match="client error"):
        fut_error.result()

    # 4. Already-done future and missing call_id return safely without error
    Session.handle_invoke_method_results(session, 10, "call_4", "late", None)
    assert fut_done.result() == "already_done"
    Session.handle_invoke_method_results(
        session, 10, "unknown_call", None, None
    )
    Session.handle_invoke_method_results(
        session, 999, "unknown_call", None, None
    )


def test_app_main_options() -> None:
    """Test app.py main entry point with custom window dimensions."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    mock_page.window = MagicMock()
    mock_page.controls = []

    app_main(
        mock_page,
        window_width=1400,
        window_height=900,
        auto_close=True,
    )

    assert mock_page.window.width == 1400
    assert mock_page.window.height == 900
    assert mock_page.window.prevent_close is False


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_gui_controller_methods_and_delegations() -> None:
    """Test GUIController initialisation and delegation methods."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = True
    mock_page.run_javascript = MagicMock()
    mock_page.window = MagicMock()
    mock_page.controls = []

    controller = GUIController(
        page=mock_page,
        auto_close=False,
        state_file="custom_state.yaml",
    )
    controller.initialise()

    # Trigger input change and stop editing callbacks
    if (change_cb := controller.input_view.on_change) is not None:
        change_cb(None)
    cb = controller.input_view.on_stop_editing_callback

    if cb is not None:
        with patch.object(controller, "save_last_state") as mock_save:
            cb(None)
            mock_save.assert_called_once()

    # Desktop configuration
    mock_page.web = False
    controller._configure_page_and_window()

    # View switching and callbacks
    controller.on_platform_brightness_change(None)
    controller.switch_view(MagicMock(), controller.settings_view)
    controller.on_pcr_click(MagicMock())
    controller.on_dimers_click(MagicMock())

    with patch.object(controller._update_manager, "on_update_found"):
        controller.on_update_found("v1.0.0")

    with patch.object(
        controller._update_manager,
        "check_updates_async",
        new_callable=AsyncMock,
    ):
        await controller.check_updates_async()

    # Settings change handling across views
    controller.view_container.content = controller.input_view
    controller.on_settings_change()

    controller.view_container.content = controller.settings_view
    controller.designer_view_dirty = False
    controller.designer_2d_view_dirty = False
    controller.on_settings_change()
    assert controller.designer_view_dirty is True
    assert controller.designer_2d_view_dirty is True

    controller.view_container.content = controller.designer_view
    controller.designer_view_dirty = False
    with patch.object(controller.designer_view, "update_ui") as mock_1d_up:
        controller.on_settings_change()
        mock_1d_up.assert_called_once()
        assert controller.designer_view_dirty is False

    controller.view_container.content = controller.designer_2d_view
    controller.designer_2d_view_dirty = False
    with patch.object(controller.designer_2d_view, "update_ui") as mock_2d_up:
        controller.on_settings_change()
        mock_2d_up.assert_called_once()
        assert controller.designer_2d_view_dirty is False

    controller.view_container.content = controller.pcr_view
    controller.on_settings_change()

    controller.view_container.content = controller.dimers_view
    controller.on_settings_change()

    # Settings change on input_view saves settings to local storage
    controller.view_container.content = controller.input_view
    with patch.object(controller.settings, "save_to_local") as mock_save:
        controller.on_settings_change(MagicMock())
        mock_save.assert_called_once_with(mock_page)

    # PCR button state updates with validation errors and active primers
    controller.input_data.template = "ATGCATGC"
    controller.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True}
    ]
    controller.input_view.primer_input.validation_errors = [
        {"name": None, "seq": None}
    ]
    controller.update_pcr_button_state(sync=False)

    # With validation error on active primer
    controller.input_view.primer_input.validation_errors = [
        {"name": "Invalid primer", "seq": None}
    ]
    controller.update_pcr_button_state(sync=False)

    # Submodule helper delegations
    with (
        patch("amplifyp.gui.utils.data_helpers.get_last_state_path"),
        patch("amplifyp.gui.utils.data_helpers.save_last_state"),
        patch("amplifyp.gui.utils.data_helpers.load_last_state"),
        patch("amplifyp.gui.utils.data_helpers.restore_state_from_file"),
        patch("amplifyp.gui.utils.data_helpers.apply_parsed_state"),
        patch(
            "amplifyp.gui.utils.data_helpers.save_state",
            new_callable=AsyncMock,
        ),
        patch(
            "amplifyp.gui.utils.data_helpers.load_state",
            new_callable=AsyncMock,
        ),
        patch("amplifyp.gui.utils.data_helpers.confirm_clear"),
        patch("amplifyp.gui.utils.data_helpers.dismiss_clear"),
        patch("amplifyp.gui.utils.data_helpers.clear_all"),
        patch("amplifyp.gui.utils.system.confirm_dismiss"),
        patch(
            "amplifyp.gui.utils.system.confirm_exit_async",
            new_callable=AsyncMock,
        ),
        patch("amplifyp.gui.utils.system.confirm_exit"),
        patch(
            "amplifyp.gui.utils.system.restore_state_and_auto_close_async",
            new_callable=AsyncMock,
        ),
        patch(
            "amplifyp.gui.utils.system.auto_close_and_quit_delayed",
            new_callable=AsyncMock,
        ),
        patch("amplifyp.gui.utils.system.on_window_event"),
        patch("amplifyp.gui.utils.gui_helpers.handle_keyboard_event"),
    ):
        controller._get_last_state_path()
        controller.save_last_state()
        controller.load_last_state()
        await controller._load_last_state_async()
        with patch(
            "amplifyp.gui.utils.data_helpers.load_last_state_async",
            new_callable=AsyncMock,
        ) as mock_web_load:
            mock_page.web = True
            await controller._load_last_state_async()
            mock_web_load.assert_awaited_once_with(controller)
            mock_page.web = False
        controller._restore_state_from_file("dummy.yaml")
        controller._apply_parsed_state({})
        await controller.save_state(MagicMock())
        await controller.load_state(MagicMock())
        controller.confirm_dismiss(MagicMock())
        await controller.confirm_exit_async()
        controller.confirm_exit(MagicMock())
        await controller._restore_state_and_auto_close_async()
        await controller._auto_close_and_quit_delayed(MagicMock())
        controller.on_window_event(MagicMock())
        controller._confirm_clear(MagicMock())
        controller._dismiss_clear(MagicMock())
        controller.clear_all(MagicMock())
        controller._on_keyboard_event(MagicMock())


def test_gui_controller_run_pcr_methods(tmp_path: Path) -> None:
    """Test run_pcr_with_primer and run_pcr_with_primer_pair edge cases."""
    page = MagicMock(spec=ft.Page)
    controller = GUIController(page)
    controller.pcr_view = MagicMock()
    controller.designer_view = MagicMock()
    controller.designer_2d_view = MagicMock()
    controller._nav_manager = MagicMock()

    # 1. run_pcr_with_primer without template
    controller.input_data.template = ""
    with patch("amplifyp.gui.utils.gui_helpers.show_error_dialog") as mock_err:
        controller.run_pcr_with_primer("ATGC", "Primer1")
        mock_err.assert_called_once_with(
            page,
            "Template Required",
            "Please enter a DNA template in the Input view before running PCR.",
        )

    # 2. run_pcr_with_primer with invalid primer sequence (no valid nucleotides)
    controller.input_data.template = "ATGCGATCGATC"
    with patch("amplifyp.gui.utils.gui_helpers.show_error_dialog") as mock_err:
        controller.run_pcr_with_primer("   ", "PrimerInvalid")
        mock_err.assert_called_once_with(
            page,
            "Invalid Primer",
            "The primer sequence contains no valid nucleotides.",
        )

    # 3. run_pcr_with_primer matching existing primer in list and pcr_view fails
    controller.input_data.primers = [
        {"name": "OldName", "seq": "ATGC", "active": False},
        {"name": "Other", "seq": "GGCC", "active": True},
    ]
    controller.pcr_view.run_pcr.return_value = False
    controller.run_pcr_with_primer("ATGC", "NewName")
    assert controller.input_data.primers[0]["name"] == "NewName"
    assert controller.input_data.primers[0]["active"] is True
    assert controller.input_data.primers[1]["active"] is False
    controller._nav_manager.switch_view.assert_called_with(
        None, controller.designer_view
    )

    # 4. run_pcr_with_primer_pair without template
    controller.input_data.template = ""
    with patch("amplifyp.gui.utils.gui_helpers.show_error_dialog") as mock_err:
        controller.run_pcr_with_primer_pair("ATGC", "Fwd", "CGTA", "Rev")
        mock_err.assert_called_once_with(
            page,
            "Template Required",
            "Please enter a DNA template in the Input view before running PCR.",
        )

    # 5. run_pcr_with_primer_pair with invalid fwd or rev
    controller.input_data.template = "ATGCGATCGATC"
    with patch("amplifyp.gui.utils.gui_helpers.show_error_dialog") as mock_err:
        controller.run_pcr_with_primer_pair("   ", "Fwd", "CGTA", "Rev")
        mock_err.assert_called_once_with(
            page,
            "Invalid Primers",
            "The primer sequences must contain valid nucleotides.",
        )

    # 6. run_pcr_with_primer_pair matching existing primers and pcr_view fails
    controller.input_data.primers = [
        {"name": "FwdOld", "seq": "AAAA", "active": False},
        {"name": "RevOld", "seq": "TTTT", "active": False},
    ]
    controller.pcr_view.run_pcr.return_value = False
    controller.run_pcr_with_primer_pair("AAAA", "FwdNew", "TTTT", "RevNew")
    assert controller.input_data.primers[0]["name"] == "FwdNew"
    assert controller.input_data.primers[0]["active"] is True
    assert controller.input_data.primers[1]["name"] == "RevNew"
    assert controller.input_data.primers[1]["active"] is True
    controller._nav_manager.switch_view.assert_called_with(
        None, controller.designer_2d_view
    )

    # 7. run_pcr_with_primer not matching existing and pcr_view succeeds
    controller.input_data.primers = []
    controller.pcr_view.run_pcr.return_value = True
    controller.run_pcr_with_primer("CCGG", "NewPrimer")
    assert len(controller.input_data.primers) == 1
    assert controller.input_data.primers[0]["name"] == "NewPrimer"
    assert controller.input_data.primers[0]["seq"] == "CCGG"
    assert controller.input_data.primers[0]["active"] is True

    # 8. run_pcr_with_primer_pair not matching existing and pcr succeeds
    controller.input_data.primers = []
    controller.pcr_view.run_pcr.return_value = True
    controller.run_pcr_with_primer_pair("ACGT", "FwdPair", "TGCA", "RevPair")
    assert len(controller.input_data.primers) == 2
    assert controller.input_data.primers[0]["name"] == "FwdPair"
    assert controller.input_data.primers[1]["name"] == "RevPair"

    # 9. add_primer_to_input adds without overwriting existing, marks dirty,
    # and respects web state persistence
    controller.input_view_dirty = False
    page.web = False
    with patch.object(controller, "save_last_state") as mock_save:
        assert controller.add_primer_to_input("Blank", "   ") == (False, "")
        assert controller.input_view_dirty is False
        mock_save.assert_not_called()

        page.web = True
        added, added_name = controller.add_primer_to_input(
            "2D Fwd (4 nt)", "GGGG"
        )
        assert (added, added_name) == (True, "2D Fwd (4 nt)")
        assert controller.input_view_dirty is True
        mock_save.assert_called_once()
        assert len(controller.input_data.primers) == 3
        assert controller.input_data.primers[2] == {
            "name": "2D Fwd (4 nt)",
            "seq": "GGGG",
            "active": True,
        }

    # Verify save_last_state does not overwrite input_data from stale UI
    from amplifyp.gui.utils.data_helpers import save_last_state

    controller.input_view_dirty = True
    controller.input_view = MagicMock()
    page.web = False
    with patch("amplifyp.gui.utils.data_helpers.get_last_state_path") as m_path:
        m_path.return_value = tmp_path / "last_state.yaml"
        save_last_state(controller)
    controller.input_view.sync_to_state.assert_not_called()


def test_on_settings_change_skips_sync_when_input_view_dirty() -> None:
    """Test on_settings_change avoids syncing stale Input view rows."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    mock_page.window = MagicMock()
    mock_page.controls = []

    controller = GUIController(page=mock_page)
    controller.initialise(load_settings=False)
    controller.input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True}
    ]
    controller.input_view_dirty = True
    controller.view_container.content = controller.settings_view

    with (
        patch.object(controller.input_view, "sync_to_state") as mock_sync,
        patch.object(
            controller,
            "update_pcr_button_state",
            wraps=controller.update_pcr_button_state,
        ) as mock_update_btn,
        patch.object(controller.settings, "save_to_local"),
        patch.object(controller.settings_view, "update_ui"),
    ):
        controller.on_settings_change()
        mock_update_btn.assert_called_once_with(sync=False, update_page=False)
        mock_sync.assert_not_called()

    controller.input_view_dirty = False
    controller.view_container.content = controller.input_view
    with (
        patch.object(controller.input_view, "sync_to_state") as mock_sync,
        patch.object(controller.input_view, "update_ui"),
        patch.object(
            controller,
            "update_pcr_button_state",
            wraps=controller.update_pcr_button_state,
        ) as mock_update_btn,
        patch.object(controller.settings, "save_to_local"),
    ):
        controller.on_settings_change()
        mock_update_btn.assert_called_once_with(sync=True, update_page=False)
        mock_sync.assert_called_once_with()


def test_settings_view_change_saves_only_changed_keys() -> None:
    """Single setting changes save only changed keys and skip full refresh."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = True
    mock_page.window = MagicMock()
    mock_page.controls = []

    controller = GUIController(page=mock_page)
    controller.initialise(load_settings=False)
    controller.view_container.content = controller.settings_view

    with (
        patch.object(controller.settings, "save_to_local") as mock_save,
        patch.object(
            controller.settings_view, "_reconfigure_logging"
        ) as mock_log,
        patch.object(controller.settings_view, "update_ui") as mock_ui,
        patch.object(controller, "apply_theme") as mock_theme,
    ):
        # Toggle show_primer_temperature -> saves only that key, skips theme/log
        controller.settings_view.set_show_primer_temperature.value = True
        ev = MagicMock()
        ev.control = controller.settings_view.set_show_primer_temperature
        controller.settings_view._on_change_handler(ev)

        mock_save.assert_called_once_with(
            mock_page, keys=("show_primer_temperature",)
        )
        mock_log.assert_not_called()
        mock_ui.assert_not_called()
        mock_theme.assert_not_called()

        # Select tm_colour_scheme -> saves only that key
        mock_save.reset_mock()
        controller.settings_view.set_tm_colour_scheme.value = "Traffic Light"
        ev_scheme = MagicMock()
        ev_scheme.control = controller.settings_view.set_tm_colour_scheme
        controller.settings_view._on_change_handler(ev_scheme)

        mock_save.assert_called_once_with(mock_page, keys=("tm_colour_scheme",))
        mock_log.assert_not_called()
        mock_ui.assert_not_called()
        mock_theme.assert_not_called()

        # Changing log setting reconfigures logging and refreshes Settings UI
        mock_save.reset_mock()
        log_ctrl = controller.settings_view.settings_map["log_level_amplifyp"]
        log_ctrl.value = "DEBUG"
        ev_log = MagicMock()
        ev_log.control = log_ctrl
        controller.settings_view._on_change_handler(ev_log)

        mock_save.assert_called_once_with(
            mock_page, keys=("log_level_amplifyp",)
        )
        mock_log.assert_called_once()
        mock_ui.assert_called_once()
        mock_theme.assert_not_called()

        # Changing theme colour scheme runs apply_theme and settings update_ui
        mock_save.reset_mock()
        mock_ui.reset_mock()
        controller.settings_view.set_colour_scheme.value = "Dark"
        controller.settings_view.general_tile._on_colour_scheme_change(
            MagicMock()
        )
        mock_theme.assert_called_once()
        mock_ui.assert_called_once()
        assert mock_save.call_count == 1
        assert "dark_mode" in mock_save.call_args.kwargs["keys"]


def test_update_pcr_button_state_enables_disabled_buttons() -> None:
    """Test update_pcr_button_state enables disabled PCR and dimers buttons."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    mock_page.window = MagicMock()
    mock_page.controls = []

    controller = GUIController(page=mock_page)
    controller.initialise(load_settings=False)

    pcr_btn = ft.FilledButton(
        "PCR", disabled=True, ref=controller.pcr_button_ref
    )
    dimers_btn = ft.FilledButton(
        "Dimers", disabled=True, ref=controller.dimers_button_ref
    )
    mock_page.update.reset_mock()

    controller.update_pcr_button_state(sync=False, update_page=True)

    assert pcr_btn.disabled is False
    assert dimers_btn.disabled is False
    mock_page.update.assert_called_once()
