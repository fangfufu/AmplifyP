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

"""Tests for GUI state saving and loading."""

import asyncio
from typing import Any
from unittest.mock import AsyncMock, MagicMock, patch

import flet as ft
import pytest
import yaml

from amplifyp.gui.colours import GUIColours
from amplifyp.gui.views.input import InputView
from amplifyp.gui.views.settings import SettingsView


def test_gui_state_save_load() -> None:
    """Test saving and loading GUI state."""
    mock_page = MagicMock(spec=ft.Page)

    # 1. Setup InputView with data
    input_view = InputView(mock_page)

    # Set template sequence (long enough to trigger multiline formatting)
    template_seq = "ATGC" * 30
    input_view.input_data.template = template_seq
    input_view.input_data.template_circular = True

    # Add primers
    input_view.input_data.primers = [
        {"name": "Primer1", "seq": "ATGC", "active": True},
        {"name": "Primer2", "seq": "CGTA", "active": False},
    ]
    input_view.update_ui()

    # 2. Setup SettingsView with modified settings
    settings_view = SettingsView(mock_page)
    settings_view.set_primability_cutoff.value = "0.9"
    settings_view.set_amp4_compat.value = True
    settings_view.set_improved_visualisation.value = True
    settings_view.set_show_primer_temperature.value = True
    settings_view.set_tm_dna_conc.value = "100.0"
    settings_view.set_tm_method.value = "Lander / Amplify 4"
    settings_view.set_font_family.value = "Courier New"
    settings_view.set_sequence_separator.value = "Space (' ')"
    settings_view.input_tile.set_primer_info_panel_position.value = "bottom"
    settings_view.set_primer_info_panel_fixed_height.value = True
    settings_view.general_tile.set_colour_scheme.value = (
        "Dark (Colour Deficient Friendly)"
    )
    settings_view.settings_map["bp_score_G_G"].value = "99.0"
    settings_view.settings_map["pd_score_G_G"].value = "99.0"

    # 3. Capture State - now as separate input + settings dicts
    input_state = input_view.get_state()
    settings_state = settings_view.get_state()

    # Combine state as app.py does: {"input": ..., "settings": ...}
    full_state = {
        "input": input_state,
        "settings": settings_state,
    }

    # 4. Serialise (replicating main.py logic)
    def multiline_presenter(dumper: yaml.Dumper, data: str) -> yaml.ScalarNode:
        if "\n" in data:
            return dumper.represent_scalar(
                "tag:yaml.org,2002:str", data, style="|"
            )
        return dumper.represent_scalar("tag:yaml.org,2002:str", data)

    yaml.add_representer(str, multiline_presenter)
    yaml_str = yaml.dump(full_state, sort_keys=False)

    # 5. Deserialize
    loaded_state = yaml.safe_load(yaml_str)

    # 6. Restore to new views
    new_input_view = InputView(mock_page)
    new_settings_view = SettingsView(mock_page)

    new_input_view.set_state(loaded_state["input"])
    new_settings_view.set_state(loaded_state["settings"])

    # 7. Assertions

    # Verify InputView
    # Template sequence should match (ignoring newlines inserted by formatting)
    assert (
        new_input_view.template_sequence.value.replace("\n", "") == template_seq
    )
    assert new_input_view.template_circular.value

    # Verify Primers
    # get_primers() only returns active primers, so we should check controls
    # directly or get_all_primers_state.
    # But let's check what get_primers returns first
    active_primers = new_input_view.get_primers()
    assert len(active_primers) == 1
    assert active_primers[0]["name"] == "Primer1"
    assert active_primers[0]["seq"] == "ATGC"

    # Check all primers including inactive ones
    all_primers = new_input_view.get_all_primers_state()
    assert len(all_primers) == 2

    p1 = next(p for p in all_primers if p["name"] == "Primer1")
    assert p1["seq"].replace("\n", "") == "ATGC"
    assert p1["active"]

    p2 = next(p for p in all_primers if p["name"] == "Primer2")
    assert p2["seq"].replace("\n", "") == "CGTA"
    assert not p2["active"]

    # Verify SettingsView
    assert new_settings_view.set_primability_cutoff.value == "0.9"
    assert new_settings_view.set_amp4_compat.value
    assert new_settings_view.set_improved_visualisation.value
    assert new_settings_view.set_tm_dna_conc.value == "100.0"
    assert new_settings_view.set_tm_method.value == "Lander / Amplify 4"
    assert new_settings_view.set_font_family.value == "Courier New"
    assert new_settings_view.set_sequence_separator.value == "Space (' ')"
    assert (
        new_settings_view.input_tile.set_primer_info_panel_position.value
        == "bottom"
    )
    assert new_settings_view.settings["primer_info_panel_position"] == "bottom"
    assert new_settings_view.settings["primer_info_panel_fixed_height"] is True
    assert new_settings_view.set_primer_info_panel_fixed_height.value is True
    assert (
        new_settings_view.general_tile.set_colour_scheme.value
        == "Dark (Colour Deficient Friendly)"
    )
    assert new_settings_view.settings["dark_mode"] is True
    assert new_settings_view.settings["colour_deficient"] is True
    assert new_settings_view.settings["improved_visualisation"] is True
    assert new_settings_view.settings["show_primer_temperature"] is True
    assert new_settings_view.set_show_primer_temperature.value
    assert new_settings_view.settings_map["bp_score_G_G"].value == "99.0"
    assert new_settings_view.settings_map["pd_score_G_G"].value == "99.0"
    # Check a default value wasn't changed
    assert new_settings_view.set_stability_cutoff.value == "0.4"

    # Reset GUIColours to avoid test contamination
    GUIColours.colour_deficient_mode = False
    GUIColours.dark_mode = False


def test_settings_view_buttons() -> None:
    """Test Reset Settings button in SettingsView and no bottom divider."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.overlay = []

    reset_called = False

    def on_reset_callback(e: ft.ControlEvent) -> None:
        nonlocal reset_called
        reset_called = True

    settings_view = SettingsView(
        mock_page,
        on_reset=on_reset_callback,
    )

    # Change some values
    settings_view.set_primability_cutoff.value = "0.95"
    settings_view.set_amp4_compat.value = True
    settings_view.set_improved_visualisation.value = True
    settings_view.set_show_primer_temperature.value = True
    settings_view.set_auto_activate_new_valid_primer.value = False
    settings_view.settings_map["bp_score_G_G"].value = "50.0"
    settings_view.settings_map["pd_score_G_G"].value = "50.0"

    # Bottom control should be diagnostics_tile (no bottom divider or reset row)
    assert settings_view.controls[-1] is settings_view.diagnostics_tile

    # Use the Reset Settings button in the General section
    reset_btn = settings_view.general_tile.factory_reset_button
    assert isinstance(reset_btn, ft.OutlinedButton)
    assert reset_btn.content == "Reset Settings"

    # Trigger Reset -> opens confirmation dialogue, then confirm
    reset_btn.on_click(MagicMock(spec=ft.ControlEvent))
    assert not reset_called
    assert settings_view.general_tile._factory_reset_dialogue is not None
    assert settings_view.general_tile._factory_reset_dialogue.open is True
    settings_view.general_tile._confirm_factory_reset()
    assert reset_called
    assert (
        settings_view.settings["tm_method"]
        == "SantaLucia 1998 / Owczarzy 2008 (Default)"
    )
    assert settings_view.settings["bp_score_G_G"] == "100"
    assert settings_view.settings["pd_score_G_G"] == "-20"
    assert settings_view.settings["improved_visualisation"] is True
    assert settings_view.settings["show_primer_temperature"] is False
    assert settings_view.settings["auto_activate_new_valid_primer"] is True
    assert settings_view.settings["tm_colour_scheme"] == "None"
    # Controls should be updated too
    assert settings_view.set_primability_cutoff.value == "0.8"
    assert settings_view.set_amp4_compat.value is False
    assert settings_view.set_improved_visualisation.value is True
    assert settings_view.set_show_primer_temperature.value is False
    assert settings_view.set_auto_activate_new_valid_primer.value is True
    assert settings_view.set_tm_colour_scheme.value == "None"
    assert (
        settings_view.set_tm_method.value
        == "SantaLucia 1998 / Owczarzy 2008 (Default)"
    )
    assert settings_view.settings_map["bp_score_G_G"].value == "100"
    assert settings_view.settings_map["pd_score_G_G"].value == "-20"


def test_settings_backup_and_restore() -> None:
    """Test saving and loading settings in SettingsView via BackupTile."""
    mock_page = MagicMock(spec=ft.Page)
    settings_view = SettingsView(mock_page)

    # 1. Modify settings view controls
    settings_view.set_primability_cutoff.value = "0.95"
    settings_view.set_amp4_compat.value = True
    settings_view.set_tm_dna_conc.value = "150.0"
    settings_view.settings_map["bp_score_G_G"].value = "88.0"

    # Save to state
    settings_view.sync_to_state()

    # 2. Mock saving
    serialised_yaml = ""

    def mock_save_and_write_file(
        page: Any,
        dialog_title: Any,
        file_name: Any,
        allowed_extensions: Any,
        content: Any,
        show_notification: Any,
        success_message_desktop: Any,
        success_message_web: Any,
    ) -> bool:
        nonlocal serialised_yaml
        serialised_yaml = content
        return True

    # Click save button
    with patch(
        "amplifyp.gui.views.settings.general_tile.save_and_write_file",
        new=AsyncMock(side_effect=mock_save_and_write_file),
    ):
        asyncio.run(
            settings_view.general_tile._save_settings_async(MagicMock())
        )

    # Verify saved YAML contains settings and the modified values
    parsed = yaml.safe_load(serialised_yaml)
    assert "settings" in parsed
    assert parsed["settings"]["primability_cutoff"] == "0.95"
    assert parsed["settings"]["amp4_compat"] is True
    assert parsed["settings"]["tm_dna_conc"] == "150.0"
    assert parsed["settings"]["bp_score_G_G"] == "88.0"
    # Ensure there is no input data in the backup
    assert "input" not in parsed

    # 3. Modify controls again to prepare for load
    settings_view.set_primability_cutoff.value = "0.50"
    settings_view.set_amp4_compat.value = False
    settings_view.set_tm_dna_conc.value = "50.0"
    settings_view.settings_map["bp_score_G_G"].value = "10.0"
    settings_view.sync_to_state()

    # 4. Mock loading
    with patch(
        "amplifyp.gui.views.settings.general_tile.pick_and_read_file",
        new=AsyncMock(return_value=serialised_yaml),
    ):
        asyncio.run(
            settings_view.general_tile._load_settings_async(MagicMock())
        )

    # Verify values have been restored to the controls
    assert settings_view.set_primability_cutoff.value == "0.95"
    assert settings_view.set_amp4_compat.value is True
    assert settings_view.set_tm_dna_conc.value == "150.0"
    assert settings_view.settings_map["bp_score_G_G"].value == "88.0"


def test_colour_deficient_mode_switching() -> None:
    """Test toggling colour deficient setting shifts GUIColours."""
    from amplifyp.gui.settings import GUISettings

    settings = GUISettings()
    # 1. Initially false/standard
    assert settings["colour_deficient"] is False
    assert GUIColours.colour_deficient_mode is False
    standard_success = GUIColours.SUCCESS_GREEN
    standard_error = GUIColours.ERROR_RED
    standard_fwd = GUIColours.FWD_PRIMER
    standard_rev = GUIColours.REV_PRIMER

    # 2. Toggle setting to True
    settings["colour_deficient"] = True
    assert GUIColours.colour_deficient_mode is True
    assert GUIColours.SUCCESS_GREEN != standard_success
    assert GUIColours.ERROR_RED != standard_error
    assert GUIColours.FWD_PRIMER != standard_fwd
    assert GUIColours.REV_PRIMER != standard_rev

    # 3. Toggle back
    settings["colour_deficient"] = False
    assert GUIColours.colour_deficient_mode is False
    assert GUIColours.SUCCESS_GREEN == standard_success
    assert GUIColours.ERROR_RED == standard_error
    assert GUIColours.FWD_PRIMER == standard_fwd
    assert GUIColours.REV_PRIMER == standard_rev


def test_dark_mode_switching() -> None:
    """Test toggling dark mode setting shifts GUIColours."""
    from amplifyp.gui.settings import GUISettings

    settings = GUISettings()
    # 1. Initially false/standard
    assert settings["dark_mode"] == "system"
    assert GUIColours.dark_mode is False
    standard_selected_bg = GUIColours.SELECTED_ROW_BG
    standard_info_header = GUIColours.INFO_HEADER_BG
    standard_fwd = GUIColours.FWD_PRIMER
    standard_rev = GUIColours.REV_PRIMER

    # 2. Toggle setting to True
    settings["dark_mode"] = True
    assert GUIColours.dark_mode is True
    assert GUIColours.SELECTED_ROW_BG != standard_selected_bg
    assert GUIColours.INFO_HEADER_BG != standard_info_header
    assert GUIColours.FWD_PRIMER != standard_fwd
    assert GUIColours.REV_PRIMER != standard_rev

    # 3. Toggle back
    settings["dark_mode"] = False
    assert GUIColours.dark_mode is False
    assert GUIColours.SELECTED_ROW_BG == standard_selected_bg
    assert GUIColours.INFO_HEADER_BG == standard_info_header
    assert GUIColours.FWD_PRIMER == standard_fwd
    assert GUIColours.REV_PRIMER == standard_rev


def test_system_theme_saving_loading() -> None:
    """Test saving and loading system theme settings."""
    mock_page = MagicMock(spec=ft.Page)
    settings_view = SettingsView(mock_page)

    # 1. Select System dropdown
    settings_view.general_tile.set_colour_scheme.value = "System"
    settings_view.sync_to_state()

    assert settings_view.settings["dark_mode"] == "system"
    assert settings_view.settings["colour_deficient"] is False

    # 2. Serialise / deserialize settings state
    settings_state = settings_view.get_state()
    new_settings_view = SettingsView(mock_page)
    new_settings_view.set_state(settings_state)

    # 3. Assertions
    assert new_settings_view.general_tile.set_colour_scheme.value == "System"
    assert new_settings_view.settings["dark_mode"] == "system"
    assert new_settings_view.settings["colour_deficient"] is False

    # 4. Now with Colour Deficient Friendly System option
    settings_view.general_tile.set_colour_scheme.value = (
        "System (Colour Deficient Friendly)"
    )
    settings_view.sync_to_state()

    assert settings_view.settings["dark_mode"] == "system"
    assert settings_view.settings["colour_deficient"] is True

    settings_state_2 = settings_view.get_state()
    new_settings_view_2 = SettingsView(mock_page)
    new_settings_view_2.set_state(settings_state_2)

    assert (
        new_settings_view_2.general_tile.set_colour_scheme.value
        == "System (Colour Deficient Friendly)"
    )
    assert new_settings_view_2.settings["dark_mode"] == "system"
    assert new_settings_view_2.settings["colour_deficient"] is True

    # Reset GUIColours to avoid test contamination
    GUIColours.colour_deficient_mode = False
    GUIColours.dark_mode = False


def test_simple_state_font_sizes_are_integers() -> None:
    """Test that GUISettings parses font sizes as integers."""
    from amplifyp.gui.settings import GUISettings

    settings = GUISettings()
    font_size_keys = {
        "font_size_map_baseline": "16",
        "font_size_map_primer": "13",
        "font_size_map_amplicon": "13",
        "font_size_header": "18",
        "font_size_subheader": "16",
        "font_size_body": "13",
        "font_size_small": "12",
        "font_size_default": "14",
        "font_size_micro": "10",
        "font_size_table_header": "15",
    }
    settings.from_dict(font_size_keys)

    # Assert that all font size settings are actual integers
    for key in font_size_keys:
        val = settings.get(key)
        assert isinstance(val, int), (
            f"{key} should be an int, but got {type(val)}"
        )

    # Test manual assignment using __setitem__ with string values
    settings["font_size_map_baseline"] = "20"
    assert isinstance(settings.get("font_size_map_baseline"), int)
    assert settings.get("font_size_map_baseline") == 20


def test_tm_colour_scheme_application() -> None:
    """Test colour scheme changes in SettingsView colour PrimerRow Tm text."""
    from amplifyp.gui.settings import GUISettings
    from amplifyp.gui.user_data import GUIInput
    from amplifyp.gui.views.input import InputView
    from amplifyp.gui.views.settings import SettingsView

    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    input_data = GUIInput()
    # P1 has Tm around 50-60C, seq must be valid DNA to calculate Tm
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGCATGCATGCAT", "active": True}
    ]

    # 1. Create the views sharing the same settings and page
    input_view = InputView(mock_page, input_data, settings)

    # Enable show primer temperature so Tm column is shown
    settings["show_primer_temperature"] = True
    input_view.update_ui()

    # The row initially has tm_colour_scheme = None, so color should be None
    row = input_view.primers_list.controls[0]
    assert row.tm_text.color is None

    # 2. Open SettingsView and select a colour scheme
    settings_view = SettingsView(mock_page, settings)
    settings_view.set_tm_colour_scheme.value = "Traffic Light"
    settings_view.sync_to_state()
    assert settings["tm_colour_scheme"] == "Traffic Light"

    # 3. Simulate controller.run_apply_settings -> input_view.update_ui()
    input_view.update_ui()

    # 4. Check that the row now has the correct color scheme color applied
    row = input_view.primers_list.controls[0]
    assert row.tm_text.color is not None


def test_controller_load_save_only_affects_input() -> None:
    """Test that controller save and load only affect input state.

    Settings should be ignored.
    """
    from amplifyp.gui.controller import GUIController

    mock_page = MagicMock(spec=ft.Page)
    mock_page.window = MagicMock()
    mock_page.overlay = []

    controller = GUIController(mock_page)
    controller.input_view = MagicMock()
    controller.settings_view = MagicMock()
    controller.notification_helper = MagicMock()
    # Set mock settings
    controller.settings["tm_method"] = "Lander / Amplify 4"
    controller.settings["dark_mode"] = True

    # Set mock input
    controller.input_data.template = "ATGCT"
    controller.input_data.template_circular = True
    controller.input_data.primers = [
        {"name": "P1", "seq": "ATG", "active": True},
        {"name": "P2", "seq": "TGC", "active": False},
    ]

    # Mock pick_and_read_file and save_and_write_file
    serialised_yaml = ""

    def mock_save_and_write_file(
        page: ft.Page,
        dialog_title: str,
        file_name: str,
        allowed_extensions: list[str],
        content: str,
        show_notification: Any,
        success_message_desktop: str,
        success_message_web: str,
    ) -> None:
        nonlocal serialised_yaml
        serialised_yaml = content

    with patch(
        "amplifyp.gui.utils.data_helpers.save_and_write_file",
        new=AsyncMock(side_effect=mock_save_and_write_file),
    ):
        asyncio.run(controller.save_state(MagicMock()))

    # Check serialised yaml content
    parsed_yaml = yaml.safe_load(serialised_yaml)
    assert "input" in parsed_yaml
    assert "settings" not in parsed_yaml
    assert parsed_yaml["input"]["template"] == "ATGCT"
    assert parsed_yaml["input"]["template_circular"] is True
    assert len(parsed_yaml["input"]["primers"]) == 2
    assert parsed_yaml["input"]["primers"][0]["name"] == "P1"
    assert parsed_yaml["input"]["primers"][0]["active"] is True
    assert parsed_yaml["input"]["primers"][1]["active"] is False

    # Now let's test load_state. If the loaded YAML contains both input
    # and settings, settings should be ignored (not applied to settings).
    test_yaml = """
input:
  template: "CGTAC"
  template_circular: false
  primers:
    - name: "P3"
      seq: "CGT"
      active: true
settings:
  tm_method: "SantaLucia 1998 / Owczarzy 2008 (Default)"
  dark_mode: false
"""
    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new=AsyncMock(return_value=test_yaml),
    ):
        asyncio.run(controller.load_state(MagicMock()))

    # Input state should be updated
    assert controller.input_data.template == "CGTAC"
    assert controller.input_data.template_circular is False
    assert len(controller.input_data.primers) == 1
    assert controller.input_data.primers[0]["name"] == "P3"

    # Settings should remain unchanged (ignored)
    assert controller.settings["tm_method"] == "Lander / Amplify 4"
    assert controller.settings["dark_mode"] is True


def test_general_settings_auto_reload() -> None:
    """Test general settings tile and the auto reload setting."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False

    # 1. Verify default setting value in GUISettings
    from amplifyp.gui.settings import GUISettings

    settings = GUISettings()
    assert settings["auto_reload_on_startup"] is True

    # 2. Verify SettingsView includes GeneralTile and InputTile
    settings_view = SettingsView(mock_page)
    assert hasattr(settings_view, "general_tile")
    assert hasattr(settings_view, "input_tile")
    assert settings_view.set_auto_reload_on_startup.value is True

    # Toggle checkbox
    settings_view.set_auto_reload_on_startup.value = False
    # Trigger setting change
    event = MagicMock(spec=ft.ControlEvent)
    event.control = settings_view.set_auto_reload_on_startup
    settings_view._on_change_handler(event)
    assert settings_view.settings["auto_reload_on_startup"] is False

    # Reset
    settings_view._on_reset_handler()
    assert settings_view.settings["auto_reload_on_startup"] is True


def test_controller_exit_warning_and_reload() -> None:
    """Test the exit dialog text and load/save last state based on settings."""
    from unittest.mock import mock_open

    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    mock_page.window = MagicMock()
    mock_page.overlay = []

    from amplifyp.gui.controller import GUIController

    controller = GUIController(mock_page)
    controller.initialise()

    # Verify reload on startup behavior: default is True
    # Let's mock the load_last_state to see if it's called
    with patch.object(controller, "load_last_state"):
        # Run initialization
        controller.initialise()
        # Verify run_task was called to load asynchronously
        assert mock_page.run_task.called

    # Verify exit message when auto_reload is True (Default)
    controller.settings["auto_reload_on_startup"] = True
    win_event = MagicMock(spec=ft.WindowEvent)
    win_event.data = "close"
    controller.on_window_event(win_event)
    assert controller._confirm_dialog is not None
    assert (
        "Unsaved changes will be lost"
        not in controller._confirm_dialog.content.value
    )

    # Verify exit message when auto_reload is False
    controller.settings["auto_reload_on_startup"] = False
    controller.on_window_event(win_event)
    assert (
        "Unsaved changes will be lost"
        in controller._confirm_dialog.content.value
    )

    # Verify save_last_state / load_last_state logic
    # Set up some state
    controller.input_data.template = "ATGCT"
    controller.input_data.primers = [
        {"name": "P1", "seq": "ATG", "active": True}
    ]
    controller.input_view.update_ui()

    # When enabled, save should write to last_state.yaml
    controller.settings["auto_reload_on_startup"] = True
    mock_path = MagicMock()
    mock_path.parent = MagicMock()

    m_open = mock_open()
    with (
        patch.object(
            controller, "_get_last_state_path", return_value=mock_path
        ),
        patch("builtins.open", m_open),
    ):
        controller.save_last_state()

    mock_path.parent.mkdir.assert_called_once_with(parents=True, exist_ok=True)
    written_data = "".join(
        call[0][0] for call in m_open.return_value.write.call_args_list
    )
    parsed = yaml.safe_load(written_data)
    assert parsed["input"]["template"] == "ATGCT"

    # When enabled, load should restore
    controller.input_data.template = ""
    with (
        patch.object(
            controller, "_get_last_state_path", return_value=mock_path
        ),
        patch("builtins.open", mock_open(read_data=written_data)),
        patch.object(mock_path, "exists", return_value=True),
    ):
        controller.load_last_state()
    assert controller.input_data.template == "ATGCT"


def _setup_controller_for_clear() -> tuple[MagicMock, Any]:
    """Set up controller with non-empty data for testing clear_all."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.window = MagicMock()
    mock_page.overlay = []

    from amplifyp.gui.controller import GUIController

    controller = GUIController(mock_page)
    controller.initialise()

    controller.input_data.template = "ATGCT"
    controller.input_data.template_circular = True
    controller.input_data.primers = [
        {"name": "P1", "seq": "ATG", "active": True}
    ]
    return mock_page, controller


def _get_clear_dialog(overlay: list[Any]) -> ft.AlertDialog:
    """Find the clear confirmation dialog in the overlay."""
    dialog = next(
        (
            c
            for c in overlay
            if isinstance(c, ft.AlertDialog)
            and c.title.value == "Confirm Clear"
        ),
        None,
    )
    assert dialog is not None
    return dialog


def test_controller_clear_all() -> None:
    """Test clear_all prompts user and clears inputs on confirmation."""
    mock_page, controller = _setup_controller_for_clear()

    # Trigger clear_all
    controller.clear_all(MagicMock())

    # Verify dialog is created and added to overlay
    dialog = _get_clear_dialog(mock_page.overlay)
    assert dialog.open is True

    # Simulate clicking "Yes" to confirm (index 0 in actions)
    yes_button = dialog.actions[0]
    yes_button.on_click(MagicMock())

    # Verify it cleared everything
    assert controller.input_data.template == ""
    assert controller.input_data.template_circular is False
    assert len(controller.input_data.primers) == 1
    assert controller.input_data.primers[0]["name"] == ""
    assert dialog.open is False


def test_controller_clear_all_dismiss() -> None:
    """Test dismissing clear confirmation dialogue does not clear inputs."""
    mock_page, controller = _setup_controller_for_clear()

    # Trigger clear_all
    controller.clear_all(MagicMock())

    # Verify dialog is created and added to overlay
    dialog = _get_clear_dialog(mock_page.overlay)
    assert dialog.open is True

    # Simulate clicking "No" to dismiss (index 1 in actions)
    no_button = dialog.actions[1]
    no_button.on_click(MagicMock())

    # Verify it did not clear anything
    assert controller.input_data.template == "ATGCT"
    assert controller.input_data.template_circular is True
    assert len(controller.input_data.primers) == 1
    assert controller.input_data.primers[0]["name"] == "P1"
    assert dialog.open is False


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_load_last_state_async_skips_if_edited_during_await() -> None:
    """Startup web restore must not overwrite intervening template edits."""
    import json

    from amplifyp.gui.controller import GUIController
    from amplifyp.gui.utils.data_helpers import load_last_state_async

    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = True
    mock_page.overlay = []
    mock_page.window = MagicMock()
    controller = GUIController(mock_page)
    controller.initialise(load_settings=False)

    stored_payload = json.dumps({"template": "AAAA", "primers": []})

    class _MockPrefs:
        async def contains_key(self, _key: str) -> bool:
            return True

        async def get(self, _key: str) -> str:
            # Simulate user editing template while SharedPreferences.get awaits
            controller.input_data.template = "CCCCGGGG"
            return stored_payload

    with patch("flet.SharedPreferences", return_value=_MockPrefs()):
        await load_last_state_async(controller)

    assert controller.input_data.template == "CCCCGGGG"


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_failed_state_loads_preserve_existing_input_data(
    tmp_path: Any,
) -> None:
    """Invalid state payloads must not partially mutate live input_data."""
    import json

    from amplifyp.gui.controller import GUIController
    from amplifyp.gui.utils.data_helpers import (
        apply_parsed_state,
        load_last_state,
        load_last_state_async,
        restore_state_from_file,
    )

    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    mock_page.overlay = []
    mock_page.window = MagicMock()
    controller = GUIController(mock_page)
    controller.initialise(load_settings=False)

    orig_primers = [{"name": "Keep", "seq": "ACGTACGT", "active": True}]
    controller.input_data.template = "GGGGCCCC"
    controller.input_data.template_circular = True
    controller.input_data.primers = list(orig_primers)

    # 1. apply_parsed_state with valid template and malformed primer entry
    with pytest.raises(ValueError, match="expected a mapping"):
        apply_parsed_state(
            controller,
            {
                "input": {
                    "template": "TTTT",
                    "template_circular": False,
                    "primers": [{"name": "P1", "seq": "AAAA"}, "bad_entry"],
                }
            },
        )
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.template_circular is True
    assert controller.input_data.primers == orig_primers

    # 2. apply_parsed_state with valid input and invalid settings
    with pytest.raises(ValueError, match="settings"):
        apply_parsed_state(
            controller,
            {
                "input": {"template": "TTTT", "primers": []},
                "settings": ["invalid"],
            },
            ignore_settings=False,
        )
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.primers == orig_primers

    # 3. restore_state_from_file with malformed primer entry preserves state
    bad_file = tmp_path / "bad_primers.yaml"
    bad_file.write_text(
        "input:\n  template: TTTT\n  primers:\n    - not_a_mapping\n",
        encoding="utf-8",
    )
    restore_state_from_file(controller, str(bad_file))
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.primers == orig_primers

    # 4. load_last_state (desktop) with malformed primer entry preserves state
    last_file = tmp_path / "last_state.yaml"
    last_file.write_text(
        "input:\n  template: TTTT\n  primers: bad_string\n",
        encoding="utf-8",
    )
    with patch.object(
        controller, "_get_last_state_path", return_value=last_file
    ):
        load_last_state(controller)
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.primers == orig_primers

    # 5. load_last_state_async (web) with malformed primer entry preserves state
    mock_page.web = True
    bad_web_payload = json.dumps({"template": "TTTT", "primers": ["bad"]})

    class _BadMockPrefs:
        async def contains_key(self, _key: str) -> bool:
            return True

        async def get(self, _key: str) -> str:
            return bad_web_payload

    with patch("flet.SharedPreferences", return_value=_BadMockPrefs()):
        await load_last_state_async(controller)
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.primers == orig_primers

    # 6. apply_parsed_state handles oversized float settings without partial
    # mutation, and preserves input_data if staged settings conversion raises.
    controller.input_data.template = "GGGGCCCC"
    controller.input_data.primers = list(orig_primers)
    apply_parsed_state(
        controller,
        {
            "input": {"template": "ATATATAT", "primers": []},
            "settings": {"last_version_check_timestamp": 10**400},
        },
        ignore_settings=False,
    )
    assert controller.input_data.template == "ATATATAT"
    assert controller.settings["last_version_check_timestamp"] == pytest.approx(
        0.0
    )

    controller.input_data.template = "GGGGCCCC"
    controller.input_data.primers = list(orig_primers)
    with (
        patch(
            "amplifyp.gui.settings.GUISettings.from_dict",
            side_effect=ValueError("bad settings"),
        ),
        pytest.raises(ValueError, match="bad settings"),
    ):
        apply_parsed_state(
            controller,
            {
                "input": {"template": "TTTT", "primers": []},
                "settings": {"dark_mode": True},
            },
            ignore_settings=False,
        )
    assert controller.input_data.template == "GGGGCCCC"
    assert controller.input_data.primers == orig_primers
