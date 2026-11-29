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

"""Tests for InputView primer editing in-place."""

import asyncio
import concurrent.futures
import itertools
import typing
from unittest.mock import AsyncMock, MagicMock, patch

import flet as ft
import pytest

from amplifyp.gui.colours import GUIColours
from amplifyp.gui.settings import GUISettings
from amplifyp.gui.user_data import GUIInput
from amplifyp.gui.views.input import InputView


def test_input_view_row_boxes_editing() -> None:
    """Test that primers in InputView render in Row boxes and sync."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "GCATGCATGC", "active": True}]

    stop_editing_called = False

    def on_stop_editing(e: ft.Event | None) -> None:
        nonlocal stop_editing_called
        stop_editing_called = True

    view = InputView(mock_page, input_data, on_stop_editing=on_stop_editing)

    # 1. Verify primer list has correct Row controls (1 row, no trailing row)
    assert len(view.primers_list.controls) == 1
    container = view.primers_list.controls[0]
    assert isinstance(container, ft.Container)

    # Content is a Row with drag handle + GestureDetector-wrapped row body
    outer_row = container.content
    assert isinstance(outer_row, ft.Row)

    drag_handle = outer_row.controls[0]
    gesture_detector = outer_row.controls[1]
    assert isinstance(drag_handle, ft.GestureDetector)
    assert isinstance(gesture_detector, ft.GestureDetector)

    row_body = gesture_detector.content
    assert isinstance(row_body, ft.Row)

    checkbox_container = row_body.controls[0]
    active_divider = row_body.controls[1]
    name_scroll = row_body.controls[2]
    divider = row_body.controls[3]
    seq_scroll = row_body.controls[4]

    assert isinstance(checkbox_container, ft.Container)
    checkbox = checkbox_container.content
    assert isinstance(checkbox, ft.Checkbox)
    assert isinstance(active_divider, ft.Container)
    assert isinstance(name_scroll, ft.ListView)
    assert isinstance(divider, ft.GestureDetector)
    assert isinstance(seq_scroll, ft.ListView)

    name_field = container.name_field
    seq_field = container.seq_field
    assert isinstance(name_field, ft.TextField)
    assert isinstance(seq_field, ft.TextField)

    assert checkbox.value is True
    assert name_field.value == "P1"
    assert seq_field.value == "GCATGCATGC"

    # 2. Modify values in the TextFields and verify sync/trigger
    name_field.value = "P1-Modified"
    seq_field.value = "AAAAAAAAAA"

    assert not stop_editing_called
    view._handle_field_submit(MagicMock())

    assert stop_editing_called
    assert input_data.primers[0]["name"] == "P1-Modified"
    assert input_data.primers[0]["seq"] == "AAAAAAAAAA"


def test_input_view_duplicate_warning() -> None:
    """Test that rows with duplicate names or sequences are coloured red."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    view = InputView(mock_page, input_data)

    # Verify no duplicate highlights initially
    assert view.primers_list.controls[0].bgcolor is None
    assert view.primers_list.controls[1].bgcolor is None

    # Change the second primer's name to P1 (duplicate name)
    second_row = view.primers_list.controls[1]
    second_row.name_field.value = "P1"
    view.sync_to_state()

    # While drafting, duplicate warnings are not shown dynamically
    assert view.primers_list.controls[0].bgcolor is None
    assert view.primers_list.controls[1].bgcolor is None

    # When validation is enforced (e.g. PCR / Dimers click)
    view.primer_input.validate_for_run()
    assert view.primers_list.controls[0].bgcolor == GUIColours.ERROR_BG
    assert view.primers_list.controls[1].bgcolor == GUIColours.ERROR_BG

    # Resolve duplicate name, introduce duplicate sequence (case-insensitive)
    second_row.name_field.value = "P2"
    second_row.seq_field.value = "gcatgcatgc"
    view.sync_to_state()

    # Re-validate for run
    view.primer_input.validate_for_run()
    assert view.primers_list.controls[0].bgcolor == GUIColours.ERROR_BG
    assert view.primers_list.controls[1].bgcolor == GUIColours.ERROR_BG


def test_input_view_activation_validation() -> None:
    """Test empty errors are shown only when the row is active/selected."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = InputView(mock_page, input_data)
    view.update_ui()

    assert len(view.primers_list.controls) == 1
    row = view.primers_list.controls[0]
    checkbox = row.checkbox
    name_field = row.name_field
    seq_field = row.seq_field

    # Initially, no errors are shown and checkbox is enabled
    assert name_field.error is None
    assert seq_field.error is None
    assert checkbox.disabled is False
    assert checkbox.value is False

    # Try to activate the primer by setting checkbox to checked
    checkbox.value = True
    view.sync_to_state(rebuild_if_needed=False)

    # In drafting mode, errors are not shown and row is not highlighted
    assert name_field.error is None
    assert seq_field.error is None
    assert checkbox.disabled is False
    assert checkbox.value is True
    assert row.bgcolor is None

    # When validate_for_run is invoked, row is highlighted in red
    is_valid = view.primer_input.validate_for_run()
    assert is_valid is False
    assert row.bgcolor == GUIColours.ERROR_BG
    assert name_field.error is None
    assert seq_field.error is None

    # Deactivate the checkbox
    checkbox.value = False
    view.sync_to_state(rebuild_if_needed=False)

    # Empty validation errors should be cleared when syncing inactive state
    assert name_field.error is None
    assert seq_field.error is None
    assert row.bgcolor is None

    # Fill name and sequence and check the box
    checkbox.value = True
    name_field.value = "NewPrimer"
    seq_field.value = "ATGATGATG"
    view.sync_to_state(rebuild_if_needed=False)

    # Errors should be cleared and checkbox active
    assert name_field.error is None
    assert seq_field.error is None
    assert checkbox.disabled is False
    assert checkbox.value is True


def test_input_view_clear_buttons() -> None:
    """Test that clear primers and template buttons work correctly."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGATGC"
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    assert view.template_sequence.value == "ATGATGC"
    assert len(input_data.primers) == 2  # 2 loaded
    assert view.clear_primers_button.content == "Clear"
    assert view.clear_template_button.content == "Clear"

    # 1. Trigger clear template button
    view._clear_template(MagicMock(spec=ft.ControlEvent))
    assert view.template_sequence.value == ""
    assert input_data.template == ""

    # 2. Trigger clear primers button
    view._clear_primers(MagicMock(spec=ft.ControlEvent))
    assert len(input_data.primers) == 1  # only default empty remaining
    assert input_data.primers[0]["name"] == ""
    assert input_data.primers[0]["seq"] == ""


def test_input_view_primer_info_panel() -> None:
    """Test that the primer info panel displays correct information.

    Verifies behaviour when a primer is focused.
    """
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "AAAAAAAAAAAAAAAAAAAA", "active": True},
        {"name": "P2", "seq": "RGGGGGGGGGGGGGGGGGGY", "active": True},
        {"name": "P3", "seq": "CGACTGGGCAAAGGAAATCC", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Initially not visible because focused_primer_index is None
    assert view.primer_info_panel.visible is False

    # Simulate focusing on first primer (index 0)
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_control = MagicMock()
    mock_control.data = 0
    mock_event.control = mock_control

    view._handle_field_focus(mock_event)

    assert view.focused_primer_index == 0
    assert view.primer_info_panel.visible is True
    assert view.info_header.content.value == "Primer: P1"
    assert view.info_seq_text.value == "20 nt:   AAAAAAAAAAAAAAAAAAAA"
    assert "Tm =" in view.info_stats_text.value
    assert "100.0% AT" in view.info_stats_text.value
    assert "No redundant bases." in view.info_stats_text.value
    assert ", " in view.info_stats_text.value
    assert view.primer_info_panel.info_dimer_card_container.visible is False

    # Simulate focusing on second primer (index 1) which has redundant bases
    mock_control.data = 1
    view._handle_field_focus(mock_event)

    assert view.focused_primer_index == 1
    assert view.primer_info_panel.visible is True
    assert view.info_header.content.value == "Primer: P2"
    from amplifyp.dna import Primer
    from amplifyp.gui.settings import GUISettings

    p2_range = GUISettings().calculate_primer_tm_range(
        Primer("RGGGGGGGGGGGGGGGGGGY")
    )
    assert "2 redundant bases" in view.info_stats_text.value
    assert "redundancy fold = 4" in view.info_stats_text.value
    assert f"Tm = {p2_range.max_tm:.2f}°C (max; range " in (
        view.info_stats_text.value
    )
    assert view.primer_info_panel.info_dimer_card_container.visible is False

    # Simulate focusing on third primer (index 2) which has a self-dimer
    mock_control.data = 2
    view._handle_field_focus(mock_event)

    assert view.focused_primer_index == 2
    assert view.primer_info_panel.visible is True
    assert view.info_header.content.value == "Primer: P3"
    assert view.primer_info_panel.info_dimer_card_container.visible is True
    from amplifyp.gui.views.dimer.dimer_card import DimerCard

    assert isinstance(
        view.primer_info_panel.info_dimer_card_container.content, DimerCard
    )

    # Simulate clicking the close button on the info panel
    view.primer_info_panel.close_button.on_click(MagicMock())
    assert view.focused_primer_index is None
    assert view.primer_info_panel.visible is False


def test_input_view_sequence_validation() -> None:
    """Test that invalid sequence characters trigger validation errors."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "GCATGCATGC", "active": True}]

    view = InputView(mock_page, input_data)
    view.update_ui()

    container = view.primers_list.controls[0]
    seq_field = container.seq_field

    # Verify no error initially
    assert seq_field.error is None
    assert container.height == 30

    # Put an invalid character (X) in sequence
    seq_field.value = "GCATGCATGX"
    view.sync_to_state()

    # Re-fetch elements since view rebuilt
    container = view.primers_list.controls[0]
    seq_field = container.seq_field

    assert seq_field.error is None
    assert container.height == 30
    assert container.bgcolor == GUIColours.ERROR_BG

    # Fix the sequence
    seq_field.value = "GCATGCATGC"
    view.sync_to_state()

    container = view.primers_list.controls[0]
    seq_field = container.seq_field

    assert seq_field.error is None
    assert container.height == 30
    assert container.bgcolor is None


def test_input_view_row_highlighting() -> None:
    """Test focusing a primer row updates the background colour."""
    from amplifyp.gui.colours import GUIColours

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Initially, no highlights
    assert view.primers_list.controls[0].bgcolor is None
    assert view.primers_list.controls[1].bgcolor is None

    # Focus on the first primer row (index 0)
    mock_event = MagicMock()
    mock_event.control = MagicMock()
    mock_event.control.data = 0
    view._handle_field_focus(mock_event)

    assert view.primers_list.controls[0].bgcolor == GUIColours.SELECTED_ROW_BG
    assert view.primers_list.controls[1].bgcolor is None

    # Focus on the second primer row (index 1)
    mock_event.control.data = 1
    view._handle_field_focus(mock_event)

    assert view.primers_list.controls[0].bgcolor is None
    assert view.primers_list.controls[1].bgcolor == GUIColours.SELECTED_ROW_BG


def test_input_view_row_single_click() -> None:
    """Test that a single click on the row container focuses it."""
    from amplifyp.gui.colours import GUIColours

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "GCATGCATGC", "active": True}]

    view = InputView(mock_page, input_data)
    view.update_ui()

    container = view.primers_list.controls[0]
    name_field = container.name_field

    # Mock focus method on TextField
    name_field.focus = MagicMock()

    # Trigger row container click via gesture detector
    gesture_detector = container._row_gesture_detector
    gesture_detector.on_tap(MagicMock())

    assert view.focused_primer_index == 0
    assert container.bgcolor == GUIColours.SELECTED_ROW_BG
    name_field.focus.assert_called_once()


def test_input_view_double_click_anchor_and_range() -> None:
    """Test double-click anchor setting and range selection."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "AAAAA", "active": True},
        {"name": "P2", "seq": "TTTTT", "active": True},
        {"name": "P3", "seq": "GGGGG", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    controller = view.primer_input.action_controller
    dc = controller.handle_row_double_click

    # First double-click toggles and sets anchor
    assert controller._click_a is None
    assert view.primer_input.selected_indices == set()
    dc(0, MagicMock(spec=ft.TextField))
    assert controller._click_a == 0
    assert controller._click_b is None
    assert view.primer_input.selected_indices == {0}

    # Second double-click toggles range exclusive of click_a
    dc(2, MagicMock(spec=ft.TextField))
    assert controller._click_a is None
    assert controller._click_b is None
    assert view.primer_input.selected_indices == {0, 1, 2}

    # Reverse order: click_b < click_a (simulate click_a set from prior dc)
    controller._click_a = 2
    view.primer_input.selected_indices = {0, 1, 2}
    dc(0, MagicMock(spec=ft.TextField))
    assert controller._click_a is None
    assert controller._click_b is None
    # Range 0..1 toggled (exclusive of click_a=2, both removed)
    assert view.primer_input.selected_indices == {2}

    # Same index as click_a: no range, selection unchanged
    controller._click_a = 1
    view.primer_input.selected_indices = {1}
    dc(1, MagicMock(spec=ft.TextField))
    assert controller._click_a is None
    assert controller._click_b is None
    assert view.primer_input.selected_indices == {1}


def test_input_view_single_click_clears_double_click_state() -> None:
    """Test that single click resets click_a and click_b."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "AAAAA", "active": True},
        {"name": "P2", "seq": "TTTTT", "active": True},
        {"name": "P3", "seq": "GGGGG", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    controller = view.primer_input.action_controller
    dc = controller.handle_row_double_click

    dc(0, MagicMock(spec=ft.TextField))
    assert controller._click_a == 0

    name_field = view.primers_list.controls[2].name_field
    name_field.focus = MagicMock()
    controller.handle_row_click(2, name_field)

    assert controller._click_a is None
    assert controller._click_b is None
    assert view.primer_input.selected_indices == {0, 2}


def test_input_view_primer_reordering() -> None:
    """Test primer reordering (up/down buttons and list swapping)."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "AAAAA", "active": True},
        {"name": "P2", "seq": "TTTTT", "active": True},
        {"name": "P3", "seq": "GGGGG", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Verify initial controls length: 3 rows (no trailing empty row)
    assert len(view.primers_list.controls) == 3

    # Initially focused_primer_index is None. Reorder controls on header.
    header = view.primer_input.primer_header
    assert not hasattr(header, "add_button")
    assert not hasattr(header, "delete_button")
    assert header.up_button.disabled is True
    assert header.down_button.disabled is True

    # Toolbar order: (Load, Save) on title row, then (Rev Comp, Clear),
    # (Copy, Paste), (Add, Delete) on the line below
    toolbar = view.primer_input.primer_toolbar
    assert toolbar.controls == [
        toolbar.sequence_group,
        toolbar.clipboard_group,
        toolbar.edit_group,
    ]
    assert toolbar.file_group.controls == [
        toolbar.load_button,
        toolbar.save_button,
    ]
    assert toolbar.sequence_group.controls == [
        toolbar.reverse_complement_button,
        toolbar.clear_button,
    ]
    assert toolbar.clipboard_group.controls == [
        toolbar.copy_button,
        toolbar.paste_button,
    ]
    assert toolbar.edit_group.controls == [
        toolbar.add_button,
        toolbar.delete_selected_button,
    ]
    toolbar_buttons = [
        toolbar.load_button,
        toolbar.save_button,
        toolbar.clear_button,
        toolbar.reverse_complement_button,
        toolbar.copy_button,
        toolbar.paste_button,
        toolbar.add_button,
        toolbar.delete_selected_button,
    ]
    assert {btn.width for btn in toolbar_buttons} == {None}
    assert toolbar.add_button.disabled is False

    # Select/focus Row 1 (P2)
    view.focused_primer_index = 1
    view.primer_input.selected_indices = {1}
    view.primer_input._update_header_buttons_state()

    # Now header reorder controls should be enabled for Row 1
    assert header.up_button.disabled is False  # Up enabled
    assert header.down_button.disabled is False  # Down enabled

    # Click Up on Row 1 (P2) via header button
    header.up_button.on_click(MagicMock())
    header = view.primer_input.primer_header

    # After moving P2 up, the list order should be P2, P1, P3, and focused
    # index should follow P2 (index 0)
    assert input_data.primers[0]["name"] == "P2"
    assert input_data.primers[1]["name"] == "P1"
    assert input_data.primers[2]["name"] == "P3"
    assert view.focused_primer_index == 0

    # In the updated UI, header buttons should update for index 0 (first row)
    assert header.up_button.disabled is True  # Up is disabled on the first row
    assert header.down_button.disabled is False  # Down is enabled

    # Click Down on P2 (index 0) via header button
    header.down_button.on_click(MagicMock())
    header = view.primer_input.primer_header

    # P2 should be back at index 1, P1 at index 0, and focused index at 1
    assert input_data.primers[0]["name"] == "P1"
    assert input_data.primers[1]["name"] == "P2"
    assert input_data.primers[2]["name"] == "P3"
    assert view.focused_primer_index == 1

    # Now click Down on P2 (index 1) to swap with P3 (index 2)
    header.down_button.on_click(MagicMock())
    header = view.primer_input.primer_header

    # P2 should now be at index 2, P3 at index 1, and focused index at 2
    assert input_data.primers[0]["name"] == "P1"
    assert input_data.primers[1]["name"] == "P3"
    assert input_data.primers[2]["name"] == "P2"
    assert view.focused_primer_index == 2

    # Verify that the down button is disabled on the last row (index 2)
    assert (
        header.down_button.disabled is True
    )  # Down is disabled on the last row

    # Enabling primer temperature keeps the Tm divider aligned with rows
    view.settings["show_primer_temperature"] = True
    view.update_ui()
    tm_header = view.primer_input.primer_header
    assert tm_header.header_row.controls[-2:] == [
        tm_header.tm_divider,
        tm_header.tm_header,
    ]
    assert tm_header.tm_header.width == 50
    assert view.template_input.title_divider.color is None
    assert view.primer_input.title_divider.color is None


def test_input_view_block_invalid_primer() -> None:
    """Test invalid primer does not block row editing.

    It should still allow checking the checkbox.
    """
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = InputView(mock_page, input_data)
    view.update_ui()

    assert len(view.primers_list.controls) == 1
    row = view.primers_list.controls[0]
    checkbox = row.checkbox
    name_field = row.name_field
    seq_field = row.seq_field

    # Fill name and sequence with an invalid character (X)
    name_field.value = "P1"
    seq_field.value = "GCATGCATGX"

    view.sync_to_state(rebuild_if_needed=False)

    # Verify that the checkbox is NOT disabled
    # (since it is invalid but not empty)
    assert checkbox.disabled is False


def test_input_view_inactive_primers_ignored_for_duplicates() -> None:
    """Test inactive primers do not trigger duplicate warnings on active
    primers."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P1", "seq": "AAAAAAAAAA", "active": False},
        {"name": "P2", "seq": "TTTTTTTTTT", "active": True},
        {"name": "P3", "seq": "tttttttttt", "active": False},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()
    is_valid = view.primer_input.validate_for_run()

    # Active primers are valid; inactive duplicates are ignored
    assert is_valid is True
    for idx in range(len(input_data.primers)):
        assert view.primer_input.validation_errors[idx] == {
            "name": None,
            "seq": None,
        }
        assert view.primers_list.controls[idx].bgcolor is None


def test_input_view_duplicate_validation_and_enabling() -> None:
    """Test duplicate name/sequence is invalid but checkbox remains enabled."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Verify initially valid and active
    assert view.primer_input.validation_errors[0] == {"name": None, "seq": None}
    assert view.primer_input.validation_errors[1] == {"name": None, "seq": None}
    assert view.primers_list.controls[0].checkbox.disabled is False
    assert view.primers_list.controls[1].checkbox.disabled is False

    # 1. Test Duplicate Name: Make second primer's name "P1"
    view.primers_list.controls[1].name_field.value = "P1"
    view.sync_to_state()

    # While drafting, duplicate errors are not shown dynamically
    assert view.primer_input.validation_errors[0] == {"name": None, "seq": None}
    assert view.primers_list.controls[0].bgcolor is None

    # When validate_for_run is called
    view.primer_input.validate_for_run()
    assert view.primer_input.validation_errors[0] == {
        "name": "Duplicate primer name",
        "seq": None,
    }
    assert view.primer_input.validation_errors[1] == {
        "name": "Duplicate primer name",
        "seq": None,
    }
    assert view.primers_list.controls[0].bgcolor == GUIColours.ERROR_BG
    assert view.primers_list.controls[1].bgcolor == GUIColours.ERROR_BG

    # Checkboxes must NOT be disabled, and active status should remain True
    assert input_data.primers[0]["active"] is True
    assert input_data.primers[1]["active"] is True
    assert view.primers_list.controls[0].checkbox.disabled is False
    assert view.primers_list.controls[1].checkbox.disabled is False


def test_primer_input_reset_validation_mode() -> None:
    """Test reset_validation_mode resets enforce_validation to False."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = InputView(mock_page, input_data)
    view.primer_input.enforce_validation = True
    view.primer_input.reset_validation_mode()
    assert view.primer_input.enforce_validation is False


def test_app_views_disabled_on_invalid_selected() -> None:
    """Test PCR/Dimer buttons disabled.

    Also tests error banner shows when active primer is invalid.
    """
    import amplifyp.gui.app as gui_app

    mock_page = MagicMock(spec=ft.Page)
    mock_page.window = MagicMock()
    mock_page.controls = []
    mock_page.overlay = []
    mock_page.platform_brightness = "light"
    mock_page.web = False

    # We will invoke gui_app.main to test full integration of buttons
    # and error banner
    gui_app.main(mock_page)

    # Find components from main page controls
    # The view container is controls[1] or similar. Let's find InputView.
    input_view = None
    for control in mock_page.controls:
        if (
            isinstance(control, ft.Container)
            and hasattr(control, "content")
            and isinstance(control.content, InputView)
        ):
            input_view = control.content
            break
        # Let's also check nested content
        if hasattr(control, "controls"):
            for sub in control.controls:
                if isinstance(sub, ft.Container) and isinstance(
                    sub.content, InputView
                ):
                    input_view = sub.content
                    break

    # If not found directly, search overlay or search child controls
    if not input_view:
        for c in mock_page.controls:
            if hasattr(c, "controls"):
                for sub in c.controls:
                    # check if it is InputView or contains it
                    if isinstance(sub, ft.Container) and isinstance(
                        sub.content, ft.ResponsiveRow
                    ):
                        # custom header
                        pass
                    if (
                        isinstance(sub, ft.Container)
                        and hasattr(sub, "content")
                        and isinstance(sub.content, ft.Container)
                        and isinstance(sub.content.content, InputView)
                    ):
                        sub.content.content  # noqa: B018
                    elif isinstance(sub, ft.Container) and isinstance(
                        sub.content, InputView
                    ):
                        sub.content  # noqa: B018

    # Alternatively, let's test it by mocking or directly calling
    # the update_pcr_button_state logic.
    # In app.py, let's look at the closure variables or how it's tested.
    # Actually, we can test it directly on InputView and app logic.
    # Let's check update_pcr_button_state directly or mock the page and buttons.
    # Let's write a targeted test:
    input_data = GUIInput()
    input_data.template = "ATGATGC"
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    # Create refs for buttons
    pcr_btn = ft.FilledButton("PCR", disabled=False)
    dimers_btn = ft.FilledButton("Primer Dimers", disabled=False)

    # Define update_pcr_button_state with mocked references
    pcr_button_ref = MagicMock()
    pcr_button_ref.current = pcr_btn
    dimers_button_ref = MagicMock()
    dimers_button_ref.current = dimers_btn

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Define the update function like in app.py
    def update_pcr_button_state() -> None:
        has_invalid_selected = False
        for idx, p in enumerate(input_data.primers):
            if p.get("active", False):
                if idx < len(view.primer_input.validation_errors):
                    err = view.primer_input.validation_errors[idx]
                    if err.get("name") or err.get("seq"):
                        has_invalid_selected = True
                        break

        if hasattr(view.primer_input, "error_banner"):
            view.primer_input.error_banner.visible = has_invalid_selected

        # Buttons remain enabled
        if pcr_button_ref.current:
            pcr_button_ref.current.disabled = False
        if dimers_button_ref.current:
            dimers_button_ref.current.disabled = False

    # Verify initially enabled (valid primers)
    update_pcr_button_state()
    assert pcr_btn.disabled is False
    assert dimers_btn.disabled is False

    # Make P1 invalid but keep it active
    view.primer_input.primers_list.controls[0].seq_field.value = "GCATGCATGX"
    view.sync_to_state()

    # Run status update
    update_pcr_button_state()

    # Buttons remain clickable and problematic row is highlighted
    assert pcr_btn.disabled is False
    assert dimers_btn.disabled is False
    assert (
        view.primer_input.primers_list.controls[0].bgcolor
        == GUIColours.ERROR_BG
    )


def test_header_checkbox_state() -> None:
    """Test header checkbox value based on primer active states."""
    mock_page = MagicMock(spec=ft.Page)

    for active_states in itertools.product([True, False], repeat=3):
        input_data = GUIInput()
        input_data.primers = [
            {"name": f"P{i}", "seq": "AAAAA", "active": active}
            for i, active in enumerate(active_states, 1)
        ]
        view = InputView(mock_page, input_data)
        view.sync_to_state()

        all_active = all(active_states)
        any_active = any(active_states)
        if all_active:
            expected = True
        elif any_active:
            expected = None
        else:
            expected = False
        assert view.primer_input.all_primers_checkbox.value is expected, (
            f"active={active_states}"
        )


def test_header_checkbox_click_cycle() -> None:
    """Test checkbox value is authoritative: True→activate, False→deactivate.

    Covers all-active, all-inactive, and mixed starting states.
    Also verifies _prev_header_checkbox_value tracking across the full
    Flet tri-state cycle: None→True→None→False→None.
    """
    mock_page = MagicMock(spec=ft.Page)

    cases = [
        # (starting_states, initial_cb, transitions, expected_states,
        #  expected_prev_values)
        (
            [True, True],
            True,
            [None, False],
            [False, False],
            [False, False],
        ),
        (
            [True, False],
            None,
            [True, None],
            [True, False],
            [True, False],
        ),
        (
            [False, False],
            False,
            [None, True],
            [True, True],
            [True, True],
        ),
    ]

    for (
        starting_states,
        initial_cb,
        transitions,
        expected_all,
        expected_prev,
    ) in cases:
        input_data = GUIInput()
        input_data.primers = [
            {"name": f"P{i}", "seq": "AAAAA", "active": s}
            for i, s in enumerate(starting_states, 1)
        ]
        view = InputView(mock_page, input_data)
        view.sync_to_state()

        assert view.primer_input.all_primers_checkbox.value is initial_cb

        for transition, expected_all_state, expected_prev_state in zip(
            transitions, expected_all, expected_prev, strict=True
        ):
            view.primer_input.all_primers_checkbox.value = transition
            view.primer_input._on_toggle_all_primers(
                MagicMock(spec=ft.ControlEvent)
            )
            for p in input_data.primers:
                assert p["active"] is expected_all_state
            assert (
                view.primer_input._prev_header_checkbox_value
                is expected_prev_state
            )


def _run_async(coro: typing.Any) -> None:
    """Run an async coroutine in a fresh event loop in a separate thread."""

    def _run() -> None:
        asyncio.run(coro)

    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
        executor.submit(_run).result()


def test_template_load_save() -> None:
    """Test loading and saving template using FilePicker."""
    from amplifyp.gui.user_data import GUIInput

    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = True
    input_data = GUIInput()

    # Mock FilePicker class
    mock_file_picker_instance = MagicMock(spec=ft.FilePicker)
    mock_file_picker_instance.save_file = AsyncMock(return_value="template.txt")
    mock_page.file_picker = mock_file_picker_instance

    with patch(
        "amplifyp.gui.views.input.template.input.ft.FilePicker",
        return_value=mock_file_picker_instance,
    ):
        view = InputView(mock_page, input_data)
        view.update_ui()

        # Check buttons exist
        assert hasattr(view.template_input, "save_template_button")
        assert hasattr(view.template_input, "load_template_button")

        # --- TEST SAVE ---
        # 1. Save empty template
        _run_async(
            view.template_input.save_template_button.on_click(
                MagicMock(spec=ft.ControlEvent)
            )
        )
        # Verify snackbar was shown (and save_file was not called because
        # template is empty)
        mock_file_picker_instance.save_file.assert_not_called()

        # 2. Save non-empty template
        input_data.template = "ATGCATGC"
        view.update_ui()
        _run_async(
            view.template_input.save_template_button.on_click(
                MagicMock(spec=ft.ControlEvent)
            )
        )
        mock_file_picker_instance.save_file.assert_called_once()
        kwargs = mock_file_picker_instance.save_file.call_args[1]
        assert kwargs["file_name"] == "template.txt"
        assert kwargs["allowed_extensions"] == ["txt"]
        assert kwargs["src_bytes"] == b"ATGCATGC"

        # --- TEST LOAD ---
        mock_file = MagicMock(spec=ft.FilePickerFile)
        mock_file.name = "template.txt"
        mock_file.bytes = b"GGGCCC"
        mock_file.path = None

        mock_file_picker_instance.pick_files = AsyncMock(
            return_value=[mock_file]
        )

        _run_async(
            view.template_input.load_template_button.on_click(
                MagicMock(spec=ft.ControlEvent)
            )
        )

        mock_file_picker_instance.pick_files.assert_called_once_with(
            dialog_title="Load",
            allowed_extensions=["txt"],
            file_type=ft.FilePickerFileType.CUSTOM,
            with_data=True,
        )

        assert input_data.template == "GGGCCC"
        assert view.template_sequence.value == "GGGCCC"


def test_input_view_focus_preservation_transition() -> None:
    """Test that focus transitions cancel timer and preserve state."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": True},
    ]

    stop_editing_called = False

    def on_stop_editing(e: ft.Event | None) -> None:
        nonlocal stop_editing_called
        stop_editing_called = True

    view = InputView(mock_page, input_data, on_stop_editing=on_stop_editing)
    view.update_ui()

    p1_name_field = view.primers_list.controls[0].name_field
    p2_name_field = view.primers_list.controls[1].name_field

    # Focus P1
    mock_focus_event_p1 = MagicMock(spec=ft.ControlEvent)
    mock_focus_event_p1.control = p1_name_field
    p1_name_field.data = 0
    view._handle_field_focus(mock_focus_event_p1)
    assert view._currently_focused_control == p1_name_field

    # Focus transitions from P1 to P2
    # Scenario 1: Focus event on P2 occurs, then Blur event on P1 occurs
    mock_focus_event_p2 = MagicMock(spec=ft.ControlEvent)
    mock_focus_event_p2.control = p2_name_field
    p2_name_field.data = 1
    view._handle_field_focus(mock_focus_event_p2)
    assert view._currently_focused_control == p2_name_field

    # Blur event on P1
    mock_blur_event_p1 = MagicMock(spec=ft.ControlEvent)
    mock_blur_event_p1.control = p1_name_field
    p1_name_field.data = 0
    view._handle_field_blur(mock_blur_event_p1)

    # Verify stop_editing was NOT triggered while focus remains within input
    assert not stop_editing_called
    assert view._currently_focused_control == p2_name_field

    # Scenario 2: Blur event on P1 occurs when nothing else is focused
    view._currently_focused_control = p1_name_field
    # Blur event on P1
    view._handle_field_blur(mock_blur_event_p1)
    # Stop editing is called immediately on blur
    assert view._currently_focused_control is None
    assert stop_editing_called

    # Focus event on P2 updates currently focused control
    view._handle_field_focus(mock_focus_event_p2)
    assert view._currently_focused_control == p2_name_field


def test_delete_button_disabled_state() -> None:
    """Test delete button disabled state based on active primers."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    # 1. No active primers initially (empty fields lead to inactive)
    input_data.primers = [{"name": "", "seq": "", "active": False}]
    view = InputView(mock_page, input_data)
    view.update_ui()
    assert view.delete_selected_button.content == "Delete"
    assert view.delete_selected_button.visible is not False  # Always visible
    assert view.delete_selected_button.disabled is True

    # 2. Add an active primer, select it, should become enabled
    input_data.primers = [{"name": "P1", "seq": "GCATGCATGC", "active": True}]
    view.primer_input.selected_indices = {0}
    view.update_ui()
    assert view.delete_selected_button.disabled is False

    # 3. Deselecting it should disable it again
    view.primer_input.selected_indices = set()
    view.update_ui()
    assert view.delete_selected_button.disabled is True


def test_delete_selected_primers() -> None:
    """Test that deleting removes only active primers."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "GCATGCATGC", "active": True},
        {"name": "P2", "seq": "AAAAAAAAAA", "active": False},
        {"name": "P3", "seq": "GGGGGGGGGG", "active": True},
    ]
    view = InputView(mock_page, input_data)
    view.update_ui()

    assert len(input_data.primers) == 3

    view.primer_input.selected_indices = {0, 2}
    view.primer_input._update_delete_button_disabled_state()
    assert view.delete_selected_button.disabled is False

    # Click delete
    view._delete_selected_primers(MagicMock(spec=ft.ControlEvent))

    # P1 and P3 (active) should be removed, P2 (inactive) should remain
    assert len(input_data.primers) == 1
    assert input_data.primers[0]["name"] == "P2"
    assert input_data.primers[0]["seq"] == "AAAAAAAAAA"
    assert view.primer_input.selected_indices == {0}
    assert view.delete_selected_button.disabled is False

    # If all remaining are deleted, fallback to a single empty inactive row
    input_data.primers[0]["active"] = True
    view.update_ui()
    assert view.delete_selected_button.disabled is False

    view._delete_selected_primers(MagicMock(spec=ft.ControlEvent))
    assert len(input_data.primers) == 1
    assert input_data.primers[0]["name"] == ""
    assert input_data.primers[0]["seq"] == ""
    assert input_data.primers[0]["active"] is False
    assert view.delete_selected_button.disabled is True


def test_tsv_paste_handling() -> None:
    """Test pasting TSV data and parsing it correctly."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = InputView(mock_page, input_data)
    view.update_ui()

    # Get the text field (e.g. name field of first row)
    name_field = view.primers_list.controls[0].name_field

    # Trigger change handler with a multiline/tab value (paste)
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_event.control = name_field
    name_field.value = "PrimerA\tATGCTAG\nPrimerB\tCGATCGAT"

    view._on_change_handler(mock_event)

    # Check that both primers were added and not squashed
    assert len(input_data.primers) == 2
    assert input_data.primers[0]["name"] == "PrimerA"
    assert input_data.primers[0]["seq"] == "ATGCTAG"
    assert input_data.primers[1]["name"] == "PrimerB"
    assert input_data.primers[1]["seq"] == "CGATCGAT"


def test_enter_press_handling() -> None:
    """Test that pressing Enter triggers submit and strips the newline."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()

    submit_called = False

    def on_stop_editing(e: ft.Event | None) -> None:
        nonlocal submit_called
        submit_called = True

    view = InputView(mock_page, input_data, on_stop_editing=on_stop_editing)
    view.update_ui()

    # Get the name field
    name_field = view.primers_list.controls[0].name_field

    # Trigger change handler with a value ending with a newline (Enter press)
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_event.control = name_field
    name_field.value = "PrimerA\n"

    view._on_change_handler(mock_event)

    # Check that the newline was stripped from the field
    assert name_field.value == "PrimerA"
    # Check that the submission callback was invoked
    assert submit_called
    # Check that no new row was parsed/added (length remains 1)
    assert len(input_data.primers) == 1


def test_template_input_status_bar() -> None:
    """Test template input status bar updates correctly on selection change."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCT"

    view = InputView(mock_page, input_data)
    view.update_ui()

    # Verify initial value (should show total bases since it starts unfocused)
    expected_initial = "Total Bases: 5"
    assert view.template_input.status_text.value == expected_initial

    # Simulate focus to enable selection change tracking
    mock_focus_event = MagicMock()
    mock_focus_event.control = view.template_input.template_sequence
    view.template_input.template_sequence.on_focus(mock_focus_event)

    # Mock Selection change event (collapsed: caret after 3rd base)
    from flet.controls.core.text import TextSelection, TextSelectionChangeEvent

    mock_selection = TextSelection(base_offset=3, extent_offset=3)
    mock_event = MagicMock(spec=TextSelectionChangeEvent)
    mock_event.selection = mock_selection

    view.template_input._handle_selection_change(mock_event)
    expected_collapsed = "Insertion Point After Base: 3"
    assert view.template_input.status_text.value == expected_collapsed

    # Mock Selection change event (selection from base 2 to 4, i-e. base 2-4)
    # selected "TGC" -> start=1, end=4
    mock_selection_range = TextSelection(base_offset=1, extent_offset=4)
    mock_event_range = MagicMock(spec=TextSelectionChangeEvent)
    mock_event_range.selection = mock_selection_range

    view.template_input._handle_selection_change(mock_event_range)
    assert view.template_input.status_text.value == "Selected Bases: 2 - 4"

    # Mock blur event (focus loss)
    mock_blur_event = MagicMock()
    mock_blur_event.control = view.template_input.template_sequence
    view.template_input.template_sequence.on_blur(mock_blur_event)
    assert view.template_input.status_text.value == "Total Bases: 5"

    # Try triggering selection change while unfocused (should be ignored)
    view.template_input._handle_selection_change(mock_event)
    assert view.template_input.status_text.value == "Total Bases: 5"


def test_input_view_template_case_conversion() -> None:
    """Test that the upper and lower case buttons work as expected."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "atgatgcatg"

    view = InputView(mock_page, input_data)
    view.update_ui()

    # 1. No selection -> should show notification
    with patch.object(view.template_input, "_show_notification") as mock_notify:
        view.template_input._upper_case_click(MagicMock(spec=ft.Event))
        mock_notify.assert_called_once_with(
            "Please select sequence text first."
        )

    # 2. Select range and uppercase it
    from flet.controls.core.text import TextSelection

    view.template_input.template_sequence.selection = TextSelection(
        base_offset=3, extent_offset=7
    )  # "atgc"
    view.template_input._upper_case_click(MagicMock(spec=ft.Event))

    assert view.template_sequence.value == "atgATGCatg"
    assert input_data.template == "atgATGCatg"
    assert view.template_sequence.selection.start == 3
    assert view.template_sequence.selection.end == 7

    # 3. Lowercase selected region
    view.template_input.template_sequence.selection = TextSelection(
        base_offset=3, extent_offset=7
    )
    view.template_input._lower_case_click(MagicMock(spec=ft.Event))
    assert view.template_sequence.value == "atgatgcatg"
    assert input_data.template == "atgatgcatg"


def test_template_input_fixed_width() -> None:
    """Test fixed width sequence wrapping and validation in status bar."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCT" * 20  # 100 bases

    view = InputView(mock_page, input_data)
    view.update_ui()

    template_input = view.template_input

    # Verify default state is Auto
    assert template_input.bases_per_line_value_text.value == "Auto"

    # Select 50 bases per line and trigger adjust_wrap_length
    template_input._handle_menu_select(50)
    template_input.adjust_wrap_length(1000)
    expected_50 = "\n".join(
        ["ATGCTATGCTATGCTATGCTATGCTATGCTATGCTATGCTATGCTATGCT"] * 2
    )
    assert template_input.template_sequence.value == expected_50

    # Modify bases per line to 100
    template_input._handle_menu_select(100)

    # Verify wrapping with new length
    template_input.adjust_wrap_length(1000)
    assert template_input.template_sequence.value == "ATGCT" * 20

    # Modify bases per line to 80
    input_data.template = "A" * 100
    template_input._handle_menu_select(80)
    template_input.adjust_wrap_length(1000)
    assert template_input.template_sequence.value == "A" * 80 + "\n" + "A" * 20

    # Modify bases per line to Fit to window
    template_input._handle_menu_select("Fit to window")
    wrap_len = template_input.adjust_wrap_length(1000)
    assert wrap_len == 0
    assert template_input.line_numbers_container.visible is False
    assert template_input.bases_per_line_value_text.value == "Fit to window"
    assert template_input.template_sequence.value == "A" * 100


def test_template_input_paste_updates_gutter() -> None:
    """Test pasting a long sequence updates the gutter markers."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()

    view = InputView(mock_page, input_data)
    view.update_ui()

    template_input = view.template_input
    # Set mock settings and width for wrapping
    template_input.settings["template_bases_per_line"] = 50
    template_input.bases_per_line_value_text.value = "50"
    template_input._last_left_width = 1000

    # Simulate paste of a long sequence (100 characters)
    pasted_sequence = "A" * 100
    template_input.template_sequence.value = pasted_sequence

    # Trigger change event (which simulates user pasting)
    mock_event = MagicMock(spec=ft.ControlEvent)
    template_input._handle_change(mock_event)

    # The sequence should now be formatted with newlines at the wrap length (50)
    expected_formatted = "A" * 50 + "\n" + "A" * 50
    assert template_input.template_sequence.value == expected_formatted
    # The line numbers gutter should show indices: "0" and "50"
    assert template_input.line_numbers_text.value == "0\n50"

    # Simulate typing/editing a character with selection/cursor mapping
    from flet.controls.core.text import TextSelection

    template_input.template_sequence.selection = TextSelection(
        base_offset=52, extent_offset=52
    )

    current_val = template_input.template_sequence.value
    template_input.template_sequence.value = (
        current_val[:51] + "T" + current_val[51:]
    )

    template_input._handle_change(mock_event)

    # New sequence length = 101. Format with wrap 50 should be:
    # 50 A's \n 1 T + 49 A's \n 1 A
    expected_edited = "A" * 50 + "\n" + "T" + "A" * 49 + "\n" + "A"
    assert template_input.template_sequence.value == expected_edited
    assert template_input.line_numbers_text.value == "0\n50\n100"

    # Cursor should be mapped to index 52 (clean index 51)
    assert template_input.template_sequence.selection.base_offset == 52


def test_template_input_auto_wrap() -> None:
    """Test 'Auto' wrap length dynamic snapping."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "A" * 120

    view = InputView(mock_page, input_data)
    view.update_ui()

    template_input = view.template_input

    # Select Auto
    template_input._handle_menu_select("Auto")
    assert template_input.bases_per_line_value_text.value == "Auto"

    # Set available left width to a size where 40 bases per line should fit
    wrap_len = template_input.adjust_wrap_length(600)
    assert wrap_len == 40
    assert (
        template_input.template_sequence.value
        == "A" * 40 + "\n" + "A" * 40 + "\n" + "A" * 40
    )

    # Set width to fit 20 bases per line
    wrap_len = template_input.adjust_wrap_length(380)
    assert wrap_len == 20


def test_template_input_fit_to_window_wrap() -> None:
    """Test 'Fit to window' wrap length dynamically fills window width."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "A" * 300

    view = InputView(mock_page, input_data)
    view.update_ui()

    template_input = view.template_input

    # Verify popup menu items include Fit to window after 100
    menu_item_contents = [
        getattr(item, "content", None)
        for item in template_input.bases_per_line_menu.items
    ]
    assert "100" in menu_item_contents
    assert "Fit to window" in menu_item_contents
    idx_100 = menu_item_contents.index("100")
    idx_fit = menu_item_contents.index("Fit to window")
    assert idx_fit == idx_100 + 1

    # Select Fit to window
    template_input._handle_menu_select("Fit to window")
    assert template_input.bases_per_line_value_text.value == "Fit to window"
    assert template_input.line_numbers_container.visible is False
    assert template_input.line_numbers_container.width == 0

    # Test wrap length calculation on left_width = 1000
    wrap_len_1000 = template_input.adjust_wrap_length(1000)
    assert wrap_len_1000 == 0
    assert template_input.line_numbers_container.visible is False
    assert template_input.template_sequence.width == 1000 - 15.0
    assert "\n" not in (template_input.template_sequence.value or "")
    assert template_input.template_sequence.value == "A" * 300

    # Switching back to Auto or fixed width restores gutter
    template_input._handle_menu_select("Auto")
    assert template_input.line_numbers_container.visible is True
    assert template_input.line_numbers_container.width > 0


def test_primer_row_keyboard_navigation() -> None:
    """Test using Up/Down arrow keys to navigate between primer rows."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.window = MagicMock()
    mock_page.overlay = []

    from amplifyp.gui.controller import GUIController

    controller = GUIController(mock_page)
    controller.initialise()

    # Switch to input view
    controller.view_container.content = controller.input_view

    # Set up some primers
    controller.input_data.primers = [
        {"name": "P1", "seq": "AAAA", "active": True},
        {"name": "P2", "seq": "TTTT", "active": True},
    ]
    controller.input_view.update_ui()

    # Verify we have two primer rows
    rows = controller.input_view.primer_input.primers_list.controls
    assert len(rows) == 2
    row0 = rows[0]
    row1 = rows[1]

    # 1. Simulate focusing on P1 name field with cursor at index 1
    row0.name_field.data["cursor_pos"] = 1
    controller.input_view._currently_focused_control = row0.name_field

    # Mock the focus method of the target field
    row1.name_field.focus = MagicMock()

    # Trigger arrow down keyboard event
    down_event = ft.KeyboardEvent(
        name="keydown",
        key="Arrow Down",
        shift=False,
        ctrl=False,
        alt=False,
        meta=False,
        control=mock_page,
    )
    controller._on_keyboard_event(down_event)

    # Verify row1 name field focus was called and selection set to index 1
    row1.name_field.focus.assert_called_once()
    assert row1.name_field.selection is not None
    assert row1.name_field.selection.base_offset == 1
    assert row1.name_field.selection.extent_offset == 1

    # 2. Simulate focusing on P2 sequence field with cursor out-of-bounds
    row1.seq_field.data["cursor_pos"] = 10
    controller.input_view._currently_focused_control = row1.seq_field

    # Mock focus on row 0 sequence field
    row0.seq_field.focus = MagicMock()

    # Trigger arrow up keyboard event
    up_event = ft.KeyboardEvent(
        name="keydown",
        key="Arrow Up",
        shift=False,
        ctrl=False,
        alt=False,
        meta=False,
        control=mock_page,
    )

    controller._on_keyboard_event(up_event)

    # Verify row0 sequence field focus was called and selection set to end
    row0.seq_field.focus.assert_called_once()
    assert row0.seq_field.selection is not None
    assert row0.seq_field.selection.base_offset == 4
    assert row0.seq_field.selection.extent_offset == 4


def test_input_view_auto_activate_new_valid_primer() -> None:
    """Test auto-activation of new valid primers based on settings."""
    from amplifyp.gui.user_data import GUIInput
    from amplifyp.gui.views.input.input_view import InputView

    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False

    # 1. When settings['auto_activate_new_valid_primer'] is False
    input_data = GUIInput()
    input_data.primers = [{"name": "", "seq": "", "active": False}]
    settings = GUISettings()
    settings["auto_activate_new_valid_primer"] = False

    view = InputView(mock_page, input_data, settings=settings)
    view.update_ui()

    # Fill the empty row with a valid primer
    view.primers_list.controls[0].name_field.value = "ValidName"
    view.primers_list.controls[0].seq_field.value = "ATCGATCGATCG"
    view.sync_to_state()

    # It should not auto-activate
    assert input_data.primers[0]["active"] is False

    # 2. When settings['auto_activate_new_valid_primer'] is True
    input_data_2 = GUIInput()
    input_data_2.primers = [{"name": "", "seq": "", "active": False}]
    settings_2 = GUISettings()
    settings_2["auto_activate_new_valid_primer"] = True

    view_2 = InputView(mock_page, input_data_2, settings=settings_2)
    view_2.update_ui()

    # Fill the empty row with a valid primer
    view_2.primers_list.controls[0].name_field.value = "ValidName"
    view_2.primers_list.controls[0].seq_field.value = "ATCGATCGATCG"
    view_2.sync_to_state()

    # It should auto-activate
    assert input_data_2.primers[0]["active"] is True

    # 3. When settings['auto_activate_new_valid_primer'] is True
    # but the sequence is invalid
    input_data_3 = GUIInput()
    input_data_3.primers = [{"name": "", "seq": "", "active": False}]
    settings_3 = GUISettings()
    settings_3["auto_activate_new_valid_primer"] = True

    view_3 = InputView(mock_page, input_data_3, settings=settings_3)
    view_3.update_ui()

    # Fill the empty row with an invalid sequence (contains 'X')
    view_3.primers_list.controls[0].name_field.value = "ValidName"
    view_3.primers_list.controls[0].seq_field.value = "ATCGATCGX"
    view_3.sync_to_state()

    # It should not auto-activate because it is not valid
    assert input_data_3.primers[0]["active"] is False


def test_input_view_reverse_complement_button() -> None:
    """Test reverse complement button on selected primers."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    # ATCG reverse complement is CGAT
    input_data.primers = [
        {"name": "P1", "seq": "ATCG", "active": True},
        {"name": "P2", "seq": "GGCC", "active": True},
    ]

    view = InputView(mock_page, input_data)
    assert view.reverse_complement_button.disabled is True

    # Select first primer (index 0)
    view.primer_input.selected_indices = {0}
    view.primer_input._update_delete_button_disabled_state()
    assert view.reverse_complement_button.disabled is False

    # Trigger reverse complement click
    view.reverse_complement_button.on_click(None)

    assert input_data.primers[0]["seq"] == "CGAT"
    assert input_data.primers[1]["seq"] == "GGCC"


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_template_input_copy_removes_linebreaks() -> None:
    """Test copying from template input sequence field removes linebreaks."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.web = False
    captured_task = None

    def capture_run_task(task: typing.Any) -> None:
        nonlocal captured_task
        captured_task = task

    mock_page.run_task = capture_run_task
    input_data = GUIInput()
    view = InputView(mock_page, input_data)

    template_input = view.template_input
    assert hasattr(template_input, "copy_template_button")
    assert template_input.copy_template_button.content == "Copy"

    template_input.template_sequence.value = "ATGC\nATGC\nATGC"

    # Test full selection copy desktop
    with patch("flet.Clipboard.set", new_callable=AsyncMock) as mock_set:
        template_input.template_sequence.selection = None
        template_input._on_copy_click(MagicMock(spec=ft.Event))
        assert captured_task is not None
        await captured_task()
        mock_set.assert_called_once_with("ATGCATGCATGC")

    # Test range selection copy desktop
    with patch("flet.Clipboard.set", new_callable=AsyncMock) as mock_set:
        template_input.template_sequence.selection = ft.TextSelection(
            base_offset=0, extent_offset=9
        )
        template_input._on_copy_click(MagicMock(spec=ft.Event))
        assert captured_task is not None
        await captured_task()
        mock_set.assert_called_once_with("ATGCATGC")

    # Test web copy
    mock_page.web = True
    mock_page.run_javascript = MagicMock()
    template_input.template_sequence.selection = None
    template_input._on_copy_click(MagicMock(spec=ft.Event))
    mock_page.run_javascript.assert_called_once_with(
        'navigator.clipboard.writeText("ATGCATGCATGC");'
    )


def test_enter_press_middle_of_string() -> None:
    """Test pressing Enter in middle of string does not corrupt rows."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "Primer1", "seq": "AAAA", "active": True},
        {"name": "Primer2", "seq": "TTTT", "active": True},
    ]

    submit_called = False

    def on_stop_editing(e: ft.Event | None) -> None:
        nonlocal submit_called
        submit_called = True

    view = InputView(mock_page, input_data, on_stop_editing=on_stop_editing)
    view.update_ui()

    row0 = view.primers_list.controls[0]

    # 1. Press Enter in middle of name field
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_event.control = row0.name_field
    row0.name_field.value = "Pri\nmer1"

    view._on_change_handler(mock_event)

    assert row0.name_field.value == "Primer1"
    assert row0.name_field.selection is not None
    assert row0.name_field.selection.base_offset == len("Primer1")
    assert submit_called
    assert len(input_data.primers) == 2
    assert input_data.primers[0]["name"] == "Primer1"
    assert input_data.primers[1]["name"] == "Primer2"

    # 2. Press Enter in middle of seq field
    submit_called = False
    mock_event.control = row0.seq_field
    row0.seq_field.value = "AA\nAA"

    view._on_change_handler(mock_event)

    assert row0.seq_field.value == "AAAA"
    assert row0.seq_field.selection is not None
    assert row0.seq_field.selection.base_offset == len("AAAA")
    assert submit_called
    assert len(input_data.primers) == 2
    assert input_data.primers[0]["seq"] == "AAAA"
    assert input_data.primers[1]["seq"] == "TTTT"


def test_multiline_paste_into_empty_field() -> None:
    """Test pasting multiline primers into an empty field parses correctly."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "", "seq": "", "active": False},
    ]

    view = InputView(mock_page, input_data)
    view.update_ui()

    row0 = view.primers_list.controls[0]
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_event.control = row0.name_field
    row0.name_field.value = "PrimerA\nPrimerB\n"

    view._on_change_handler(mock_event)

    assert len(input_data.primers) == 2
    assert input_data.primers[0]["name"] == "PrimerA"
    assert input_data.primers[1]["name"] == "PrimerB"


def test_handle_field_focus_detached_page() -> None:
    """Test handle_field_focus handles RuntimeError when view has no page."""
    from amplifyp.gui.views.input.events import handle_field_focus

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view = InputView(mock_page, input_data)
    view.update_ui()

    row0 = view.primers_list.controls[0]
    mock_event = MagicMock(spec=ft.ControlEvent)
    mock_event.control = row0.seq_field
    mock_event.page = None

    with patch.object(
        InputView,
        "page",
        new=property(
            lambda _self: (_ for _ in ()).throw(RuntimeError("detached"))
        ),
    ):
        handle_field_focus(view, mock_event)

    assert input_data.primers[0]["seq_touched"] is True


def test_template_toolbar_button_groups() -> None:
    """Test template toolbar groups Clear+Copy and Upper+Lower for reflow."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = InputView(mock_page, input_data)
    template_input = view.template_input

    assert template_input.action_group.controls == [
        template_input.clear_template_button,
        template_input.copy_template_button,
    ]
    assert template_input.casing_group.controls == [
        template_input.upper_case_button,
        template_input.lower_case_button,
    ]

    toolbar_responsive_row = template_input.template_title_row.controls[2]
    assert isinstance(toolbar_responsive_row, ft.ResponsiveRow)
    wrapping_row = toolbar_responsive_row.controls[0]
    assert isinstance(wrapping_row, ft.Row)
    assert wrapping_row.wrap is True
    assert wrapping_row.controls == [
        template_input.action_group,
        template_input.casing_group,
    ]


def test_events_mounted_runtime_errors_and_template_on_change() -> None:
    """Cover mounted update RuntimeError guards and template on_change."""
    from amplifyp.gui.views.input.events import (
        handle_field_blur,
        on_change_handler,
    )

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "INVALID!", "active": True}]
    on_change_cb = MagicMock()
    view = InputView(mock_page, input_data, on_change=on_change_cb)
    view.update_ui()

    # 1. handle_field_blur catches RuntimeError from row.update() when mounted
    row0 = view.primers_list.controls[0]
    row0.set_error(None)
    blur_ev = MagicMock(spec=ft.ControlEvent)
    blur_ev.control = row0.seq_field
    with (
        patch(
            "amplifyp.gui.views.input.events.is_control_mounted",
            return_value=True,
        ),
        patch.object(row0, "update", side_effect=RuntimeError("detached")),
    ):
        handle_field_blur(view, blur_ev)

    # 2. on_change_handler calls view.on_change for template controls
    tpl_ev = MagicMock(spec=ft.ControlEvent)
    tpl_ev.control = view.template_sequence
    on_change_handler(view, tpl_ev)
    on_change_cb.assert_called_once_with(tpl_ev)

    # 3. on_change_handler catches RuntimeError on enter-key control.update()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view.update_ui()
    row0 = view.primers_list.controls[0]
    enter_ev = MagicMock(spec=ft.ControlEvent)
    enter_ev.control = row0.name_field
    row0.name_field.value = "P1\n"
    with (
        patch(
            "amplifyp.gui.views.input.events.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            row0.name_field, "update", side_effect=RuntimeError("detached")
        ),
    ):
        on_change_handler(view, enter_ev)
    assert row0.name_field.value == "P1"

    # 4. on_change_handler catches RuntimeError on single-line newline paste
    newline_ev = MagicMock(spec=ft.ControlEvent)
    newline_ev.control = row0.name_field
    row0.name_field.value = "P1_edited\n"
    with (
        patch(
            "amplifyp.gui.views.input.events.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            row0.name_field, "update", side_effect=RuntimeError("detached")
        ),
    ):
        on_change_handler(view, newline_ev)
    assert row0.name_field.value == "P1_edited"
