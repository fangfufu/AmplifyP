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

"""Comprehensive unit tests for InputView and subcomponents."""

import asyncio
from typing import Any, cast
from unittest.mock import AsyncMock, MagicMock, patch

import flet as ft
import pytest

from amplifyp.dna import Primer
from amplifyp.gui.colours import GUIColours
from amplifyp.gui.settings import GUISettings
from amplifyp.gui.user_data import GUIInput
from amplifyp.gui.views.input.events import (
    auto_add_empty_row_if_needed,
    handle_field_blur,
    handle_field_focus,
    handle_field_submit,
)
from amplifyp.gui.views.input.input_view import InputView
from amplifyp.gui.views.input.layout import (
    adjust_template_wrap,
    handle_resize,
    on_pan_end,
    on_pan_update,
)
from amplifyp.gui.views.input.primer.clipboard import (
    copy_primers_click,
    parse_primer_clipboard_text,
    paste_primers_click,
)
from amplifyp.gui.views.input.primer.row import PrimerRow
from amplifyp.gui.views.input.template.casing import (
    change_selection_case,
    lower_case_click,
    upper_case_click,
)
from amplifyp.gui.views.input.template.formatter import (
    adjust_wrap_length,
    update_line_numbers,
    validate_bases_per_line,
)


def _setup_test_view() -> tuple[InputView, MagicMock, GUIInput, GUISettings]:
    """Helper to initialise a mock-enabled InputView."""
    page = MagicMock(spec=ft.Page)
    page.width = 1000.0
    page.height = 600.0
    page.overlay = []

    input_data = GUIInput()
    input_data.template = "ATGCGATCGATC"
    input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True},
        {"name": "P2", "seq": "GGCC", "active": True},
    ]

    settings = GUISettings()
    settings["show_primer_temperature"] = True
    settings["tm_colour_scheme"] = "SantaLucia"

    view = InputView(page, input_data, settings=settings)
    view.update = MagicMock()
    view.template_input.update = MagicMock()
    view.template_input.template_sequence.update = MagicMock()
    view.template_input.template_sequence_wrapper.update = MagicMock()
    view.template_input.template_sequence_container.update = MagicMock()
    view.template_input.line_numbers_text.update = MagicMock()
    view.template_input.line_numbers_container.update = MagicMock()

    view.primer_input.update = MagicMock()
    view.primer_input.primer_header.update = MagicMock()
    view.primer_input.primers_list.update = MagicMock()

    return view, page, input_data, settings


def _make_primer_row(
    idx: int,
    name: str,
    seq: str,
    settings: GUISettings,
) -> PrimerRow:
    """Construct a PrimerRow with mock event handlers for testing."""
    return PrimerRow(
        idx=idx,
        name=name,
        seq=seq,
        is_active=True,
        is_dup=False,
        name_error=None,
        seq_error=None,
        font_family="Roboto Mono",
        name_column_width=150.0,
        settings=settings,
        on_change_handler=MagicMock(),
        handle_field_focus=MagicMock(),
        handle_field_blur=MagicMock(),
        handle_field_submit=MagicMock(),
        on_row_click=MagicMock(),
        on_row_double_click=MagicMock(),
        on_divider_pan=MagicMock(),
        on_divider_pan_end=MagicMock(),
        is_focused=True,
        is_last_row=True,
        on_drag_start=MagicMock(),
        on_drag_update=MagicMock(),
        on_drag_end=MagicMock(),
    )


def test_input_layout_and_resizing() -> None:
    """Test layout pan and resize handlers."""
    view, _page, _, _ = _setup_test_view()

    # 1. on_pan_update with local delta
    ev_drag = MagicMock()
    ev_drag.local_delta = MagicMock(x=50.0)
    on_pan_update(view, ev_drag)
    assert view.right_fraction > 0.0

    # 2. on_pan_end
    on_pan_end(view, MagicMock())
    assert view.template_input.width is None

    # 3. handle_resize
    handle_resize(view, MagicMock())

    # 4. adjust_template_wrap
    adjust_template_wrap(view, update_first=True)
    adjust_template_wrap(view, update_first=False)


def test_primer_layout_manager() -> None:
    """Test PrimerLayoutManager column sizing and caching."""
    view, _, _, _ = _setup_test_view()
    mgr = view.primer_input.layout_manager

    # 1. get_panel_width
    width = mgr.get_panel_width()
    assert width > 0

    # 2. on_primer_divider_pan
    ev_drag = MagicMock()
    ev_drag.local_delta = MagicMock(x=20.0)
    mgr.on_primer_divider_pan(ev_drag)
    assert mgr.owner.name_column_width >= 80.0

    # 3. on_primer_divider_pan_end
    mgr.on_primer_divider_pan_end(MagicMock())
    assert mgr.owner._visible_rows_cache is None

    # 4. adjust_name_column_width
    mgr.adjust_name_column_width(600.0, during_drag=True)
    mgr.adjust_name_column_width(600.0, during_drag=False)


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_primer_clipboard_operations() -> None:
    """Test primer clipboard parsing, copying, and pasting."""
    view, _, _, _ = _setup_test_view()
    primer_input = view.primer_input

    # 1. parse_primer_clipboard_text
    parsed = parse_primer_clipboard_text(
        "P1\tATGC\nP2,GGCC\nTTTT\nPrimerOnly\n\n"
    )
    assert len(parsed) == 4
    assert parsed[0]["name"] == "P1"
    assert parsed[0]["seq"] == "ATGC"
    assert parsed[2]["seq"] == "TTTT"
    assert parsed[3]["name"] == "PrimerOnly"

    # 2. copy_primers_click with selection
    primer_input.selected_indices = {0}
    with patch("flet.Clipboard.set", new_callable=AsyncMock) as mock_set:
        await copy_primers_click(primer_input, None)
        mock_set.assert_called_once()

    # Fallback to focused index
    primer_input.selected_indices = set()
    primer_input.focused_primer_index = 0
    with patch("flet.Clipboard.set", new_callable=AsyncMock) as mock_set:
        await copy_primers_click(primer_input, None)
        mock_set.assert_called_once()

    # No selection / focus
    primer_input.focused_primer_index = None
    await copy_primers_click(primer_input, None)

    # 3. paste_primers_click
    with patch(
        "flet.Clipboard.get",
        new_callable=AsyncMock,
        side_effect=Exception("Clip fail"),
    ):
        await paste_primers_click(primer_input, None)

    with patch("flet.Clipboard.get", new_callable=AsyncMock, return_value=""):
        await paste_primers_click(primer_input, None)

    with patch(
        "flet.Clipboard.get", new_callable=AsyncMock, return_value="   \n\n"
    ):
        await paste_primers_click(primer_input, None)

    with patch(
        "flet.Clipboard.get", new_callable=AsyncMock, return_value="P3\tGGCC"
    ):
        primer_input.input_data.primers = [
            {"name": "", "seq": "", "active": False}
        ]
        await paste_primers_click(primer_input, None)
        assert len(primer_input.input_data.primers) == 1
        assert primer_input.input_data.primers[0]["name"] == "P3"


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_primer_file_manager_operations() -> None:
    """Test loading and saving primers via PrimerFileManager."""
    view, _, input_data, _ = _setup_test_view()
    file_mgr = view.primer_input.file_manager

    # 1. _parse_primers_from_text
    tsv_content = (
        "# Comment\nATGC,P1\nGGCC\tP2\tThirdColumnDescription\n\nInvalid\n"
    )
    parsed = file_mgr._parse_primers_from_text(tsv_content)
    assert len(parsed) == 2
    assert parsed[1]["name"] == "P2 - ThirdColumnDescription"

    # 2. _serialise_primers_to_tsv
    serialised = file_mgr._serialise_primers_to_tsv(input_data.primers)
    assert "ATGC\tP1" in serialised

    # 3. load_primers_click
    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new_callable=AsyncMock,
        return_value=None,
    ):
        await file_mgr.load_primers_click(None)

    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new_callable=AsyncMock,
        return_value="ATGC,P1",
    ):
        input_data.primers = [{"name": "", "seq": "", "active": False}]
        await file_mgr.load_primers_click(None)
        assert input_data.primers[0]["name"] == "P1"

    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new_callable=AsyncMock,
        return_value="# no primers",
    ):
        await file_mgr.load_primers_click(None)

    # 4. save_primers_click
    input_data.primers = []
    await file_mgr.save_primers_click(None)

    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    with patch(
        "amplifyp.gui.utils.data_helpers.save_and_write_file",
        new_callable=AsyncMock,
    ):
        await file_mgr.save_primers_click(None)


def test_primer_action_controller_mutations() -> None:
    """Test selections, movements, reordering, and deletions in controller."""
    view, _, _, _ = _setup_test_view()
    act = view.primer_input.action_controller
    primer_input = view.primer_input

    # 1. Single click select / deselect
    mock_field = MagicMock(spec=ft.TextField)
    mock_field.focus = MagicMock(return_value=None)
    act.handle_row_click(0, mock_field)
    assert 0 in primer_input.selected_indices

    act.handle_row_click(0, mock_field)
    assert 0 not in primer_input.selected_indices

    # 2. Double click range selection
    act.handle_row_double_click(0, mock_field)
    assert act._click_a == 0
    act.handle_row_double_click(1, mock_field)
    assert act._click_a is None
    assert {0, 1}.issubset(primer_input.selected_indices)

    # 3. on_add_primer_row
    act.on_add_primer_row(0)
    assert len(view.input_data.primers) == 3

    # 4. move_primers
    primer_input.selected_indices = {1}
    act.move_primers({1}, -1)
    act.move_primers({0}, -1)  # top boundary
    act.move_primers({0}, 1)
    act.move_primers({2}, 1)  # bottom boundary

    # 5. reverse_complement_primers
    act.reverse_complement_primers({0})

    # 6. delete_primers
    act.delete_primers({0})

    # 7. Drag events
    act.handle_drag_start(0, MagicMock())

    ev_drag_up = MagicMock()
    ev_drag_up.local_delta = MagicMock(y=-40.0)
    act.handle_drag_update(0, ev_drag_up)

    ev_drag_down = MagicMock()
    ev_drag_down.local_delta = MagicMock(y=40.0)
    act.handle_drag_update(0, ev_drag_down)

    act.handle_drag_end(0, MagicMock())

    # 8. Header action clicks
    act.add_primer_click(None)
    act.header_up_click(None)
    act.header_down_click(None)


def test_primer_row_components_and_events() -> None:
    """Test PrimerRow selection changes, blur, errors, and Tm updates."""
    view, page, _, settings = _setup_test_view()
    row = view.primer_input.primers_list.controls[0]
    assert isinstance(row, PrimerRow)

    # 1. _on_selection_change
    ev_sel = MagicMock()
    ev_sel.control = row.name_field
    ev_sel.control.selection = MagicMock(base_offset=3)
    row._on_selection_change(ev_sel)
    assert row.name_field.data["cursor_pos"] == 3

    # 2. _on_blur
    row.name_scroll.scroll_to = MagicMock(return_value=None)
    ev_blur = MagicMock()
    ev_blur.control = row.name_field
    ev_blur.page = page
    row._on_blur(ev_blur)

    # 3. update_highlight_and_reorder
    row.update_highlight_and_reorder(is_focused=True, is_dup=True)
    row.update_highlight_and_reorder(is_focused=False, is_dup=True)
    row.update_highlight_and_reorder(is_focused=True, is_dup=False)
    row.update_highlight_and_reorder(is_focused=False, is_dup=False)

    # 4. set_error
    row.set_error({"name": "Name error", "seq": "Seq error"})
    assert row.tooltip == "Name error; Seq error"
    row.set_error("Duplicate primer name")
    assert row.tooltip == "Duplicate primer name"
    row.set_error("Other error")
    assert row.tooltip == "Other error"
    row.set_error(None)
    assert row.tooltip is None

    # 5. update_tm (preserves _row_gesture_detector, busts cache on Tm settings)
    settings["show_primer_temperature"] = True
    row.seq_field.value = "ATGCATGCATGCATGC"
    row.update_tm(settings)
    assert row._row_gesture_detector in row.content.controls
    assert row._row_gesture_detector.expand is True
    assert row._row_content.expand is True
    first_tm = row.tm_text.value
    assert first_tm.endswith("°C")

    settings["tm_method"] = "Lander / Amplify 4"
    row.update_tm(settings)
    assert row.tm_text.value != first_tm
    assert row._row_gesture_detector in row.content.controls

    settings["tm_method"] = "SantaLucia 1998 / Owczarzy 2008 (Default)"
    row.seq_field.value = "ACGTNNACGT"
    row.update_tm(settings)
    expected_range = settings.calculate_primer_tm_range(Primer("ACGTNNACGT"))
    assert row.tm_text.value == f"{expected_range.max_tm:.1f}°C"
    assert row.tm_container.tooltip is not None
    assert row.tm_container.tooltip.startswith("Max Tm: ")
    assert "range:" in row.tm_container.tooltip
    assert "16 variants)" in row.tm_container.tooltip
    assert row.tooltip is None

    row.seq_field.value = "N" * 600
    row.update_tm(settings)
    assert row.tm_container.tooltip is not None
    assert "approx. range:" in row.tm_container.tooltip

    row.seq_field.value = "ATGCATGCATGCATGC"
    row.update_tm(settings)
    assert row.tm_container.tooltip is None

    row.seq_field.value = "NNNNNNNN"
    with patch.object(
        settings, "calculate_primer_tm", side_effect=KeyError("bad base")
    ):
        row.update_tm(settings)
    assert row.tm_text.value == "-"
    assert row.tm_container.tooltip is None

    row.seq_field.value = "invalid sequence %%%"
    row.update_tm(settings)
    settings["show_primer_temperature"] = False
    row.update_tm(settings)
    assert row._row_gesture_detector in row.content.controls


def test_template_casing_and_formatter() -> None:
    """Test TemplateInput casing controller, wrap calculation, and lines."""
    view, _, _, _ = _setup_test_view()
    template_input = view.template_input

    # 1. Casing clicks
    template_input.template_sequence.value = "atgcgatc"
    template_input.template_sequence.selection = ft.TextSelection(
        base_offset=0, extent_offset=4
    )
    upper_case_click(template_input, MagicMock())
    assert template_input.template_sequence.value.startswith("ATGC")

    lower_case_click(template_input, MagicMock())
    assert template_input.template_sequence.value.startswith("atgc")

    # Selection invalid / empty
    template_input.template_sequence.selection = None
    change_selection_case(template_input, to_upper=True)

    # 2. adjust_wrap_length & validate_bases_per_line
    assert validate_bases_per_line(template_input, "Auto") == "Auto"
    assert (
        validate_bases_per_line(template_input, "Fit to window")
        == "Fit to window"
    )
    assert (
        validate_bases_per_line(template_input, "fit to window")
        == "Fit to window"
    )
    assert (
        validate_bases_per_line(template_input, "Unrestricted")
        == "Fit to window"
    )
    assert (
        validate_bases_per_line(template_input, "best fit") == "Fit to window"
    )
    assert validate_bases_per_line(template_input, "60") == 60
    assert validate_bases_per_line(template_input, "invalid") is None

    template_input.bases_per_line_value_text.value = "Auto"
    wrap_len = adjust_wrap_length(template_input, 600.0, update=False)
    assert wrap_len >= 10
    assert template_input.line_numbers_container.visible is True

    template_input.bases_per_line_value_text.value = "Fit to window"
    wrap_len_fit = adjust_wrap_length(template_input, 600.0, update=False)
    assert wrap_len_fit == 0
    assert template_input.line_numbers_container.visible is False
    assert template_input.line_numbers_container.width == 0
    assert template_input.bases_per_line_value_text.value == "Fit to window"

    template_input.bases_per_line_value_text.value = "40"
    wrap_len = adjust_wrap_length(template_input, 600.0, update=False)
    assert wrap_len == 40
    assert template_input.line_numbers_container.visible is True

    # 3. update_line_numbers
    update_line_numbers(template_input, update=False, gutter_only=True)
    template_input.bases_per_line_value_text.value = "Fit to window"
    update_line_numbers(template_input, update=False, gutter_only=True)
    assert template_input.line_numbers_container.visible is False


def test_input_events_coordination() -> None:
    """Test handle_field_focus, blur, submit, and empty row append."""
    view, _, _, _ = _setup_test_view()
    row = view.primer_input.primers_list.controls[0]
    assert isinstance(row, PrimerRow)

    # 1. handle_field_focus
    ev_focus_name = MagicMock()
    ev_focus_name.control = row.name_field
    handle_field_focus(view, ev_focus_name)

    ev_focus_seq = MagicMock()
    ev_focus_seq.control = row.seq_field
    handle_field_focus(view, ev_focus_seq)

    # 2. handle_field_blur
    ev_blur = MagicMock()
    ev_blur.control = row.seq_field
    handle_field_blur(view, ev_blur)

    # Blur on template sequence
    ev_blur_tmpl = MagicMock()
    ev_blur_tmpl.control = view.template_sequence
    handle_field_blur(view, ev_blur_tmpl)

    # 3. handle_field_submit
    ev_submit = MagicMock()
    ev_submit.control = row.name_field
    handle_field_submit(view, ev_submit)

    # 4. auto_add_empty_row_if_needed
    auto_add_empty_row_if_needed(view, row.seq_field)


def test_blur_last_row_does_not_auto_add_empty_row() -> None:
    """Blurring the last row's seq field should not append a new empty row."""
    view, _, input_data, _ = _setup_test_view()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view.update_ui()

    last_row = view.primer_input.primers_list.controls[-1]
    assert isinstance(last_row, PrimerRow)

    ev_focus = MagicMock()
    ev_focus.control = last_row.seq_field
    handle_field_focus(view, ev_focus)

    ev_blur = MagicMock()
    ev_blur.control = last_row.seq_field
    handle_field_blur(view, ev_blur)

    assert len(input_data.primers) == 1

    ev_submit = MagicMock()
    ev_submit.control = last_row.seq_field
    handle_field_submit(view, ev_submit)

    assert len(input_data.primers) == 2
    assert input_data.primers[1] == {"name": "", "seq": "", "active": False}


def test_primer_info_panel_details() -> None:
    """Test PrimerInfoPanel for zero, single, and multiple selected primers."""
    view, _, _input_data, _ = _setup_test_view()
    primer_input = view.primer_input

    # 1. Zero selection / focus
    primer_input.selected_indices = set()
    primer_input.focused_primer_index = None
    primer_input._update_primer_info_panel()

    # 2. Single selection
    primer_input.selected_indices = {0}
    primer_input.focused_primer_index = 0
    primer_input._update_primer_info_panel()
    assert primer_input.info_header.visible is True

    # 3. Multiple selection (triggers dimer stats calculation)
    primer_input.selected_indices = {0, 1}
    primer_input._update_primer_info_panel()


def test_input_view_state_and_lifecycle() -> None:
    """Test InputView state queries, serialisation, and panel repositioning."""
    view, _, input_data, _ = _setup_test_view()

    # 1. get_primers & get_all_primers_state
    primers = view.get_primers()
    assert len(primers) == 2

    all_state = view.get_all_primers_state()
    assert len(all_state) == 2

    # 2. get_state & set_state
    state = view.get_state()
    assert "primers" in state
    view.set_state(state)

    # 3. reposition_primer_info_panel
    view.reposition_primer_info_panel()
    view._update_row_highlights()
    view._update_primer_info_panel()

    # 4. Clear and delete callbacks
    view._clear_template(None)
    assert input_data.template == ""

    view._clear_primers(None)
    assert len(input_data.primers) == 1

    view.primer_input.selected_indices = {0}
    view._delete_selected_primers(None)


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_template_input_file_operations() -> None:
    """Test TemplateInput file loading, saving, and formatting."""
    from amplifyp.gui.views.input.template.file_manager import (
        load_template_click,
        save_template_click,
    )

    view, _, input_data, _ = _setup_test_view()
    tmpl = view.template_input

    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new_callable=AsyncMock,
        return_value=">seq1\nATGCGATCGATC",
    ):
        await load_template_click(tmpl, MagicMock())
        assert "ATGCGATCGATC" in input_data.template

    # Empty cancel
    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new_callable=AsyncMock,
        return_value=None,
    ):
        await load_template_click(tmpl, MagicMock())

    # Empty template save
    input_data.template = ""
    await save_template_click(tmpl, MagicMock())

    # Valid template save
    input_data.template = "ATGCGATCGATC"
    with patch(
        "amplifyp.gui.utils.data_helpers.save_and_write_file",
        new_callable=AsyncMock,
    ):
        await save_template_click(tmpl, MagicMock())

    captured_tmpl_task = None

    def capture_tmpl_task(task: Any) -> None:
        nonlocal captured_tmpl_task
        captured_tmpl_task = task

    tmpl.app_page.run_task = capture_tmpl_task

    with patch("flet.Clipboard.set", new_callable=AsyncMock) as mock_set:
        tmpl._on_copy_click(MagicMock())
        assert captured_tmpl_task is not None
        await captured_tmpl_task()
        mock_set.assert_called_once_with(">seq1ATGCGATCGATC")

    tmpl._handle_menu_select("Auto")
    tmpl._handle_menu_select("Fit to window")
    assert tmpl.bases_per_line_value_text.value == "Fit to window"
    assert tmpl.line_numbers_container.visible is False
    tmpl._handle_menu_select(60)
    assert tmpl.line_numbers_container.visible is True
    tmpl._upper_case_click(MagicMock())
    tmpl._lower_case_click(MagicMock())
    tmpl._show_notification("Message")


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_all_subcomponent_edge_cases() -> None:
    """Test all remaining branch edge cases across input view submodules."""
    from amplifyp.gui.views.input.primer.validation import validate_primers

    view, page, input_data, settings = _setup_test_view()

    tasks: list[asyncio.Task[Any]] = []

    def mock_run_task(fn: Any, *args: Any) -> None:
        tasks.append(asyncio.create_task(fn(*args)))

    page.run_task = mock_run_task

    # 1. coordinator.py line 60 (non-PrimerRow in primers_list)
    view.primer_input.primers_list.controls.append(ft.Container())
    extracted = view.primer_input.coordinator.extract_primer_data_from_ui()
    assert len(extracted) >= 1
    view.primer_input.primers_list.controls.pop()

    # 2. validation.py line 153 (invalid primer auto-activation check)
    from amplifyp.gui.views.input.primer.validation import (
        reconcile_primer_states,
    )

    ui_pr = [{"name": "P1", "seq": "123INVALID", "active": True}]
    prev_pr = [{"name": "P1", "seq": "123INVALID", "active": False}]
    reconciled = reconcile_primer_states(ui_pr, prev_pr)
    validated = validate_primers(reconciled)
    assert len(validated) == 1

    # 3. primer/list.py (on_scroll, focused index clamp, non-row controls)
    list_ctrl = view.primer_input.primers_list
    list_ctrl.on_scroll(MagicMock(pixels=150.0))
    assert list_ctrl.scroll_pixels == 150.0

    view.primer_input.focused_primer_index = 999
    list_ctrl.update_list_ui()
    assert view.primer_input.focused_primer_index is None

    # 4. primer/row.py (Tm calculation in __init__ with invalid seq)
    row_bad_tm = _make_primer_row(0, "Bad", "NNNNNNNN", settings)
    assert row_bad_tm is not None

    # Drag divider handlers in PrimerRow
    if row_bad_tm.divider.on_pan_update:
        row_bad_tm.divider.on_pan_update(MagicMock())
    if row_bad_tm.divider.on_pan_end:
        row_bad_tm.divider.on_pan_end(MagicMock())

    # 5. primer/action_controller.py
    # (delayed delete, double click out-of-bounds)
    act = view.primer_input.action_controller
    act._click_a = 999  # out of bounds anchor

    act.handle_row_double_click(0, MagicMock(spec=ft.TextField))
    assert act._click_a == 0
    act.handle_row_double_click(0, MagicMock(spec=ft.TextField))  # unselect
    assert act._click_a is None

    # Tm error in PrimerRow __init__
    with patch.object(
        settings, "calculate_primer_tm", side_effect=ValueError("Tm err")
    ):
        row_tm_err = _make_primer_row(0, "TmErr", "ATGC", settings)
        assert row_tm_err.tm_text.value == "-"

    # Drag swapping
    input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True},
        {"name": "P2", "seq": "GGCC", "active": True},
        {"name": "P3", "seq": "TTTT", "active": True},
    ]
    view.update_ui()
    view.primer_input.selected_indices = {0}
    act.handle_drag_start(0, MagicMock())
    ev_down = MagicMock(local_delta=MagicMock(y=100.0), delta_y=100.0)
    act.handle_drag_update(0, ev_down)
    ev_up = MagicMock(local_delta=MagicMock(y=-100.0), delta_y=-100.0)
    act.handle_drag_update(0, ev_up)
    act.handle_drag_end(0, MagicMock())

    # Delayed delete with mock page run_task
    act.delete_primers({0, 1})
    if tasks:
        await asyncio.gather(*tasks)

    # 6. input_view.py properties & delegates
    assert view.delete_selected_button is not None
    assert view.reverse_complement_button is not None
    assert view.primer_info_panel is not None
    assert view.info_header is not None
    assert view.info_seq_text is not None
    assert view.info_stats_text is not None
    assert view.info_dimer_text is not None

    view.validation_errors = [{"name": "Err", "seq": None}]
    assert len(view.validation_errors) == 1

    view.focused_primer_index = 0
    assert view.focused_primer_index == 0

    # 7. events.py (pasted text handler, submit on template, focus/blur tasks)
    txt_fld = ft.TextField(value="ATGC")
    txt_fld.data = {"idx": 0, "field": "seq"}
    txt_fld.focus = AsyncMock()
    view._handle_pasted_text("P9\tATGCATGC\n", 0, "name", txt_fld)

    # Focus on seq with cursor reset task
    ev_focus_seq = MagicMock(control=txt_fld, page=page)
    handle_field_focus(view, ev_focus_seq)
    if tasks:
        await asyncio.gather(*tasks)

    # Reset currently focused control before blur test
    view._currently_focused_control = view.template_sequence

    # Blur stop editing trigger
    on_stop_called = False

    def on_stop(e: Any) -> None:
        nonlocal on_stop_called
        on_stop_called = True

    view.on_stop_editing_callback = on_stop
    view.template_sequence.data = {"idx": 0, "field": "name"}
    handle_field_blur(
        view, MagicMock(control=view.template_sequence, page=page)
    )

    assert on_stop_called

    # Submit on template sequence
    tmpl_ev = MagicMock(control=view.template_sequence)
    view._handle_field_submit(tmpl_ev)

    # Pan and resize on input_view
    view.primer_input.primer_header.update = MagicMock()
    view.primer_input.primers_list.update = MagicMock()
    view._on_pan_update(MagicMock(local_delta=MagicMock(x=10.0)))
    view._on_pan_end(MagicMock())
    view._handle_resize(MagicMock())


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_input_additional_branches() -> None:
    """Test additional missing branches in primer input and events."""
    view, page, input_data, settings = _setup_test_view()
    primer_input = view.primer_input

    # 1. primer_input._reposition_info_panel top vs bottom
    settings["primer_info_panel_position"] = "top"
    primer_input._reposition_info_panel()
    settings["primer_info_panel_position"] = "bottom"
    primer_input._reposition_info_panel()

    # 2. _reverse_complement_selected_click
    primer_input.selected_indices = {0}
    primer_input._reverse_complement_selected_click(None)

    # 3. _on_toggle_all_primers tri-state
    primer_input.all_primers_checkbox.value = None
    primer_input._prev_header_checkbox_value = True
    primer_input._on_toggle_all_primers(MagicMock())

    primer_input.all_primers_checkbox.value = None
    primer_input._prev_header_checkbox_value = False
    primer_input._on_toggle_all_primers(MagicMock())

    # Empty primers toggle
    primer_input.input_data.primers = []
    primer_input._on_toggle_all_primers(MagicMock())

    # 4. _copy_primers_click and _paste_primers_click
    with patch(
        "amplifyp.gui.views.input.primer.clipboard.copy_primers_click",
        new_callable=AsyncMock,
    ):
        await primer_input._copy_primers_click(None)

    with patch(
        "amplifyp.gui.views.input.primer.clipboard.paste_primers_click",
        new_callable=AsyncMock,
    ):
        await primer_input._paste_primers_click(None)

    # 5. _load_primers_click and _save_primers_click
    with patch(
        "amplifyp.gui.views.input.primer.file_manager.PrimerFileManager.load_primers_click",
        new_callable=AsyncMock,
    ):
        await primer_input._load_primers_click(None)

    with patch(
        "amplifyp.gui.views.input.primer.file_manager.PrimerFileManager.save_primers_click",
        new_callable=AsyncMock,
    ):
        await primer_input._save_primers_click(None)

    # 6. Primer info panel fixed height when focused_idx is None
    info_panel = primer_input.primer_info_panel
    info_panel.update = MagicMock()
    with patch(
        "amplifyp.gui.views.input.primer.info_panel.PrimerInfoPanel.page",
        new=property(lambda self: page),
    ):
        settings["primer_info_panel_fixed_height"] = True
        info_panel.update_panel(
            focused_idx=None,
            input_data=input_data,
            app_page=page,
            on_update_highlights=MagicMock(),
        )
        assert info_panel.height == 260

        # 7. Primer info panel with empty seq or invalid index
        info_panel.update_panel(
            focused_idx=-1,
            input_data=input_data,
            app_page=page,
            on_update_highlights=MagicMock(),
        )
        input_data.primers = [{"name": "P1", "seq": "", "active": True}]
        info_panel.update_panel(
            focused_idx=0,
            input_data=input_data,
            app_page=page,
            on_update_highlights=MagicMock(),
        )

        # Primer info panel with valid primer having dimers
        input_data.primers = [
            {"name": "D1", "seq": "GCATGCATGCATGCATGC", "active": True},
            {"name": "D2", "seq": "GCATGCATGCATGCATGC", "active": True},
        ]
        info_panel.update_panel(
            focused_idx=0,
            input_data=input_data,
            app_page=page,
            on_update_highlights=MagicMock(),
        )

        # Primer info panel Tm calculation exception handling
        with patch.object(
            info_panel.settings,
            "resolve_primer_tm_display",
            side_effect=ValueError("Tm fail"),
        ):
            info_panel.update_panel(
                focused_idx=0,
                input_data=input_data,
                app_page=page,
                on_update_highlights=MagicMock(),
            )
            assert info_panel.info_stats_text.value is not None
            assert "Tm = N/A" in info_panel.info_stats_text.value

        # Primer info panel calculation exception handling
        # (outer try/except block)
        with patch(
            "amplifyp.dimer.PrimerDimerGenerator.generate_primer_dimer",
            side_effect=ValueError("Dimer fail"),
        ):
            info_panel.update_panel(
                focused_idx=0,
                input_data=input_data,
                app_page=page,
                on_update_highlights=MagicMock(),
            )

    # 8. Template input text selection clamping in _handle_change
    tmpl = view.template_input
    tmpl.template_sequence.selection = ft.TextSelection(
        base_offset=0, extent_offset=0
    )
    tmpl.template_sequence.value = "ATGC"
    tmpl._handle_change(MagicMock())

    tmpl.template_sequence.selection = ft.TextSelection(
        base_offset=100, extent_offset=100
    )
    tmpl._handle_change(MagicMock())


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_all_remaining_input_branches_to_100_percent() -> None:
    """Test all remaining branches across input views for 100% coverage."""
    view, page, input_data, settings = _setup_test_view()
    tasks: list[asyncio.Task[Any]] = []

    def mock_run_task(fn: Any, *args: Any) -> None:
        tasks.append(asyncio.create_task(fn(*args)))

    page.run_task = mock_run_task

    # 1. input_view.py properties
    assert view.template_circular is not None
    assert view.upper_case_button is not None
    assert view.lower_case_button is not None

    # Callbacks attached in _clear_primers, _delete_selected_primers
    change_called = False

    stop_called = False

    def on_chg(e: Any) -> None:
        nonlocal change_called
        change_called = True

    def on_stp(e: Any) -> None:
        nonlocal stop_called
        stop_called = True

    view.on_change = on_chg
    view.on_stop_editing_callback = on_stp

    view._clear_primers(None)
    assert change_called and stop_called

    change_called = False
    stop_called = False
    view.primer_input.selected_indices = {0}
    view._delete_selected_primers(None)
    assert change_called and stop_called

    change_called = False
    stop_called = False
    view._clear_template(None)
    assert change_called and stop_called

    # get_all_primers_state with empty primer
    input_data.primers = [{"name": "", "seq": "", "active": False}]
    assert len(view.get_all_primers_state()) == 0

    # 2. primer/clipboard.py
    # empty parsed
    from amplifyp.gui.views.input.primer.clipboard import (
        parse_primer_clipboard_text,
    )

    p_empty = parse_primer_clipboard_text("\n   \n")
    assert len(p_empty) == 0

    # valid_selected insertion with selected indices
    view.primer_input.selected_indices = {0}
    with patch(
        "flet.Clipboard.get",
        new_callable=AsyncMock,
        return_value="PNew\tATGCAAAA",
    ):
        await view.primer_input._paste_primers_click(None)

    # 3. primer/file_manager.py
    file_mgr = view.primer_input.file_manager
    # csv.reader error
    parsed_lines = file_mgr._parse_primers_from_text('""\n,\n')
    assert len(parsed_lines) == 0

    with (
        patch(
            "amplifyp.gui.utils.data_helpers.pick_and_read_file",
            new_callable=AsyncMock,
            return_value="some,data",
        ),
        patch.object(
            file_mgr,
            "_parse_primers_from_text",
            side_effect=ValueError("Parse error"),
        ),
    ):
        await file_mgr.load_primers_click(None)

    # 4. primer/layout_manager.py
    lm = view.primer_input.layout_manager
    view.primer_input._visible_rows_cache = []
    lm._cache_visible_rows_if_needed()  # hits early return

    # 5. primer/list.py
    # update with page present
    with patch(
        "amplifyp.gui.views.input.primer.list.PrimerList.page",
        new=property(lambda self: page),
    ):
        view.primer_input.primers_list.update_row_highlights()

    # 6. primer/row.py
    row = view.primer_input.primers_list.controls[0]
    if isinstance(row, PrimerRow):
        # selection without base_offset
        ev_no_base = MagicMock(control=MagicMock(selection=MagicMock(spec=[])))
        row._on_selection_change(ev_no_base)

        # _on_blur with coroutine and error handling
        async def mock_scroll(offset: int = 0) -> None:
            pass

        row.name_scroll.scroll_to = MagicMock(
            side_effect=lambda offset=0: mock_scroll(offset)
        )

        with (
            patch.object(PrimerRow, "page", new=property(lambda self: page)),
            patch.object(ft.ListView, "page", new=property(lambda self: page)),
        ):
            row._on_blur(MagicMock(control=row.name_field, page=page))
            if tasks:
                await asyncio.gather(*tasks)

    # 7. primer/validation.py
    from amplifyp.gui.views.input.primer.validation import (
        reconcile_primer_states,
    )

    val_res = reconcile_primer_states(
        [{"name": "P1", "seq": "ZZZ", "active": True}],
        prev_primers=[{"name": "P1", "seq": "ZZZ", "active": False}],
        auto_activate_new=True,
    )
    assert len(val_res) == 1

    # 8. template/formatter.py & template/input.py
    tmpl = view.template_input
    with (
        patch.object(ft.Container, "page", new=property(lambda self: page)),
        patch.object(ft.Row, "page", new=property(lambda self: page)),
        patch.object(ft.TextField, "page", new=property(lambda self: page)),
    ):
        tmpl.adjust_wrap_length(500.0, update=True)
        tmpl._update_line_numbers(update=True, gutter_only=True)
        tmpl._update_line_numbers(update=True, gutter_only=False)
        tmpl._update_status_bar(update=True)

    # template current_left_width
    tmpl.width = 400.0
    assert tmpl.current_left_width == 400.0
    tmpl.width = None
    assert tmpl.current_left_width > 0

    # template copy empty
    input_data.template = ""
    tmpl.template_sequence.value = ""
    tmpl.template_sequence.selection = None
    tmpl.app_page.run_task = MagicMock()
    tmpl._on_copy_click(MagicMock())
    tmpl.app_page.run_task.assert_not_called()

    # template _validate_bases_per_line
    assert tmpl._validate_bases_per_line("50") == 50
    assert tmpl._validate_bases_per_line("Fit to window") == "Fit to window"
    assert tmpl._validate_bases_per_line("Unrestricted") == "Fit to window"

    # 9. events.py & action_controller.py edge cases
    # auto_add_empty_row_if_needed
    input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True},
    ]
    view.primer_input.validation_errors = [{"name": None, "seq": None}]
    view.update_ui()
    last_row = view.primer_input.primers_list.controls[-1]
    if isinstance(last_row, PrimerRow):
        last_row.seq_field.data = {"idx": 0, "field": "seq"}
        from amplifyp.gui.views.input.events import auto_add_empty_row_if_needed

        auto_add_empty_row_if_needed(view, last_row.seq_field)

    # on_change_handler with newline text submission
    from amplifyp.gui.views.input.events import on_change_handler

    mock_field_nl = ft.TextField(value="ATGC\n")
    mock_field_nl.data = {"idx": 0, "field": "seq"}
    on_change_handler(view, MagicMock(control=mock_field_nl))

    # on_change_handler with tab pasted text
    mock_field_tab = ft.TextField(value="P1\tATGC\nP2\tGGCC\n")
    mock_field_tab.data = {"idx": 0, "field": "seq"}
    on_change_handler(view, MagicMock(control=mock_field_tab))

    # handle_pasted_text empty
    view._handle_pasted_text("", 0, "seq", mock_field_tab)

    # handle_row_click with coroutine focus
    act = view.primer_input.action_controller

    async def mock_async_focus() -> None:
        pass

    mock_fld = MagicMock(spec=ft.TextField)
    mock_fld.focus = MagicMock(side_effect=mock_async_focus)
    act.handle_row_click(0, mock_fld)
    if tasks:
        await asyncio.gather(*tasks)

    # move_primers and reverse_complement_primers empty
    act.move_primers(set(), -1)
    act.reverse_complement_primers(set())
    act._delete_primers_impl(set())
    act._delete_primers_impl(set(), set())
    act._delete_primers_impl({9999})

    # _delete_primers_impl fallback to indices_to_delete when IDs do not match
    initial_primer_count = len(input_data.primers)
    act._delete_primers_impl({999999}, indices_to_delete={0})
    assert len(input_data.primers) == initial_primer_count - 1

    # _delete_primers_impl with invalid indices_to_delete fallback
    act._delete_primers_impl({999999}, indices_to_delete={99999})

    # drag start non-contiguous block scan
    view.primer_input.selected_indices = {0, 2}
    act.handle_drag_start(0, MagicMock())
    assert act.drag_block == [0]

    # add_primer_click when focused_primer_index is set vs neither
    view.primer_input.selected_indices = set()
    view.primer_input.focused_primer_index = 0
    act.add_primer_click(None)

    view.primer_input.focused_primer_index = None
    act.add_primer_click(None)

    # _update_delete_button_disabled_state updates toolbar delete button
    view.primer_input.selected_indices = {0}
    view.primer_input._update_delete_button_disabled_state()
    assert not view.primer_input.delete_selected_button.disabled

    view.primer_input.selected_indices = set()
    view.primer_input._update_delete_button_disabled_state()
    assert view.primer_input.delete_selected_button.disabled

    # primer_input content reset
    view.primer_input.content = None
    view.primer_input._reposition_info_panel()

    # primer_list_container update with page
    with patch.object(ft.Container, "page", new=property(lambda self: page)):
        view.primer_input.update_ui()
        view.primer_input._update_header_buttons_state()

    # 10. action_controller.py drag & selection block scanning
    input_data.primers = [
        {"name": "P0", "seq": "ATGC", "active": True},
        {"name": "P1", "seq": "GGCC", "active": True},
        {"name": "P2", "seq": "TTTT", "active": True},
        {"name": "P3", "seq": "CCCC", "active": True},
    ]
    view.update_ui()
    # Scanning contiguous block surrounding row 2: {1, 2, 3}
    view.primer_input.selected_indices = {1, 2, 3}
    act.handle_drag_start(2, MagicMock())
    assert act.drag_block == [1, 2, 3]

    # Drag update with no drag_block
    delattr(act, "drag_block")
    act.handle_drag_update(0, MagicMock())

    # Drag end when on_change_handler is None
    cast(Any, view.primer_input).on_change_handler = None
    act.handle_drag_end(0, MagicMock())

    # _delete_primers_impl when on_change_handler is None
    act._delete_primers_impl({id(input_data.primers[0])})

    # Restore on_change_handler
    cast(Any, view.primer_input).on_change_handler = MagicMock()

    # Double click on selected and focused row
    view.primer_input.selected_indices = {1}
    view.primer_input.focused_primer_index = 1
    act._click_a = None
    act.handle_row_double_click(1, MagicMock(spec=ft.TextField))
    assert 1 not in view.primer_input.selected_indices

    # 11. primer_input._on_toggle_all_primers
    # when cb_value is None and prev_value is None
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view.primer_input.all_primers_checkbox.value = None
    view.primer_input._prev_header_checkbox_value = None
    view.primer_input._on_toggle_all_primers(MagicMock())

    # _update_header_buttons_state when primer_header missing
    delattr(view.primer_input, "primer_header")
    view.primer_input._update_header_buttons_state()

    # 12. primer/list.py when non-PrimerRow is encountered during update_list_ui
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view.primer_input.primers_list.controls = [ft.Container()]
    view.primer_input.primers_list.update_list_ui()

    # 13. primer/row.py divider handlers, errors in __init__, and _on_blur
    row_err_init = PrimerRow(
        idx=0,
        name="ErrP",
        seq="ATGC",
        is_active=True,
        is_dup=False,
        name_error="Name err init",
        seq_error="Seq err init",
        font_family="Roboto Mono",
        name_column_width=150.0,
        settings=settings,
        on_change_handler=MagicMock(),
        handle_field_focus=MagicMock(),
        handle_field_blur=MagicMock(),
        handle_field_submit=MagicMock(),
        on_row_click=MagicMock(),
        on_row_double_click=MagicMock(),
        on_divider_pan=MagicMock(),
        on_divider_pan_end=MagicMock(),
        is_focused=True,
        is_last_row=True,
        on_drag_start=MagicMock(),
        on_drag_update=MagicMock(),
        on_drag_end=MagicMock(),
    )
    assert row_err_init.name_field.error is None
    assert row_err_init.seq_field.error is None
    assert row_err_init.height == 30
    assert row_err_init.tooltip == "Name err init; Seq err init"

    row = view.primer_input.primers_list.controls[0]
    if isinstance(row, PrimerRow):
        # Coroutine _on_blur with async exception inside _do_scroll
        async def failing_scroll(offset: int = 0) -> None:
            raise RuntimeError("Scroll failure")

        row.name_scroll.scroll_to = MagicMock(
            side_effect=lambda offset=0: failing_scroll(offset)
        )

        with (
            patch.object(PrimerRow, "page", new=property(lambda self: page)),
            patch.object(ft.ListView, "page", new=property(lambda self: page)),
            patch.object(
                ft.ListView,
                "update",
                side_effect=RuntimeError("Scroll update err"),
            ),
        ):
            row._on_blur(MagicMock(control=row.name_field, page=page))
            if tasks:
                await asyncio.gather(*tasks)

        # Synchronous _on_blur with update raising RuntimeError
        row.seq_scroll.scroll_to = MagicMock(return_value=None)
        with (
            patch.object(PrimerRow, "page", new=property(lambda self: page)),
            patch.object(ft.ListView, "page", new=property(lambda self: page)),
            patch.object(
                ft.ListView,
                "update",
                side_effect=RuntimeError("Scroll update err"),
            ),
        ):
            row._on_blur(MagicMock(control=row.seq_field, page=None))

    # 14. template/input.py and formatter.py exceptions during update
    tmpl = view.template_input
    parent_mock = MagicMock(right_fraction=0.4)
    with patch.object(
        type(tmpl), "parent", new=property(lambda self: parent_mock)
    ):
        assert tmpl.current_left_width > 0

    with patch.object(ft.Container, "page", new=property(lambda self: page)):
        tmpl.status_bar.update = MagicMock(
            side_effect=RuntimeError("Status bar err")
        )
        tmpl._update_status_bar(update=True)

        tmpl.update = MagicMock(side_effect=RuntimeError("Tmpl update err"))
        from amplifyp.gui.views.input.template.formatter import (
            update_line_numbers,
        )

        update_line_numbers(tmpl, update=True, gutter_only=False)

    # 15. events.py focus and blur stop editing execution
    view._currently_focused_control = None
    view.on_stop_editing_callback = MagicMock()
    handle_field_blur(
        view, MagicMock(control=view.template_sequence, page=page)
    )
    view.on_stop_editing_callback.assert_called_once()

    # 16. primer/clipboard.py line 68
    from amplifyp.gui.views.input.primer.clipboard import (
        parse_primer_clipboard_text,
    )

    parsed_extra = parse_primer_clipboard_text("part1,part2,part3\n")
    assert len(parsed_extra) == 1

    class CustomLine(str):
        def split(self, *args: Any, **kwargs: Any) -> list[str]:
            return []

        def strip(self, *args: Any, **kwargs: Any) -> "CustomLine":
            return self

    mock_text = MagicMock()
    mock_text.splitlines.return_value = [CustomLine("foo")]
    parsed_empty_split = parse_primer_clipboard_text(mock_text)
    assert len(parsed_empty_split) == 0

    # 17. primer/file_manager.py line 77-78 (StopIteration / csv.Error)
    with patch(
        "amplifyp.gui.views.input.primer.file_manager.csv.reader",
        return_value=iter([]),
    ):
        parsed_err = file_mgr._parse_primers_from_text("P1\tATGC\n")
        assert len(parsed_err) == 0

    # 18. Delayed delete async execution
    with patch.object(
        type(view.primer_input), "page", new=property(lambda self: page)
    ):
        view.primer_input.action_controller.delete_primers({0})
        await asyncio.sleep(0.1)
        if tasks:
            await asyncio.gather(*tasks)

    # 19. primer/action_controller.py all remaining branches
    act = view.primer_input.action_controller
    page.run_task = mock_run_task
    view.primer_input.app_page = page

    # Coroutine focus task in handle_row_click (when not yet selected)
    view.primer_input.selected_indices = set()
    view.primer_input.focused_primer_index = None

    async def mock_coro_focus() -> None:
        pass

    mock_field_coro = MagicMock(spec=ft.TextField)
    mock_field_coro.focus = MagicMock(side_effect=mock_coro_focus)
    act.handle_row_click(0, mock_field_coro)
    if tasks:
        await asyncio.gather(*tasks)

    # Contiguous block boundary breaking on non-contiguous selected indices
    input_data.primers = [
        {"name": "P0", "seq": "ATGC", "active": True},
        {"name": "P1", "seq": "GGCC", "active": True},
        {"name": "P2", "seq": "TTTT", "active": True},
        {"name": "P3", "seq": "CCCC", "active": True},
        {"name": "P4", "seq": "AAAA", "active": True},
    ]
    view.update_ui()
    view.primer_input.selected_indices = {0, 2, 4}
    act.handle_drag_start(2, MagicMock())
    assert act.drag_block == [2]

    # Drag start when start_idx is not in selected_indices
    view.primer_input.selected_indices = {0}
    act.handle_drag_start(3, MagicMock())
    assert view.primer_input.selected_indices == {3}

    # Drag update boundary checks (at bottom and at top)
    view.primer_input.primers_list.controls = [
        ft.Container() for _ in range(10)
    ]
    act.drag_block = [len(input_data.primers) + 5, 0]
    act.current_drag_y = 100.0
    act.handle_drag_update(0, MagicMock(local_delta=MagicMock(y=10.0)))

    act.drag_block = [1, len(input_data.primers) + 5]
    act.current_drag_y = -100.0
    act.handle_drag_update(0, MagicMock(local_delta=MagicMock(y=-10.0)))

    # Header add click with no selection / focus
    view.primer_input.selected_indices = set()
    view.primer_input.focused_primer_index = None
    act.add_primer_click(None)

    # Template input sync dark mode non-system branch
    settings["dark_mode"] = "true"
    view.template_input._sync_dark_mode()

    # 20. primer/row.py _on_blur exception paths
    row_blur_test = _make_primer_row(0, "BlurTest", "ATGC", settings)

    async def failing_coro_scroll(offset: int = 0) -> None:
        raise RuntimeError("Scroll failure")

    captured_coro = None

    def record_task(fn: Any, *args: Any) -> None:
        nonlocal captured_coro
        captured_coro = fn(*args)

    mock_page = MagicMock(spec=ft.Page)
    mock_page.run_task = record_task

    row_blur_test.name_scroll.scroll_to = MagicMock(
        side_effect=lambda offset=0: failing_coro_scroll(offset)
    )

    row_blur_test.name_scroll._Control__page = mock_page
    row_blur_test.name_scroll.update = MagicMock(
        side_effect=RuntimeError("Scroll update err")
    )

    row_blur_test._on_blur(
        MagicMock(control=row_blur_test.name_field, page=mock_page)
    )
    assert captured_coro is not None
    await captured_coro

    # Synchronous scroll where scroll_target.update raises RuntimeError
    row_blur_test.seq_scroll.scroll_to = MagicMock(return_value=None)
    row_blur_test.seq_scroll.update = MagicMock(
        side_effect=RuntimeError("Sync scroll update err")
    )
    with patch.object(ft.Control, "page", new=property(lambda self: mock_page)):
        row_blur_test._on_blur(
            MagicMock(control=row_blur_test.seq_field, page=mock_page)
        )

    # 21. primer/row.py _on_field_blur_scroll_into_view fallbacks
    row_fallback = _make_primer_row(0, "FallbackTest", "ATGC", settings)
    a_coros: list[Any] = []

    def make_a_coro(offset: int = 0) -> Any:
        async def _ac() -> None:
            pass

        co = _ac()
        a_coros.append(co)
        return co

    row_fallback.name_scroll.scroll_to = MagicMock(side_effect=make_a_coro)

    # Path A: page.run_task raises RuntimeError, falls back to running loop
    mock_failing_page = MagicMock(spec=ft.Page)
    mock_failing_page.run_task = MagicMock(
        side_effect=RuntimeError("run_task failed")
    )
    with patch.object(
        ft.Control, "page", new=property(lambda self: mock_failing_page)
    ):
        row_fallback._on_blur(
            MagicMock(control=row_fallback.name_field, page=mock_failing_page)
        )
    await asyncio.sleep(0)


def test_primer_row_blur_no_running_loop_fallbacks() -> None:
    """Test primer row blur fallbacks when no event loop is running."""
    _, _, _, settings = _setup_test_view()
    mock_failing_page = MagicMock(spec=ft.Page)
    mock_failing_page.run_task = MagicMock(
        side_effect=RuntimeError("run_task failed")
    )

    # Path B: no running loop, new_event_loop runs _do_scroll to completion
    scroll_called = False

    async def make_b_coro(offset: int = 0) -> None:
        nonlocal scroll_called
        scroll_called = True

    row_fallback_b = _make_primer_row(0, "FallbackTestB", "ATGC", settings)
    row_fallback_b.name_scroll.scroll_to = MagicMock(side_effect=make_b_coro)
    with patch.object(
        ft.Control, "page", new=property(lambda self: mock_failing_page)
    ):
        row_fallback_b._on_blur(
            MagicMock(control=row_fallback_b.name_field, page=mock_failing_page)
        )
    assert scroll_called

    # Path C: new_event_loop.run_until_complete raises RuntimeError
    coros_to_close: list[Any] = []

    def make_coro(offset: int = 0) -> Any:
        async def _c() -> None:
            pass

        co = _c()
        coros_to_close.append(co)
        return co

    row_fallback_c = _make_primer_row(0, "FallbackTestC", "ATGC", settings)
    row_fallback_c.name_scroll.scroll_to = MagicMock(side_effect=make_coro)
    mock_loop = MagicMock()

    def fail_loop(coro: Any) -> None:
        coro.close()
        for c in coros_to_close:
            c.close()
        raise RuntimeError("loop error")

    mock_loop.run_until_complete.side_effect = fail_loop
    with (
        patch.object(
            ft.Control, "page", new=property(lambda self: mock_failing_page)
        ),
        patch(
            "amplifyp.gui.views.input.primer.row.asyncio.new_event_loop",
            return_value=mock_loop,
        ),
    ):
        row_fallback_c._on_blur(
            MagicMock(control=row_fallback_c.name_field, page=mock_failing_page)
        )
        mock_loop.close.assert_called_once()


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_input_components_additional_coverage() -> None:
    """Test formatter, fit-to-window selection, and delayed delete."""
    from amplifyp.gui.views.input.template.formatter import (
        adjust_wrap_length,
        update_line_numbers,
    )

    view, mock_page, input_data, settings = _setup_test_view()
    tmpl = view.template_input
    input_data.template = "ATGC" * 10

    # 1. adjust_wrap_length with "Fit to window" and page present
    settings["template_bases_per_line"] = "Fit to window"
    tmpl.bases_per_line_value_text.value = "Fit to window"
    tmpl.bases_per_line_value_text.update = MagicMock()
    with patch.object(
        ft.Container, "page", new=property(lambda self: mock_page)
    ):
        # Normal update
        res = adjust_wrap_length(tmpl, 500.0, update=True)
        assert res == 0
        tmpl.template_sequence_wrapper.update.assert_called()
        tmpl.template_sequence.update.assert_called()
        tmpl.template_sequence_container.update.assert_called()
        tmpl.bases_per_line_value_text.update.assert_called()

        # Exception handling in adjust_wrap_length
        tmpl.template_sequence_wrapper.update.side_effect = RuntimeError(
            "update error"
        )
        res_err = adjust_wrap_length(tmpl, 500.0, update=True)
        assert res_err == 0
        tmpl.template_sequence_wrapper.update.side_effect = None

        # 2. update_line_numbers with "Fit to window" and update=True
        # gutter_only=True
        update_line_numbers(tmpl, update=True, gutter_only=True)
        tmpl.line_numbers_container.update.assert_called()

        # gutter_only=False
        tmpl.update = MagicMock()
        update_line_numbers(tmpl, update=True, gutter_only=False)
        tmpl.update.assert_called_once()

        # Exception handling in update_line_numbers
        tmpl.line_numbers_container.update.side_effect = RuntimeError(
            "gutter err"
        )
        update_line_numbers(tmpl, update=True, gutter_only=True)
        tmpl.line_numbers_container.update.side_effect = None

    # 3. _handle_change in "Fit to window" mode (wrap_length <= 0)
    settings["template_bases_per_line"] = "Fit to window"
    tmpl.bases_per_line_value_text.value = "Fit to window"
    tmpl.template_sequence.value = "ATGCATGC"
    tmpl.template_sequence.selection = ft.TextSelection(
        base_offset=2, extent_offset=5
    )
    tmpl._handle_change(
        MagicMock(control=tmpl.template_sequence, page=mock_page)
    )
    assert tmpl.template_sequence.selection.base_offset == 2

    # 4. delayed_delete in primer action controller
    mock_ft_page = MagicMock(spec=ft.Page)
    pending_tasks: list[asyncio.Task[Any]] = []

    def mock_run_task(coro_fn: Any, *args: Any) -> None:
        pending_tasks.append(asyncio.create_task(coro_fn(*args)))

    mock_ft_page.run_task = mock_run_task

    view.primer_input.selected_indices = {0}
    input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True},
        {"name": "P2", "seq": "GGCC", "active": True},
    ]

    with patch.object(
        type(view.primer_input), "page", new=property(lambda self: mock_ft_page)
    ):
        view.primer_input.action_controller.delete_primers({0})
        assert len(pending_tasks) == 1
        await asyncio.gather(*pending_tasks)
        assert len(input_data.primers) == 1
        assert input_data.primers[0]["name"] == "P2"

        # Test delayed delete where primer dict IDs are recreated
        input_data.primers = [
            {"name": "P1", "seq": "ATGC", "active": True},
            {"name": "P2", "seq": "GGCC", "active": True},
        ]
        pending_tasks.clear()
        view.primer_input.action_controller.delete_primers({0})
        # Simulate state re-sync recreating dictionaries with new IDs
        input_data.primers = [
            {"name": "P1_new", "seq": "ATGC", "active": True},
            {"name": "P2_new", "seq": "GGCC", "active": True},
        ]
        assert len(pending_tasks) == 1
        await asyncio.gather(*pending_tasks)
        assert len(input_data.primers) == 1
        assert input_data.primers[0]["name"] == "P2_new"

        # Test partial identity matches: one row matched by ID, one re-created
        input_data.primers = [
            {"name": "P1", "seq": "ATGC", "active": True},
            {"name": "P2", "seq": "GGCC", "active": True},
            {"name": "P3", "seq": "TTAA", "active": True},
        ]
        p1 = input_data.primers[0]
        p2 = input_data.primers[1]
        # Recreate dict for P2 only
        p2_synced = {"name": "P2_synced", "seq": "GGCC", "active": True}
        input_data.primers[1] = p2_synced
        act = view.primer_input.action_controller
        act._delete_primers_impl(
            primers_to_delete={id(p1), id(p2)},
            indices_to_delete={0, 1},
        )
        assert len(input_data.primers) == 1
        assert input_data.primers[0]["name"] == "P3"

        # Prevent overlapping deletes
        act._deleting = True
        act.delete_primers({0})
        act._deleting = False


def test_reconcile_and_highlight_incomplete_primer() -> None:
    """Test ticking incomplete primer preserves active state and highlights."""
    from amplifyp.gui.views.input.primer.validation import (
        reconcile_primer_states,
    )

    # Ticking an empty primer
    ui_pr = [{"name": "", "seq": "", "active": True}]
    prev_pr = [{"name": "", "seq": "", "active": False}]
    reconciled = reconcile_primer_states(ui_pr, prev_pr)
    assert reconciled[0]["active"] is True
    assert reconciled[0]["show_empty_errors"] is False

    # Unticking an empty primer
    ui_pr_inactive = [{"name": "", "seq": "", "active": False}]
    reconciled_inactive = reconcile_primer_states(ui_pr_inactive, reconciled)
    assert reconciled_inactive[0]["active"] is False
    assert reconciled_inactive[0]["show_empty_errors"] is False

    # While drafting, incomplete primer does not highlight row in red
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "", "seq": "", "active": True}]
    view = InputView(mock_page, input_data)
    view.update_ui()
    row = view.primer_input.primers_list.controls[0]
    assert row.bgcolor is None

    # On validate_for_run (e.g. clicking PCR / Dimers), invalid
    # row is highlighted
    is_valid = view.primer_input.validate_for_run()
    assert is_valid is False
    assert row.bgcolor == GUIColours.ERROR_BG


def test_primer_list_update_highlights_non_int_idx() -> None:
    """Test update_row_highlights skips rows without integer index."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view = InputView(mock_page, input_data)
    view.update_ui()
    invalid_row = MagicMock(spec=PrimerRow)
    invalid_row.idx = None
    invalid_row.data = None
    view.primer_input.primers_list.controls.append(invalid_row)
    view.primer_input.primers_list.update_row_highlights()
    invalid_row.update_highlight_and_reorder.assert_not_called()


def test_handle_field_focus_no_echo_loop() -> None:
    """Test sequence focus preserves cursor position and drops echo events."""
    mock_page = MagicMock(spec=ft.Page)
    tasks: list[Any] = []
    mock_page.run_task = lambda t: tasks.append(t())

    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view = InputView(mock_page, input_data)
    view.update_ui()

    txt_fld = view.primers_list.controls[0].seq_field
    txt_fld.selection = ft.TextSelection(base_offset=2, extent_offset=2)
    txt_fld.focus = MagicMock()
    txt_fld.update = MagicMock()

    ev = MagicMock(control=txt_fld, page=mock_page)

    # First focus event should not reset cursor or call focus()
    handle_field_focus(view, ev)
    assert len(tasks) == 0
    txt_fld.focus.assert_not_called()
    assert txt_fld.selection.base_offset == 2
    assert txt_fld.selection.extent_offset == 2

    # Second identical focus event (echo) is dropped immediately
    mock_page.update.reset_mock()
    handle_field_focus(view, ev)
    assert len(tasks) == 0
    mock_page.update.assert_not_called()


def test_handle_field_focus_minimal_updates() -> None:
    """Test focus skips same-row updates and only updates changed rows."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P0", "seq": "ATGC", "active": True},
        {"name": "P1", "seq": "CGTA", "active": True},
        {"name": "P2", "seq": "GGGG", "active": True},
    ]
    view = InputView(mock_page, input_data)
    view.update_ui()

    row_0 = view.primers_list.controls[0]
    row_1 = view.primers_list.controls[1]
    row_2 = view.primers_list.controls[2]
    assert isinstance(row_0, PrimerRow)
    assert isinstance(row_1, PrimerRow)
    assert isinstance(row_2, PrimerRow)

    view.primer_input.primers_list.update = MagicMock()
    view.primer_input.primer_header.update = MagicMock()
    view.primer_input.primer_info_panel.update = MagicMock()
    view.primer_input.primer_info_divider.update = MagicMock()
    view.primer_input.delete_selected_button.update = MagicMock()
    view.primer_input.reverse_complement_button.update = MagicMock()
    row_0.update = MagicMock()
    row_1.update = MagicMock()
    row_2.update = MagicMock()

    with (
        patch.object(
            type(view.primer_input.primers_list),
            "page",
            new=property(lambda _self: mock_page),
        ),
        patch.object(
            PrimerRow,
            "page",
            new=property(lambda _self: mock_page),
        ),
        patch.object(
            type(view.primer_input.primer_header),
            "page",
            new=property(lambda _self: mock_page),
        ),
        patch.object(
            type(view.primer_input.delete_selected_button),
            "page",
            new=property(lambda _self: mock_page),
        ),
    ):
        mock_page.update.reset_mock()

        # 1. Focus row 0 name_field: updates only row_0, not list or page
        ft.context.enable_auto_update()
        ft.context.reset_auto_update()
        assert ft.context.auto_update_enabled() is True
        handle_field_focus(view, MagicMock(control=row_0.name_field))
        assert ft.context.auto_update_enabled() is False
        view.primer_input.primers_list.update.assert_not_called()
        mock_page.update.assert_not_called()
        row_0.update.assert_called_once()
        row_1.update.assert_not_called()
        row_2.update.assert_not_called()
        view.primer_input.primer_header.update.assert_called_once()
        view.primer_input.delete_selected_button.update.assert_called_once()
        view.primer_input.reverse_complement_button.update.assert_called_once()

        # 2. Focus row 0 seq_field (same row): zero UI updates, no auto-update
        row_0.update.reset_mock()
        view.primer_input.primer_header.update.reset_mock()
        view.primer_input.primer_info_panel.update = MagicMock()
        view.primer_input.delete_selected_button.update.reset_mock()
        view.primer_input.reverse_complement_button.update.reset_mock()
        ft.context.enable_auto_update()
        ft.context.reset_auto_update()
        assert ft.context.auto_update_enabled() is True
        handle_field_focus(view, MagicMock(control=row_0.seq_field))
        assert ft.context.auto_update_enabled() is False
        row_0.update.assert_not_called()
        view.primer_input.primers_list.update.assert_not_called()
        view.primer_input.primer_header.update.assert_not_called()
        view.primer_input.primer_info_panel.update.assert_not_called()
        view.primer_input.delete_selected_button.update.assert_not_called()
        view.primer_input.reverse_complement_button.update.assert_not_called()
        mock_page.update.assert_not_called()

        # 3. Focus row 1 name_field: updates only row_0 and row_1 (not row_2)
        ft.context.enable_auto_update()
        ft.context.reset_auto_update()
        handle_field_focus(view, MagicMock(control=row_1.name_field))
        assert ft.context.auto_update_enabled() is False
        view.primer_input.primers_list.update.assert_not_called()
        mock_page.update.assert_not_called()
        row_0.update.assert_called_once()
        row_1.update.assert_called_once()
        row_2.update.assert_not_called()
        view.primer_input.primer_header.update.assert_called_once()


def test_primer_row_ignores_up_down_keys() -> None:
    """Primer name and seq fields must intercept Arrow Up/Down in Flutter."""
    _, _, _, settings = _setup_test_view()
    row = _make_primer_row(0, "P0", "ATGC", settings)
    assert row.name_field.ignore_up_down_keys is True
    assert row.seq_field.ignore_up_down_keys is True


def test_handle_row_click_preserves_active_field_focus() -> None:
    """Test row click does not deselect or steal focus when field is active."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [{"name": "P1", "seq": "ATGC", "active": True}]
    view = InputView(mock_page, input_data)
    view.update_ui()

    row = view.primers_list.controls[0]
    act = view.primer_input.action_controller

    # Focus on seq_field
    ev = MagicMock(control=row.seq_field, page=mock_page)
    handle_field_focus(view, ev)
    assert view.primer_input.selected_indices == {0}
    assert view.primer_input.focused_primer_index == 0

    # Row click on the same row while seq_field is active should NOT toggle off
    row.name_field.focus = MagicMock()
    act.handle_row_click(0, row.name_field)

    assert view.primer_input.selected_indices == {0}
    assert view.primer_input.focused_primer_index == 0
    row.name_field.focus.assert_not_called()


def test_delete_primers_clears_focused_control_reference() -> None:
    """Test deleting active primer clears stale _currently_focused_control."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.primers = [
        {"name": "P1", "seq": "ATGC", "active": True},
        {"name": "P2", "seq": "CGTA", "active": True},
    ]
    view = InputView(mock_page, input_data)
    view.update_ui()

    row_0 = view.primers_list.controls[0]
    ev = MagicMock(control=row_0.name_field, page=mock_page)
    handle_field_focus(view, ev)

    assert view._currently_focused_control is row_0.name_field
    assert view.primer_input._currently_focused_control is row_0.name_field

    # Delete row 0
    act = view.primer_input.action_controller
    act._delete_primers_impl(
        primers_to_delete={id(input_data.primers[0])},
        indices_to_delete={0},
    )

    assert view._currently_focused_control is None
    assert view.primer_input._currently_focused_control is None


def test_primer_info_panel_divider_resizing() -> None:
    """Test dragging the horizontal divider to resize the primer info panel."""
    view, page, _input_data, settings = _setup_test_view()
    primer_input = view.primer_input
    mgr = primer_input.layout_manager

    # Verify property delegate on InputView
    assert view.primer_info_divider is primer_input.primer_info_divider
    assert view.primer_info_divider.visible is False

    # Focus primer 0 so info panel and divider become visible
    primer_input.focused_primer_index = 0
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.visible is True
    assert primer_input.primer_info_divider.visible is True
    assert primer_input.primer_info_panel.height is None

    # Zero delta_y should return early without modifying height
    ev_zero = MagicMock(spec=ft.DragUpdateEvent)
    ev_zero.local_delta = MagicMock(y=0.0)
    mgr.on_info_panel_divider_pan(ev_zero)
    assert primer_input.primer_info_panel.height is None

    # Test bottom position with fixed height unticked (default False):
    # dragging up -> negative delta_y increases height from default_height (120)
    settings["primer_info_panel_position"] = "bottom"
    ev_up = MagicMock(spec=ft.DragUpdateEvent)
    ev_up.local_delta = MagicMock(y=-40.0)
    mgr.on_info_panel_divider_pan(ev_up)
    assert primer_input.primer_info_panel.height == 160
    assert settings["primer_info_panel_fixed_height"] is False
    assert settings["primer_info_panel_height"] == 260

    # Selecting another primer when fixed height is unticked automatically
    # resets height to None (auto-sizing)
    primer_input.focused_primer_index = 1
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.height is None
    assert primer_input.primer_info_panel.info_body_column.scroll is None
    assert primer_input.primer_info_panel.info_body_column.expand is False

    # Enable fixed height for persistent drag tests
    settings["primer_info_panel_fixed_height"] = True
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.height == 260

    mgr.on_info_panel_divider_pan(ev_up)
    assert primer_input.primer_info_panel.height == 300
    assert settings["primer_info_panel_height"] == 300

    # Test top position (dragging down -> positive delta_y increases height)
    settings["primer_info_panel_position"] = "top"
    ev_down = MagicMock(spec=ft.DragUpdateEvent)
    ev_down.local_delta = MagicMock(y=20.0)
    with patch(
        "amplifyp.gui.views.input.primer.info_panel.PrimerInfoPanel.page",
        new=property(lambda self: page),
    ):
        primer_input.primer_info_panel.update = MagicMock()
        mgr.on_info_panel_divider_pan(ev_down)
        assert primer_input.primer_info_panel.height == 320
        assert settings["primer_info_panel_height"] == 320
        primer_input.primer_info_panel.update.assert_called_once()

    # Test runtime error handling when updating info panel during drag
    with patch(
        "amplifyp.gui.views.input.primer.info_panel.PrimerInfoPanel.page",
        new=property(lambda self: page),
    ):
        primer_input.primer_info_panel.update = MagicMock(
            side_effect=RuntimeError("detached")
        )
        mgr.on_info_panel_divider_pan(ev_down)

    # Test pan end saves to local settings
    with patch.object(settings, "save_to_local") as mock_save:
        mgr.on_info_panel_divider_pan_end(MagicMock(spec=ft.DragEndEvent))
        mock_save.assert_called_once_with(
            page, keys=("primer_info_panel_height",)
        )

    # Test divider update when attached to page during _update_primer_info_panel
    # and on_dismiss
    with patch.object(
        ft.GestureDetector, "page", new=property(lambda self: page)
    ):
        primer_input.primer_info_divider.update = MagicMock()
        primer_input._update_primer_info_panel()
        primer_input.primer_info_divider.update.assert_called_once()

        # Dismiss via close button in fixed-height mode keeps placeholder and
        # divider visible
        primer_input.primer_info_divider.update.reset_mock()
        primer_input.primer_info_panel._on_close_click(MagicMock())
        assert primer_input.primer_info_divider.visible is True
        primer_input.primer_info_divider.update.assert_called_once()

        # When fixed-height mode is disabled, dismissing hides the divider
        settings["primer_info_panel_fixed_height"] = False
        primer_input.focused_primer_index = 0
        primer_input._update_primer_info_panel()
        primer_input.primer_info_divider.update.reset_mock()
        primer_input.primer_info_panel._on_close_click(MagicMock())
        assert primer_input.primer_info_divider.visible is False
        primer_input.primer_info_divider.update.assert_called_once()

        # RuntimeError handling in _update_primer_info_panel and on_dismiss
        primer_input.primer_info_divider.update = MagicMock(
            side_effect=RuntimeError("detached")
        )
        primer_input.focused_primer_index = 0
        primer_input._update_primer_info_panel()
        primer_input.primer_info_panel._on_close_click(MagicMock())


def test_primer_info_panel_persistent_fixed_height() -> None:
    """Test that primer info panel stays visible in fixed-height mode."""
    page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    settings["primer_info_panel_fixed_height"] = True
    input_data = GUIInput()
    input_data.primers = [{"name": "Empty", "seq": "", "active": True}]
    view = InputView(page, input_data, settings, None)
    primer_input = view.primer_input

    # 1. No focused primer -> visible placeholder
    primer_input.focused_primer_index = None
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.visible is True
    assert primer_input.primer_info_panel.info_header_text.value == "Primer: -"
    assert primer_input.primer_info_panel.info_seq_text.value == ""

    # 2. Focused primer with empty sequence -> still visible placeholder
    primer_input.focused_primer_index = 0
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.visible is True
    assert primer_input.primer_info_panel.info_header_text.value == "Primer: -"
    assert primer_input.primer_info_panel.info_seq_text.value == ""

    # 3. Focused primer index out of range -> still visible placeholder
    primer_input.focused_primer_index = 5
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.visible is True
    assert primer_input.primer_info_panel.info_header_text.value == "Primer: -"
    assert primer_input.primer_info_panel.close_button.visible is False

    # 4. Dismissing a focused primer in fixed-height mode reverts directly to
    # the visible "Primer: -" placeholder without collapsing
    input_data.primers = [
        {"name": "P1", "seq": "ATGCATGCATGCATGC", "active": True}
    ]
    primer_input.focused_primer_index = 0
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.close_button.visible is True
    primer_input.primer_info_panel._on_close_click(MagicMock())
    assert primer_input.primer_info_panel.visible is True
    assert primer_input.primer_info_panel.info_header_text.value == "Primer: -"
    assert primer_input.primer_info_panel.close_button.visible is False
    assert primer_input.focused_primer_index is None

    # 5. When fixed-height mode is disabled, dismissing hides the panel
    settings["primer_info_panel_fixed_height"] = False
    primer_input.focused_primer_index = 0
    primer_input._update_primer_info_panel()
    assert primer_input.primer_info_panel.visible is True
    primer_input.primer_info_panel._on_close_click(MagicMock())
    assert primer_input.primer_info_panel.visible is False

    # 6. Font family and outline border refresh on update_ui()
    prev_dark = GUIColours.dark_mode
    try:
        settings["font_family"] = "Consolas"
        GUIColours.dark_mode = True
        primer_input.focused_primer_index = 0
        primer_input.update_ui()
        assert primer_input.primer_info_panel.font_family == "Consolas"
        assert (
            primer_input.primer_info_panel.info_seq_text.font_family
            == "Consolas"
        )
        assert (
            primer_input.primer_info_panel.info_header_text.color
            == GUIColours.TEXT_ON_SURFACE
        )
        assert primer_input.primer_list_container.border == ft.Border.all(
            1, GUIColours.OUTLINE
        )
        reused_row = primer_input.primers_list.controls[0]
        assert isinstance(reused_row, PrimerRow)
        assert reused_row.seq_field.text_style is not None
        assert reused_row.seq_field.text_style.font_family == "Consolas"

        view.template_input.update_ui()
        expected_outline = ft.Border.all(1, GUIColours.OUTLINE)
        assert (
            view.template_input.bases_per_line_value_container.border
            == expected_outline
        )
        assert view.template_input.circular_container.border == expected_outline
        assert (
            view.template_input.template_box_container.border
            == expected_outline
        )

        # 7. PrimerRow.update_tm refreshes tm_text.color on cache hit when
        # palette changes
        settings["show_primer_temperature"] = True
        settings["tm_colour_scheme"] = "Cool-Warm"
        reused_row.seq_field.value = "ATGCATGCATGCATGC"
        GUIColours.dark_mode = False
        reused_row.update_tm(settings)
        light_colour = reused_row.tm_text.color
        assert light_colour is not None
        GUIColours.dark_mode = True
        reused_row.update_tm(settings)
        assert reused_row.tm_text.color != light_colour
    finally:
        GUIColours.dark_mode = prev_dark


def test_template_input_status_bar_selection_branches() -> None:
    """Test collapsed caret, forward slice, backward, and escaped status."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput(template="ACGTACGT")
    settings = GUISettings()
    view = InputView(mock_page, input_data, settings)
    ti = view.template_input
    ti.template_sequence.value = "ACGT ACGT"
    ti._cleaned_len = 8
    ti._is_focused = True

    ti._update_status_bar(
        ft.TextSelection(base_offset=4, extent_offset=4), False
    )
    assert ti.status_text.value == "Insertion Point After Base: 4"

    ti._update_status_bar(
        ft.TextSelection(base_offset=1, extent_offset=6), False
    )
    assert ti.status_text.value == "Selected Bases: 2 - 5"

    ti._update_status_bar(
        ft.TextSelection(base_offset=6, extent_offset=2), False
    )
    assert ti.status_text.value == "Selected Bases: 3 - 5"

    mock_reverse_sel = cast(
        "Any",
        type("_RevSel", (), {"start": 6, "end": 2, "is_valid": True})(),
    )
    ti._update_status_bar(mock_reverse_sel, False)
    assert ti.status_text.value == "Insertion Point After Base: 5"

    mock_neg_start_sel = cast(
        "Any",
        type("_NegSel", (), {"start": -1, "end": 2, "is_valid": True})(),
    )
    ti._update_status_bar(mock_neg_start_sel, False)
    assert ti.status_text.value == "Insertion Point After Base: 7"

    ti.template_sequence.value = "AC\\nGT"
    ti._update_status_bar(
        ft.TextSelection(base_offset=1, extent_offset=5), False
    )
    assert ti.status_text.value == "Selected Bases: 2 - 3"


def test_update_line_numbers_escaped_and_non_ascii_fallback() -> None:
    """Test update_line_numbers fallback branch for escaped/non-ASCII text."""
    from amplifyp.gui.views.input.template.formatter import update_line_numbers

    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    settings["show_line_numbers"] = True
    view = InputView(mock_page, GUIInput(template="ACGT"), settings)
    ti = view.template_input

    ti.template_sequence.value = "AC\\nGT\nTG\\tCA"
    update_line_numbers(ti, update=False)
    assert ti.line_numbers_text.value == "0\n4"

    ti.template_sequence.value = "AC\u00a0GT\nTGCA"
    update_line_numbers(ti, update=False)
    assert ti.line_numbers_text.value == "0\n4"


def test_format_variant_count_rounding_carryover() -> None:
    """Test _format_variant_count when mantissa rounds up to 10.0."""
    from amplifyp.gui.views.input.primer.row import _format_variant_count

    assert _format_variant_count(9_999_000) == "1.00e+07"
    assert _format_variant_count(1_234_567) == "1.23e+06"
    assert _format_variant_count(500) == "500"


def test_primer_row_tm_and_colour_caching_and_in_place_toggle() -> None:
    """Test PrimerRow Tm/colour caching, in-place toggle, and stable taps."""
    from amplifyp.gui.colours import GUIColours

    view, _page, input_data, settings = _setup_test_view()
    settings["show_primer_temperature"] = False
    settings["tm_colour_scheme"] = "None"
    input_data.primers = [
        {"name": "P1", "seq": "ATGCATGCATGCATGC", "active": True},
    ]
    view.update_ui()
    row = cast("PrimerRow", view.primers_list.controls[0])

    orig_row_content = row._row_content
    orig_content = row.content
    orig_detector = row._row_gesture_detector
    orig_tap = orig_detector.on_tap
    orig_double_tap = orig_detector.on_double_tap

    # 1. Toggling show_primer_temperature ON mutates _row_content in place
    settings["show_primer_temperature"] = True
    settings["tm_colour_scheme"] = "None"
    with patch.object(
        settings,
        "resolve_primer_tm_display",
        wraps=settings.resolve_primer_tm_display,
    ) as mock_resolve:
        assert row.update_tm(settings) is True
        assert mock_resolve.call_count == 1
        assert row._row_content is orig_row_content
        assert row.content is orig_content
        assert row._row_gesture_detector is orig_detector
        assert row.tm_container in row._row_content.controls
        assert row.tm_divider in row._row_content.controls

        # 2. Changing colour scheme or primer name reuses cached Tm
        settings["tm_colour_scheme"] = "Traffic Light"
        row.name_field.value = "Renamed"
        assert row.update_tm(settings) is True
        assert mock_resolve.call_count == 1
        traffic_colour = row.tm_text.color
        assert traffic_colour is not None

        # 3. Repeated call with unchanged state hits colour cache
        with patch(
            "amplifyp.gui.views.input.primer.row.tm_colour"
        ) as mock_colour:
            assert row.update_tm(settings) is False
            mock_colour.assert_not_called()

        # 4. Switching scheme to Cool-Warm refreshes colour without Tm recalc
        settings["tm_colour_scheme"] = "Cool-Warm"
        assert row.update_tm(settings) is True
        assert mock_resolve.call_count == 1
        assert row.tm_text.color is not None

        # 5. Flipping colour_deficient_mode refreshes colour on cache hit
        prev_def = GUIColours.colour_deficient_mode
        try:
            GUIColours.colour_deficient_mode = not prev_def
            row.update_tm(settings)
            assert mock_resolve.call_count == 1
        finally:
            GUIColours.colour_deficient_mode = prev_def

        # 6. Toggling show_primer_temperature OFF mutates _row_content in place
        settings["show_primer_temperature"] = False
        assert row.update_tm(settings) is True
        assert row._row_content is orig_row_content
        assert row.tm_container not in row._row_content.controls
        assert row.tm_divider not in row._row_content.controls

    # 7. update_index preserves bound tap handlers without creating closures
    row.update_index(
        5,
        view.primer_input.action_controller.handle_row_click,
        view.primer_input.action_controller.handle_row_double_click,
    )
    assert row._row_gesture_detector.on_tap == orig_tap
    assert row._row_gesture_detector.on_double_tap == orig_double_tap


def test_primer_list_isolation_auto_update_and_mounted_guards() -> None:
    """Test PrimerList isolation, mounted checks, auto-update, and fast path."""
    import weakref

    from amplifyp.gui.utils.gui_helpers import (
        handle_keyboard_event,
        is_control_mounted,
    )

    view, _page, input_data, settings = _setup_test_view()
    input_data.primers = [
        {"name": "P1", "seq": "ATGCATGCATGCATGC", "active": True},
        {"name": "P2", "seq": "GCTAGCTAGCTAGCTA", "active": True},
    ]
    settings["show_primer_temperature"] = True
    settings["tm_colour_scheme"] = "Traffic Light"
    view.update_ui()

    primers_list = view.primer_input.primers_list
    assert primers_list.is_isolated() is True

    # Verify is_control_mounted handles WeakValueDictionary session index
    mounted_ctrl = ft.Text("hi")
    mounted_index: weakref.WeakValueDictionary[int, ft.BaseControl] = (
        weakref.WeakValueDictionary()
    )
    mock_session = MagicMock()
    mock_session.index = mounted_index
    fake_page = MagicMock()
    fake_page.session = mock_session
    with patch.object(
        type(mounted_ctrl),
        "page",
        new=property(lambda _self: None),
    ):
        assert is_control_mounted(mounted_ctrl) is False

    with patch.object(
        type(mounted_ctrl),
        "page",
        new=property(lambda _self: fake_page),
    ):
        assert is_control_mounted(mounted_ctrl) is False
        mounted_index[mounted_ctrl._i] = mounted_ctrl
        assert is_control_mounted(mounted_ctrl) is True

    # Verify high-frequency handlers disable Flet auto-update
    row0 = cast("PrimerRow", primers_list.controls[0])
    with patch.object(ft.context, "disable_auto_update") as mock_disable:
        scroll_ev = MagicMock(spec=ft.OnScrollEvent)
        scroll_ev.pixels = 120.0
        primers_list._on_scroll(scroll_ev)
        assert mock_disable.call_count == 1

        sel_ev = MagicMock()
        sel_ev.control = row0.seq_field
        row0._on_selection_change(sel_ev)
        assert mock_disable.call_count == 2

        tpl_sel_ev = MagicMock()
        tpl_sel_ev.selection = None
        view.template_input._handle_selection_change(tpl_sel_ev)
        assert mock_disable.call_count == 3

        kb_ctrl = MagicMock()
        kb_ctrl.view_container.content = view
        kb_ctrl.input_view = view
        kb_ev = MagicMock(spec=ft.KeyboardEvent)
        kb_ev.key = "A"
        kb_ev.ctrl = False
        kb_ev.meta = False
        kb_ev.shift = False
        handle_keyboard_event(kb_ctrl, kb_ev)
        assert mock_disable.call_count == 4

    # Verify sync_to_state only marks modified rows dirty
    row0.seq_field.value = "ATGCATGCATGCATGCG"
    with patch.object(
        view.primer_input,
        "_update_row_highlights",
        wraps=view.primer_input._update_row_highlights,
    ) as mock_highlights:
        view.primer_input.sync_to_state()
        mock_highlights.assert_called_once()
        _, kwargs = mock_highlights.call_args
        assert kwargs["only_changed"] is True
        assert kwargs["extra_dirty_rows"] == [row0]

    # Verify template-only on_change skips primer list sync
    tpl_change_ev = MagicMock()
    tpl_change_ev.control = view.template_sequence
    with patch.object(view.primer_input, "sync_to_state") as mock_primer_sync:
        view._on_change_handler(tpl_change_ev)
        mock_primer_sync.assert_not_called()

    # Verify PrimerInfoPanel caches identical renders
    info_panel = view.primer_input.primer_info_panel
    with patch(
        "amplifyp.dimer.PrimerDimerGenerator.generate_primer_dimer",
        wraps=None,
    ) as mock_dimer:
        mock_dimer.return_value = MagicMock(overlap=0, quality=0)
        info_panel.update_panel(
            focused_idx=0,
            input_data=view.input_data,
            app_page=view.app_page,
            on_update_highlights=MagicMock(),
        )
        assert mock_dimer.call_count == 1
        info_panel.update_panel(
            focused_idx=0,
            input_data=view.input_data,
            app_page=view.app_page,
            on_update_highlights=MagicMock(),
        )
        assert mock_dimer.call_count == 1


def test_primer_components_uncovered_branches() -> None:
    """Cover remaining branches in info_panel, primer input, list, row, etc."""
    view, _page, input_data, settings = _setup_test_view()
    input_data.primers = [
        {"name": "P1", "seq": "ATGCATGCATGCATGC", "active": True},
        {"name": "P2", "seq": "GCTAGCTAGCTAGCTA", "active": False},
    ]
    view.update_ui()

    info_panel = view.primer_input.primer_info_panel
    # 1. InfoPanel colour/font reset on empty & valid focus, _update_safe error
    info_panel.info_header_text.color = "wrong"
    info_panel.info_seq_text.font_family = "wrong"
    info_panel.info_dimer_text.color = "wrong"
    info_panel._last_render_key = None
    info_panel.update_panel(
        focused_idx=None,
        input_data=input_data,
        app_page=view.app_page,
        on_update_highlights=MagicMock(),
    )
    assert info_panel.info_header_text.color == GUIColours.TEXT_ON_SURFACE
    assert info_panel.info_dimer_text.color == GUIColours.ERROR_RED

    info_panel.info_header_text.color = "wrong"
    info_panel.info_dimer_text.color = "wrong"
    info_panel._last_render_key = None
    info_panel.update_panel(
        focused_idx=0,
        input_data=input_data,
        app_page=view.app_page,
        on_update_highlights=MagicMock(),
    )
    assert info_panel.info_header_text.color == GUIColours.TEXT_ON_SURFACE
    assert info_panel.info_dimer_text.color == GUIColours.ERROR_RED

    with (
        patch(
            "amplifyp.gui.views.input.primer.info_panel.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            info_panel, "update", side_effect=RuntimeError("detached")
        ),
    ):
        info_panel._update_safe()

    # 2. PrimerInput mounted RuntimeError guards
    primer_input = view.primer_input
    with (
        patch(
            "amplifyp.gui.views.input.primer.input.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            primer_input, "update", side_effect=RuntimeError("detached")
        ),
        patch.object(
            primer_input.delete_selected_button,
            "update",
            side_effect=RuntimeError("detached"),
        ),
        patch.object(
            primer_input.reverse_complement_button,
            "update",
            side_effect=RuntimeError("detached"),
        ),
        patch.object(
            primer_input.primers_list,
            "update",
            side_effect=RuntimeError("detached"),
        ),
        patch.object(
            primer_input.all_primers_checkbox,
            "update",
            side_effect=RuntimeError("detached"),
        ),
        patch.object(
            primer_input.primer_header,
            "update",
            side_effect=RuntimeError("detached"),
        ),
    ):
        primer_input._reposition_info_panel(update=True)
        primer_input.update_ui()

        primer_input.selected_indices = {0}
        primer_input._update_delete_button_disabled_state()

        primer_input.all_primers_checkbox.value = True
        primer_input._on_toggle_all_primers(MagicMock())

        primer_input.all_primers_checkbox.value = False
        primer_input._update_header_checkbox_state(update=True)

        primer_input.selected_indices = {1}
        primer_input.primer_header.up_button.disabled = True
        primer_input._update_header_buttons_state()

    # 3. LayoutManager._update_visible_row_widths when controls are mounted
    row0 = cast("PrimerRow", primer_input.primers_list.controls[0])
    with (
        patch(
            "amplifyp.gui.views.input.primer.layout_manager.is_control_mounted",
            return_value=True,
        ),
        patch.object(row0.name_scroll, "update") as mock_ns_update,
    ):
        primer_input.layout_manager._update_visible_row_widths([row0])
        mock_ns_update.assert_called_once()

    # 4. PrimerList._apply_row_updates (or update_list_ui) RuntimeError guard
    with (
        patch(
            "amplifyp.gui.views.input.primer.list.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            primer_input.primers_list,
            "update",
            side_effect=RuntimeError("detached"),
        ),
    ):
        primer_input.primers_list.update_list_ui()

    # 5. PrimerRow double-tap, clear_error, and update_appearance
    double_click_cb = MagicMock()
    row0._on_row_double_click = double_click_cb
    row0._handle_row_double_tap(MagicMock())
    double_click_cb.assert_called_once_with(row0.idx, row0.name_field)

    row0.name_field.error = "err"
    row0.seq_field.error = "err"
    row0.checkbox.disabled = True
    assert row0.set_error(None) is True
    assert row0.name_field.error is None
    assert row0.seq_field.error is None
    assert row0.checkbox.disabled is False

    row0._drag_icon.color = "wrong"
    row0.active_divider.bgcolor = "wrong"
    cast(ft.Container, row0.divider.content).bgcolor = "wrong"
    row0.tm_divider.bgcolor = "wrong"
    row0.tm_text.size = 99
    row0.update_appearance("Courier", settings)
    assert row0._drag_icon.color == GUIColours.DIVIDER_GREY
    assert row0.active_divider.bgcolor == GUIColours.DIVIDER_GREY
    assert cast(ft.Container, row0.divider.content).bgcolor == (
        GUIColours.DIVIDER_GREY
    )
    assert row0.tm_divider.bgcolor == GUIColours.DIVIDER_GREY
    assert row0.tm_text.size == settings.get("font_size_body", 13)

    # 6. TemplateInput._update_status_bar RuntimeError guard
    tpl_input = view.template_input
    tpl_input.status_text.value = "stale"
    with (
        patch(
            "amplifyp.gui.views.input.template.input.is_control_mounted",
            return_value=True,
        ),
        patch.object(
            tpl_input.status_bar,
            "update",
            side_effect=RuntimeError("detached"),
        ),
    ):
        tpl_input._update_status_bar(update=True)


def test_primer_info_panel_refreshes_on_font_size_changes() -> None:
    """Test PrimerInfoPanel rebuilds DimerCard on font size changes."""
    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    input_data = GUIInput(
        primers=[
            {
                "name": "SelfDimer",
                "seq": "ACGTACGTACGTACGTACGT",
                "active": True,
            }
        ]
    )
    view = InputView(mock_page, input_data, settings)
    panel = view.primer_input.primer_info_panel
    view.primer_input.focused_primer_index = 0

    view.primer_input._update_primer_info_panel()
    first_card = panel.info_dimer_card_container.content
    assert first_card is not None

    # Changing font_size_default should reconstruct DimerCard
    settings["font_size_default"] = settings.get("font_size_default", 14) + 2
    view.primer_input._update_primer_info_panel()
    second_card = panel.info_dimer_card_container.content
    assert second_card is not None
    assert second_card is not first_card

    # Changing font_size_small should reconstruct DimerCard
    settings["font_size_small"] = settings.get("font_size_small", 12) + 2
    view.primer_input._update_primer_info_panel()
    third_card = panel.info_dimer_card_container.content
    assert third_card is not None
    assert third_card is not second_card


@pytest.mark.asyncio  # type: ignore[untyped-decorator]
async def test_paste_primers_auto_activate_and_preserve_inactive() -> None:
    """Test pasted valid primers activate while existing inactive stay off."""
    from amplifyp.gui.views.input.events import handle_pasted_text

    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    settings["auto_activate_new_valid_primer"] = True
    input_data = GUIInput(
        primers=[{"name": "Existing", "seq": "ACGTACGT", "active": False}]
    )
    view = InputView(mock_page, input_data, settings)
    view.update_ui()

    # 1. paste_primers_click with valid and invalid records
    with patch(
        "flet.Clipboard.get",
        new_callable=AsyncMock,
        return_value="PastedValid\tGGGGCCCC\nPastedInvalid\tZZZZ",
    ):
        await paste_primers_click(view.primer_input, None)

    assert input_data.primers[0]["active"] is False
    assert input_data.primers[1]["name"] == "PastedValid"
    assert input_data.primers[1]["active"] is True
    assert input_data.primers[2]["name"] == "PastedInvalid"
    assert input_data.primers[2]["active"] is False

    # 2. handle_pasted_text with auto_activate_new_valid_primer=True
    handle_pasted_text(
        view, "DirectPaste\tATCGATCG", 1, "name", MagicMock(spec=ft.TextField)
    )
    assert input_data.primers[0]["active"] is False
    assert input_data.primers[1]["name"] == "DirectPaste"
    assert input_data.primers[1]["active"] is True

    # 3. paste_primers_click with auto_activate_new_valid_primer=False
    settings["auto_activate_new_valid_primer"] = False
    with patch(
        "flet.Clipboard.get",
        new_callable=AsyncMock,
        return_value="PastedOff\tTTTTAAAA",
    ):
        await paste_primers_click(view.primer_input, None)

    assert input_data.primers[-1]["name"] == "PastedOff"
    assert input_data.primers[-1]["active"] is False


def test_template_input_status_bar_pending_publish_on_selection() -> None:
    """Test locally updated status bar is still published on selection event."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput(template="ACGT")
    settings = GUISettings()
    view = InputView(mock_page, input_data, settings)
    ti = view.template_input
    ti._is_focused = True
    ti.template_sequence.value = "ACGTACGT"
    ti.template_sequence.selection = ft.TextSelection(
        base_offset=4, extent_offset=4
    )

    # sync_to_state updates status_text locally without publishing
    ti.sync_to_state()
    assert ti.status_text.value == "Insertion Point After Base: 4"

    # Subsequent selection event with the same status must still publish
    sel_event = MagicMock()
    sel_event.selection = ft.TextSelection(base_offset=4, extent_offset=4)
    with (
        patch(
            "amplifyp.gui.views.input.template.input.is_control_mounted",
            return_value=True,
        ),
        patch.object(ti.status_bar, "update") as mock_status_update,
    ):
        ti._handle_selection_change(sel_event)
        mock_status_update.assert_called_once()

    # _handle_change publishes status via self.update()
    ti.template_sequence.value = "ACGTACGTACGT"
    ti.template_sequence.selection = ft.TextSelection(
        base_offset=8, extent_offset=8
    )
    with patch.object(ti, "update") as mock_self_update:
        ti._handle_change(MagicMock())
        mock_self_update.assert_called_once()
        assert ti.status_text.value == "Insertion Point After Base: 8"
        assert ti._last_published_status == "Insertion Point After Base: 8"
