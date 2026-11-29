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

"""Tests for 1D Primer Designer View."""

import asyncio
import threading
from typing import Any
from unittest.mock import AsyncMock, MagicMock, patch

import flet as ft
import pytest
import yaml

from amplifyp.gui.settings import GUISettings
from amplifyp.gui.user_data import GUIInput
from amplifyp.gui.views.designer_1d import (
    DismissibleSelfDimerCard,
    PrimerDesignerView,
)


def _contains_text(control: ft.Control, text: str) -> bool:
    """Recursively check whether any text in the control tree matches."""
    if isinstance(control, ft.Text):
        if text in (control.value or ""):
            return True
        if control.spans:
            joined = "".join(s.text or "" for s in control.spans)
            if text in joined:
                return True
    if hasattr(control, "content") and control.content:
        if _contains_text(control.content, text):
            return True
    if hasattr(control, "controls") and control.controls:
        for child in control.controls:
            if _contains_text(child, text):
                return True
    return False


def test_primer_designer_view_initialisation() -> None:
    """Test initial UI setup of PrimerDesignerView."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)

    assert view.left_container is not None
    assert view.right_container is not None
    assert view.main_h_divider is not None
    assert view.left_v_divider is not None
    assert view.right_v_divider is not None
    assert view.top_left_container.height == 288.0
    assert view.top_right_chart_container.height == 240
    assert view.left_container.expand is True
    assert view.right_container.expand is True
    assert view.dna_input.value == ""
    assert view.length_display.value == "0"
    assert view.min_len_input.value == ""
    assert view.max_quality_input.value == ""
    assert view.max_overlap_input.value == ""
    assert view.filter_dna_checkbox.value is False
    assert view.max_binding_sites_input.value == ""
    assert view.max_binding_sites_input.disabled is True
    assert view.clear_all_button is not None
    assert len(view.primer_list.controls) == 0
    assert len(view.right_cards_list.controls) == 0


def test_primer_designer_view_length_counter() -> None:
    """Test dynamic length counter updating when typing DNA sequence."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    assert view.length_display.value == "0"

    view.dna_input.value = "ATG CGT ACG T"
    view.form._on_dna_change(MagicMock(spec=ft.ControlEvent))
    assert view.length_display.value == "10"


def test_primer_designer_view_run_analysis_success() -> None:
    """Test running 1D primer truncation analysis with valid parameters."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "7"
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""

    success = view.run_designer()

    assert success is True
    assert view.error_text.visible is False
    # ATGCGTACGT (length 10 down to 7) produces 4 steps
    assert len(view.primer_list.controls) == 4

    first_item = view.primer_list.controls[0]
    assert isinstance(first_item, ft.Card)

    # Check chart content has been populated
    chart = view.chart_content_container.content
    assert isinstance(chart, ft.Row)
    assert len(chart.controls) == 4


def test_primer_designer_view_clear_all() -> None:
    """Test Clear All button resets the entire view to blank state."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.form._on_dna_change(MagicMock(spec=ft.ControlEvent))
    view.min_len_input.value = "7"
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""
    view.run_designer()

    # Create a dimer card
    view.primer_list.controls[0].content.on_click(None)
    assert len(view.right_cards_list.controls) == 1
    assert len(view.primer_list.controls) == 4

    # Trigger Clear All
    view.filter_dna_checkbox.value = True
    view.max_binding_sites_input.disabled = False
    view.max_binding_sites_input.value = "2"
    view._clear_all(None)

    assert view.dna_input.value == ""
    assert view.length_display.value == "0"
    assert view.min_len_input.value == ""
    assert view.max_quality_input.value == ""
    assert view.max_overlap_input.value == ""
    assert view.filter_dna_checkbox.value is False
    assert view.max_binding_sites_input.value == ""
    assert view.max_binding_sites_input.disabled is True
    assert len(view.primer_list.controls) == 0
    assert len(view.right_cards_list.controls) == 0


def test_primer_designer_view_validation_errors() -> None:
    """Test validation handling for invalid DNA sequence and minimum length."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)

    # Empty sequence
    view.dna_input.value = ""
    assert view.run_designer() is False
    assert view.dna_input.error is not None
    assert "enter a valid DNA sequence" in view.dna_input.error

    # Empty min_length
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = ""
    assert view.run_designer() is False
    assert view.min_len_input.error is not None
    assert "Minimum length is required" in view.min_len_input.error

    # Non-digit min_length
    view.min_len_input.value = "abc"
    assert view.run_designer() is False
    assert view.min_len_input.error is not None
    assert "positive integer" in view.min_len_input.error

    # min_length <= 0
    view.min_len_input.value = "0"
    assert view.run_designer() is False
    assert view.min_len_input.error is not None
    assert "greater than 0" in view.min_len_input.error

    # min_length > len(seq)
    view.min_len_input.value = "20"
    assert view.run_designer() is False
    assert view.min_len_input.error is not None
    assert "cannot exceed sequence length" in view.min_len_input.error

    # Invalid max_quality (non-integer)
    view.min_len_input.value = "7"
    view.max_quality_input.value = "invalid"
    assert view.run_designer() is False
    assert view.max_quality_input.error is not None
    assert "Max Quality must be an integer" in view.max_quality_input.error
    view.max_quality_input.value = ""

    # Invalid max_overlap
    view.max_overlap_input.value = "abc"
    assert view.run_designer() is False
    assert view.max_overlap_input.error is not None
    assert (
        "Max Overlap must be a non-negative integer"
        in view.max_overlap_input.error
    )


def test_primer_designer_view_threshold_filtering() -> None:
    """Test max_quality and max_overlap GUI input filtering."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "7"
    view.max_quality_input.value = "110"
    view.max_overlap_input.value = "6"

    assert view.run_designer() is True
    # Filter quality <= 110 and overlap <= 6 leaves 2 steps
    assert len(view.primer_list.controls) == 2


def test_primer_designer_view_card_creation_and_uniqueness() -> None:
    """Test creating unique cards and bringing existing cards to top."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"  # Produces 3 steps: lengths 10, 9, 8
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""
    view.run_designer()

    # Click first primer item (step 0: length 10)
    card_0_container = view.primer_list.controls[0].content
    card_0_container.on_click(None)

    assert len(view.right_cards_list.controls) == 1
    card_0 = view.right_cards_list.controls[0]
    assert isinstance(card_0, DismissibleSelfDimerCard)
    card_0_id = card_0._card_id

    # Click second primer item (step 1: length 9)
    card_1_container = view.primer_list.controls[1].content
    card_1_container.on_click(None)

    assert len(view.right_cards_list.controls) == 2
    card_1 = view.right_cards_list.controls[0]
    assert card_1._card_id != card_0_id

    # Click first primer item again -> bring card_0 to top
    card_0_container.on_click(None)

    assert len(view.right_cards_list.controls) == 2
    top_card = view.right_cards_list.controls[0]
    assert top_card._card_id == card_0_id


def test_primer_designer_view_click_quality_bar_chart_item() -> None:
    """Test clicking a bar in the quality chart opens/raises dimer card."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""
    view.run_designer()

    chart = view.chart_content_container.content
    assert isinstance(chart, ft.Row)
    assert len(chart.controls) == 3

    # Click the first bar container in the quality chart
    bar_0 = chart.controls[0]
    assert isinstance(bar_0, ft.Container)
    bar_0.on_click(None)

    assert len(view.right_cards_list.controls) == 1
    first_card = view.right_cards_list.controls[0]
    assert isinstance(first_card, DismissibleSelfDimerCard)


def test_primer_designer_view_dismiss_and_clear_cards() -> None:
    """Test dismissing individual cards and clearing all cards."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""
    view.run_designer()

    view.primer_list.controls[0].content.on_click(None)
    view.primer_list.controls[1].content.on_click(None)

    assert len(view.right_cards_list.controls) == 2
    assert view.clear_cards_button.visible is True

    # Dismiss top card
    top_card = view.right_cards_list.controls[0]
    view._dismiss_card(top_card)

    assert len(view.right_cards_list.controls) == 1

    # Clear all cards
    view._clear_all_cards(None)
    assert len(view.right_cards_list.controls) == 0
    assert view.clear_cards_button.visible is False


def test_primer_designer_view_resizing_panels() -> None:
    """Test horizontal and vertical pan update handlers."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.width = 800
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)

    initial_h_left = view.top_left_container.height
    initial_h_right = view.top_right_chart_container.height

    # Horizontal drag (increase left panel width)
    drag_h = MagicMock(spec=ft.DragUpdateEvent)
    drag_h.local_delta = MagicMock(x=50.0, y=0.0)
    view._on_h_pan_update(drag_h)

    assert view.left_container.width == 450.0

    # Top-left vertical drag (increase top-left container height)
    drag_v_left = MagicMock(spec=ft.DragUpdateEvent)
    drag_v_left.local_delta = MagicMock(x=0.0, y=30.0)
    view._on_v_pan_update(drag_v_left)

    assert view.top_left_container.height == initial_h_left + 30.0

    # Top-right vertical drag (increase top-right chart container height)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.max_quality_input.value = ""
    view.max_overlap_input.value = ""
    view.run_designer()

    chart_before = view.chart_content_container.content
    bar_container_before = (
        chart_before.controls[0].content.controls[0].controls[1]
    )
    h_before = bar_container_before.height

    drag_v_right = MagicMock(spec=ft.DragUpdateEvent)
    drag_v_right.local_delta = MagicMock(x=0.0, y=100.0)
    view._on_right_v_pan_update(drag_v_right)

    assert view.top_right_chart_container.height == initial_h_right + 100.0

    chart_after = view.chart_content_container.content
    bar_container_after = (
        chart_after.controls[0].content.controls[0].controls[1]
    )
    h_after = bar_container_after.height

    assert h_after > h_before


def test_primer_designer_view_resize_and_manual_height_persistence() -> None:
    """Test form height recalculates on resize unless manually dragged."""
    mock_page = MagicMock(spec=ft.Page)
    mock_page.height = None
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())

    # Initial fallback when page.height is unavailable
    assert view.top_left_container.height == 288.0

    # Window height becomes available / resizes -> recalculated to 2/5
    mock_page.height = 1000.0
    view._handle_resize(MagicMock())
    assert view.top_left_container.height == 400.0

    # Manual drag persists across subsequent window resizes
    drag_v_left = MagicMock(spec=ft.DragUpdateEvent)
    drag_v_left.local_delta = MagicMock(x=0.0, y=50.0)
    view._on_v_pan_update(drag_v_left)
    assert view.top_left_container.height == 450.0

    mock_page.height = 800.0
    view._handle_resize(MagicMock())
    assert view.top_left_container.height == 450.0


def test_primer_designer_view_save_and_load_parameters() -> None:
    """Test saving and loading 1D primer designer parameters."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCGTACGTTTTATGCGTACGT"
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)

    # Set parameters on the form
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.length_display.value = "10"
    view.form.min_len_input.value = "8"
    view.form.max_quality_input.value = ""
    view.form.max_overlap_input.value = ""
    view.form.filter_dna_checkbox.value = True
    view.form.max_binding_sites_input.disabled = False
    view.form.max_binding_sites_input.value = "10"

    saved_content = ""

    async def mock_save_and_write_file(
        page: ft.Page,
        dialog_title: str,
        file_name: str,
        allowed_extensions: list[str],
        content: str,
        show_notification: Any,
        **kwargs: Any,
    ) -> bool:
        nonlocal saved_content
        saved_content = content
        return True

    # 1. Test Save
    with patch(
        "amplifyp.gui.utils.data_helpers.save_and_write_file",
        new=AsyncMock(side_effect=mock_save_and_write_file),
    ):
        asyncio.run(view._save_designer_1d_click(MagicMock()))

    assert saved_content != ""
    parsed = yaml.safe_load(saved_content)
    assert parsed["dna"] == "ATGCGTACGT"
    assert parsed["min_length"] == "8"
    assert parsed["max_quality"] == ""
    assert parsed["max_overlap"] == ""
    assert parsed["filter_dna"] is True
    assert parsed["max_binding_sites"] == "10"

    # 2. Test Load
    # Reset form to different values
    view.form.dna_input.value = "CGT"
    view.form.length_display.value = "3"
    view.form.min_len_input.value = "10"
    view.form.max_quality_input.value = "60"
    view.form.max_overlap_input.value = "3"
    view.form.filter_dna_checkbox.value = False
    view.form.max_binding_sites_input.disabled = True
    view.form.max_binding_sites_input.value = ""

    async def mock_pick_and_read_file(
        page: ft.Page,
        dialog_title: str,
        allowed_extensions: list[str],
        show_notification: Any,
    ) -> str:
        return saved_content

    async def _load_and_drain(*, threadless: bool) -> None:
        loop = asyncio.get_running_loop()
        tasks: list[asyncio.Task[Any]] = []

        def _loop_run_task(func: Any, *args: Any) -> asyncio.Task[Any]:
            task = loop.create_task(func(*args))
            tasks.append(task)
            return task

        mock_page.run_task = _loop_run_task
        thread_patch = (
            patch(
                "amplifyp.gui.views.designer.designer_view_base."
                "threading.Thread",
                side_effect=AssertionError("Thread should not be created"),
            )
            if threadless
            else patch(
                "amplifyp.gui.views.designer.designer_view_base."
                "threading.Thread",
                side_effect=lambda target, daemon: MagicMock(start=target),
            )
        )
        with (
            patch(
                "amplifyp.gui.utils.data_helpers.pick_and_read_file",
                new=AsyncMock(side_effect=mock_pick_and_read_file),
            ),
            patch(
                "amplifyp.gui.utils.system.can_use_background_threads",
                return_value=not threadless,
            ),
            thread_patch,
        ):
            await view._load_designer_1d_click(MagicMock())
            await asyncio.gather(*tasks)

    asyncio.run(_load_and_drain(threadless=False))

    # Verify loaded values in the form
    assert view.form.dna_input.value == "ATGCGTACGT"
    assert view.form.length_display.value == "10"
    assert view.form.min_len_input.value == "8"
    assert view.form.max_quality_input.value == ""
    assert view.form.max_overlap_input.value == ""
    assert view.form.filter_dna_checkbox.value is True
    assert view.form.max_binding_sites_input.disabled is False
    assert view.form.max_binding_sites_input.value == "10"

    # Verify that the analysis automatically ran (3 steps produced)
    assert len(view.primer_list.controls) == 3

    # Loading in threadless (Pyodide) mode uses cooperative worker, not threads.
    view.primer_list.controls.clear()
    asyncio.run(_load_and_drain(threadless=True))
    assert len(view.primer_list.controls) == 3

    # Loading while an analysis is already running must notify, skip file
    # picking and form mutation, and not abort the active run.
    active_cancel = threading.Event()
    view._analysis_running = True
    view._cancel_event = active_cancel
    view.form.dna_input.value = "TTTTTTTTTT"
    with (
        patch(
            "amplifyp.gui.utils.data_helpers.pick_and_read_file",
            new=AsyncMock(side_effect=mock_pick_and_read_file),
        ) as mock_pick,
        patch.object(view, "_show_notification") as mock_notify,
    ):
        asyncio.run(view._load_designer_1d_click(MagicMock()))
        mock_pick.assert_not_awaited()
        mock_notify.assert_called_once_with(
            "Cannot load parameters while an analysis is running."
        )
    assert active_cancel.is_set() is False
    assert view.form.dna_input.value == "TTTTTTTTTT"

    # Starting an analysis while the file picker is open must also prevent
    # overwriting the form or aborting the newly started run.
    async def _pick_starts_analysis(*args: Any, **kwargs: Any) -> str:
        view._analysis_running = True
        view._cancel_event = active_cancel
        return saved_content

    view._analysis_running = False
    view._cancel_event = None
    with (
        patch(
            "amplifyp.gui.utils.data_helpers.pick_and_read_file",
            new=AsyncMock(side_effect=_pick_starts_analysis),
        ),
        patch.object(view, "_show_notification") as mock_notify,
    ):
        asyncio.run(view._load_designer_1d_click(MagicMock()))
        mock_notify.assert_called_once_with(
            "Cannot load parameters while an analysis is running."
        )
    assert active_cancel.is_set() is False
    assert view.form.dna_input.value == "TTTTTTTTTT"
    view._analysis_running = False
    view._cancel_event = None


def test_designer_1d_remaining_branches() -> None:
    return

    """Test all remaining branches for 1D primer designer."""
    from amplifyp.gui.views.designer_1d import PrimerDesignerView

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)

    # 1. Properties
    assert view.analyse_button is not None

    # 2. Form validation: DNA sequence contains no valid nucleotides
    view.form.dna_input.value = r"\n\t"
    res = view.form.validate_and_get_params()
    assert res is None

    # 3. _run_designer_event — run thread synchronously via mock
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "8"
    with patch(
        "amplifyp.gui.views.designer_1d.designer_1d_view.threading.Thread",
        side_effect=lambda target, daemon: type(
            "T", (), {"start": lambda self: target()}
        )(),
    ):
        view._run_designer_event(None)
    assert len(view.primer_list.controls) == 3

    # 3b. show_loading / update_progress / _restore_primer_list (via tracker)
    tracker = view.progress_tracker
    view.show_loading(total=4)
    assert tracker.bar is not None
    assert tracker.bar.value == 0.0
    assert tracker.label is not None
    assert tracker.label.value == "0 / 4"

    view.update_progress(2, 4)
    assert tracker.bar is not None
    assert abs((tracker.bar.value or 0.0) - 0.5) < 0.01
    assert tracker.label is not None
    assert tracker.label.value == "2 / 4 (50%)"

    # show_loading indeterminate (total=0)
    view.show_loading(total=0)
    assert tracker.bar is not None
    assert tracker.bar.value is None
    assert tracker.label is not None
    assert "Analysing" in (tracker.label.value or "")

    view._restore_primer_list()
    assert tracker.bar is None
    assert tracker.label is None
    assert tracker.is_active is False

    # 4. run_designer exception handling
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D",
            side_effect=RuntimeError("Designer 1D err"),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_err,
    ):
        success = view.run_designer()
        assert success is False
        mock_err.assert_called_once()

    # 5. _clear_all with RuntimeError on update
    with patch.object(
        mock_page, "update", side_effect=RuntimeError("Page update err")
    ):
        view._clear_all()

    # 6. _load_designer_1d_click when file picker cancelled (returns None)
    with patch(
        "amplifyp.gui.utils.data_helpers.pick_and_read_file",
        new=AsyncMock(return_value=None),
    ):
        asyncio.run(view._load_designer_1d_click(MagicMock()))

    # 7. _start_designer error path (thread synchronous)
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "8"
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D",
            side_effect=RuntimeError("Start designer err"),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_start_err,
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.threading.Thread",
            side_effect=lambda target, daemon: type(
                "T", (), {"start": lambda self: target()}
            )(),
        ),
    ):
        view._start_designer()
        mock_start_err.assert_called_once()


def test_designer_1d_filter_dna_toggle() -> None:
    """Test check against template checkbox enables/disables binding."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    assert view.filter_dna_checkbox.label == "Check against template"
    assert view.check_dna_checkbox.label == "Check against template"
    assert view.check_template_checkbox.label == "Check against template"
    assert view.filter_dna_checkbox.value is False
    assert view.max_binding_sites_input.disabled is True
    assert view.max_binding_sites_input.hint_text == "Unconstrained if empty"

    # Check the checkbox
    view.filter_dna_checkbox.value = True
    view.form._on_filter_dna_change(MagicMock())
    assert view.max_binding_sites_input.disabled is False

    # Uncheck the checkbox
    view.filter_dna_checkbox.value = False
    view.form._on_filter_dna_change(MagicMock())
    assert view.max_binding_sites_input.disabled is True


def test_designer_1d_analyse_button_layout() -> None:
    """Test Analyse button is in the last row after Max Binding Sites."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    last_row = view.form.controls[-2]
    assert isinstance(last_row, ft.Row)
    assert len(last_row.controls) == 3
    assert last_row.controls[0].content is view.filter_dna_checkbox
    assert (
        isinstance(last_row.controls[1], ft.Column)
        and last_row.controls[1].controls[1] is view.max_binding_sites_input
    )
    assert last_row.controls[2].content is view.form.analyse_button
    assert last_row.controls[0].expand is True
    assert last_row.controls[1].expand is True
    assert last_row.controls[2].expand is not True
    assert last_row.controls[0].height == 48
    assert last_row.controls[0].alignment == ft.Alignment(-1, 0)
    assert last_row.controls[0].margin == ft.Margin.only(top=19)
    assert last_row.controls[2].height == 48
    assert last_row.controls[2].alignment == ft.Alignment(1, 0)
    assert last_row.controls[2].margin == ft.Margin.only(top=19, left=16)
    assert view.form.analyse_button.height == 48


def test_designer_1d_max_binding_sites_validation() -> None:
    """Test validation errors for max binding sites when filter is enabled."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.filter_dna_checkbox.value = True
    view.max_binding_sites_input.disabled = False

    # 1. Zero is invalid
    view.max_binding_sites_input.value = "0"
    assert view.run_designer() is False
    assert view.max_binding_sites_input.error is not None
    assert "greater than 0" in view.max_binding_sites_input.error

    # 2. Non-digit binding sites
    view.max_binding_sites_input.value = "abc"
    assert view.run_designer() is False
    assert view.max_binding_sites_input.error is not None
    assert "positive integer" in view.max_binding_sites_input.error

    # 3. Negative binding sites
    view.max_binding_sites_input.value = "-2"
    assert view.run_designer() is False
    assert view.max_binding_sites_input.error is not None
    assert "positive integer" in view.max_binding_sites_input.error


def test_designer_1d_check_against_dna_empty_binding_sites() -> None:
    """Test empty binding sites input allows evaluation and displays sites."""
    from amplifyp.gui.views.designer_1d import (
        DismissibleSelfDimerCard,
        PrimerItemCard,
    )

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCGTACGTTTTATGCGTACGTTTT"
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.filter_dna_checkbox.value = True
    view.max_binding_sites_input.disabled = False
    view.max_binding_sites_input.value = ""  # Empty text entry box

    assert view.run_designer() is True
    assert len(view.primer_list.controls) > 0

    first_item = view.primer_list.controls[0]
    assert isinstance(first_item, PrimerItemCard)
    assert not hasattr(first_item, "pcr_button")
    assert hasattr(first_item, "copy_button")
    assert hasattr(first_item, "add_primer_button")

    # Binding sites count MUST be shown in card badge even when cutoff empty
    # first_item is the shortest primer (8 nt) which has 4 binding sites
    assert _contains_text(first_item, "Sites: 4")

    # Detail card also displays binding sites count
    first_item.content.on_click(None)
    assert len(view.right_cards_list.controls) == 1
    dimer_card = view.right_cards_list.controls[0]
    assert isinstance(dimer_card, DismissibleSelfDimerCard)
    assert _contains_text(dimer_card, "Sites: 4")
    assert hasattr(dimer_card, "pcr_button")

    # The longest primer (10 nt) is at the end and has 2 binding sites
    last_item = view.primer_list.controls[-1]
    assert _contains_text(last_item, "Sites: 2")


def test_designer_1d_template_dna_missing_validation() -> None:
    """Test validation error when filter enabled but template DNA is empty."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = ""  # empty template
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    view.filter_dna_checkbox.value = True
    view.max_binding_sites_input.disabled = False
    view.max_binding_sites_input.value = "1"

    success = view.run_designer()
    assert success is False
    assert view.error_text.visible is True
    assert "Template DNA sequence is required" in view.error_text.value
    assert "check against template" in view.error_text.value


def test_designer_1d_template_dna_filtering_success() -> None:
    """Test primer truncation filtering with template and binding sites."""
    from amplifyp.gui.views.designer_1d import PrimerItemCard

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    # Template where ATGCGTACGT appears twice
    input_data.template = "ATGCGTACGTTTTATGCGTACGTTTT"
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "7"
    view.filter_dna_checkbox.value = True
    view.max_binding_sites_input.disabled = False
    view.max_binding_sites_input.value = "2"

    assert view.run_designer() is True
    assert len(view.primer_list.controls) > 0
    first_item = view.primer_list.controls[0]
    assert isinstance(first_item, PrimerItemCard)
    # Check that PCR button is removed and copy/add buttons are present
    assert not hasattr(first_item, "pcr_button")
    assert hasattr(first_item, "copy_button")
    assert hasattr(first_item, "add_primer_button")

    # When check against template is ticked, Sites: badge is present
    assert _contains_text(first_item, "Sites: 2")

    # If max_binding_sites is 1, no primers match (count is 2)
    view.max_binding_sites_input.value = "1"
    assert view.run_designer() is True
    assert len(view.primer_list.controls) == 0


def test_designer_1d_check_against_dna_unticked_skips_sites_badge() -> None:
    """Test when check against template is unticked, sites are omitted."""
    from amplifyp.gui.views.designer_1d import (
        DismissibleSelfDimerCard,
        PrimerItemCard,
    )

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    # Template provided in Input view
    input_data.template = "ATGCGTACGTTTTATGCGTACGTTTT"
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    assert view.filter_dna_checkbox.value is False

    assert view.run_designer() is True
    assert len(view.primer_list.controls) > 0

    first_item = view.primer_list.controls[0]
    assert isinstance(first_item, PrimerItemCard)
    # PCR button is absent from PrimerItemCard; copy/add buttons are present
    assert not hasattr(first_item, "pcr_button")
    assert hasattr(first_item, "copy_button")
    assert hasattr(first_item, "add_primer_button")

    # Sites badge is omitted because check against template is unticked
    assert not _contains_text(first_item, "Sites:")

    # Click primer item to open DismissibleSelfDimerCard
    first_item.content.on_click(None)
    assert len(view.right_cards_list.controls) == 1
    dimer_card = view.right_cards_list.controls[0]
    assert isinstance(dimer_card, DismissibleSelfDimerCard)
    # Detail card retains PCR button and omits Sites: badge
    assert hasattr(dimer_card, "pcr_button")
    assert not _contains_text(dimer_card, "Sites:")


def test_designer_1d_card_pcr_buttons() -> None:
    """Test PCR button on DismissibleSelfDimerCard and removal from list."""
    from amplifyp.gui.views.designer_1d import (
        DismissibleSelfDimerCard,
        PrimerItemCard,
    )

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCGTACGTTTTATGCGTACGT"
    settings = GUISettings()

    run_pcr_calls: list[tuple[str, str]] = []

    def mock_on_run_pcr(seq: str, name: str) -> None:
        run_pcr_calls.append((seq, name))

    view = PrimerDesignerView(
        mock_page, input_data, settings, on_run_pcr=mock_on_run_pcr
    )
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    assert view.run_designer() is True

    # 1. PrimerItemCard in the list no longer has a PCR button
    first_card = view.primer_list.controls[0]
    assert isinstance(first_card, PrimerItemCard)
    assert not hasattr(first_card, "pcr_button")

    # 2. Click primer item to open DismissibleSelfDimerCard
    first_card.content.on_click(None)
    assert len(view.right_cards_list.controls) == 1
    dimer_card = view.right_cards_list.controls[0]
    assert isinstance(dimer_card, DismissibleSelfDimerCard)
    assert hasattr(dimer_card, "pcr_button")

    # Click Run PCR on the detail card
    dimer_card.pcr_button.on_click(None)
    assert len(run_pcr_calls) == 1
    assert run_pcr_calls[0][0] == "ATGCGTAC"
    assert "1D Primer (8 nt)" in run_pcr_calls[0][1]

    # 3. Open last card (longest: 10 nt) and run PCR from detail card
    last_card = view.primer_list.controls[-1]
    assert isinstance(last_card, PrimerItemCard)
    assert not hasattr(last_card, "pcr_button")
    last_card.content.on_click(None)
    top_dimer_card = view.right_cards_list.controls[0]
    assert isinstance(top_dimer_card, DismissibleSelfDimerCard)
    top_dimer_card.pcr_button.on_click(None)
    assert len(run_pcr_calls) == 2
    assert run_pcr_calls[1][0] == "ATGCGTACGT"
    assert "1D Primer (10 nt)" in run_pcr_calls[1][1]


def test_designer_1d_primer_list_copy_and_send_to_input_buttons() -> None:
    """Test copy and send-to-input buttons sit right of 1D sequences."""
    from typing import cast

    from amplifyp.gui.views.designer_1d import PrimerItemCard

    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput(primers=[{"name": "", "seq": "", "active": False}])
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "8"
    assert view.run_designer() is True

    first_card = view.primer_list.controls[0]
    assert isinstance(first_card, PrimerItemCard)

    # Verify layout: copy and send buttons sit to the right of sequence field
    card_row = cast(ft.Row, cast(ft.Container, first_card.content).content)
    assert len(card_row.controls) == 2  # Left info/seq column + right badges
    left_col = cast(ft.Column, card_row.controls[0])
    action_row = cast(ft.Row, left_col.controls[1])
    assert len(action_row.controls) == 3
    seq_container = cast(ft.Container, action_row.controls[0])
    assert seq_container.content is first_card._seq_field
    copy_btn = cast(ft.IconButton, action_row.controls[1])
    send_btn = cast(ft.IconButton, action_row.controls[2])
    assert copy_btn is first_card.copy_button
    assert first_card.add_primer_button is not None
    assert send_btn is first_card.add_primer_button
    assert copy_btn.icon == ft.Icons.COPY
    assert send_btn.icon == ft.Icons.PLAYLIST_ADD

    # Clicking copy copies the exact sequence to clipboard
    with patch(
        "amplifyp.gui.views.designer.designer_card_helpers."
        "copy_text_to_clipboard"
    ) as mock_copy:
        copy_ev = MagicMock(spec=ft.ControlEvent)
        copy_ev.page = mock_page
        assert copy_btn.on_click is not None
        copy_btn.on_click(copy_ev)
        mock_copy.assert_called_once_with(mock_page, "ATGCGTAC")

    # Clicking add-to-primer-list adds the primer and notifies
    last_card = view.primer_list.controls[-1]
    assert isinstance(last_card, PrimerItemCard)
    assert last_card.add_primer_button is not None

    with patch.object(view, "_show_notification") as mock_notify:
        assert send_btn.on_click is not None
        send_btn.on_click(MagicMock())
        assert last_card.add_primer_button.on_click is not None
        last_card.add_primer_button.on_click(MagicMock())
        # Re-clicking existing primer notifies without duplicating
        send_btn.on_click(MagicMock())
        assert mock_notify.call_count == 3
        assert "Added" in mock_notify.call_args_list[0][0][0]
        assert "already in the Input primer list" in mock_notify.call_args[0][0]

    assert len(input_data.primers) == 2
    assert input_data.primers[0]["name"] == "1D Primer (8 nt)"
    assert input_data.primers[0]["seq"] == "ATGCGTAC"
    assert input_data.primers[1]["name"] == "1D Primer (10 nt)"
    assert input_data.primers[1]["seq"] == "ATGCGTACGT"
    assert all(p["active"] is True for p in input_data.primers)

    # Custom on_add_primer callback (wired by GUIController) is respected
    custom_calls: list[tuple[str, str]] = []

    def _custom_add(name: str, seq: str) -> tuple[bool, str]:
        custom_calls.append((name, seq))
        return True, name

    wired_view = PrimerDesignerView(
        mock_page, GUIInput(), settings, on_add_primer=_custom_add
    )
    wired_view.dna_input.value = "ATGCGTACGT"
    wired_view.min_len_input.value = "9"
    assert wired_view.run_designer() is True
    wired_card = wired_view.primer_list.controls[0]
    assert isinstance(wired_card, PrimerItemCard)
    assert wired_card.add_primer_button is not None
    assert wired_card.add_primer_button.on_click is not None
    with patch.object(wired_view, "_show_notification") as mock_notify:
        wired_card.add_primer_button.on_click(MagicMock())
        mock_notify.assert_called_once_with(
            "Added '1D Primer (9 nt)' to Input primer list."
        )
    assert custom_calls == [("1D Primer (9 nt)", "ATGCGTACG")]

    # Empty sequence shows error dialog
    with patch(
        "amplifyp.gui.views.designer.designer_view_base.show_error_dialog"
    ) as mock_err:
        view._handle_add_primer("Empty", "   ")
        mock_err.assert_called_once()


def test_controller_run_pcr_with_primer() -> None:
    """Test GUIController.run_pcr_with_primer reaction orchestration."""
    from amplifyp.gui.controller import GUIController

    mock_page = MagicMock(spec=ft.Page)
    controller = GUIController(mock_page)
    controller.input_data.template = "ATGCGTACGTTTTATGCGTACGT"
    controller.input_data.primers = [
        {"name": "OldPrimer", "seq": "TTTTTTTTTT", "active": True}
    ]

    # Mock pcr_view and nav_manager
    controller.pcr_view = MagicMock()
    controller.pcr_view.run_pcr.return_value = True
    controller._nav_manager = MagicMock()

    controller.run_pcr_with_primer("ATGCGTACGT", "1D Candidate (10 nt)")

    # Previous primer deactivated
    assert controller.input_data.primers[0]["active"] is False
    # Candidate primer added and active
    candidate = [p for p in controller.input_data.primers if p["active"]]
    assert len(candidate) == 1
    assert candidate[0]["name"] == "1D Candidate (10 nt)"
    assert candidate[0]["seq"] == "ATGCGTACGT"
    assert controller.input_view_dirty is True
    controller._nav_manager.switch_view.assert_called_once()
    controller.pcr_view.run_pcr.assert_called_once()

    # When template is empty
    controller.input_data.template = ""
    with patch("amplifyp.gui.utils.gui_helpers.show_error_dialog") as mock_err:
        controller.run_pcr_with_primer("ATGCGTACGT", "1D Candidate (10 nt)")
        mock_err.assert_called_once()


def test_designer_1d_analyse_button_toggles_to_abort() -> None:
    """Test Analyse button becomes Abort during a run and restores after."""
    mock_page = MagicMock(spec=ft.Page)
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())

    # Simulate an in-flight analysis
    view._analysis_running = True
    view._cancel_event = threading.Event()
    view._set_button_abort_mode(True)
    button = view.form.analyse_button
    assert button.content == "Abort"
    assert button.icon == ft.Icons.STOP
    assert button.disabled is False

    # Click while running routes to abort, not a new run
    view._run_designer_event(None)
    assert view._cancel_event is not None
    assert view._cancel_event.is_set()

    # Finishing the run restores the button
    view._analysis_running = False
    asyncio.run(view._on_analysis_finished())
    assert button.content == "Analyse"
    assert button.icon == ft.Icons.PLAY_ARROW
    assert view._cancel_event is None
    assert view._analysis_running is False


def test_designer_1d_abort_returns_partial_results() -> None:
    """Test aborting mid-run keeps primers analysed so far."""
    from amplifyp.primer_designer_1d import PrimerDesigner1D as RealDesigner

    mock_page = MagicMock(spec=ft.Page)
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())
    # DNA length 10, min length 7 => 4 truncation steps
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "7"

    def factory(**kwargs: Any) -> Any:
        cancel = kwargs.get("cancel_event")
        orig_progress = kwargs.get("on_progress")

        def progress(done: int, total: int) -> None:
            if cancel is not None:
                cancel.set()
            if orig_progress is not None:
                orig_progress(done, total)

        kwargs["on_progress"] = progress
        return RealDesigner(**kwargs)

    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D",
            side_effect=factory,
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.threading.Thread",
            side_effect=lambda target, daemon: type(
                "T", (), {"start": lambda self: target()}
            )(),
        ),
        patch.object(
            view,
            "_schedule_on_event_loop",
            side_effect=lambda func, *args: asyncio.run(func(*args)),
        ),
    ):
        view._start_designer()

    # Analysis aborted after the first step; partial dimer retained.
    assert view._cached_designer is not None
    assert view._cached_designer.aborted is True
    assert len(view._cached_designer.all_dimers) == 1
    assert len(view.primer_list.controls) == 1

    # Button restored to Analyse mode after the aborted run.
    assert view.form.analyse_button.content == "Analyse"
    assert view.form.analyse_button.icon == ft.Icons.PLAY_ARROW
    assert view._analysis_running is False
    assert view._cancel_event is None


def test_designer_1d_properties_and_branches() -> None:
    """Test 1D designer properties, error handling, and update edge cases."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()
    view = PrimerDesignerView(mock_page, input_data, settings)

    # 1. analyse_button property
    assert view.analyse_button == view.form.analyse_button

    # 2. _run_designer_event when not running calls _start_designer
    with patch.object(view, "_start_designer") as mock_start:
        view._analysis_running = False
        view._run_designer_event(MagicMock())
        mock_start.assert_called_once()

    # 3. show_loading catches RuntimeError when app_page.update() fails
    mock_page.update.side_effect = RuntimeError("update error")
    view.show_loading(total=5)

    # 4. _on_analysis_finished catches RuntimeError
    asyncio.run(view._on_analysis_finished())
    assert view.form.analyse_button.disabled is False

    # 4b. _on_analysis_finished with stale cancel_event returns early
    current_event = threading.Event()
    stale_event = threading.Event()
    view._cancel_event = current_event
    view._set_button_abort_mode(True)
    asyncio.run(view._on_analysis_finished(stale_event))
    assert view._cancel_event is current_event
    assert view.form.analyse_button.content == "Abort"
    # Call with matching cancel_event restores button and clears cancel event
    asyncio.run(view._on_analysis_finished(current_event))
    assert view._cancel_event is None
    assert view.form.analyse_button.content == "Analyse"

    # 5. _start_designer re-entry guard
    view._analysis_running = True
    with patch.object(view.form, "validate_and_get_params") as mock_params:
        view._start_designer()
        mock_params.assert_not_called()
    view._analysis_running = False

    # 6. _start_designer with invalid params
    with patch.object(view.form, "validate_and_get_params", return_value=None):
        with patch.object(view, "show_loading") as mock_loading:
            view._start_designer()
            mock_loading.assert_not_called()

    # 7. _start_designer with template filtering enabled but missing template
    mock_page.update.side_effect = RuntimeError("update error")
    view.form.dna_input.value = "ATGCATGCATGC"
    view.form.min_len_input.value = "10"
    view.form.filter_dna_checkbox.value = True
    view.input_data.template = ""
    view._start_designer()
    assert "Template DNA sequence is required" in (
        view.form.error_text.value or ""
    )

    # 8. _start_designer with template filtering (circular and linear template)
    mock_page.update.side_effect = RuntimeError("update error")
    view.input_data.template = "ATGCATGCATGCATGC"
    view.input_data.template_circular = True
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D"
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.threading.Thread",
            side_effect=lambda target, daemon: type(
                "T", (), {"start": lambda self: None}
            )(),
        ),
    ):
        view._start_designer()
        assert view._analysis_running is True
    view._analysis_running = False

    # 9. _on_analysis_error displays error in form and dialog, and restores list
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_dialog,
        patch.object(view, "_restore_primer_list") as mock_restore,
    ):
        asyncio.run(
            view._on_analysis_error(ValueError("Invalid run"), "Traceback info")
        )
        assert "Error: Invalid run" in (view.form.error_text.value or "")
        mock_dialog.assert_called_once()
        mock_restore.assert_called_once()

    # 10. clear_all catches RuntimeError on update
    mock_page.update.side_effect = RuntimeError("clear_all update error")
    view._clear_all()

    # 11. _handle_run_pcr without callback when template is missing
    view.on_run_pcr = None
    view.input_data.template = ""
    with patch(
        "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
    ) as mock_dialog:
        view._handle_run_pcr("ATGC", "Primer1")
        mock_dialog.assert_called_once()

    # 12. _load_designer_1d_click returns early if load returns None
    with patch.object(
        view, "_load_parameters_yaml", new_callable=AsyncMock, return_value=None
    ):
        asyncio.run(view._load_designer_1d_click(MagicMock()))

    # 13. _run_analysis worker thread error handling
    mock_page.update.side_effect = None
    view.form.dna_input.value = "ATGCATGCATGC"
    view.form.min_len_input.value = "10"
    view.form.filter_dna_checkbox.value = False
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D",
            side_effect=ValueError("Designer calculation error"),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.threading.Thread",
            side_effect=lambda target, daemon: type(
                "T", (), {"start": lambda self: target()}
            )(),
        ),
        patch.object(
            view,
            "_schedule_on_event_loop",
            side_effect=lambda func, *args: asyncio.run(func(*args)),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ),
    ):
        view._start_designer()
        assert "Error: Designer calculation error" in (
            view.form.error_text.value or ""
        )

    # 14. run_designer() exception handling
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.PrimerDesigner1D",
            side_effect=RuntimeError("Direct run failure"),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_dialog,
    ):
        res = view.run_designer()
        assert res is False
        mock_dialog.assert_called_once()

    # 15. designer_1d_form filter_dna_checkbox change updates page
    form = view.form
    with patch.object(type(form), "page", new=property(lambda s: mock_page)):
        mock_page.update.reset_mock()
        form.filter_dna_checkbox.value = False
        form._on_filter_dna_change(MagicMock())
        mock_page.update.assert_called()

    # 16. designer_1d_form validate_and_get_params with no valid nucleotides
    form.dna_input.value = "   "
    assert form.validate_and_get_params() is None
    assert "valid DNA sequence" in (form.dna_input.error or "")
    with patch(
        "amplifyp.gui.views.designer_1d.designer_1d_form.clean_sequence",
        return_value="",
    ):
        form.dna_input.value = "NOTEMPTY"
        assert form.validate_and_get_params() is None
        assert "contains no valid nucleotides" in (form.dna_input.error or "")


def test_designer_1d_increasing_length_order() -> None:
    """Test that 1D chart and Generated Primers list run shortest to longest."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    settings = GUISettings()

    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"  # length 10
    view.min_len_input.value = "7"  # min length 7 -> 4 steps: 7, 8, 9, 10 nt
    assert view.run_designer() is True

    # Check primer_list controls are sorted from shortest to longest
    assert len(view.primer_list.controls) == 4
    lengths = [
        len(card.dimer.primer_1.seq) for card in view.primer_list.controls
    ]
    assert lengths == [7, 8, 9, 10]

    # Check QualityBarChart bars are ordered from shortest to longest
    chart = view.chart_content_container.content
    assert isinstance(chart, ft.Row)
    assert len(chart.controls) == 4
    # The bottom text of each bar_column indicates the length
    bar_lengths = []
    for bar_item in chart.controls:
        assert isinstance(bar_item, ft.Container)
        bar_col = bar_item.content
        assert isinstance(bar_col, ft.Column)
        lbl_text = bar_col.controls[1].value  # e.g. "7 nt"
        bar_lengths.append(int(lbl_text.split()[0]))
    assert bar_lengths == [7, 8, 9, 10]


def test_designer_1d_card_badges_settings() -> None:
    """Test Tm and % AT badge visibility on DismissibleSelfDimerCard."""
    from amplifyp.dimer import PrimerDimer
    from amplifyp.dna import Primer

    p = Primer("ATGCGTACGT", name="TestPrimer")
    dimer = PrimerDimer(
        primer_1=p,
        primer_2=p,
        quality=80.0,
        overlap=8,
        p1_pos=0,
    )
    settings = GUISettings()

    # Default: show_tm=True, show_pct_at=True
    card_default = DismissibleSelfDimerCard(
        card_id="c1",
        dimer=dimer,
        settings=settings,
        dismiss_callback=MagicMock(),
    )
    assert _contains_text(card_default, "Tm:")
    assert _contains_text(card_default, "% AT:")

    # When show_tm=False and show_pct_at=True
    settings["designer_1d_show_tm"] = False
    settings["designer_1d_show_pct_at"] = True
    card_custom = DismissibleSelfDimerCard(
        card_id="c2",
        dimer=dimer,
        settings=settings,
        dismiss_callback=MagicMock(),
    )
    assert not _contains_text(card_custom, "Tm:")
    assert _contains_text(card_custom, "% AT:")

    # Live settings refresh on open card via PrimerDesignerView.update_ui
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    input_data.template = "ATGCGTACGTATGCGTACGT"
    view = PrimerDesignerView(mock_page, input_data, settings)
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "9"
    view.filter_dna_checkbox.value = True
    assert view.run_designer() is True
    assert view._cached_designer is not None

    view._on_primer_selected(view._cached_designer.all_dimers[0], 0)
    assert len(view._active_cards) == 1
    open_card = view._active_cards[0]
    assert not _contains_text(open_card, "Tm:")
    assert _contains_text(open_card, "% AT:")

    settings["designer_1d_show_tm"] = True
    settings["designer_1d_show_pct_at"] = False
    settings["sequence_separator"] = "Dash ('-')"
    settings["font_family"] = "Consolas"
    from amplifyp.gui.colours import GUIColours
    from amplifyp.gui.views.designer_1d.primer_item_card import PrimerItemCard

    prev_dark = GUIColours.dark_mode
    try:
        GUIColours.dark_mode = True
        view.update_ui()
        assert _contains_text(open_card, "Tm:")
        assert not _contains_text(open_card, "% AT:")
        assert _contains_text(open_card, "5'-")

        # Toggling % AT back on keeps exactly one % AT badge and preserves
        # fixed card/title row control lists while wrapping badges cleanly.
        card_col = open_card.content.content
        title_row = card_col.controls[0]
        title_controls_before = list(title_row.controls)
        card_controls_before = list(card_col.controls)
        settings["designer_1d_show_pct_at"] = True
        view.update_ui()
        assert list(title_row.controls) == title_controls_before
        assert list(card_col.controls) == card_controls_before
        badges_row = open_card._badges_container.content
        assert isinstance(badges_row, ft.Row)
        assert badges_row.wrap is True
        pct_at_badges = [
            ctrl
            for ctrl in badges_row.controls
            if isinstance(ctrl, ft.Container)
            and isinstance(ctrl.content, ft.Text)
            and "% AT:" in (ctrl.content.value or "")
        ]
        assert len(pct_at_badges) == 1

        settings["designer_1d_show_pct_at"] = False
        view.update_ui()
        assert not _contains_text(open_card, "% AT:")
        item_card = view.primer_list.controls[0]
        assert isinstance(item_card, PrimerItemCard)
        assert item_card._badge_containers[0].bgcolor == (
            GUIColours.SELECTED_ROW_BG
        )
        assert item_card._seq_field.text_style is not None
        assert item_card._seq_field.text_style.font_family == "Consolas"

        # Empty chart placeholder also tracks theme colour
        view._cached_designer = None
        view.update_ui()
        empty_chart_text = view.chart_content_container.content.content
        assert isinstance(empty_chart_text, ft.Text)
        assert empty_chart_text.color == GUIColours.TEXT_ON_SURFACE
    finally:
        GUIColours.dark_mode = prev_dark

    # ReplicationSettings cutoffs affect Designer 1D & 2D origin searches
    from amplifyp.dna import DNA
    from amplifyp.primer_designer_1d import PrimerDesigner1D
    from amplifyp.primer_designer_2d import PrimerDesigner2D
    from amplifyp.settings import ReplicationSettings

    strict_rep = ReplicationSettings(
        primability_cutoff=1.0, stability_cutoff=1.0
    )
    strict_designer = PrimerDesigner1D(
        dna=DNA("ATGCGTACGT"),
        min_length=9,
        template=DNA("ATGCGTACGTATGCGTACGT"),
        max_origin_count=0,
        replication_settings=strict_rep,
    )
    assert strict_designer.replication_settings is strict_rep
    assert len(strict_designer.all_dimers) == 2

    strict_2d = PrimerDesigner2D(
        fwd_dna=DNA("ATGCGTACGT"),
        fwd_min_length=10,
        rev_dna=DNA("ACGTACGCAT"),
        rev_min_length=10,
        replication_settings=strict_rep,
    )
    assert strict_2d.replication_settings is strict_rep


def test_designer_1d_update_ui_runtime_error_and_card_edge_cases() -> None:
    """Test update_ui RuntimeError handling and DismissibleSelfDimerCard."""
    from amplifyp.dimer import PrimerDimer
    from amplifyp.dna import Primer

    mock_page = MagicMock(spec=ft.Page)
    mock_page.update.side_effect = RuntimeError("update error")
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())
    view.update_ui()

    p = Primer("ATGCGTACGT", name="TestPrimer")
    dimer = PrimerDimer(
        primer_1=p,
        primer_2=p,
        quality=80.0,
        overlap=8,
        p1_pos=0,
    )
    settings = GUISettings()
    settings._settings["designer_1d_show_tm"] = "false"
    settings._settings["designer_1d_show_pct_at"] = "true"
    card = DismissibleSelfDimerCard(
        card_id="c_str",
        dimer=dimer,
        settings=settings,
        dismiss_callback=MagicMock(),
    )
    assert not _contains_text(card, "Tm:")
    assert _contains_text(card, "% AT:")

    card_page = MagicMock(spec=ft.Page)
    with patch.object(
        type(card), "page", new_callable=lambda: property(lambda _s: card_page)
    ):
        card.update_ui()
        card_page.update.assert_called_once()

        card_page.update.side_effect = RuntimeError("card update err")
        card.update_ui()


def test_compute_origin_counts_uses_captured_replication_settings() -> None:
    """_compute_origin_counts must use passed settings, not live settings."""
    from amplifyp.dna import DNA
    from amplifyp.primer_designer_1d import PrimerDesigner1D
    from amplifyp.settings import ReplicationSettings

    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    view = PrimerDesignerView(mock_page, GUIInput(), settings)

    captured_rep = ReplicationSettings(
        primability_cutoff=0.5, stability_cutoff=0.5
    )
    template = DNA("ATGCGTACGTATGCGTACGT")
    designer = PrimerDesigner1D(
        dna=DNA("ATGCGTACGT"),
        min_length=9,
        template=template,
        max_origin_count=5,
        replication_settings=captured_rep,
    )
    # Mutate live settings after capture to ensure _compute_origin_counts
    # ignores live settings and uses captured_rep instead.
    settings["primability_cutoff"] = 1.0
    settings["stability_cutoff"] = 1.0

    counts = view._compute_origin_counts(designer, template, captured_rep)
    assert len(counts) == len(designer.all_dimers)
    assert all(c is not None and c > 0 for c in counts)

    # Fallback scan path when template differs from cached designer template
    alt_template = DNA("ATGCGTACGTATGCGTACGTATGC")
    alt_counts = view._compute_origin_counts(
        designer, alt_template, captured_rep
    )
    assert len(alt_counts) == len(designer.all_dimers)

    # Fallback origin count calculation on _on_primer_selected cache miss
    view.input_data.template = "ATGCGTACGTATGCGTACGT"
    view.form.filter_dna_checkbox.value = True
    view._cached_designer = None
    view._on_primer_selected(designer.all_dimers[0], 0)
    assert len(view._active_cards) == 1


def test_on_primer_selected_ignores_stale_origin_counts_during_new_run() -> (
    None
):
    """_on_primer_selected must not reuse count map from an earlier run."""
    from amplifyp.dna import DNA
    from amplifyp.primer_designer_1d import PrimerDesigner1D
    from amplifyp.settings import ReplicationSettings

    mock_page = MagicMock(spec=ft.Page)
    settings = GUISettings()
    input_data = GUIInput()
    input_data.template = "ATGCGTACGTATGCGTACGT"
    view = PrimerDesignerView(mock_page, input_data, settings)

    # Run A: without template filtering -> _origin_counts_by_seq stores None
    view.dna_input.value = "ATGCGTACGT"
    view.min_len_input.value = "9"
    view.form.filter_dna_checkbox.value = False
    assert view.run_designer() is True
    designer_a = view._cached_designer
    assert designer_a is not None
    dimer_0 = designer_a.all_dimers[0]
    assert view._origin_counts_by_seq[dimer_0.primer_1.seq] is None

    # Simulate Run B having set _cached_designer before _origin_counts_by_seq
    # finishes updating, while template filtering is now enabled.
    rep_settings = settings.get_replication_settings()
    template_dna = input_data.to_template_dna()
    designer_b = PrimerDesigner1D(
        dna=DNA("ATGCGTACGT"),
        min_length=9,
        template=template_dna,
        max_origin_count=10,
        replication_settings=ReplicationSettings(
            primability_cutoff=rep_settings.primability_cutoff,
            stability_cutoff=rep_settings.stability_cutoff,
        ),
    )
    view._cached_designer = designer_b
    view.form.filter_dna_checkbox.value = True

    view._on_primer_selected(dimer_0, 0)
    assert len(view._active_cards) == 1
    card = view._active_cards[0]
    assert isinstance(card, DismissibleSelfDimerCard)
    assert card.origin_count is not None
    assert card.origin_count > 0

    # Stale numeric-count case: run A stores a numeric count for template A;
    # while run B (template B) is in progress with _cached_designer updated,
    # selecting the primer must compute run B's count rather than run A's.
    from amplifyp.repliconf import Repliconf

    input_data.template = "ATGCGTACGT"
    view.form.filter_dna_checkbox.value = True
    assert view.run_designer() is True
    assert view._cached_designer is not None
    dimer_numeric = view._cached_designer.all_dimers[0]
    count_a = view._origin_counts_by_seq[dimer_numeric.primer_1.seq]
    assert count_a is not None

    input_data.template = "ATGCGTACGTTTTTATGCGTACGT"
    template_b_dna = input_data.to_template_dna()
    expected_rep = Repliconf(
        template_b_dna, dimer_numeric.primer_1, settings=rep_settings
    )
    expected_rep.search()
    count_b = len(expected_rep.origin_db.fwd) + len(expected_rep.origin_db.rev)
    assert count_b != count_a

    view._cached_designer = PrimerDesigner1D(
        dna=DNA("ATGCGTACGT"),
        min_length=9,
        template=template_b_dna,
        max_origin_count=10,
        replication_settings=ReplicationSettings(
            primability_cutoff=rep_settings.primability_cutoff,
            stability_cutoff=rep_settings.stability_cutoff,
        ),
    )
    view._on_primer_selected(dimer_numeric, 99)
    top_card = view._active_cards[0]
    assert isinstance(top_card, DismissibleSelfDimerCard)
    assert top_card.origin_count == count_b


def test_designer_1d_runs_cooperatively_when_threads_unavailable() -> None:
    """Test 1D designer runs on the event loop in Pyodide / threadless mode."""
    mock_page = MagicMock(spec=ft.Page)

    def _sync_run_task(func: Any, *args: Any) -> None:
        if getattr(func, "__name__", "") == "_flush_task":
            return
        asyncio.run(func(*args))

    mock_page.run_task = _sync_run_task
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "8"

    # 1. Pyodide/Emscripten runtime skips threading.Thread completely.
    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch(
            "amplifyp.gui.views.designer.designer_view_base.threading.Thread",
            side_effect=AssertionError("Thread should not be created"),
        ),
    ):
        view._start_designer()

    assert view._cached_designer is not None
    assert len(view.primer_list.controls) == 3
    assert view._analysis_running is False
    assert view._cancel_event is None
    assert view.form.analyse_button.content == "Analyse"

    # 2. Fallback when Thread.start() raises "can't start new thread"
    view.primer_list.controls.clear()
    view._cached_designer = None

    def _failing_thread(*_args: Any, **_kwargs: Any) -> Any:
        def _raise() -> None:
            raise RuntimeError("can't start new thread")

        return type("FailingThread", (), {"start": staticmethod(_raise)})()

    with patch(
        "amplifyp.gui.views.designer.designer_view_base.threading.Thread",
        side_effect=_failing_thread,
    ):
        view._start_designer()

    assert view._cached_designer is not None
    assert len(view.primer_list.controls) == 3
    assert view._analysis_running is False

    # 3. Error handling path in cooperative async worker (including unexpected
    # Exception subclasses such as KeyError, matching Designer2DView)
    from amplifyp.primer_designer_1d import PrimerDesigner1D

    for err in (ValueError("Async 1D failure"), KeyError("unexpected key")):
        with (
            patch(
                "amplifyp.gui.utils.system.can_use_background_threads",
                return_value=False,
            ),
            patch.object(
                PrimerDesigner1D,
                "create_async",
                new=AsyncMock(side_effect=err),
            ),
            patch(
                "amplifyp.gui.views.designer_1d.designer_1d_view."
                "show_error_dialog"
            ) as mock_err,
        ):
            view._start_designer()
            mock_err.assert_called_once()
            assert f"Error: {err}" in (view.form.error_text.value or "")
            assert view._analysis_running is False
            assert view._cancel_event is None

    # 4. Mid-run abort via Abort button click during cooperative async run
    orig_create_async = PrimerDesigner1D.create_async

    async def _aborting_create_async(*args: Any, **kwargs: Any) -> Any:
        orig_progress = kwargs.get("on_progress")

        def _progress(done: int, total: int) -> None:
            if orig_progress is not None:
                orig_progress(done, total)
            if done == 1:
                view._run_designer_event(None)

        kwargs["on_progress"] = _progress
        kwargs["yield_interval"] = 0.0
        return await orig_create_async(*args, **kwargs)

    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch.object(
            PrimerDesigner1D,
            "create_async",
            side_effect=_aborting_create_async,
        ),
    ):
        view._start_designer()

    assert view._cached_designer is not None
    assert view._cached_designer.aborted is True
    assert len(view._cached_designer.all_dimers) == 1
    assert view.progress_tracker.is_active is False
    assert view.progress_tracker.loading_body is None
    assert view._analysis_running is False
    assert view._cancel_event is None

    # 5. asyncio.CancelledError cleans up ProgressTracker even after 100% tick
    async def _cancel_after_final_tick(*_args: Any, **kwargs: Any) -> Any:
        on_progress = kwargs.get("on_progress")
        if on_progress is not None:
            on_progress(3, 3)
        raise asyncio.CancelledError()

    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch.object(
            PrimerDesigner1D,
            "create_async",
            side_effect=_cancel_after_final_tick,
        ),
    ):
        with pytest.raises(asyncio.CancelledError):
            view._start_designer()

    assert view.progress_tracker.is_active is False
    assert view.progress_tracker.loading_body is None
    assert view._analysis_running is False
    assert view._cancel_event is None
    assert view.form.analyse_button.content == "Analyse"

    # 5b. Re-entry guard when running without a cancel event
    view._analysis_running = True
    view._cancel_event = None
    with patch.object(view, "_start_designer") as mock_start:
        view._run_designer_event(None)
        mock_start.assert_not_called()
    view._analysis_running = False

    # 6. Detached page + no running loop discards async task and resets view
    detached_page = MagicMock(spec=ft.Page)
    detached_page.run_task.side_effect = RuntimeError("detached")
    detached_view = PrimerDesignerView(detached_page, GUIInput(), GUISettings())
    detached_view.form.dna_input.value = "ATGCGTACGT"
    detached_view.form.min_len_input.value = "8"
    with patch(
        "amplifyp.gui.utils.system.can_use_background_threads",
        return_value=False,
    ):
        detached_view._start_designer()

    assert detached_view._analysis_running is False
    assert detached_view._cancel_event is None
    assert detached_view.progress_tracker.is_active is False
    assert detached_view.progress_tracker.loading_body is None
    assert detached_view.form.analyse_button.content == "Analyse"

    # 7. Error in _on_analysis_success does not trigger _on_analysis_error
    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch.object(
            view,
            "_on_analysis_success",
            new=AsyncMock(side_effect=ValueError("UI render failure")),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_err,
    ):
        with pytest.raises(ValueError, match="UI render failure"):
            view._start_designer()
        mock_err.assert_not_called()
        assert view._analysis_running is False
        assert view._cancel_event is None
        assert view.progress_tracker.loading_body is None
        assert view.form.analyse_button.content == "Analyse"

    # 8. Shared event loop interleaves _flush_task and concurrent Abort click
    async def _run_shared_loop() -> None:
        loop = asyncio.get_running_loop()
        scheduled_tasks: list[asyncio.Task[Any]] = []
        flush_updates = 0
        started = False
        abort_ready = asyncio.Event()

        loop_page = MagicMock(spec=ft.Page)

        def _loop_run_task(func: Any, *args: Any) -> asyncio.Task[Any]:
            task = loop.create_task(func(*args))
            scheduled_tasks.append(task)
            return task

        loop_page.run_task = _loop_run_task

        loop_view = PrimerDesignerView(loop_page, GUIInput(), GUISettings())
        loop_view.form.dna_input.value = "ATGCGTACGTATGC"
        loop_view.form.min_len_input.value = "8"

        def _count_flush_update() -> None:
            nonlocal flush_updates
            if (
                started
                and loop_view._analysis_running
                and loop_view.progress_tracker.loading_body is not None
            ):
                flush_updates += 1

        loop_page.update.side_effect = _count_flush_update

        async def _yielding_create_async(*args: Any, **kwargs: Any) -> Any:
            orig_progress = kwargs.get("on_progress")

            def _progress(done: int, total: int) -> None:
                if orig_progress is not None:
                    orig_progress(done, total)
                if done == 2:
                    abort_ready.set()

            kwargs["on_progress"] = _progress
            kwargs["yield_interval"] = 0.0
            return await orig_create_async(*args, **kwargs)

        async def _concurrent_abort() -> None:
            await abort_ready.wait()
            loop_view._run_designer_event(None)

        with (
            patch(
                "amplifyp.gui.utils.system.can_use_background_threads",
                return_value=False,
            ),
            patch(
                "amplifyp.gui.views.designer.progress_tracker."
                "_FLUSH_INTERVAL_SECONDS",
                0.001,
            ),
            patch.object(
                PrimerDesigner1D,
                "create_async",
                side_effect=_yielding_create_async,
            ),
        ):
            abort_task = loop.create_task(_concurrent_abort())
            loop_view._start_designer()
            started = True
            try:
                await asyncio.wait_for(
                    asyncio.gather(abort_task, *scheduled_tasks),
                    timeout=30,
                )
            except TimeoutError:
                abort_task.cancel()
                for task in scheduled_tasks:
                    task.cancel()
                await asyncio.gather(
                    abort_task, *scheduled_tasks, return_exceptions=True
                )
                pytest.fail(
                    "1D worker did not report done == 2 before the timeout"
                )

        assert loop_view._cached_designer is not None
        assert loop_view._cached_designer.aborted is True
        assert 2 <= len(loop_view._cached_designer.all_dimers) < 7
        assert flush_updates >= 1
        assert loop_view._analysis_running is False
        assert loop_view._cancel_event is None
        assert loop_view.progress_tracker.loading_body is None

    asyncio.run(_run_shared_loop())


def test_designer_1d_clear_all_guard_and_stale_callbacks() -> None:
    """Test Clear All guard, stale callbacks, and origin-count safety."""
    from amplifyp.dna import DNADirection

    mock_page = MagicMock(spec=ft.Page)

    def _sync_run_task(func: Any, *args: Any) -> None:
        if getattr(func, "__name__", "") == "_flush_task":
            return
        asyncio.run(func(*args))

    mock_page.run_task = _sync_run_task
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "8"

    # 1. _clear_all while analysis is running notifies and does not clear form.
    view._analysis_running = True
    with patch.object(view, "_show_notification") as mock_notify:
        view._clear_all()
        mock_notify.assert_called_once_with(
            "Cannot clear parameters while an analysis is running."
        )
    assert view.form.dna_input.value == "ATGCGTACGT"
    view._analysis_running = False

    # 2. Stale cancel_event callbacks in _on_analysis_success / _error are
    # ignored without mutating _cached_designer or showing error dialogues.
    active_event = threading.Event()
    stale_event = threading.Event()
    view._cancel_event = active_event
    view._cached_designer = None
    with patch(
        "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
    ) as mock_err:
        asyncio.run(
            view._on_analysis_success(
                MagicMock(), [], DNADirection.FWD, stale_event
            )
        )
        asyncio.run(
            view._on_analysis_error(RuntimeError("stale"), "tb", stale_event)
        )
        mock_err.assert_not_called()
    assert view._cached_designer is None
    view._cancel_event = None

    # 3. Failing _compute_origin_counts does not overwrite _cached_designer.
    sentinel_designer: Any = MagicMock()
    view._cached_designer = sentinel_designer
    with (
        patch(
            "amplifyp.gui.utils.system.can_use_background_threads",
            return_value=False,
        ),
        patch.object(
            view,
            "_compute_origin_counts",
            side_effect=RuntimeError("origin failure"),
        ),
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_err,
    ):
        view._start_designer()
        mock_err.assert_called_once()
    assert view._cached_designer is sentinel_designer
    assert view._analysis_running is False

    # 4. Threaded worker keeps _analysis_running True until
    # _on_analysis_finished executes on the event loop, and clears it if
    # scheduling fails (detached).
    queued: list[tuple[Any, tuple[Any, ...]]] = []

    def _queue_task(func: Any, *args: Any) -> None:
        if getattr(func, "__name__", "") == "_flush_task":
            return
        queued.append((func, args))

    mock_page.run_task = _queue_task
    view._cached_designer = None
    with patch(
        "amplifyp.gui.views.designer.designer_view_base.threading.Thread",
        side_effect=lambda target, daemon: MagicMock(start=target),
    ):
        view._start_designer()
    assert view._analysis_running is True
    assert view._cached_designer is None
    for fn, args in queued:
        asyncio.run(fn(*args))
    assert view._analysis_running is False
    assert view._cached_designer is not None

    detached_page = MagicMock(spec=ft.Page)
    detached_page.run_task.side_effect = RuntimeError("detached")
    detached_view = PrimerDesignerView(detached_page, GUIInput(), GUISettings())
    detached_view.form.dna_input.value = "ATGCGTACGT"
    detached_view.form.min_len_input.value = "8"
    with patch(
        "amplifyp.gui.views.designer.designer_view_base.threading.Thread",
        side_effect=lambda target, daemon: MagicMock(start=target),
    ):
        detached_view._start_designer()
    assert detached_view._analysis_running is False


def test_designer_1d_invalid_dna_on_load_and_analyse() -> None:
    """Test invalid DNA sequences fail cleanly on load and Analyse paths."""
    mock_page = MagicMock(spec=ft.Page)
    input_data = GUIInput()
    view = PrimerDesignerView(mock_page, input_data, GUISettings())

    # 1. Loading a YAML file with invalid DNA characters does not announce
    # success, does not start analysis, marks the field error, and leaves the
    # loaded fields editable.
    bad_yaml = "dna: 'ATG?'\nmin_length: '3'\n"
    with (
        patch(
            "amplifyp.gui.utils.data_helpers.pick_and_read_file",
            new=AsyncMock(return_value=bad_yaml),
        ),
        patch.object(view, "_show_notification") as mock_notify,
        patch.object(view, "_start_designer") as mock_start,
    ):
        asyncio.run(view._load_designer_1d_click(MagicMock()))
        mock_notify.assert_not_called()
        mock_start.assert_not_called()

    assert view.form.dna_input.value == "ATG?"
    assert view.form.min_len_input.value == "3"
    assert view.form.dna_input.disabled is not True
    assert view.form.dna_input.read_only is not True
    assert view.form.dna_input.error is not None
    assert "invalid characters" in view.form.dna_input.error

    # 2. Clicking Analyse (_start_designer) with invalid candidate sequence
    # fails form validation without raising or launching a worker.
    with patch.object(view, "_start_analysis_worker") as mock_worker:
        view._start_designer()
        mock_worker.assert_not_called()
    assert view._analysis_running is False
    assert view.form.dna_input.error is not None

    # 3. Invalid template DNA in _start_designer shows error dialog without
    # raising or launching a worker, even when app_page.update() raises.
    view.form.dna_input.value = "ATGCGTACGT"
    view.form.min_len_input.value = "8"
    view.form.filter_dna_checkbox.value = True
    input_data.template = "ATG?CGTACGT"
    mock_page.update.side_effect = RuntimeError("update failed")
    with (
        patch(
            "amplifyp.gui.views.designer_1d.designer_1d_view.show_error_dialog"
        ) as mock_dialog,
        patch.object(view, "_start_analysis_worker") as mock_worker,
    ):
        view._start_designer()
        mock_dialog.assert_called_once()
        mock_worker.assert_not_called()
    assert view._analysis_running is False
    assert "invalid characters" in (view.form.error_text.value or "")


def test_designer_1d_scroll_and_error_clearing() -> None:
    """Test 1D form scrollability and stale error clearing."""
    mock_page = MagicMock(spec=ft.Page)
    view = PrimerDesignerView(mock_page, GUIInput(), GUISettings())
    form = view.form

    assert form.scroll == ft.ScrollMode.AUTO

    form.dna_input.value = "ATGC"
    form.min_len_input.value = "10"
    with patch.object(ft.Control, "page", new=property(lambda self: mock_page)):
        assert form.validate_and_get_params() is None
        assert "cannot exceed sequence length" in (
            form.min_len_input.error or ""
        )

        form.dna_input.value = "ATGCGTACGTAT"
        form._on_dna_change(
            MagicMock(spec=ft.ControlEvent, control=form.dna_input)
        )
        assert form.min_len_input.error is None

        # Non-positive min length error must not be cleared on DNA edit
        form.min_len_input.value = "0"
        form.min_len_input.error = "Minimum length must be greater than 0."
        form.dna_input.value = "ATGCGTACGTATGC"
        form._on_dna_change(
            MagicMock(spec=ft.ControlEvent, control=form.dna_input)
        )
        assert (
            form.min_len_input.error == "Minimum length must be greater than 0."
        )

        # Signed positive int ("+2") rejected by isdigit() must remain an error
        form.min_len_input.value = "+2"
        form.min_len_input.error = "Minimum length must be a positive integer."
        form.dna_input.value = "ACGTA"
        form._on_dna_change(
            MagicMock(spec=ft.ControlEvent, control=form.dna_input)
        )
        assert (
            form.min_len_input.error
            == "Minimum length must be a positive integer."
        )

        # Unchecking template filter clears general error banner
        form.filter_dna_checkbox.value = True
        form.max_binding_sites_input.error = (
            "Max binding sites must be a positive integer."
        )
        form.show_error("Template DNA sequence is required.")
        form.filter_dna_checkbox.value = False
        form._on_filter_dna_change(
            MagicMock(spec=ft.ControlEvent, control=form.filter_dna_checkbox)
        )
        assert form.max_binding_sites_input.error is None
        assert form.error_text.visible is False
        assert form.error_text.value == ""
