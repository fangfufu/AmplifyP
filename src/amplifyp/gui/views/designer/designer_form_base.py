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

"""Base form component and input validation for primer designer views."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import flet as ft

from amplifyp.gui.colours import GUIColours
from amplifyp.gui.settings import GUISettings
from amplifyp.gui.utils.gui_helpers import BorderedCheckbox


def create_field_container(
    label_text: str,
    field: ft.Control,
    expand: bool | int | None = True,
    width: int | None = None,
) -> ft.Column:
    """Create a column with a fixed header label above an input control.

    Args:
        label_text: Text displayed above the control.
        field: Input control (e.g. TextField).
        expand: Expand property for the container. Defaults to True.
        width: Optional fixed width in pixels.

    Returns:
        Flet Column containing label and input field.
    """
    return ft.Column(
        [
            ft.Text(
                label_text,
                size=12,
                weight=ft.FontWeight.W_500,
                color=GUIColours.TEXT_ON_SURFACE,
            ),
            field,
        ],
        spacing=2,
        expand=expand,
        width=width,
    )


class BaseDesignerForm(ft.Column):  # type: ignore[misc]
    """Base form providing standard designer controls and validation."""

    def __init__(
        self,
        settings: GUISettings,
        on_submit_callback: Callable[[], Any],
        on_clear_error_callback: Callable[[Any], None] | None = None,
        on_save_callback: Callable[[ft.ControlEvent], Any] | None = None,
        on_load_callback: Callable[[ft.ControlEvent], Any] | None = None,
        on_clear_all_callback: Callable[[ft.ControlEvent], Any] | None = None,
        spacing: int = 8,
    ) -> None:
        """Initialise BaseDesignerForm.

        Args:
            settings: GUI settings object.
            on_submit_callback: Callback when user submits or analyses.
            on_clear_error_callback: Callback when input changes.
            on_save_callback: Callback for save button.
            on_load_callback: Callback for load button.
            on_clear_all_callback: Callback for clear all button.
            spacing: Vertical spacing between form rows.
        """
        super().__init__(spacing=spacing, scroll=ft.ScrollMode.AUTO)
        self.settings = settings
        self.on_submit_callback = on_submit_callback
        self.on_clear_error_callback = on_clear_error_callback

        # Action buttons
        self.save_button = ft.FilledTonalButton(
            "Save",
            icon=ft.Icons.SAVE,
            tooltip="Save parameters to YAML",
            on_click=on_save_callback,
            height=32,
        )
        self.load_button = ft.FilledTonalButton(
            "Load",
            icon=ft.Icons.UPLOAD_FILE,
            tooltip="Load parameters from YAML",
            on_click=on_load_callback,
            height=32,
        )
        self.clear_all_button = ft.FilledTonalButton(
            "Clear All",
            icon=ft.Icons.CLEAR_ALL,
            tooltip="Clear all parameters and results",
            on_click=on_clear_all_callback,
            height=32,
        )

        # Common filter inputs
        self.max_quality_input = ft.TextField(
            hint_text="Unconstrained if empty",
            value="",
            expand=True,
            border=ft.OutlineInputBorder(
                side=ft.BorderSide(color=GUIColours.OUTLINE)
            ),
            on_submit=self._on_submit_event,
            on_change=self._clear_field_error,
        )
        self.max_overlap_input = ft.TextField(
            hint_text="Unconstrained if empty",
            value="",
            expand=True,
            border=ft.OutlineInputBorder(
                side=ft.BorderSide(color=GUIColours.OUTLINE)
            ),
            on_submit=self._on_submit_event,
            on_change=self._clear_field_error,
        )

        # Analyse button & error text
        self.analyse_button = ft.FilledButton(
            "Analyse",
            icon=ft.Icons.PLAY_ARROW,
            tooltip="Run Primer Truncation Analysis",
            on_click=self._on_submit_event,
        )
        self.error_text = ft.Text(
            "", color=GUIColours.ERROR_RED, visible=False, size=12
        )

        # Check against template filter (common to 1D and 2D forms)
        self.filter_dna_checkbox = BorderedCheckbox(
            label="Check against template",
            value=False,
            on_change=self._on_filter_dna_change,
        )

    def _build_header_container(self, title: str) -> ft.Container:
        """Build standard form header row with title and action buttons.

        Args:
            title: Header title text.

        Returns:
            Flet Container with title and action buttons.
        """
        return ft.Container(
            content=ft.Row(
                [
                    ft.Text(
                        title,
                        weight=ft.FontWeight.BOLD,
                        size=self.settings.get("font_size_subheader", 16),
                    ),
                    ft.Row(
                        [
                            self.load_button,
                            self.save_button,
                            self.clear_all_button,
                        ],
                        spacing=4,
                        tight=True,
                    ),
                ],
                alignment=ft.MainAxisAlignment.SPACE_BETWEEN,
                vertical_alignment=ft.CrossAxisAlignment.CENTER,
            ),
            margin=ft.Margin.only(bottom=6),
        )

    def _build_filter_row(
        self,
        extra_controls: list[ft.Control] | None = None,
        include_analyse_button: bool = True,
    ) -> ft.Row:
        """Build the standard bottom filter row with filter controls.

        Args:
            extra_controls: Optional additional controls to prepend or append.
            include_analyse_button: Whether to include the Analyse button.

        Returns:
            Flet Row containing filter controls.
        """
        row_controls: list[ft.Control] = []
        if extra_controls:
            row_controls.extend(extra_controls)

        row_controls.extend(
            [
                create_field_container(
                    "Max Quality", self.max_quality_input, expand=True
                ),
                create_field_container(
                    "Max Overlap (bp)", self.max_overlap_input, expand=True
                ),
            ]
        )
        if include_analyse_button:
            row_controls.append(
                ft.Container(
                    content=self.analyse_button,
                    margin=ft.Margin.only(top=18, left=8),
                )
            )

        return ft.Row(
            row_controls,
            alignment=ft.MainAxisAlignment.START,
            vertical_alignment=ft.CrossAxisAlignment.START,
            spacing=8,
        )

    def _build_analyse_row(
        self,
        max_label: str,
        max_input: ft.TextField,
    ) -> ft.Row:
        """Build the bottom row: filter checkbox, max-value field, Analyse.

        Args:
            max_label: Label for the max-value input field.
            max_input: The max-value TextField control.

        Returns:
            Flet Row containing the filter checkbox, max field and Analyse
            button.
        """
        return ft.Row(
            [
                ft.Container(
                    content=self.filter_dna_checkbox,
                    alignment=ft.Alignment(-1, 0),
                    expand=True,
                    height=48,
                    margin=ft.Margin.only(top=19),
                ),
                create_field_container(max_label, max_input, expand=True),
                ft.Container(
                    content=self.analyse_button,
                    alignment=ft.Alignment(1, 0),
                    height=48,
                    margin=ft.Margin.only(top=19, left=16),
                ),
            ],
            spacing=8,
            vertical_alignment=ft.CrossAxisAlignment.START,
        )

    def _on_submit_event(self, e: Any) -> None:
        """Handle submit/click events from form controls."""
        self.on_submit_callback()

    def _update_page(self) -> None:
        """Safely push pending form changes to the attached Flet page."""
        try:
            if self.page:
                self.page.update()
        except RuntimeError:
            pass

    def _clear_field_error(self, e: Any) -> None:
        """Clear error highlight when user edits an input field."""
        ctrl = getattr(e, "control", None)
        if isinstance(ctrl, ft.TextField) and ctrl.error:
            ctrl.error = None
            self._update_page()
        if self.on_clear_error_callback:
            self.on_clear_error_callback(e)

    def clear_error_text(self) -> None:
        """Hide and clear the general form error banner."""
        self.error_text.visible = False
        self.error_text.value = ""

    def _clear_stale_min_len_error(
        self,
        cleaned_seq: str,
        min_len_input: ft.TextField,
        *,
        digits_only: bool = False,
    ) -> bool:
        """Clear min-length error when updated DNA covers the entered length.

        Args:
            cleaned_seq: Cleaned candidate primer sequence.
            min_len_input: Corresponding minimum-length TextField.
            digits_only: Whether to require ``isdigit()`` like the 1D form.

        Returns:
            True if an existing min-length error was cleared.
        """
        if not min_len_input.error:
            return False
        raw_min = (min_len_input.value or "").strip()
        if digits_only and not raw_min.isdigit():
            return False
        try:
            min_len = int(raw_min)
        except ValueError:
            return False
        if 0 < min_len <= len(cleaned_seq):
            min_len_input.error = None
            return True
        return False

    def _handle_filter_dna_change(
        self, e: ft.ControlEvent, max_input: ft.TextField
    ) -> None:
        """Toggle template max-count field and clear stale template errors.

        Args:
            e: Control change event from ``filter_dna_checkbox``.
            max_input: Template filter TextField paired with the checkbox.
        """
        is_checked = bool(self.filter_dna_checkbox.value)
        max_input.disabled = not is_checked
        if not is_checked:
            max_input.error = None
            self.clear_error_text()
        self._update_page()
        self._clear_field_error(e)

    def _on_filter_dna_change(self, e: ft.ControlEvent) -> None:
        """Handle the check-against-template toggle.

        Subclasses override this to enable/disable their max-value input
        field when the filter is toggled.
        """

    def clear_errors(self) -> None:
        """Clear all field error indicators and general error message."""
        self.max_quality_input.error = None
        self.max_overlap_input.error = None
        self.clear_error_text()

    def update_colours(self, *extra_fields: ft.TextField) -> None:
        """Refresh form borders, field labels, and error colour from theme."""
        input_border = ft.OutlineInputBorder(
            side=ft.BorderSide(color=GUIColours.OUTLINE)
        )
        for field in (
            self.max_quality_input,
            self.max_overlap_input,
            *extra_fields,
        ):
            field.border = input_border
        self.filter_dna_checkbox.border = ft.Border.all(1, GUIColours.OUTLINE)
        self.error_text.color = GUIColours.ERROR_RED

        def _refresh_labels(ctrl: ft.Control) -> None:
            if isinstance(ctrl, ft.Column) and len(ctrl.controls) == 2:
                label = ctrl.controls[0]
                field = ctrl.controls[1]
                if isinstance(label, ft.Text) and isinstance(
                    field, ft.TextField
                ):
                    label.color = GUIColours.TEXT_ON_SURFACE
                    return
            children = getattr(ctrl, "controls", None)
            if isinstance(children, list):
                for child in children:
                    _refresh_labels(child)
            content = getattr(ctrl, "content", None)
            if isinstance(content, ft.Control):
                _refresh_labels(content)

        for child in self.controls:
            _refresh_labels(child)

    def show_field_error(self, field: ft.TextField, message: str) -> None:
        """Set error text on a specific input field.

        Args:
            field: The target TextField control.
            message: The error message to display.
        """
        field.error = message
        try:
            if self.page:
                self.page.update()
        except RuntimeError:
            pass

    def show_error(self, message: str) -> None:
        """Display general validation or execution error message.

        Args:
            message: The error message to display.
        """
        self.error_text.value = message
        self.error_text.visible = True

    @property
    def check_template_checkbox(self) -> BorderedCheckbox | ft.Checkbox:
        """Get the check against template checkbox control."""
        return self.filter_dna_checkbox

    @property
    def check_dna_checkbox(self) -> BorderedCheckbox | ft.Checkbox:
        """Get the check against template checkbox control."""
        return self.filter_dna_checkbox

    def validate_max_quality(
        self, int_only: bool = False
    ) -> tuple[float | None, bool]:
        """Validate max quality input field.

        Args:
            int_only: Whether quality value must be an integer. Defaults to
                False.

        Returns:
            Tuple of (quality_value_or_none, is_valid).
        """
        raw = (self.max_quality_input.value or "").strip()
        if not raw:
            return None, True
        if int_only:
            try:
                int_val = int(raw)
                if int_val < 0:
                    self.show_field_error(
                        self.max_quality_input,
                        "Max Quality must be a non-negative integer.",
                    )
                    return None, False
                return float(int_val), True
            except ValueError:
                self.show_field_error(
                    self.max_quality_input,
                    "Max Quality must be an integer.",
                )
                return None, False
        try:
            val = float(raw)
            if val < 0:
                self.show_field_error(
                    self.max_quality_input,
                    "Max Quality must be non-negative.",
                )
                return None, False
            return val, True
        except ValueError:
            self.show_field_error(
                self.max_quality_input,
                "Max Quality must be an integer.",
            )
            return None, False

    def validate_max_overlap(self) -> tuple[int | None, bool]:
        """Validate max overlap input field.

        Returns:
            Tuple of (overlap_value_or_none, is_valid).
        """
        raw = (self.max_overlap_input.value or "").strip()
        if not raw:
            return None, True
        try:
            val = int(raw)
            if val < 0:
                self.show_field_error(
                    self.max_overlap_input,
                    "Max Overlap must be non-negative.",
                )
                return None, False
            return val, True
        except ValueError:
            self.show_field_error(
                self.max_overlap_input,
                "Max Overlap must be a non-negative integer.",
            )
            return None, False
