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

"""Clipboard interaction helpers for DNA primers input."""

from __future__ import annotations

import logging
from typing import Any

import flet as ft

from amplifyp.io import parse_primer_clipboard_text

from .validation import should_auto_activate_primer

logger = logging.getLogger(__name__)

__all__ = [
    "copy_primers_click",
    "parse_primer_clipboard_text",
    "paste_primers_click",
]


async def copy_primers_click(primer_input: Any, _e: ft.Event | None) -> None:
    """Copy selected or focused primers to clipboard in TSV format."""
    primers = primer_input.input_data.primers
    selected_primers = (
        [
            primers[i]
            for i in sorted(primer_input.selected_indices)
            if 0 <= i < len(primers)
        ]
        if primer_input.selected_indices
        else []
    )

    # Fallback to focused primer if no selected rows
    if not selected_primers and primer_input.focused_primer_index is not None:
        if 0 <= primer_input.focused_primer_index < len(primers):
            selected_primers = [primers[primer_input.focused_primer_index]]

    if not selected_primers:
        primer_input._show_notification(
            "No primers highlighted or focused to copy."
        )
        return

    lines = []
    for p in selected_primers:
        name = str(p.get("name", "")).strip()
        seq = str(p.get("seq", "")).strip()
        lines.append(f"{name}\t{seq}")

    tsv_text = "\n".join(lines)
    await ft.Clipboard().set(tsv_text)
    primer_input._show_notification(
        f"Copied {len(selected_primers)} primer(s) to clipboard."
    )


async def paste_primers_click(primer_input: Any, _e: ft.Event | None) -> None:
    """Paste primers from clipboard starting at focused index or end."""
    try:
        clipboard_text = await ft.Clipboard().get()
    except Exception as ex:
        logger.warning("Failed to access clipboard: %s", ex)
        primer_input._show_notification(
            "Unable to read clipboard. Try pasting directly into a "
            "primer field using Ctrl+V."
        )
        return
    if not clipboard_text:
        primer_input._show_notification("Clipboard is empty.")
        return

    parsed = parse_primer_clipboard_text(clipboard_text)
    if not parsed:
        primer_input._show_notification("No valid primers found in clipboard.")
        return

    primers = primer_input.input_data.primers
    valid_selected = {
        i for i in primer_input.selected_indices if 0 <= i < len(primers)
    }
    if valid_selected:
        insert_idx = max(valid_selected) + 1
    else:
        insert_idx = len(primers)

    # Replace single empty row
    if (
        len(primers) == 1
        and not primers[0].get("name")
        and not primers[0].get("seq")
    ):
        primers.clear()
        insert_idx = 0

    auto_activate = primer_input.settings.get(
        "auto_activate_new_valid_primer", True
    )
    for i, new_p in enumerate(parsed):
        new_p["active"] = auto_activate and should_auto_activate_primer(
            str(new_p.get("name") or ""), str(new_p.get("seq") or "")
        )
        primers.insert(insert_idx + i, new_p)

    primer_input.selected_indices = set(
        range(insert_idx, insert_idx + len(parsed))
    )
    primer_input.focused_primer_index = insert_idx

    primer_input.sync_to_state(rebuild_if_needed=True, skip_extract=True)
    if primer_input.on_change_handler is not None:
        primer_input.on_change_handler(None)

    primer_input._show_notification(f"Pasted {len(parsed)} primer(s).")
