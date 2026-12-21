# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""Designer2DTile expansion tile component for settings view."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import flet as ft

from amplifyp.gui.colours import GUIColours
from amplifyp.gui.settings import GUISettings
from amplifyp.gui.utils.gui_helpers import BorderedCheckbox


class Designer2DTile(ft.ExpansionTile):  # type: ignore[misc]
    """Expansion tile for Designer 2D settings."""

    def __init__(
        self,
        settings: GUISettings,
        settings_map: dict[str, Any],
        on_change_handler: Callable[[ft.ControlEvent], None],
        header_size: int,
    ) -> None:
        """Initialise the Designer2DTile."""
        self.settings = settings
        self.settings_map = settings_map
        self.on_change_handler = on_change_handler

        self.set_designer_2d_colour_scheme = ft.Dropdown(
            label="2D Results Grid colour map scheme",
            options=[
                ft.dropdown.Option("None"),
                ft.dropdown.Option("Cool-Warm"),
                ft.dropdown.Option("Traffic Light"),
                ft.dropdown.Option("Blue-Orange"),
                ft.dropdown.Option("Greyscale"),
            ],
            expand=True,
            on_select=self.on_change_handler,
            border=ft.OutlineInputBorder(
                side=ft.BorderSide(color=GUIColours.OUTLINE)
            ),
        )

        self.show_rev_fwd_checkbox = BorderedCheckbox(
            label="Show Reverse-Forward cross-dimer",
            value=self.settings.get("designer_2d_show_rev_fwd", True),
            on_change=self.on_change_handler,
        )
        self.show_rev_fwd_checkbox.expand = True

        self.show_tm_checkbox = BorderedCheckbox(
            label="Show melting temperature (Tm) on cards",
            value=self.settings.get("designer_2d_show_tm", True),
            on_change=self.on_change_handler,
        )
        self.show_tm_checkbox.expand = True

        self.show_pct_at_checkbox = BorderedCheckbox(
            label="Show % AT on cards",
            value=self.settings.get("designer_2d_show_pct_at", True),
            on_change=self.on_change_handler,
        )
        self.show_pct_at_checkbox.expand = True

        self.settings_map["designer_2d_colour_scheme"] = (
            self.set_designer_2d_colour_scheme
        )
        self.settings_map["designer_2d_show_rev_fwd"] = (
            self.show_rev_fwd_checkbox
        )
        self.settings_map["designer_2d_show_tm"] = self.show_tm_checkbox
        self.settings_map["designer_2d_show_pct_at"] = self.show_pct_at_checkbox

        super().__init__(
            title=ft.Text(
                "Designer 2D",
                weight=ft.FontWeight.BOLD,
                size=header_size,
            ),
            expanded_cross_axis_alignment=ft.CrossAxisAlignment.STRETCH,
            controls=[
                ft.Container(
                    content=ft.Column(
                        [
                            ft.Container(
                                content=ft.Column(
                                    [
                                        ft.Row(
                                            [
                                                self.set_designer_2d_colour_scheme,
                                                self.show_rev_fwd_checkbox,
                                            ],
                                            spacing=15,
                                        ),
                                        ft.Row(
                                            [
                                                self.show_tm_checkbox,
                                                self.show_pct_at_checkbox,
                                            ],
                                            spacing=15,
                                        ),
                                    ],
                                    spacing=15,
                                    horizontal_alignment=ft.CrossAxisAlignment.STRETCH,
                                ),
                                width=700,
                            ),
                        ],
                        spacing=15,
                        horizontal_alignment=ft.CrossAxisAlignment.CENTER,
                    ),
                    padding=ft.Padding(0, 20, 0, 10),
                )
            ],
        )

    @property
    def set_designer_2d_show_rev_fwd(self) -> BorderedCheckbox:
        """Get the show reverse-forward cross-dimer checkbox."""
        return self.show_rev_fwd_checkbox

    @property
    def set_designer_2d_show_tm(self) -> BorderedCheckbox:
        """Get the show melting temperature checkbox."""
        return self.show_tm_checkbox

    @property
    def set_designer_2d_show_pct_at(self) -> BorderedCheckbox:
        """Get the show % AT checkbox."""
        return self.show_pct_at_checkbox
