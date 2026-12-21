# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""GUI Views for the Flet application."""

from amplifyp.gui.settings import GUISettings
from amplifyp.gui.user_data import GUIInput

from .about import AboutView
from .designer_1d import PrimerDesignerView
from .designer_2d import Designer2DView
from .dimer import DimerView
from .input import InputView
from .pcr import PCRView
from .settings import SettingsView

__all__ = [
    "AboutView",
    "Designer2DView",
    "DimerView",
    "GUIInput",
    "GUISettings",
    "InputView",
    "PCRView",
    "PrimerDesignerView",
    "SettingsView",
]
