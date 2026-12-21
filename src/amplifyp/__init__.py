# Copyright (C) 2026 AmplifyP Contributors
# SPDX-License-Identifier: LicenseRef-MITNC-1.0

"""AmplifyP - A Python package for simulating DNA amplification (PCR).

This package provides tools to simulate Polymerase Chain Reaction (PCR)
experiments. It includes classes for handling DNA sequences, primers,
replication configurations, and calculating binding statistics such as
primability and stability.
"""

__version__ = "1.34.1"

from .amplicon import Amplicon
from .dna import DNA, DNAType, Primer
from .pcr import PCR

__all__ = [
    "DNA",
    "PCR",
    "Amplicon",
    "DNAType",
    "Primer",
    "__version__",
]
