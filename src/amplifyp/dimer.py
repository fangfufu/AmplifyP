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

"""Primer dimer analysis module for AmplifyP."""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field

from .dna import Primer
from .settings import (
    GLOBAL_PRIMER_DIMER_SETTINGS,
    PrimerDimerSettings,
)


@dataclass(slots=True, frozen=True)
class DimerAlignment:
    """Formatted plain-text representation of a primer dimer alignment.

    Attributes:
        top_name_line: Optional label line for ``primer_2``.
        top_seq_line: Formatted 5'-to-3' sequence line for ``primer_2``.
        bonds_line: Indented base-pairing symbol line.
        bottom_seq_line: Formatted 3'-to-5' sequence line for ``primer_1``.
        bottom_name_line: Optional label line for ``primer_1``.
    """

    top_name_line: str
    top_seq_line: str
    bonds_line: str
    bottom_seq_line: str
    bottom_name_line: str

    def to_text(self) -> str:
        """Render the alignment as a single multi-line string."""
        lines = [
            line
            for line in (
                self.top_name_line,
                self.top_seq_line,
                self.bonds_line,
                self.bottom_seq_line,
                self.bottom_name_line,
            )
            if line
        ]
        return "\n".join(lines)


@dataclass(slots=True, frozen=True)
class PrimerDimer:
    """Represents a primer dimer.

    Attributes:
        primer_1 (Primer): The first primer.
        primer_2 (Primer): The second primer.
        quality (float): The calculated dimer quality score.
        overlap (int): The length of the overlap region.
        p1_pos (int): Starting position of ``primer_1``'s 3' end relative to
            ``primer_2``'s 5' end (0-indexed). Negative values indicate that
            ``primer_1``'s 3' end overhangs to the left of ``primer_2``'s 5'
            end while ``primer_2``'s 3' end is annealed internally inside
            ``primer_1``.
        settings (PrimerDimerSettings): Settings used for calculating primer
            dimer scores.
    """

    primer_1: Primer
    primer_2: Primer
    quality: float
    overlap: int
    p1_pos: int
    settings: PrimerDimerSettings = field(
        default_factory=lambda: GLOBAL_PRIMER_DIMER_SETTINGS
    )

    @property
    def binding_strength_str(self) -> str:
        """The binding strength of each base-pair as a string."""
        seq1 = self.primer_1.seq_upper
        seq2 = self.primer_2.seq_upper
        n1 = len(self.primer_1)
        weights = self.settings.weights
        threshold = self.settings.symbol_threshold
        p1_last = n1 - 1 - max(0, -self.p1_pos)
        p2_start = max(0, self.p1_pos)

        bonds: list[str] = []
        if seq1.isascii() and seq2.isascii():
            lut = weights.ascii_lut
            b1 = seq1.encode("ascii")
            b2 = seq2.encode("ascii")
            for offset in range(self.overlap):
                score = lut[b1[p1_last - offset]][b2[p2_start + offset]]
                if score < 0:
                    symbol = " "
                elif score < threshold:
                    symbol = ":"
                else:
                    symbol = "|"
                bonds.append(symbol)
            return "".join(bonds)

        for offset in range(self.overlap):
            c1 = seq1[p1_last - offset]
            c2 = seq2[p2_start + offset]
            try:
                score = weights[c1, c2]
            except KeyError:
                score = 0.0

            if score < 0:
                symbol = " "
            elif score < threshold:
                symbol = ":"
            else:
                symbol = "|"
            bonds.append(symbol)
        return "".join(bonds)

    @property
    def is_self_dimer(self) -> bool:
        """Return True if this dimer is formed by two identical primers."""
        return (
            self.primer_1.name == self.primer_2.name
            and self.primer_1.seq_upper == self.primer_2.seq_upper
        )

    def format_alignment(
        self, separator: str = " ", include_names: bool = False
    ) -> DimerAlignment:
        """Format the antiparallel dimer alignment for display.

        Args:
            separator: Separator placed between 5'/3' markers and sequences.
                Must be ``" "`` or ``"-"``.
            include_names: Whether to populate ``top_name_line`` and
                ``bottom_name_line``.

        Returns:
            DimerAlignment containing the aligned lines.

        Raises:
            ValueError: If ``separator`` is not ``" "`` or ``"-"``.
        """
        if separator not in (" ", "-"):
            raise ValueError("separator must be ' ' or '-'")
        sep = separator
        seq1 = self.primer_1.seq
        seq2 = self.primer_2.seq
        top_indent = max(0, -self.p1_pos)
        bottom_indent = max(0, self.p1_pos)

        top_name_line = (
            f"{' ' * top_indent}{self.primer_2.name}" if include_names else ""
        )
        top_seq_line = f"{' ' * top_indent}5'{sep}{seq2}{sep}3'"
        bonds_line = (
            f"{' ' * (3 + abs(self.p1_pos))}{self.binding_strength_str}"
        )
        bottom_seq_line = f"{' ' * bottom_indent}3'{sep}{seq1[::-1]}{sep}5'"
        p1_pad = max(0, bottom_indent + len(seq1) + 5 - len(self.primer_1.name))
        bottom_name_line = (
            f"{' ' * p1_pad}{self.primer_1.name}" if include_names else ""
        )
        return DimerAlignment(
            top_name_line=top_name_line,
            top_seq_line=top_seq_line,
            bonds_line=bonds_line,
            bottom_seq_line=bottom_seq_line,
            bottom_name_line=bottom_name_line,
        )


class PrimerDimerGenerator:
    """Generates and analyses primer dimers directly from primers."""

    def __init__(
        self, settings: PrimerDimerSettings = GLOBAL_PRIMER_DIMER_SETTINGS
    ):
        """Initialise the PrimerDimerGenerator.

        Args:
            settings (PrimerDimerSettings): Settings to use for dimer
                generation.
        """
        self.settings = settings
        self.primers: list[Primer] = []
        self.primer_dimers: list[PrimerDimer] = []
        self._analysed: bool = False

    def add_primer(self, primer: Primer) -> None:
        """Add a primer to the generator.

        Args:
            primer (Primer): The primer to add.
        """
        self.primers.append(primer)
        self._analysed = False

    def remove_primer(self, primer: Primer) -> None:
        """Remove a primer from the generator.

        Args:
            primer (Primer): The primer to remove.
        """
        self.primers.remove(primer)
        self._analysed = False

    def clear(self) -> None:
        """Clear all primers and results from the generator."""
        self.primers.clear()
        self.primer_dimers.clear()
        self._analysed = False

    @property
    def analysed(self) -> bool:
        """Return whether the primers have been analysed."""
        return self._analysed

    def generate_primer_dimer(
        self, p1: Primer, p2: Primer, reorder: bool = True
    ) -> PrimerDimer:
        """Calculate the dimer potential (quality) between two primers.

        The algorithm mimics the Amplify4 implementation. It evaluates all
        3'-extendable antiparallel overlaps between ``p1`` and ``p2`` (both
        mutual 3'-to-3' overlaps and internal alignments of the shorter primer
        inside the longer primer).

        Args:
            p1 (Primer): The first primer.
            p2 (Primer): The second primer.
            reorder (bool, optional): If True, reorders primers so the shorter
                primer is ``primer_1`` (non-negative ``p1_pos``) and evaluates
                reverse orientation for equal-length distinct primers.
                Defaults to True.

        Returns:
            PrimerDimer: The best dimer alignment found.
        """
        return generate_primer_dimer(
            p1, p2, settings=self.settings, reorder=reorder
        )

    def analyse_primers(self) -> None:
        """Analyse all pairs of primers for primer dimers.

        This method iterates through all unique pairs of primers added to the
        generator, calculates their dimer potential, and stores those that
        meet the specified quality and overlap thresholds.
        """
        self.primer_dimers.clear()

        primer_props = [(p, len(p), p.seq_upper) for p in self.primers]
        memo: dict[tuple[str, str], tuple[float, int, int]] = {}

        threshold = self.settings.threshold
        min_overlap = self.settings.min_overlap

        for (p1, l1, seq1), (
            p2,
            l2,
            seq2,
        ) in itertools.combinations_with_replacement(primer_props, 2):
            if l1 <= l2:
                short_p, long_p, n1, n2 = p1, p2, l1, l2
                s1, s2 = seq1, seq2
            else:
                short_p, long_p, n1, n2 = p2, p1, l2, l1
                s1, s2 = seq2, seq1

            memo_key = (s1, s2)
            if memo_key in memo:
                best_quality, best_pos, overlap_len = memo[memo_key]
            else:
                best_quality, best_pos, overlap_len = calculate_dimer_stats(
                    s1, s2, n1, n2, settings=self.settings
                )
                if n1 == n2 and s1 != s2:
                    rev_quality, rev_pos, rev_overlap = calculate_dimer_stats(
                        s2, s1, n2, n1, settings=self.settings
                    )
                    if rev_quality > best_quality:
                        short_p, long_p = long_p, short_p
                        best_quality, best_pos, overlap_len = (
                            rev_quality,
                            rev_pos,
                            rev_overlap,
                        )
                memo[memo_key] = (best_quality, best_pos, overlap_len)

            if best_quality > threshold and overlap_len > min_overlap:
                res = PrimerDimer(
                    primer_1=short_p,
                    primer_2=long_p,
                    overlap=overlap_len,
                    quality=best_quality,
                    p1_pos=best_pos,
                    settings=self.settings,
                )
                self.primer_dimers.append(res)

        self.primer_dimers.sort(key=lambda x: x.quality, reverse=True)
        self._analysed = True


def calculate_dimer_stats(
    s1: str,
    s2: str,
    n1: int,
    n2: int,
    settings: PrimerDimerSettings = GLOBAL_PRIMER_DIMER_SETTINGS,
) -> tuple[float, int, int]:
    """Calculate the best 3'-extendable dimer alignment statistics.

    Evaluates all antiparallel alignments where at least one primer's 3' end
    is base-paired against the partner primer: both mutual 3'-to-3' overlaps
    and internal alignments of the shorter primer inside the longer primer.
    When ``n1 > n2 > 0``, ``left_end`` starts at ``n2 - n1 < 0``, representing
    alignments where ``s1``'s 3' end overhangs to the left of ``s2``'s 5' end
    while ``s2``'s 3' end is annealed internally against ``s1``.

    Args:
        s1 (str): First sequence.
        s2 (str): Second sequence.
        n1 (int): Length of first sequence.
        n2 (int): Length of second sequence.
        settings (PrimerDimerSettings): Settings to use.

    Returns:
        tuple[float, int, int]: Best quality score, best position (may be
            negative when ``n1 > n2``), and overlap length.
    """
    best_quality: float = float("-inf")
    best_pos: int = 0
    weights = settings.weights
    start_pos = min(0, n2 - n1) if n2 > 0 else 0

    if s1.isascii() and s2.isascii() and n1 <= len(s1) and n2 <= len(s2):
        lut = weights.ascii_lut
        b1_rev = s1[:n1].encode("ascii")[::-1]
        b2 = s2[:n2].encode("ascii")
        for left_end in range(start_pos, 0):
            q = 0.0
            for c1_b, c2_b in zip(
                b1_rev[-left_end : -left_end + n2], b2, strict=False
            ):
                q += lut[c1_b][c2_b]
            if q >= best_quality:
                best_quality = q
                best_pos = left_end
        for left_end in range(n2):
            q = 0.0
            for c1_b, c2_b in zip(
                b1_rev, b2[left_end : left_end + n1], strict=False
            ):
                q += lut[c1_b][c2_b]
            if q >= best_quality:
                best_quality = q
                best_pos = left_end
    else:
        for left_end in range(start_pos, n2):
            q = 0.0
            p1_rev_start = max(0, -left_end)
            p2_start = max(0, left_end)
            current_overlap = min(n1 - p1_rev_start, n2 - p2_start)
            p1_last = n1 - 1 - p1_rev_start

            for offset in range(current_overlap):
                c1 = s1[p1_last - offset]
                c2 = s2[p2_start + offset]
                try:
                    q += weights[c1, c2]
                except KeyError:
                    pass

            if q >= best_quality:
                best_quality = q
                best_pos = left_end

    overlap_len = min(n1 - max(0, -best_pos), n2 - max(0, best_pos))
    return best_quality, best_pos, overlap_len


def generate_primer_dimer(
    p1: Primer,
    p2: Primer,
    settings: PrimerDimerSettings = GLOBAL_PRIMER_DIMER_SETTINGS,
    reorder: bool = True,
) -> PrimerDimer:
    """Calculate the dimer potential (quality) between two primers.

    The algorithm mimics the Amplify4 implementation. It evaluates all
    3'-extendable antiparallel overlaps between ``p1`` and ``p2`` (both mutual
    3'-to-3' overlaps and internal alignments of the shorter primer inside the
    longer primer).

    Args:
        p1 (Primer): The first primer.
        p2 (Primer): The second primer.
        settings (PrimerDimerSettings): Settings to use.
        reorder (bool, optional): If True, reorders primers so the shorter
            primer is ``primer_1`` (non-negative ``p1_pos``) and evaluates
            reverse orientation for equal-length distinct primers. Defaults
            to True.

    Returns:
        PrimerDimer: The best dimer alignment found.
    """
    if reorder:
        if len(p1) <= len(p2):
            short_p, long_p = p1, p2
        else:
            short_p, long_p = p2, p1

        n1 = len(short_p)
        n2 = len(long_p)

        seq1 = short_p.seq_upper
        seq2 = long_p.seq_upper

        best_quality, best_pos, overlap_len = calculate_dimer_stats(
            seq1, seq2, n1, n2, settings=settings
        )

        if n1 == n2 and p1 != p2:
            rev_quality, rev_pos, rev_overlap = calculate_dimer_stats(
                seq2, seq1, n2, n1, settings=settings
            )
            if rev_quality > best_quality:
                short_p, long_p = long_p, short_p
                best_quality, best_pos, overlap_len = (
                    rev_quality,
                    rev_pos,
                    rev_overlap,
                )

        return PrimerDimer(
            primer_1=short_p,
            primer_2=long_p,
            overlap=overlap_len,
            quality=best_quality,
            p1_pos=best_pos,
            settings=settings,
        )

    n1 = len(p1)
    n2 = len(p2)
    seq1 = p1.seq_upper
    seq2 = p2.seq_upper

    best_quality, best_pos, overlap_len = calculate_dimer_stats(
        seq1, seq2, n1, n2, settings=settings
    )

    return PrimerDimer(
        primer_1=p1,
        primer_2=p2,
        overlap=overlap_len,
        quality=best_quality,
        p1_pos=best_pos,
        settings=settings,
    )
