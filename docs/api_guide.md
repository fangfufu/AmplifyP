# AmplifyP Python API Guide

This guide is for bioinformaticians, developers, and researchers who want to use
**AmplifyP** programmatically as a Python library.

The `amplifyp` library provides a fully typed (`py.typed`), high-performance API
to run Polymerase Chain Reaction (PCR) simulations, analyse potential primer
dimer risks, design primers via terminal truncation, and compute thermodynamic
melting properties of DNA. Core library modules do not import or require the
Flet GUI. For the underlying mathematical formulations, weight matrices, and
biophysical assumptions, see the [Core Algorithms Guide](algorithms.md); for
internal data structures, caching, and optimisation details, see the
[Algorithms Implementation Guide](algorithms_implementation.md).

## Installation

AmplifyP requires **Python 3.12** or higher. Install it from PyPI using `pip`:

```bash
pip install amplifyp
```

The most common entry points (`DNA`, `Primer`, `DNAType`, `PCR`, `Amplicon`, and
`__version__`) are also re-exported directly from the top-level `amplifyp`
package.

## 1. Defining DNA and Primers

The core of the library revolves around the `DNA` and `Primer` classes located
in `amplifyp.dna`.

### The `DNA` Class

The `DNA` class represents a template sequence. It supports linear and circular
topologies (`DNAType`), strand orientations (`DNADirection`), case-preserving
storage (`seq` vs cached uppercase `seq_upper`), slicing, concatenation (`+`),
transforms (`complement()`, `reverse()`, `reverse_complement()`, `lower()`,
`upper()`), and base composition counts/ratios (`count_at()`, `count_cg()`,
`ratio_at()`, `ratio_cg()`, which include `W` for A/T and `S` for C/G).

```python
from amplifyp.dna import DNA, DNADirection, DNAType

# Define a linear DNA template
template_seq = "CATGATGAAATAACATAAGGTGGTCCCGTCGAAAGCCGAAGCGCAGAGCT"
linear_template = DNA(template_seq, DNAType.LINEAR, name="MyLinearTemplate")

# Define a circular DNA template (e.g. plasmids)
circular_template = DNA(template_seq, DNAType.CIRCULAR, name="MyPlasmid")

# Basic properties and transforms
print(f"Name: {linear_template.name}")
print(f"Sequence Length: {len(linear_template)} bp")
print(f"Topology: {linear_template.type.name}")  # LINEAR or CIRCULAR
print(f"GC content: {linear_template.ratio_cg():.1%}")
rev_comp = linear_template.reverse_complement()
print(f"Direction preserved: {rev_comp.direction == DNADirection.FWD}")
```

### The `Primer` Class

The `Primer` class inherits from `DNA`, enforces `DNAType.PRIMER` and a
direction of 5' to 3' (`DNADirection.FWD`), and supports all 15 standard IUPAC
nucleotide codes (`Nucleotides.PRIMER`, excluding the gap character `"-"`).

```python
from amplifyp.dna import Primer

# Define primers (can include ambiguous codes like R, Y, M, S, W, K, V, H, D, B, N)
fwd_primer = Primer("CGACTGGGCAAAGGAAATCC", name="Fwd1701")
deg_primer = Primer("CGACTGGGYAAAGGAMATCC", name="DegeneratePrimer")

# Calculate redundancy fold (how many unique oligonucleotides are represented)
print(f"Redundancy fold: {deg_primer.redundancy_fold}")
# Count degenerate/redundant bases
print(f"Redundant base count: {deg_primer.redundant_base_count}")
```

`amplifyp.dna` also provides sequence formatting helpers, truncation generation,
and padded slicing:

- `clean_sequence(seq)` removes escaped (`\n`, `\r`, `\t`) and standard
  whitespace while preserving case.
- `format_sequence(seq, wrap_length=80)` cleans whitespace and inserts line
  breaks every `wrap_length` bases (`wrap_length <= 0` returns a single
  unwrapped line).
- `dna.padded_slice(start, length)` returns a `length`-base window from a linear
  or circular `DNA` template, wrapping circular templates modulo length or
  padding out-of-range linear positions with `"-"` (`Nucleotides.GAP`).
- `dna.generate_truncations(min_length, direction=None)` generates uppercase
  sequence strings truncated from the 3' end (`DNADirection.FWD`) or 5' end
  (`DNADirection.REV`) down to `min_length`.

## 2. PCR Simulation Engine

The `PCR` class in `amplifyp.pcr` orchestrates the simulation. It manages
primers (`add_primer()`, `add_primers()`, `remove_primer()`, `primers`,
`len(pcr)`, and `primer in pcr`), creates and exposes per-primer configurations
via `get_repliconf(primer)`, runs the origin-matching algorithm against the
template, and predicts potential amplicons. Adding or removing a primer clears
any previously predicted `amplicons`.

```python
from amplifyp.dna import DNA, DNAType, Primer
from amplifyp.pcr import PCR

# 1. Define your DNA template and primers.
#    The template contains the forward primer at its 5' end and the reverse
#    complement of the reverse primer downstream, so the reaction predicts a
#    single 92 bp amplicon.
template = DNA(
    "CGACTGGGCAAAGGAAATCC"
    "ATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGC"
    "CCCAAATTTGTGATACCCAC",  # reverse complement of "GTGGGTATCACAAATTTGGG"
    DNAType.LINEAR,
    name="TestTemplate",
)

primer_fwd = Primer("CGACTGGGCAAAGGAAATCC", name="1701")
primer_rev = Primer("GTGGGTATCACAAATTTGGG", name="10290")

# 2. Initialise the PCR simulation
pcr = PCR(template)

# 3. Add primers to the reaction (or use pcr.add_primers([...]))
pcr.add_primer(primer_fwd)
pcr.add_primer(primer_rev)

# 4. Predict amplicons (returns the count of predicted products)
num_amplicons = pcr.predict_amplicons()
print(f"Predicted {num_amplicons} amplicon(s).")

# 5. Access and print the amplicons
for amp in pcr.amplicons:
    print(f"Product Sequence: {amp.product.seq}")
    print(f"Product Length: {len(amp.product)} bp")
    print(f"Forward Primer: {amp.fwd_origin.name}")
    print(f"Reverse Primer: {amp.rev_origin.name}")
    print(f"Quality Score (Q): {amp.q_score:.2f} ({amp.q_score_report_str()})")
    # amp.start / amp.end are DirIdx positions on the template. Primability and
    # stability are cached scores in the range 0.0-1.0 (None if not yet
    # computed).
    if amp.start.primability is not None:
        print(
            f"Primability/Stability (Forward): {amp.start.primability:.2f} / "
            f"{amp.start.stability:.2f}"
        )
    if amp.end.primability is not None:
        print(
            f"Primability/Stability (Reverse): {amp.end.primability:.2f} / "
            f"{amp.end.stability:.2f}"
        )
    # amp.start.index .. amp.end.index spans the inter-primer template slice
    # template.seq[amp.start.index : amp.end.index].
    print(f"Inter-primer template span: {amp.start.index} .. {amp.end.index}")

# 6. Collect unique forward and reverse PrimerBinding sites
fwd_bindings, rev_bindings = pcr.collect_primer_bindings()
```

`PCR.collect_primer_bindings(amplicons=None)` returns a
`(fwd_bindings, rev_bindings)` pair of dictionaries keyed by
`(index, primer_name)` mapping to `PrimerBinding` instances (`name`,
`direction`, `repliconf`, `dir_idx`, `origin`). When `amplicons` (or
`pcr.amplicons` when `amplicons` is `None`) is non-empty, only binding sites
participating in those amplicons are returned; when empty, all configured
`Repliconf` objects are searched and all candidate binding sites are returned.

## 3. Inspecting Amplicons, Origins, and Replication Configurations

The result types returned by the PCR engine live in dedicated modules:

- `amplifyp.amplicon` — `Amplicon` (a predicted PCR product: `product` DNA
  sequence, `fwd_origin` / `rev_origin` primers, `start` / `end` template
  positions, `q_score` where lower scores indicate stronger predicted
  amplification, `circular`, `quality_tier`, `inter_primer_length`,
  `sequence_parts`, `q_score_report_str(verbose=False)`, and static helpers
  `quality_tier_for_score()`, `quality_report_str_for_score()`, and
  `split_sequence()`), `AmpliconGenerator` (collects `Repliconf` objects for a
  template and combines their origins into amplicons), `AmpliconQuality`
  (`GOOD`, `OKAY`, `MODERATE`, `WEAK`, `VERY_WEAK`), `AmpliconRanking`
  (`POSITION_THEN_LENGTH`, `QUALITY_SCORE`, `POSITION_THEN_QUALITY`),
  `sort_amplicons()`, and `min_positive_q_score()`.
- `amplifyp.origin` — `ReplicationOrigin`, which scores a primer/target pair and
  exposes `primability` and `stability` (both in the range `0.0`–`1.0`), a
  combined `quality` score, and `binding_strength_str` (a visual base-pairing
  alignment string), plus the standalone `calculate_origin_quality()` helper.
- `amplifyp.repliconf` — `Repliconf`, a single primer/template search
  configuration. Call `search()` to populate `origin_db` (setting `searched` to
  `True`), or iterate `iter_search(chunk_size=4096)` to scan the template in
  chunks (yielding after each chunk) so single-threaded callers can report
  progress and check cancellation. Call `origin(dir_idx)` or
  `origin_from_db(direction, i)` to obtain a `ReplicationOrigin`, and
  `format_context_alignment(var, primer_name=None, origin=None, improved_visualisation=False, separator=" ", context_bases=20)`
  (`OriginContextAlignment`, with `to_text()`, `top_block`, and `bottom_block`)
  to align the primer against the surrounding template window.
- `amplifyp.dir_idx` — `DirIdx`, a position on the template combining an integer
  `index` with a `DNADirection` (plus optional cached primability / stability
  scores, integer conversion, and comparison operators), and `DirIdxDb`, the
  results database (`fwd`, `rev`, `searched`, `clear()`, and `db[direction, i]`)
  used by `Repliconf`.

```python
from amplifyp.dna import DNA, DNAType, Primer
from amplifyp.repliconf import Repliconf

# Template starts with the primer sequence, so one forward origin is found.
template = DNA(
    "CGACTGGGCAAAGGAAATCCATGCATGCATGCCCAAATTTGTGATACCCAC",
    DNAType.LINEAR,
    name="Template",
)
primer = Primer("CGACTGGGCAAAGGAAATCC", name="FwdPrimer")

repliconf = Repliconf(template, primer)
repliconf.search()

# Iterate over all forward replication origins found. Note that origin indices
# are in the padded template coordinate system: for forward hits, a linear
# template is padded by `len(primer)` at its 5' end (so index `len(primer)`
# corresponds to a primer whose 5' end aligns at template index 0 and whose
# 3' extension begins at template index `len(primer)`).
for origin_idx in repliconf.origin_db.fwd:
    print(
        f"Forward origin at position {origin_idx.index}: "
        f"primability={origin_idx.primability}, "
        f"stability={origin_idx.stability}"
    )
    print(repliconf.format_context_alignment(origin_idx).to_text())
```

## 4. Primer Dimer Analysis

The `PrimerDimerGenerator` class in `amplifyp.dimer` identifies and scores the
potential of primers to hybridise with each other (self-dimer or cross-dimer
formation) and act as templates for DNA synthesis. It supports `add_primer()`,
`remove_primer()`, `clear()`, `analysed`, and `analyse_primers()`, storing
dimers whose scores strictly exceed `settings.threshold` and whose overlap
lengths strictly exceed `settings.min_overlap` in `primer_dimers` (sorted by
descending `quality`).

To evaluate a single primer pair directly without threshold filtering, call
`generate_primer_dimer(p1, p2, settings=..., reorder=True)` (or
`dimer_gen.generate_primer_dimer(...)`, or the lower-level sequence helper
`calculate_dimer_stats()`). Each `PrimerDimer` exposes `primer_1`, `primer_2`,
`quality`, `overlap`, `p1_pos`, `binding_strength_str`, `is_self_dimer`, and
`format_alignment(separator=" ", include_names=False)` (`DimerAlignment`, with
`to_text()` as well as individual formatted lines).

```python
from amplifyp.dimer import PrimerDimerGenerator, generate_primer_dimer
from amplifyp.dna import Primer

primer1 = Primer("CGACTGGGCAAAGGAAATCC", name="1701")
primer2 = Primer("GTGGGTATCACAAATTTGGG", name="10290")

# Initialise generator and analyse all primer pairs against thresholds
dimer_gen = PrimerDimerGenerator()
dimer_gen.add_primer(primer1)
dimer_gen.add_primer(primer2)
dimer_gen.analyse_primers()

# Retrieve results (sorted by descending binding quality)
for dimer in dimer_gen.primer_dimers:
    print(f"Dimer between: {dimer.primer_1.name} and {dimer.primer_2.name}")
    print(f"Overlap length: {dimer.overlap} bp")
    print(f"Quality Score: {dimer.quality:.1f}")
    alignment = dimer.format_alignment(include_names=True)
    print("Alignment visual representation:")
    print(alignment.to_text())
    print("-" * 30)

# Score a single primer pair directly (unfiltered)
cross_dimer = generate_primer_dimer(primer1, primer2)
print(
    f"Cross-dimer quality: {cross_dimer.quality:.1f} "
    f"(overlap {cross_dimer.overlap} bp)"
)
```

## 5. Thermodynamic Melting Temperature (Tm) Calculations

AmplifyP provides two models for computing primer melting temperatures in
`amplifyp.melting`, plus a unified `calculate_tm()` dispatcher using `TmMethod`
and a range estimator `calculate_tm_range()` returning `TmRange`:

1. **SantaLucia (1998)** with **Owczarzy (2008)** salt corrections
   (`TmMethod.SANTALUCIA_1998_OWCZARZY_2008`, default modern model). Supports
   all 15 standard IUPAC codes using mean nearest-neighbour and terminal
   initiation parameters with equimolar strand dilution
   (`dna_conc / redundancy_fold`). Returns `0.0` for sequences shorter than 2
   bases.
2. **Lander-Amplify4** model (`TmMethod.LANDER_AMPLIFY4`, legacy matrix-based
   model from original Amplify4). Supports `A`, `C`, `G`, `T`, and `N` (raising
   `InsufficientThermodynamicDataError` on 2-fold or 3-fold IUPAC codes).
   Returns `0.0` for empty sequences.

Both `calculate_tm()` and `calculate_tm_range()` accept either a `TmMethod`
member or its string value, and default to `fallback_to_amplify4=True` (falling
back to Amplify 4 if the SantaLucia/Owczarzy model raises
`InsufficientThermodynamicDataError`). For degenerate primers under the
SantaLucia/Owczarzy model, `calculate_tm_range(..., max_variants=4096)`
enumerates all concrete `ACGT` variants exhaustively when
`redundancy_fold <= max_variants`, or estimates `min_tm` and `max_tm` via `O(L)`
dynamic-programming bounds (`is_approximate=True`) above `max_variants`.

```python
from amplifyp.dna import Primer
from amplifyp.melting import (
    TmMethod,
    calculate_tm,
    calculate_tm_lander_amplify4,
    calculate_tm_range,
    calculate_tm_santalucia_1998_owczarzy_2008,
)

primer = Primer("CGACTGGGCAAAGGAAATCC", name="FwdPrimer")

# 1. Unified dispatcher
tm_dispatch = calculate_tm(
    primer, method=TmMethod.SANTALUCIA_1998_OWCZARZY_2008
)
print(f"Dispatched Tm: {tm_dispatch:.2f}°C")

# 2. Calculate modern Tm directly (degrees Celsius; supports all 15 IUPAC codes)
tm_modern = calculate_tm_santalucia_1998_owczarzy_2008(primer)
print(f"Modern Tm: {tm_modern:.2f}°C")

# 3. Calculate min/mean/max Tm range for degenerate IUPAC primers
deg_primer = Primer("CGACTGGGCAAAGGAAARCC", name="DegFwd")
tm_range = calculate_tm_range(deg_primer)
print(
    f"Range: {tm_range.min_tm:.2f}–{tm_range.max_tm:.2f}°C "
    f"(mean {tm_range.mean_tm:.2f}°C, {tm_range.variant_count} variants, "
    f"approximate={tm_range.is_approximate})"
)

# 4. Calculate legacy Amplify4 Tm directly (degrees Celsius)
tm_legacy = calculate_tm_lander_amplify4(primer)
print(f"Legacy Tm: {tm_legacy:.2f}°C")
```

## 6. Customising Simulation and Scoring Settings

The scoring thresholds, weight tables (`BasePairWeightsTbl` and
`LengthWiseWeightTbl`), and physical constants (like salt, dNTP, and primer
concentrations) are customisable via dataclasses in `amplifyp.settings`, each
paired with a default global instance (`GLOBAL_REPLICATION_SETTINGS`,
`GLOBAL_TM_SETTINGS`, `GLOBAL_PRIMER_DIMER_SETTINGS`) and `to_dict()` /
`from_dict()` serialisation helpers.

```python
from amplifyp.settings import (
    PrimerDimerSettings,
    ReplicationSettings,
    TMSettings,
)

# 1. Customise PCR matching thresholds (primability and stability cutoffs).
#    Cutoffs are fractions in the range 0.0-1.0 (defaults: 0.8 and 0.4), and
#    origins must strictly exceed both cutoffs.
custom_replication_settings = ReplicationSettings(
    primability_cutoff=0.85,  # Require >85% primability
    stability_cutoff=0.80,  # Require >80% stability
    amplify4_compatibility_mode=False,  # True mimics Amplify 4 truncation
)

# 2. Customise thermodynamic parameters.
#    Concentration units: dna_conc in nM (default 50.0); salt and dNTP
#    concentrations in mM (defaults: 50.0, 1.5, 0.0). dNTPs chelate Mg2+ 1:1.
custom_tm_settings = TMSettings(
    dna_conc=200.0,  # Total strand (oligo) concentration in nM
    monovalent_salt_conc=50.0,  # Monovalent cations (Na+, K+, Tris+) in mM
    divalent_salt_conc=1.5,  # Divalent cations (Mg2+) in mM
    dntp_conc=0.2,  # dNTP concentration in mM
)

# 3. Customise primer dimer thresholds (frozen dataclass; defaults: 60.0, 3, 10.0).
#    Dimers must strictly exceed threshold and min_overlap.
custom_dimer_settings = PrimerDimerSettings(
    threshold=40.0,  # Dimer score must exceed this value to be flagged
    min_overlap=8,  # Overlap length must exceed this value to be flagged
    symbol_threshold=10.0,  # Score boundary between ':' and '|' bond symbols
)
```

Pass custom settings objects directly to class constructors and functions:

- `PCR(template, settings=custom_replication_settings)`
- `Repliconf(template, primer, settings=custom_replication_settings)` and
  `ReplicationOrigin(target, primer, settings=custom_replication_settings)`
- `PrimerDimerGenerator(settings=custom_dimer_settings)` and
  `generate_primer_dimer(p1, p2, settings=custom_dimer_settings)`
- `calculate_tm(primer, settings=custom_tm_settings)`,
  `calculate_tm_range(primer, settings=custom_tm_settings)`,
  `calculate_tm_santalucia_1998_owczarzy_2008(primer, settings=custom_tm_settings)`,
  and `calculate_tm_lander_amplify4(primer, settings=custom_tm_settings)`
- `PrimerDesigner1D(..., generator=PrimerDimerGenerator(custom_dimer_settings), replication_settings=custom_replication_settings)`
  and `PrimerDesigner2D(..., generator=..., replication_settings=...)`

## 7. Primer Design (1D and 2D Truncation Analysis)

AmplifyP includes primer design engines to systematically evaluate dimer
formation — and optionally template specificity — across terminal sequence
truncations.

### 1D Primer Design (`PrimerDesigner1D`)

`PrimerDesigner1D` in `amplifyp.primer_designer_1d` performs 1D truncation
analysis by iteratively shortening a DNA sequence from either the 3' end
(`DNADirection.FWD`) or the 5' end (`DNADirection.REV`) down to `min_length`. At
each step, self-dimer formation potential is evaluated and steps can optionally
be filtered by inclusive upper bounds `threshold` (dimer quality), `max_overlap`
(dimer overlap length), and `max_origin_count` (total replication origins found
on `template` using `replication_settings`; specifying `max_origin_count`
requires `template`). Progress reporting (`on_progress`), cancellation
(`cancel_event` and `aborted`), step ranking (`quality_score(sorted=False)`),
and origin-count queries (`origin_counts` and `get_origin_count(index)`) are
also supported. Accessing `best_score` raises `RuntimeError` if no truncation
steps survived filtering.

```python
from amplifyp.dna import DNA, DNADirection
from amplifyp.primer_designer_1d import PrimerDesigner1D

dna_template = DNA("CGACTGGGCAAAGGAAATCCGTGA", name="CandidatePrimer")

# Initialise 1D designer (truncating 3' end down to length 18)
designer_1d = PrimerDesigner1D(
    dna=dna_template,
    min_length=18,
    mode=DNADirection.FWD,
)

# Best truncation step (lowest quality score indicates minimal self-dimer potential)
best_step_idx, best_quality = designer_1d.best_score
best_dimer = designer_1d[best_step_idx]

print(
    f"Optimal length: {len(best_dimer.primer_1)} bp (Quality: {best_quality:.2f})"
)
print(f"Optimal sequence: {best_dimer.primer_1.seq}")

# Iterate over all retained truncation steps
for idx, dimer in enumerate(designer_1d.all_dimers):
    print(
        f"Step {idx}: length {len(dimer.primer_1)} bp, quality score = {dimer.quality:.2f}"
    )
```

### 2D Primer Design (`PrimerDesigner2D`)

`PrimerDesigner2D` in `amplifyp.primer_designer_2d` performs 2D truncation
analysis on candidate forward and reverse primer pairs. The forward sequence is
truncated from the 3' end while the reverse sequence is truncated from the 5'
end.

For each pair of truncated lengths down to `fwd_min_length` and
`rev_min_length`, a `PrimerDimers2D` record stores 4 primer dimer configurations
plus an optional `amplicon_count` (when `template` is supplied):

- Forward self-dimer (`fwd_fwd`)
- Reverse self-dimer (`rev_rev`)
- Forward-reverse cross-dimer (`fwd_rev`)
- Reverse-forward cross-dimer (`rev_fwd`)

Each `PrimerDimers2D` also provides aggregate properties `max_quality`,
`mean_quality`, `max_overlap`, and `mean_overlap`. Steps can be filtered with
inclusive upper bounds `threshold`, `max_overlap` (evaluated via
`FilterMetric.MAX` or `FilterMetric.MEAN`), and `max_amplicon_count` (which
requires `template`; whenever `template` is given, pairs predicting zero
amplicons are excluded automatically). Like `PrimerDesigner1D`, it supports
`generator`, `replication_settings`, `on_progress`, `cancel_event`, `aborted`,
`all_steps`, `get_step(index)`, and `quality_score(sorted=False)`, and
`best_score` raises `RuntimeError` if no steps remain.

```python
from amplifyp.dna import DNA
from amplifyp.primer_designer_2d import FilterMetric, PrimerDesigner2D

fwd_template = DNA("CGACTGGGCAAAGGAAATCCGTGA", name="FwdCandidate")
rev_template = DNA("GTGGGTATCACAAATTTGGGGACC", name="RevCandidate")

# Initialise 2D designer (truncating forward and reverse candidates)
designer_2d = PrimerDesigner2D(
    fwd_dna=fwd_template,
    fwd_min_length=18,
    rev_dna=rev_template,
    rev_min_length=18,
    filter_metric=FilterMetric.MAX,
)

# Identify best combined truncation step
best_step_idx, best_quality = designer_2d.best_score
best_step = designer_2d[best_step_idx]

print(
    f"Optimal step index: {best_step_idx} (Max Quality Score: {best_quality:.2f})"
)
print(f"Forward primer sequence: {best_step.fwd_fwd.primer_1.seq}")
print(f"Reverse primer sequence: {best_step.rev_rev.primer_1.seq}")
print(f"Cross-dimer quality (Fwd x Rev): {best_step.fwd_rev.quality:.2f}")
```

### Cooperative Async Execution (`create_async`)

Both `PrimerDesigner1D` and `PrimerDesigner2D` expose an async classmethod
`create_async(...)` with the same arguments as the synchronous constructor plus
`yield_interval` (default `0.02` s). It performs the identical analysis while
cooperatively yielding control back to the running asyncio event loop so it can
be awaited from single-threaded runtimes such as Pyodide/WebAssembly without
spawning an OS thread. `yield_interval` is the minimum elapsed time checked at
each step or template-search chunk boundary (while `done < total` and not
cancelled) before yielding; an iteration taking longer than `yield_interval`
delays the next yield, so callers must not treat `yield_interval` as an upper
bound on event-loop responsiveness. The result is a fully completed (or aborted)
designer instance, indistinguishable from a synchronously constructed one.
`yield_interval` must be a finite, non-negative number (not a `bool`), otherwise
a `ValueError` is raised.

```python
import asyncio

from amplifyp.dna import DNA
from amplifyp.primer_designer_1d import PrimerDesigner1D

dna_template = DNA("CGACTGGGCAAAGGAAATCCGTGA", name="CandidatePrimer")


async def main() -> None:
    designer_1d = await PrimerDesigner1D.create_async(
        dna=dna_template,
        min_length=18,
        on_progress=lambda done, total: None,
        yield_interval=0.02,
    )
    best_step_idx, best_quality = designer_1d.best_score
    print(f"Optimal length: {len(designer_1d[best_step_idx].primer_1)} bp")


asyncio.run(main())
```

## 8. Error Handling

The `amplifyp.errors` module defines the exception hierarchy used across the
library. Every exception derives from `AmplifyPError`, and all subclasses also
inherit from a built-in exception (`ValueError` in most cases, `TypeError` for
`InvalidDNATypeError`, and `NotImplementedError` for
`InvalidAmpliconRangeError`), so they can be caught either way.

Key exceptions:

- **`InvalidDNASequenceError`** — a sequence contains characters invalid for its
  `DNAType`. Exposes `invalid_chars` (the offending characters).
- **`InvalidDNATypeError`** (`TypeError`) — an invalid `DNAType` was supplied to
  `DNA`.
- **`DuplicatedNameError`** / **`DuplicatedSequenceError`** — raised by
  `PCR.add_primer` when a primer with the same name (or sequence) is already in
  the reaction. Expose `name` and `sequence` respectively.
- **`PrimerNotFoundError`** — raised by `PCR.remove_primer` and
  `PCR.get_repliconf` for a primer that is not in the reaction. Exposes
  `primer`.
- **`DuplicateRepliconfError`** / **`TemplateMismatchError`** — raised by
  `AmpliconGenerator.add_repliconf` for duplicate configurations or
  configurations built on a different template.
- **`ReplicationOriginLengthError`** — raised by `ReplicationOrigin` when the
  target and primer lengths do not match or are empty.
- **`InsufficientThermodynamicDataError`** — raised when thermodynamic
  parameters are unavailable (for example, 2-fold or 3-fold IUPAC bases under
  `calculate_tm_lander_amplify4`) or denominators are zero.
- **`BasePairTableDimensionError`** (**`RowLengthMismatchError`**,
  **`ColumnLengthMismatchError`**) — raised by `BasePairWeightsTbl` when the
  weight matrix dimensions do not match the row or column nucleotide labels.
- **`AmpliconDirectionError`** (**`InvalidStartDirectionError`**,
  **`InvalidEndDirectionError`**), **`InvalidIndexOrderError`**, and
  **`InvalidAmpliconRangeError`** (`NotImplementedError`) — raised when an
  `Amplicon` has invalid strand directions or invalid linear index ordering.

```python
from amplifyp.dna import DNA, DNAType, Primer
from amplifyp.errors import DuplicatedNameError, InvalidDNASequenceError
from amplifyp.pcr import PCR

template = DNA("ACGTACGTACGT", DNAType.LINEAR, name="Template")
pcr = PCR(template)
pcr.add_primer(Primer("ACGT", name="P1"))

try:
    pcr.add_primer(Primer("TGCA", name="P1"))
except DuplicatedNameError:
    print("A primer named 'P1' is already in the reaction.")

try:
    DNA("ACGNZ", DNAType.LINEAR, name="BadSequence")
except InvalidDNASequenceError as e:
    print(f"Invalid characters: {', '.join(sorted(e.invalid_chars))}")
```

## 9. Reaction I/O, Validation, and Project State (`amplifyp.io`)

`amplifyp.io` provides Flet-free primer list parsing and serialisation,
validation, reaction builders, and YAML project state persistence:

- **Parsing and serialisation**: `parse_primers_from_text()` parses CSV/TSV file
  rows ordered `sequence, name[, extra_description]` (skipping blank lines and
  `#` comments and marking valid primers active), matching
  `serialise_primers_to_tsv()`. `parse_primer_clipboard_text()` parses pasted
  text ordered `name\tsequence`, `name,sequence`, or single-column lines
  (marking entries inactive).
- **Validation**: `validate_primer()`, `validate_primers()`,
  `count_active_primer_names_and_sequences()`, and
  `get_duplicate_primer_indices()`.
- **Reaction builders**: `ReactionInput` provides `get_active_primers()`,
  `to_template_dna()`, `to_pcr()`, `to_dimer_generator()`, `to_dict()`,
  `from_dict()`, `state_key()`, and the primer list mutation helpers described
  below.
- **Project state YAML**: `ProjectState` bundles `input`,
  `replication_settings`, `primer_dimer_settings`, `tm_settings`, and
  `raw_settings` with `from_dict()`, `to_dict(include_settings=True)`, and
  `to_yaml(include_settings=True)`. Module-level helpers `serialise_state()`,
  `parse_state_yaml()`, `load_state_yaml()`, `safe_load_yaml()`, and
  `safe_dump_yaml()` handle YAML reading and writing.

```python
from amplifyp.io import (
    ProjectState,
    ReactionInput,
    parse_primers_from_text,
    parse_state_yaml,
    serialise_primers_to_tsv,
    validate_primers,
)
from amplifyp.settings import ReplicationSettings

primers = parse_primers_from_text(
    "CGACTGGGCAAAGGAAATCC\tFwd\nGTGGGTATCACAAATTTGGG\tRev\n"
)
validation_errors = validate_primers(primers)
tsv_text = serialise_primers_to_tsv(primers)

reaction = ReactionInput(
    template="CGACTGGGCAAAGGAAATCCATGCATGCCCAAATTTGTGATACCCAC",
    template_circular=False,
    primers=primers,
)
pcr = reaction.to_pcr(
    ReplicationSettings.from_dict({"primability_cutoff": 0.85})
)
pcr.predict_amplicons()

# Serialise project state to readable YAML and parse it back
yaml_text = ProjectState(input=reaction).to_yaml()
restored = parse_state_yaml(yaml_text)
```

The `ReactionInput` primer list is stored as a list of
`{"name", "seq", "active"}` dictionaries. Change the list only through the
methods below. `add_primer()` replaces the `primers` list object for each
non-empty sequence, so read `reaction.primers` again after the call:

- `add_primer(name, seq, *, active=True) -> tuple[bool, str]` adds or activates
  a primer entry. Empty placeholder rows (entries with neither a name nor a
  sequence) are dropped first. If an entry with the same cleaned sequence
  (case-insensitive) already exists, it is activated (when `active` is true),
  assigned a deduplicated name if its existing name was blank, and
  `(False, existing_name)` is returned. Otherwise a new entry is appended under
  a name deduplicated with ` (2)`, ` (3)`, ... suffixes on `name` (falling back
  to the cleaned sequence when `name` is blank), and `(True, final_name)` is
  returned. An empty sequence leaves the list unchanged and returns
  `(False, "")`.
- `activate_only_primers(candidates)`, where `candidates` is a sequence of
  `(name, seq)` pairs, deactivates all entries, then for each non-empty
  candidate sequence activates the first unclaimed matching entry
  (case-insensitive, updating its name) or appends a new active entry.

```python
from amplifyp.io import ReactionInput

reaction = ReactionInput(template="ACGTACGT", template_circular=False)

# Append a new primer entry
added, final_name = reaction.add_primer(
    "1D Primer (20 nt)", "ACGTACGTACGTACGTACGT"
)
print(added, final_name)  # True 1D Primer (20 nt)

# A repeat sequence activates the existing entry and returns its name
added, final_name = reaction.add_primer(
    "2D Fwd (20 nt)", "acgtacgtacgtacgtacgt"
)
print(added, final_name)  # False 1D Primer (20 nt)

# Keep only the specified primers active
reaction.activate_only_primers([("Fwd", "ACGTACGTACGTACGTACGT")])
```
