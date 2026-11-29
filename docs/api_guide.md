# AmplifyP Python API Guide

This guide is for bioinformaticians, developers, and researchers who want to use
**AmplifyP** programmatically as a Python library.

The `amplifyp` library provides a fully typed, high-performance API to run
Polymerase Chain Reaction (PCR) simulations, analyse potential primer dimer
risks, and compute thermodynamic melting properties of DNA. For the underlying
mathematical formulations, weight matrices, and biophysical assumptions, see the
[Core Algorithms Guide](algorithms.md).

## Installation

Install AmplifyP from PyPI using `pip`:

```bash
pip install amplifyp
```

## 1. Defining DNA and Primers

The core of the library revolves around the `DNA` and `Primer` classes located
in `amplifyp.dna`.

### The `DNA` Class

The `DNA` class represents a template sequence. It supports different topologies
(linear or circular) and orientations.

```python
from amplifyp.dna import DNA, DNAType, DNADirection

# Define a linear DNA template
template_seq = "CATGATGAAATAACATAAGGTGGTCCCGTCGAAAGCCGAAGCGCAGAGCT"
linear_template = DNA(template_seq, DNAType.LINEAR, name="MyLinearTemplate")

# Define a circular DNA template (e.g. plasmids)
circular_template = DNA(template_seq, DNAType.CIRCULAR, name="MyPlasmid")

# Basic properties
print(f"Name: {linear_template.name}")
print(f"Sequence Length: {len(linear_template)} bp")
print(f"Topology: {linear_template.type.name}")  # LINEAR or CIRCULAR
```

### The `Primer` Class

The `Primer` class inherits from `DNA` but enforces a direction of 5' to 3' and
represents primer sequences, supporting IUPAC degenerate base codes.

```python
from amplifyp.dna import Primer

# Define primers (can include ambiguous codes like R, Y, M, S, W, K, V, H, D, B, N)
fwd_primer = Primer("CGACTGGGCAAAGGAAATCC", name="Fwd1701")
deg_primer = Primer("CGACTGGGYAAAGGAMATCC", name="DegeneratePrimer")

# Calculate redundancy fold (e.g. how many unique oligonucleotides are represented)
print(f"Redundancy fold: {deg_primer.redundancy_fold}")
# Count degenerate/redundant bases
print(f"Redundant base count: {deg_primer.redundant_base_count}")
```

`amplifyp.dna` also provides sequence formatting helpers and padded slicing:

- `clean_sequence(seq)` removes escaped and standard whitespace (preserving
  case).
- `format_sequence(seq, wrap_length=80)` inserts line breaks every `wrap_length`
  bases for readable display.
- `dna.padded_slice(start, length)` returns a `length`-base window from a linear
  or circular `DNA` template, wrapping circular templates or padding
  out-of-range linear positions with `"-"` (`Nucleotides.GAP`).

## 2. PCR Simulation Engine

The `PCR` class in `amplifyp.pcr` orchestrates the simulation. It handles adding
primers, running the matching algorithm against the template, and predicting
potential amplicons.

```python
from amplifyp.dna import DNA, Primer, DNAType
from amplifyp.pcr import PCR

# 1. Define your DNA template and primers.
#    The template contains the forward primer near its 5' end and the reverse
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

# 3. Add primers to the reaction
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
    print(f"Quality Score (Q): {amp.q_score:.2f}")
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
    print(f"Template span: {amp.start.index} .. {amp.end.index}")
```

## 3. Inspecting Amplicons, Origins, and Replication Configurations

The result types returned by the PCR engine live in dedicated modules:

- `amplifyp.amplicon` — `Amplicon` (a predicted PCR product: `product` DNA
  sequence, `fwd_origin` / `rev_origin` primers, `start` / `end` template
  positions, `q_score`, `circular`, `quality_tier`, `inter_primer_length`,
  `sequence_parts`), `AmpliconGenerator` (collects `Repliconf` objects for a
  template and combines their origins into amplicons), `AmpliconQuality`,
  `AmpliconRanking`, and `sort_amplicons`.
- `amplifyp.origin` — `ReplicationOrigin`, which scores a primer/target pair and
  exposes `primability` and `stability` (both in the range `0.0`–`1.0`), a
  combined `quality` score, and `binding_strength_str` (a visual base-pairing
  alignment string).
- `amplifyp.repliconf` — `Repliconf`, a single primer/template search
  configuration. Call `search()` to populate `origin_db` with the found
  replication origin positions (`DirIdx` objects), or iterate
  `iter_search(chunk_size=4096)` to scan the template in chunks (yielding after
  each chunk) so single-threaded callers can report progress and check
  cancellation. `format_context_alignment()` (`OriginContextAlignment`) aligns
  the primer against the surrounding template window.
- `amplifyp.dir_idx` — `DirIdx`, a position on the template combining an integer
  `index` with a `DNADirection` (plus optional cached primability / stability
  scores), and `DirIdxDb`, the results database used by `Repliconf`.

```python
from amplifyp.dna import DNA, Primer, DNAType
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

# Iterate over all forward replication origins found. Note that origin
# indices are in the padded template coordinate system, where a linear
# template is padded by the primer length at its 5' end (so index
# `len(primer)` corresponds to the true 5' end of the template).
for origin_idx in repliconf.origin_db.fwd:
    print(
        f"Forward origin at position {origin_idx.index}: "
        f"primability={origin_idx.primability}, "
        f"stability={origin_idx.stability}"
    )
```

## 4. Primer Dimer Analysis

The `PrimerDimerGenerator` class in `amplifyp.dimer` identifies and scores the
potential of primers to hybridise with each other (self-dimer or cross-dimer
formation) and act as templates for DNA synthesis. Each `PrimerDimer` also
provides `is_self_dimer` and `format_alignment()` (`DimerAlignment`) for padded
terminal alignment rendering.

```python
from amplifyp.dna import Primer
from amplifyp.dimer import PrimerDimerGenerator

primer1 = Primer("CGACTGGGCAAAGGAAATCC", name="1701")
primer2 = Primer("GTGGGTATCACAAATTTGGG", name="10290")

# Initialise generator
dimer_gen = PrimerDimerGenerator()
dimer_gen.add_primer(primer1)
dimer_gen.add_primer(primer2)

# Run dimer analysis
dimer_gen.analyse_primers()

# Retrieve results (sorted by binding quality/strength)
for dimer in dimer_gen.primer_dimers:
    print(f"Dimer between: {dimer.primer_1.name} and {dimer.primer_2.name}")
    print(f"Overlap length: {dimer.overlap} bp")
    print(f"Quality Score: {dimer.quality:.1f}")
    alignment = dimer.format_alignment()
    print("Alignment visual representation:")
    print(f"  {alignment.top_seq_line}")
    print(f"  {alignment.bonds_line}")
    print(f"  {alignment.bottom_seq_line}")
    print("-" * 30)
```

## 5. Thermodynamic Melting Temperature (Tm) Calculations

AmplifyP provides two models for computing primer melting temperatures in
`amplifyp.melting`, plus a unified `calculate_tm()` dispatcher using `TmMethod`:

1. **SantaLucia (1998)** with **Owczarzy (2008)** salt corrections
   (`TmMethod.SANTALUCIA_1998_OWCZARZY_2008`, default modern model).
2. **Lander-Amplify4** model (`TmMethod.LANDER_AMPLIFY4`, legacy matrix-based
   model from original Amplify4).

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
    f"(mean {tm_range.mean_tm:.2f}°C)"
)

# 4. Calculate legacy Amplify4 Tm directly (degrees Celsius)
tm_legacy = calculate_tm_lander_amplify4(primer)
print(f"Legacy Tm: {tm_legacy:.2f}°C")
```

## 6. Customising Simulation and Scoring Settings

The scoring thresholds, pairwise scores, and physical constants (like salt and
primer concentrations) are fully customisable.

```python
from amplifyp.settings import (
    ReplicationSettings,
    TMSettings,
    PrimerDimerSettings,
)

# 1. Customise PCR matching thresholds (stability and primability cutoffs).
#    Cutoffs are fractions in the range 0.0-1.0, not percentages.
custom_replication_settings = ReplicationSettings(
    primability_cutoff=0.85,  # Require 85% primability minimum
    stability_cutoff=0.80,  # Require 80% stability minimum
)

# 2. Customise thermodynamic parameters.
#    Concentration units: dna_conc in nM, salt/dNTP concentrations in mM.
custom_tm_settings = TMSettings(
    dna_conc=200.0,  # Total strand (oligo) concentration in nM
    monovalent_salt_conc=50.0,  # Monovalent cations (Na+, K+, Tris+) in mM
    divalent_salt_conc=1.5,  # Divalent cations (Mg2+) in mM
)

# 3. Customise primer dimer thresholds
custom_dimer_settings = PrimerDimerSettings(
    threshold=40.0,  # Minimum dimer score to flag
    min_overlap=8,  # Minimum overlapping bp
)
```

You can pass these custom settings objects to class constructors:

- `PCR(template, settings=custom_replication_settings)`
- `PrimerDimerGenerator(settings=custom_dimer_settings)`
- `calculate_tm_santalucia_1998_owczarzy_2008(primer, settings=custom_tm_settings)`

## 7. Primer Design (1D and 2D Truncation Analysis)

AmplifyP includes primer design functionality to systematically evaluate dimer
formation across sequence truncations.

### 1D Primer Design (`PrimerDesigner1D`)

`PrimerDesigner1D` in `amplifyp.primer_designer_1d` performs 1D truncation
analysis by iteratively shortening a DNA sequence from either the 3' end
(`DNADirection.FWD`) or the 5' end (`DNADirection.REV`) down to a target minimum
length (`min_length`). At each step, self-dimer formation potential is
evaluated.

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

# Iterate over all truncation steps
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
`rev_min_length`, 4 primer dimer configurations are calculated:

- Forward self-dimer (`fwd_fwd`)
- Reverse self-dimer (`rev_rev`)
- Forward-reverse cross-dimer (`fwd_rev`)
- Reverse-forward cross-dimer (`rev_fwd`)

Steps can be filtered using quality threshold limits and an evaluation metric
(`FilterMetric.MAX` or `FilterMetric.MEAN`).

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
each step boundary (while `done < total` and not cancelled) before yielding; a
step taking longer than `yield_interval` delays the next yield, so callers must
not treat `yield_interval` as an upper bound on event-loop responsiveness. The
result is a fully completed (or aborted) designer instance, indistinguishable
from a synchronously constructed one. `yield_interval` must be finite and
non-negative, otherwise a `ValueError` is raised.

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
library. Every exception derives from `AmplifyPError`, and most additionally
subclass a built-in exception (usually `ValueError`), so they can be caught
either way.

Key exceptions:

- **`InvalidDNASequenceError`** — a sequence contains characters invalid for its
  `DNAType`. Exposes `invalid_chars` (the offending characters).
- **`InvalidDNATypeError`** — an invalid `DNAType` was supplied to `DNA`.
- **`DuplicatedNameError`** / **`DuplicatedSequenceError`** — raised by
  `PCR.add_primer` when a primer with the same name (or sequence) is already in
  the reaction.
- **`PrimerNotFoundError`** — raised by `PCR.remove_primer` for a primer that
  was never added.
- **`DuplicateRepliconfError`** / **`TemplateMismatchError`** — raised by
  `AmpliconGenerator.add_repliconf` for duplicate configurations or
  configurations built on a different template.
- **`ReplicationOriginLengthError`** — raised by `ReplicationOrigin` when the
  target and primer lengths do not match.
- **`InsufficientThermodynamicDataError`** — raised when thermodynamic
  parameters are unavailable (for example, 2-fold or 3-fold IUPAC bases under
  `calculate_tm_lander_amplify4`) or denominators are zero.

```python
from amplifyp.dna import DNA, Primer, DNAType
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

`amplifyp.io` provides Flet-free primer list parsing/serialisation, validation,
`ReactionInput` builders (`to_pcr()` and `to_dimer_generator()`) and primer list
mutation helpers (`add_primer()` and `activate_only_primers()`), and YAML
project state persistence (`ProjectState`, `serialise_state`,
`parse_state_yaml`, and `load_state_yaml`), while `amplifyp.settings`
dataclasses support `to_dict()` and `from_dict()` for dictionary-based
configuration loading.

```python
from amplifyp.io import (
    ProjectState,
    ReactionInput,
    parse_primers_from_text,
    serialise_primers_to_tsv,
    serialise_state,
    validate_primers,
)
from amplifyp.settings import ReplicationSettings

primers = parse_primers_from_text(
    "CGACTGGGCAAAGGAAATCC\tFwd\nGTGGGTATCACAAATTTGGG\tRev\n"
)
validation_errors = validate_primers(primers)

reaction = ReactionInput(
    template="CGACTGGGCAAAGGAAATCCATGCATGCCCAAATTTGTGATACCCAC",
    template_circular=False,
    primers=primers,
)
pcr = reaction.to_pcr(
    ReplicationSettings.from_dict({"primability_cutoff": 0.85})
)
pcr.predict_amplicons()

# Collect forward and reverse PrimerBinding sites along the template
fwd_bindings, rev_bindings = pcr.collect_primer_bindings(pcr.amplicons)

# Serialise project state to readable YAML
yaml_text = serialise_state(ProjectState(input=reaction).to_dict())
```

The `ReactionInput` primer list is stored as a list of
`{"name", "seq", "active"}` dictionaries. Change the list only through the methods below. `add_primer()` replaces the `primers` list object for each non-empty sequence, so read `reaction.primers` again after the call:

- `add_primer(name, seq, *, active=True) -> tuple[bool, str]` adds or activates
  a primer entry. Empty placeholder rows (entries with neither a name nor a
  sequence) are dropped first. If an entry with the same cleaned sequence
  (case-insensitive) already exists, it is activated (when `active` is true) and
  `(False, existing_name)` is returned. Otherwise a new entry is appended under
  a name deduplicated with ` (2)`, ` (3)`, ... suffixes on `name` (falling back
  to the cleaned sequence when `name` is blank), and `(True, final_name)` is
  returned. An empty sequence leaves the list unchanged and returns
  `(False, "")`.
- `activate_only_primers(candidates)`, where `candidates` is a sequence of
  `(name, seq)` pairs, deactivates all entries, then activates entries matching
  the candidate sequences (case-insensitive, updating their names) or appends
  unmatched candidate sequences as new active entries.

```python
from amplifyp.io import ReactionInput

reaction = ReactionInput(template="ACGTACGT", template_circular=False)

# Append a new primer entry
added, final_name = reaction.add_primer(
    "1D Primer (20 nt)", "ACGTACGTACGTACGTACGTAC"
)
print(added, final_name)  # (True, "1D Primer (20 nt)")

# A repeat sequence activates the existing entry and returns its name
added, final_name = reaction.add_primer(
    "2D Fwd (20 nt)", "acgtacgtacgtacgtacgtac"
)
print(added, final_name)  # (False, "1D Primer (20 nt)")

# Keep only the specified primers active
reaction.activate_only_primers([("Fwd", "ACGTACGTACGTACGTACGTAC")])
```
