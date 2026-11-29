# AmplifyP Algorithms Implementation Guide

This document describes the concrete Python architecture, data structures,
caching invariants, byte-level hot loops, numerical safeguards, serialisation
formats, and cooperative async execution that implement **AmplifyP**'s core
library (`src/amplifyp/`).

For the abstract mathematical models, default scoring matrices, thermodynamic
equations, and design objectives—independent of Python implementation
details—see the [Core Algorithms Guide](algorithms.md).

## Module Architecture and Data Flow

```mermaid
flowchart LR
    DNA["dna.py<br/>DNA, Primer<br/>(Lazy bytes &amp; comp caches)"] --> RC["repliconf.py<br/>Repliconf<br/>(LRU scoring tables &amp; byte scan)"]
    SET["settings.py<br/>BasePairWeightsTbl<br/>LengthWiseWeightTbl"] --> RC
    RC --> IDX["dir_idx.py<br/>DirIdx, DirIdxDb<br/>(Inline score cache)"]
    IDX --> RO["origin.py<br/>ReplicationOrigin<br/>calculate_origin_quality()"]
    IDX --> AG["amplicon.py &amp; pcr.py<br/>AmpliconGenerator, PCR<br/>(concat_slices fast path)"]

    SET --> PD["dimer.py<br/>PrimerDimerGenerator<br/>(256x256 ascii_lut)"]
    DNA --> PD
    DNA --> TM["melting.py<br/>calculate_tm / calculate_tm_range<br/>(Tuple LUTs &amp; O(L) DP)"]
    SET --> TM

    PD --> D1["primer_designer_1d.py<br/>PrimerDesigner1D"]
    RC -. "iter_search chunks" .-> D1
    PD --> D2["primer_designer_2d.py<br/>PrimerDesigner2D<br/>(origin_cache &amp; rev_dimer_cache)"]
    RC -. "iter_search chunks" .-> D2
    AH["_async_helpers.py<br/>run_cooperative_analysis()"] -. "create_async()" .-> D1
    AH -. "create_async()" .-> D2
```

| Subsystem                        | Source Module                                                                                                                      | Primary Classes / Functions                                                                                                             | Mathematical Reference                                                                                                                                                 |
| :------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Sequence containers & fast paths | [`dna.py`](../src/amplifyp/dna.py)                                                                                                 | `DNA`, `Primer`, `Nucleotides`, `DNAType`, `DNADirection`, `clean_sequence`, `format_sequence`                                          | [§1](algorithms.md#1-sequences-topologies-and-iupac-ambiguity)                                                                                                         |
| Directed template coordinates    | [`dir_idx.py`](../src/amplifyp/dir_idx.py)                                                                                         | `DirIdx`, `DirIdxDb`                                                                                                                    | [§2.3](algorithms.md#23-geometric-interpretation-of-template-coordinates)                                                                                              |
| Weight tables & settings         | [`settings.py`](../src/amplifyp/settings.py)                                                                                       | `BasePairWeightsTbl`, `LengthWiseWeightTbl`, `ReplicationSettings`, `TMSettings`, `PrimerDimerSettings`                                 | [§3](algorithms.md#3-replication-origin-scoring), [§5](algorithms.md#5-primer-dimer-hybridisation), [§6](algorithms.md#6-primer-melting-temperature-tm-thermodynamics) |
| Origin scoring & compatibility   | [`origin.py`](../src/amplifyp/origin.py)                                                                                           | `ReplicationOrigin`, `calculate_origin_quality`, `Amplify4FwdOrigin`, `Amplify4RevOrigin`                                               | [§3](algorithms.md#3-replication-origin-scoring)                                                                                                                       |
| Sliding-window origin scanner    | [`repliconf.py`](../src/amplifyp/repliconf.py)                                                                                     | `Repliconf`, `_SettingsWrapper`, `_get_scoring_tables`, `OriginContextAlignment`                                                        | [§2](algorithms.md#2-strand-geometry-and-coordinate-conventions)–[§3](algorithms.md#3-replication-origin-scoring)                                                      |
| Amplicon assembly & PCR engine   | [`amplicon.py`](../src/amplifyp/amplicon.py), [`pcr.py`](../src/amplifyp/pcr.py)                                                   | `Amplicon`, `AmpliconGenerator`, `AmpliconQuality`, `AmpliconRanking`, `min_positive_q_score`, `sort_amplicons`, `PCR`, `PrimerBinding` | [§4](algorithms.md#4-amplicon-prediction-and-quality-scoring)                                                                                                          |
| Primer dimer evaluation          | [`dimer.py`](../src/amplifyp/dimer.py)                                                                                             | `PrimerDimer`, `DimerAlignment`, `PrimerDimerGenerator`, `calculate_dimer_stats`, `generate_primer_dimer`                               | [§5](algorithms.md#5-primer-dimer-hybridisation)                                                                                                                       |
| Melting temperature (`Tm`)       | [`melting.py`](../src/amplifyp/melting.py)                                                                                         | `calculate_tm`, `calculate_tm_range`, `calculate_tm_santalucia_1998_owczarzy_2008`, `calculate_tm_lander_amplify4`, `TmRange`           | [§6](algorithms.md#6-primer-melting-temperature-tm-thermodynamics)                                                                                                     |
| 1D & 2D truncation designers     | [`primer_designer_1d.py`](../src/amplifyp/primer_designer_1d.py), [`primer_designer_2d.py`](../src/amplifyp/primer_designer_2d.py) | `PrimerDesigner1D`, `PrimerDesigner2D`, `PrimerDimers2D`, `FilterMetric`                                                                | [§7](algorithms.md#7-truncation-based-primer-design)                                                                                                                   |
| Cooperative async runtime helper | [`_async_helpers.py`](../src/amplifyp/_async_helpers.py)                                                                           | `run_cooperative_analysis`, `validate_yield_interval`                                                                                   | —                                                                                                                                                                      |

______________________________________________________________________

## 1. Sequence Containers and Directed Indices (`dna.py`, `dir_idx.py`)

Mathematical definitions:
[algorithms.md §1](algorithms.md#1-sequences-topologies-and-iupac-ambiguity) and
[§2.3](algorithms.md#23-geometric-interpretation-of-template-coordinates).

### 1.1 `DNA` and `Primer` Storage, Validation, and Lazy Caches

`DNA` is designed to pay sequence cleaning and validation costs once at
construction whilst sharing derived buffers across all downstream primers and
scans:

1. **Whitespace Cleaning (`clean_sequence`)**: Escaped whitespace literals
   (`\n`, `\t`, `\r`) are stripped only when `"\\"` is present. ASCII strings
   are then cleaned in C via `str.translate(ASCII_WHITESPACE_TRANS)` (a
   precomputed deletion table for all ASCII `isspace()` code points); non-ASCII
   strings fall back to `"".join(clean.split())`.
2. **Uppercase Aliasing**: On construction, `seq_upper = self._seq.upper()`. If
   `seq_upper == self._seq`, `self._seq_upper` aliases `self._seq` directly (so
   downstream transforms can test `self._seq_upper is self._seq` in `O(1)`
   without duplicating strings).
3. **Alphabet Validation**: Character validity is checked via set subtraction
   `set(self._seq_upper) - valid_set` against module-level `frozenset` constants
   (`_PRIMER_VALID_SET` for `DNAType.PRIMER`, `_ALL_VALID_SET` for `LINEAR` and
   `CIRCULAR`), raising `InvalidDNASequenceError(invalid_chars)` if non-empty.
   `DNAType` is verified first (`InvalidDNATypeError`).
4. **Lazy Cached Representations**: Three properties compute and cache derived
   representations on first access (initialised to `None`):
   - `seq_upper_bytes`: `self._seq_upper.encode("ascii")`, shared across every
     `Repliconf` attached to the same template.
   - `complement_seq`: `self._seq.translate(GLOBAL_COMPLEMENT_TABLE)` (a
     24-character `str.maketrans` table covering both uppercase and lowercase
     IUPAC complements; `W`, `S`, `N`, and `-` are self-complementary so they
     pass through unchanged).
   - `comp_upper_bytes`: reuses `self.complement_seq.encode("ascii")` when
     `self._seq_upper is self._seq`,
     `self._seq_upper.translate(...).encode("ascii")` for mixed-case ASCII, or
     `self.complement_seq.upper().encode("ascii")` for non-ASCII inputs.
5. **Validated Fast Paths (`_from_validated` and `concat_slices`)**:
   - All transforms (`.lower()`, `.upper()`, `.complement()`, `.reverse()`,
     `.reverse_complement()`, slicing `__getitem__`, and concatenation
     `__add__`) bypass `__init__` via `type(self)._from_validated(...)` using
     `cls.__new__(cls)`, avoiding redundant cleaning and set validation.
   - `Primer._from_validated()` overrides `DNA._from_validated()` to force
     `DNAType.PRIMER` and `DNADirection.FWD` on every derived `Primer` object
     (including `.reverse()` and `.complement()`).
   - `DNA.concat_slices(prefix, template, start, end, suffix, wrap=...)`
     assembles linear amplicon sequences directly from raw strings without
     allocating intermediate `DNA` slice objects or re-validating characters,
     preserving uppercase aliasing whenever all three inputs satisfy
     `_seq_upper is _seq`.
6. **Hashing, Counting, and Boundary Utilities**:
   - `DNA.__eq__` and `__hash__` compare `(self._seq_upper, self.direction)`,
     making equality case-insensitive and independent of `name` or `type`.
   - `count_at()` and `count_cg()` delegate to
     `_count_bases(bases) = sum(map(self._seq_upper.count, bases))` (`"ATW"` and
     `"CGS"`), executing scans inside CPython's C `str.count`.
   - `padded_slice(start, length)` wraps indices modulo `len(self._seq)` on
     `DNAType.CIRCULAR` (returning `"-"` × `length` if empty) and fills
     out-of-bounds positions with `"-"` on `LINEAR` and `PRIMER`.
   - `generate_truncations(min_length, direction)` validates
     `0 < min_length <= len(self._seq_upper)` (`ValueError`) and returns
     uppercase candidate strings (`current_seq[:-1]` for `FWD`,
     `current_seq[1:]` for `REV`).

### 1.2 `DirIdx` and `DirIdxDb`

- **`DirIdx`** (`@dataclass(slots=True, frozen=True)`): stores
  `(direction: DNADirection, index: int, primability: float | None = None, stability: float | None = None)`.
  - Both score fields are declared with `compare=False, repr=False`, and
    `__hash__` hashes `(self.direction, self.index)`.
  - Implements `__int__` and `__index__`, allowing a `DirIdx` to be used
    directly in sequence indexing and slicing.
  - Equality (`__eq__`) checks `(direction, index)` against another `DirIdx` and
    `index` alone against an `int`. Ordering comparisons (`<`, `<=`, `>`, `>=`)
    compare `index` only against either `int` or `DirIdx`. Addition and
    subtraction return a new `DirIdx` with the same `direction` and reset cached
    scores to `None`.
- **`DirIdxDb`** (`@dataclass(slots=True)`): stores sorted origin hit lists
  `fwd: list[DirIdx]` and `rev: list[DirIdx]`, plus a `searched: bool` flag.
  Supports `db[direction, i]` lookup and `.clear()`.

______________________________________________________________________

## 2. Weight Tables and Configuration Containers (`settings.py`)

Mathematical tables:
[algorithms.md §3.1–§3.3](algorithms.md#3-replication-origin-scoring),
[§5.3](algorithms.md#53-pairwise-complementarity-weight-matrix), and
[§6.2](algorithms.md#62-legacy-lander--amplify-4-model).

### 2.1 `LengthWiseWeightTbl`

Represents positional or run-length weights sparsely as a
`_default_weight: float` plus `_overrides: dict[int, float]`:

- Lookup `__getitem__(k)` executes
  `self._overrides.get(k, self._default_weight)` in `O(1)` time (note that keys
  are **0-based** integers: `DEFAULT_RUN_WEIGHTS` stores run length `ℓ` at key
  `ℓ - 1`, i.e. `{0: 100, 1: 150, 2: 175, 3: 182, 4: 186}` with
  `default_weight = 186`).
- `cache_key()` returns
  `(self._default_weight, tuple(sorted(self._overrides.items())))`, an
  immutable, hashable snapshot used for content-keyed LRU caches.
- `to_dict(prefix)` and `from_dict(data, prefix, default_tbl)` flatten the table
  into keys `{prefix}_default` and `{prefix}_{idx}`, parsing values through
  `_coerce_float()` (which rejects `None`, `""`, `bool`, and non-finite values
  in favour of the fallback default).

### 2.2 `BasePairWeightsTbl`

Maintains three synchronised internal representations to serve general lookups,
mutation, serialisation, and ASCII hot loops:

| Internal Field | Type                                    | Purpose & Invariant                                                                                                                                                                     |
| :------------- | :-------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `_weight`      | `dict[tuple[str, str], float]`          | Canonical uppercase `(row, col) -> float` mapping; source of truth for `__eq__`, `cache_key()`, `to_dict()`.                                                                            |
| `_matrix`      | `list[list[float]]`                     | Dense `R × C` matrix indexed by `_row_map[ord(i)]` and `_col_map[ord(j)]` (`256`-entry lists with `-1` sentinel, mapping both upper- and lowercase ASCII codes) for fast `__getitem__`. |
| `_row_max`     | `dict[str, float]`                      | Precomputed per-row maximums `max(weight[i])`, updated incrementally on `__setitem__`.                                                                                                  |
| `_ascii_lut`   | `tuple[tuple[float, ...], ...] \| None` | Lazily constructed `256 × 256` immutable lookup table defaulting unknown ASCII bytes to `0.0`.                                                                                          |

Key implementation details:

- **Gap Placeholder Handling**: When `Nucleotides.GAP` (`"-"`) appears in `row`
  or `col` labels (as in `Nucleotides.TEMPLATE = "GATCN-"`), it is excluded from
  the expected input matrix dimensions (`RowLengthMismatchError` /
  `ColumnLengthMismatchError`), automatically populated with `0` in `_weight`
  and `_matrix`, and stripped by `row()` and `column()`.
- **Memory-Efficient `ascii_lut` and Safe Copying**: Unmapped ASCII row codes
  share a single immutable `zero_row = (0.0,) * 256` tuple rather than
  allocating 256 distinct zero lists. `__setitem__` invalidates the cache by
  setting `self._ascii_lut = None`. Because `_ascii_lut` is deeply immutable,
  `copy()` copies the reference directly without rebuilding it.
- **Content Cache Key**: `cache_key()` returns
  `(self._row, self._col, tuple(sorted(self._weight.items())))`.

### 2.3 Configuration Dataclasses

- `ReplicationSettings` (`@dataclass(slots=True)`), `TMSettings`
  (`@dataclass(slots=True)`), and `PrimerDimerSettings`
  (`@dataclass(slots=True, frozen=True)`) all construct fresh copies of default
  weight tables via `default_factory=...copy` so mutating one settings instance
  never corrupts module-level `DEFAULT_*` or `GLOBAL_*` constants.
- Sparse serialisation keeps YAML state files compact:
  `ReplicationSettings.to_dict()` omits `rep_pd_score_*` keys when
  `primer_dimer_scores == DEFAULT_PRIMER_DIMER_WEIGHTS`, and
  `TMSettings.to_dict()` omits `tm_enthalpy_*` and `tm_entropy_*` when equal to
  Amplify 4 defaults.
- `TMSettings.dnap_conc` is preserved for schema compatibility with Amplify 4
  configurations and is not referenced by either `Tm` calculator.

______________________________________________________________________

## 3. Replication Origin Scanning Engine (`repliconf.py`, `origin.py`)

Mathematical definitions:
[algorithms.md §2](algorithms.md#2-strand-geometry-and-coordinate-conventions)
and [§3](algorithms.md#3-replication-origin-scoring).

### 3.1 Single-Site Scoring (`origin.py`)

- `ReplicationOrigin` (`@dataclass(slots=True, frozen=True)`) validates
  `len(self.target) == len(self.primer) > 0` in `__post_init__`
  (`ReplicationOriginLengthError`).
- Its `_primability` and `_stability` slots (`compare=False, repr=False`) are
  lazily computed on first property access and stored via `object.__setattr__`,
  or injected directly by `Repliconf.origin(dir_idx)` from the scores already
  cached on `DirIdx` during scanning.
- `calculate_origin_quality(primability, stability, settings)` is a standalone
  function so `AmpliconGenerator` can evaluate origin quality directly from
  `DirIdx` scores without instantiating `ReplicationOrigin`.
- `Amplify4FwdOrigin` and `Amplify4RevOrigin` are thin convenience subclasses
  preconfigured with `ReplicationSettings(amplify4_compatibility_mode=True)` and
  Amplify 4 strand transformations (`reverse` for forward; `complement` for
  reverse).
- `ReplicationOrigin.binding_strength_str` computes
  `top_score = max(S.row_max(r) for r in S.row())` (`100` under defaults) and
  renders each aligned pair as `"|"` (`score >= top_score`), `":"`
  (`0 < score < top_score`), or `" "` (`score == 0`, catching `KeyError` as
  `0.0`).

### 3.2 Precomputed Scoring Tables and Pruning Metadata (`_get_scoring_tables`)

`Repliconf.__init__` validates that uppercase normalisation preserves primer
length (`len(primer.seq_upper) == len(primer)`, raising `ValueError` otherwise),
records `self.padding_len = len(primer)`, and precomputes
`self._rev_primer_seq = self.primer.seq[::-1]`.

At search time,
`_get_scoring_tables(primer_rev_seq, _SettingsWrapper(settings))` (decorated
with `@lru_cache(maxsize=128)`) compiles primer- and settings-specific lookup
structures once and shares them across separately constructed equal
`ReplicationSettings` instances via `_SettingsWrapper._key`:

```python
_key = (
    settings.base_pair_scores.cache_key(),
    settings.match_weight.cache_key(),
    settings.run_weights.cache_key(),
    settings.primability_cutoff,
)
```

The cached 7-tuple
`(prim_denom, stab_denom, score_pairs, run_weights, prim_req, k0_mask, good_acgt_count)`
contains:

1. **`score_pairs`**: A length-`L` tuple of `(k_lookup, rem_max[k])` pairs,
   where `k_lookup` is a 256-entry tuple mapping ASCII template byte `b` to
   `(m[k] * S[p_k, b], S[p_k, b])` (populated for uppercase and lowercase
   characters of `Nucleotides.TEMPLATE`, `(0.0, 0.0)` elsewhere) and
   `rem_max[k]` is the suffix sum `sum_{j > k} max_b (m[j] * S[p_j, b])`.
2. **`run_weights`**: A dense length-`L` tuple `(r[0], r[1], ..., r[L - 1])`
   eliminating dictionary lookups inside the inner loop.
3. **Conservative Pruning Threshold (`prim_req`)**:
   ```python
   raw_req = prim_cutoff * prim_denom
   prim_req = raw_req - 1e-12 * abs(raw_req) - 1e-12
   ```
   The `1e-12` relative-plus-absolute slack guarantees that floating-point
   rounding during incremental summation can never prematurely prune a valid
   borderline origin, whilst the final strict acceptance test
   `primability > prim_cutoff and stability > stab_cutoff` remains exact.
4. **3'-Anchor Translation Mask (`k0_mask` and `good_acgt_count`)**: A 256-byte
   `bytes` mask where `k0_mask[b] = 1` iff
   `k0_table[b][0] + rem_max[0] >= prim_req` (else `0`), alongside
   `good_acgt_count = sum(mask_arr[c] for c in (65, 67, 71, 84))` counting how
   many canonical `A, C, G, T` template bytes can possibly pass at the `3'`-most
   position `k = 0`.

### 3.3 Lazy Byte-Buffer Scan, C-Level Pre-Filter, and Inner Loop (`iter_search`)

`Repliconf.template_seq` is a `@cached_property` that is **not** allocated
during `search()` or `iter_search()`. Instead, `_get_template_bytes(direction)`
assembles uppercase ASCII `bytes` directly from `template.seq_upper_bytes` and
`template.comp_upper_bytes` (reusing `template_seq` only if it was already
materialised).

For each strand (`FWD`, `REV`), `iter_search(chunk_size=4096)` chooses between
three execution regimes:

- **Impossible `3'` Anchor (`b"\x01" not in k0_mask`)**: skips the entire strand
  immediately.
- **Selective `3'` Pre-Filter (`good_acgt_count <= 2`)**: for each chunk
  `[chunk_start, chunk_end)`, translates the anchor slice in C and harvests
  candidate offsets with `bytes.find`:
  ```python
  anchored = seq_bytes[k0_offset + chunk_start : k0_offset + chunk_end].translate(
      k0_mask
  )
  pos = anchored.find(b"\x01")
  while pos != -1:
      append_hit(chunk_start + pos)
      pos = anchored.find(b"\x01", pos + 1)
  ```
  For typical canonical primers (`good_acgt_count == 1`), this rejects ~75% of
  all template positions in C before entering the Python scoring loop.
- **Direct Range Scan (`good_acgt_count >= 3`)**: iterates
  `range(chunk_start, chunk_end)` directly when `translate` + `find` would
  filter too few positions to amortise its overhead.

Each surviving candidate `i` executes a branch-lean inner loop using
`start_offset = primer_len - 1, step = -1` on `FWD` and
`start_offset = 0, step = +1` on `REV`:

```python
for k_lookup, r_max in score_pairs:
    prim_val, val = k_lookup[seq_bytes[seq_idx]]
    prim_num += prim_val
    if prim_num + r_max < prim_req:
        break
    if val > 0:
        run_len += 1
        run_score += val
    elif run_len > 0:
        stab_num += run_weights[run_len - 1] * run_score
        run_len = 0
        run_score = 0.0
    seq_idx += step
else:
    if run_len > 0:
        stab_num += run_weights[run_len - 1] * run_score
    primability = prim_num / prim_denom if prim_denom != 0 else 0.0
    stability = stab_num / stab_denom if stab_denom != 0 else 0.0
    if primability > prim_cutoff and stability > stab_cutoff:
        origin_list.append(DirIdx(direction, i, primability, stability))
```

Using Python's `for ... else:` avoids per-window boolean flags when a window is
pruned early. After each chunk of at most `chunk_size` positions (validated as a
positive non-boolean integer), `iter_search` yields `None` so callers can check
cancellation or update progress. `search()` simply drains `iter_search()`.

### 3.4 Context Alignment Formatting (`Repliconf.origin`, `format_context_alignment`)

- When `Repliconf.origin(var)` is called on a `FWD` site, it uses a single
  reverse slice `self.template_seq[FWD][end - 1 : i - 1 : -1]` (or
  `[end - 1 :: -1]` when `i == 0`), allocating one string instead of slicing and
  reversing into two.
- `format_context_alignment()` constructs a frozen `OriginContextAlignment`
  containing 1-based genomic boundary coordinates (wrapping modulo template
  length on circular templates), pipe/arrow markers, flanking sequences via
  `DNA.padded_slice()`, base-pair bond symbols (reversed for `FWD` display so
  they read `5' → 3'`), and an optional `3' → 5'` complementary strand when
  `improved_visualisation=True` on forward sites.

______________________________________________________________________

## 4. Amplicon Assembly, PCR Orchestration, and Rendering (`amplicon.py`, `pcr.py`)

Mathematical definitions:
[algorithms.md §4](algorithms.md#4-amplicon-prediction-and-quality-scoring).

### 4.1 `PCR` State Invariants (`pcr.py`)

- `PCR` stores `_primers: list[Primer]`,
  `_primer_repliconfs: dict[Primer, Repliconf]`, and owns an
  `AmpliconGenerator(template)`.
- `add_primer()` enforces unique names (`DuplicatedNameError`) and unique
  case-insensitive sequences (`DuplicatedSequenceError`). Both `add_primer()`
  and `remove_primer()` invalidate cached results via `self._amplicons.clear()`.
- `collect_primer_bindings(amplicons=None)` returns
  `(fwd_bindings, rev_bindings)` keyed by `(index, primer_name)` mapping to
  frozen `PrimerBinding` records. When `amplicons` (or `self._amplicons`) is
  non-empty, only sites participating in those amplicons are collected;
  otherwise every configured `Repliconf` is searched (if not already `searched`)
  and all candidate sites are returned.

### 4.2 `AmpliconGenerator` Fast Paths (`amplicon.py`)

- `AmpliconGenerator` maintains a parallel `_repliconf_set: set[Repliconf]` to
  reject duplicate configurations in `O(1)` (`DuplicateRepliconfError`) after
  verifying `self.template == repliconf.template` (`TemplateMismatchError`).
- `get_amplicons()` triggers `repliconf.search()` lazily for any unsearched
  configuration, flattens all origins into `all_fwd_origins` and
  `all_rev_origins`, and loops over their Cartesian product:
  1. On non-circular templates, skips `start.index >= end.index` before calling
     `_construct_amplicon_sequence()`.
  2. `_construct_amplicon_sequence()` calls `DNA.concat_slices()` with the
     `@cached_property` `rev_conf.rev_comp_primer`, avoiding repeated reverse
     complementation and sequence re-validation.
  3. `_origin_quality(idx, conf)` checks whether `idx.primability` and
     `idx.stability` are populated; if so, it calls
     `calculate_origin_quality(idx.primability, idx.stability, conf.settings)`
     directly—never touching `ReplicationOrigin` or `Repliconf.template_seq`.
     Only manually constructed `DirIdx` objects without cached scores fall back
     to `conf.origin(idx).quality`.

### 4.3 `Amplicon` Validation, Sorting, and GUI Bar Height Scaling

- `Amplicon` (`@dataclass(slots=True, frozen=True)`) validates
  `start.direction == FWD` (`InvalidStartDirectionError`),
  `end.direction == REV` (`InvalidEndDirectionError`), and
  `start.index < end.index or circular` (`InvalidIndexOrderError`) in
  `__post_init__`.
- Qualitative tier lookup scans `Amplicon._Q_SCORE_THRESHOLDS` (`300`, `700`,
  `1500`, `4000`, `inf`) mapping to `AmpliconQuality` (`StrEnum`) and verbose
  gel-visibility strings.
- `Amplicon.split_sequence(full_seq, fwd_len, rev_len)` (and `sequence_parts`)
  splits the assembled product into `(fwd_primer, middle, rev_primer)`.
- `sort_amplicons(amplicons, ranking_mode)` applies Python's Timsort with three
  lexicographic key tuples (`AmpliconRanking`):
  - `POSITION_THEN_LENGTH`: `(a.start.index, len(a.product), a.q_score)`
  - `QUALITY_SCORE`: `(a.q_score, a.start.index, len(a.product))`
  - `POSITION_THEN_QUALITY`: `(a.start.index, a.q_score, len(a.product))`
- **GUI Bar Scaling**
  ([`amplicon_drawing.py`](../src/amplifyp/gui/views/pcr/amplicon_drawing.py)):
  `_resolve_q_score()` combines `min_positive_q_score(amplicons)` with the
  `pcr_relative_q_score` setting to compute `Q_eff`, and
  `_bar_height_for_score(Q_eff)` maps `Q_eff` smoothly onto `[1.0, 8.0]` px:

```math
h(Q_{\text{eff}}) = \begin{cases}
8.0 & \text{if } Q_{\text{eff}} \le 0, \\[4pt]
1.0 + 7.0 \exp\!\left(-\dfrac{Q_{\text{eff}}}{800}\right) & \text{if } 0 < Q_{\text{eff}} < +\infty, \\[8pt]
1.0 & \text{if } Q_{\text{eff}} \text{ is non-finite}.
\end{cases}
```

______________________________________________________________________

## 5. Primer Dimer Engine (`dimer.py`)

Mathematical definitions:
[algorithms.md §5](algorithms.md#5-primer-dimer-hybridisation).

### 5.1 Dual-Path Alignment Scanner (`calculate_dimer_stats`)

Given sequences `s1`, `s2` with lengths `n1`, `n2`,
`start_pos = min(0, n2 - n1)` (when `n2 > 0`, else `0`):

- **ASCII Fast Path**
  (`s1.isascii() and s2.isascii() and n1 <= len(s1) and n2 <= len(s2)`): Fetches
  `lut = settings.weights.ascii_lut`, pre-encodes
  `b1_rev = s1[:n1].encode("ascii")[::-1]` and `b2 = s2[:n2].encode("ascii")`,
  and scans negative and non-negative shifts in two branch-free byte-slice
  loops:
  ```python
  for left_end in range(start_pos, 0):
      q = 0.0
      for c1_b, c2_b in zip(b1_rev[-left_end : -left_end + n2], b2, strict=False):
          q += lut[c1_b][c2_b]
      if q >= best_quality:
          best_quality, best_pos = q, left_end

  for left_end in range(n2):
      q = 0.0
      for c1_b, c2_b in zip(b1_rev, b2[left_end : left_end + n1], strict=False):
          q += lut[c1_b][c2_b]
      if q >= best_quality:
          best_quality, best_pos = q, left_end
  ```
- **General Fallback**: Iterates `range(start_pos, n2)` using scalar string
  indexing into `weights[c1, c2]`, treating `KeyError` as `0.0`.
- **Floating-Point Summation Order Note**: Although exact symmetry holds under
  symmetric integer matrices such as `DEFAULT_PRIMER_DIMER_WEIGHTS`, reversing
  `(s1, s2)` sums the identical base-pair terms in reverse order; with custom
  fractional symmetric floats, IEEE-754 rounding can differ in the last ULP and
  occasionally flip near-ties.

### 5.2 Reordering Semantics and Batch Memoisation

- **`generate_primer_dimer(p1, p2, settings, reorder=True)`**:
  - When `reorder=True` (used by `PrimerDimerGenerator` and `PrimerDesigner1D`),
    the shorter primer is placed in `primer_1` so `p1_pos` is always
    non-negative. When `len(p1) == len(p2)` and `p1 != p2`, both `(s1, s2)` and
    `(s2, s1)` are evaluated and the strictly higher-scoring orientation is
    retained (relevant for custom asymmetric weight matrices).
  - When `reorder=False` (used by `PrimerDesigner2D`), `p1` and `p2` keep their
    caller-supplied roles; `p1_pos` may be negative when `len(p1) > len(p2)`.
- **`PrimerDimerGenerator.analyse_primers()`**:
  - Pre-extracts `(p, len(p), p.seq_upper)` once per primer, then iterates all
    `M(M + 1) / 2` pairs via `itertools.combinations_with_replacement`.
  - Memoises `(best_quality, best_pos, overlap_len)` by ordered uppercase tuple
    `(s1, s2)` (after length normalisation and equal-length reverse-orientation
    check).
  - Retains pairs strictly satisfying `best_quality > threshold` and
    `overlap_len > min_overlap`, then sorts `self.primer_dimers` descending by
    `quality`.

### 5.3 Bond Symbols and Text Alignment Layout (`PrimerDimer`)

- `PrimerDimer.binding_strength_str` uses `weights.ascii_lut` when both
  sequences are ASCII (falling back to `weights[c1, c2]` otherwise), mapping
  `score < 0` to `" "`, `0 <= score < symbol_threshold` (default `10.0`) to
  `":"`, and `score >= symbol_threshold` to `"|"`.
- `PrimerDimer.format_alignment()` returns a frozen `DimerAlignment` indenting
  the `5' → 3'` top line (`primer_2`) by `max(0, -p1_pos)`, the `3' → 5'` bottom
  line (`primer_1` reversed) by `max(0, p1_pos)`, and the bond line by
  `3 + abs(p1_pos)`.

______________________________________________________________________

## 6. Melting Temperature Implementation (`melting.py`)

Mathematical definitions:
[algorithms.md §6](algorithms.md#6-primer-melting-temperature-tm-thermodynamics).

### 6.1 Import-Time Thermodynamic Lookup Tables

To eliminate per-call allocations and IUPAC expansion loops, `melting.py`
precomputes four module-level tables at import time:

- `_NN_THERMO_DATA_TUPLE`: maps 2-character tuples `(c1, c2)` over `ACGT` to
  `(dH, dS)` so `for dinuc in itertools.pairwise(seq):` performs direct tuple
  lookups without creating 2-character slices.
- `_IUPAC_NN_THERMO_DATA_TUPLE`: precomputes mean `(dH, dS)` for the 209
  dinucleotide pairs containing at least one degenerate IUPAC code. It is kept
  separate from `_NN_THERMO_DATA_TUPLE` (checked only on miss) so test doubles
  patching `_NN_THERMO_DATA_TUPLE` are never shadowed.
- `_TERMINAL_INIT_IUPAC`: maps all 15 IUPAC symbols to their mean terminal
  initiation `(dH, dS)`.
- `_IUPAC_GC_FRACTION`: maps all 15 IUPAC symbols to their expected GC fraction.

### 6.2 Numerical Safeguards in `_calculate_tm_sl_owczarzy_core`

1. **Log-Space Redundancy Scaling**: Instead of dividing `total_dna_conc_M` by
   an integer `redundancy_fold` (which overflows IEEE-754 `float` past ~512 `N`
   positions), callers pass
   `log_redundancy_fold = sum(math.log(len(IUPAC_BASES[b])) for b in seq)` and
   compute:
   ```python
   log_conc_term = math.log(total_dna_conc_M / conc_factor) - log_redundancy_fold
   ```
2. **Input Clamping**: Non-positive `dna_conc` falls back to `50.0 nM`; negative
   `monovalent_salt_conc`, `divalent_salt_conc`, and `dntp_conc` clamp to `0.0`.
3. **Zero-Tolerance Guards**: `math.isclose(..., 0.0, abs_tol=1e-9)` guards
   `[Mon⁺] ≈ 0` (setting `ratio = 999.0` to force the magnesium-dominant
   branch), `[Mg²⁺]_free ≈ 0`, and zero values for `dh`, `denom_1M`, `tm_1m_K`,
   `denom_corr`, or `tm_inv` (raising `InsufficientThermodynamicDataError`).
4. **Owczarzy Regime Simplification**: Across the entire `R_salt >= 0.22` domain
   (both mixed `0.22 <= R_salt < 6.0` and magnesium-dominant `R_salt >= 6.0`),
   the implementation applies Owczarzy et al. (2008) Equation 16 directly rather
   than switching to competitive-binding interpolation coefficients.

### 6.3 Method Dispatch, Fallback, and `TmRange` Estimation

- `calculate_tm(primer, settings, method, fallback_to_amplify4=True)` resolves
  `TmMethod(method)`. Short sequences (`len(seq) < 2`) return `0.0` directly in
  `calculate_tm_santalucia_1998_owczarzy_2008` without triggering fallback. Only
  `InsufficientThermodynamicDataError` triggers fallback to
  `calculate_tm_lander_amplify4` when `fallback_to_amplify4=True`.
- `calculate_tm_range(..., max_variants=4096)` returns a frozen slotted
  `TmRange(min_tm, mean_tm, max_tm, is_approximate, variant_count)`:
  - Validates `max_variants >= 1` (`ValueError`).
  - Short-circuits for `LANDER_AMPLIFY4`, `len(seq) < 2`, and non-degenerate
    `ACGT` primers (`is_approximate=False`).
  - **Exhaustive Branch (`variant_count <= max_variants`)**: iterates
    `itertools.product(*(IUPAC_BASES[b] for b in seq))`, invoking
    `_calculate_tm_sl_owczarzy_core` with shared `log_redundancy_fold` and
    `is_degenerate=False` so each concrete canonical variant receives its own
    palindromic symmetry check.
  - **DP Branch (`variant_count > max_variants`)**:
    `_select_dp_sequence(seq, t_ref_k, pick_max)` maintains a dict
    `scores: dict[str, float]` of at most 4 entries per sequence position and a
    `backpointers: list[dict[str, str]]` chain to reconstruct both extremal
    sequences in `O(L)` time and `O(L)` space, then clamps
    `min_tm = min(weakest_tm, mean_tm)` and
    `max_tm = max(strongest_tm, mean_tm)` with `is_approximate=True`.
- `calculate_tm_lander_amplify4` returns `0.0` when `len(seq) < 1`, looks up
  `settings.entropy[y, x]` and `settings.enthalpy[y, x]` (transposed
  `[next, current]` indexing matching Amplify 4's `Primer.swift`), converts
  `KeyError` into `InsufficientThermodynamicDataError`, and falls back to `50.0`
  for non-positive `dna_conc` or `monovalent_salt_conc`.

______________________________________________________________________

## 7. 1D & 2D Primer Designers and Cooperative Async Execution

Source modules:
[`primer_designer_1d.py`](../src/amplifyp/primer_designer_1d.py),
[`primer_designer_2d.py`](../src/amplifyp/primer_designer_2d.py), and
[`_async_helpers.py`](../src/amplifyp/_async_helpers.py). Mathematical
definitions: [algorithms.md §7](algorithms.md#7-truncation-based-primer-design).

### 7.1 Unified Sync/Async Lifecycle

Both `PrimerDesigner1D` and `PrimerDesigner2D` use `__slots__` and separate
state setup (`_initialise`) from execution (`_iter_analyse` generator yielding
`(done, total)` tuples):

- **Synchronous `__init__()`** calls `_initialise(...)` then drains
  `_iter_analyse(...)` in `_analyse()`.
- **Asynchronous `create_async(..., yield_interval=0.02)`** validates
  `yield_interval` via `validate_yield_interval()` (rejecting `bool`,
  non-finite, or negative values with `ValueError`), allocates an instance via
  `cls.__new__(cls)`, calls `_initialise(...)`, and drives `_iter_analyse(...)`
  through `run_cooperative_analysis()`.

Because both entry points run the identical `_iter_analyse()` generator,
filtering, progress callbacks (`on_progress(done, total)`), and partial-result
retention on abort (`aborted = True`) behave identically across sync and async
callers.

### 7.2 `PrimerDesigner1D` Short-Circuiting and Chunked Cancellation

For each truncation `current_seq` from
`dna.generate_truncations(min_length, mode)`:

1. Checks `cancel_event.is_set()` before evaluating the step; if set, marks
   `_aborted = True` and breaks (retaining steps already stored).
2. Computes `dimer = generator.generate_primer_dimer(primer, primer)` (using
   `reorder=True`) and evaluates non-strict upper bounds (`<=`) on `threshold`
   and `max_overlap`. Failing candidates skip `Repliconf` creation and template
   scanning completely.
3. For passing candidates when `template is not None`, drives
   `repliconf.iter_search()`, yielding `(done, total)` and polling
   `cancel_event` after **every 4,096-position chunk** so aborting during a
   large template scan returns promptly.
4. `best_score` calls `self.quality_score(sorted=True)[0]` (raising
   `RuntimeError` if empty), relying on Python's stable Timsort to preserve the
   earliest (longest) retained truncation on ties.

### 7.3 `PrimerDesigner2D` Multi-Level Caching and Pruning Pipeline

`PrimerDesigner2D` evaluates the `K_f × K_r` Cartesian grid using three caches
and four stages of short-circuit pruning:

1. **Forward Row Self-Dimer & `MAX` Row Skip**: Computes
   `d_ff = gen(fwd_p, fwd_p, reorder=False)` once per forward truncation (`K_f`
   calls total). Under `FilterMetric.MAX`, if `_fails_max_dimer(d_ff)` is True,
   the entire forward template scan and all `K_r` reverse pairings in that row
   are skipped (still advancing `done`, invoking `on_progress`, and polling
   `cancel_event` per pair).
2. **Lazy Reverse Self-Dimer Cache (`rev_dimer_cache`)**: A pre-sized list of
   length `K_r` caching `(rev_p, d_rr, rev_fails_max)` on first access (`<= K_r`
   calls total). Under `FilterMetric.MAX`, a failing reverse truncation skips
   its template scan and both cross-dimers on every subsequent row.
3. **Per-Sequence Origin Cache (`origin_cache`)**: A
   `dict[str, tuple[list[int], list[int], int]]` keyed by `primer.seq_upper`
   storing `(fwd_idx, rev_idx, self_count)`, populated lazily via
   `_iter_populate_origin_cache()` using chunked `Repliconf.iter_search()` with
   per-chunk cancellation checks. This caps template scans at `<= K_f + K_r`
   instead of `2 · K_f · K_r`. When `fwd_p.seq_upper == rev_p.seq_upper`,
   `rev_origins` aliases `fwd_origins` directly.
4. **Two-Pointer Linear Amplicon Counting (`_count_linear_amplicons`)**: Rather
   than constructing `AmpliconGenerator` or slicing product `DNA` objects,
   linear amplicon counts are computed in `O(|starts| + |ends|)` time and `O(1)`
   extra space via a monotone two-pointer sweep over the sorted origin index
   lists:
   ```python
   count = 0
   j = 0
   for s in starts:
       while j < n_ends and ends[j] <= s:
           j += 1
       if j == n_ends:
           break
       count += n_ends - j
   ```
5. **Pair Evaluation Order (`_evaluate_pair`)**: Enforces the combinatorial
   amplicon-count bounds (`1 <= amplicon_count <= max_amplicon_count`) *before*
   computing either cross-dimer. For surviving pairs, computes `d_fr` first;
   under `FilterMetric.MAX`, a failing `d_fr` skips `d_rf` completely. Under
   `FilterMetric.MEAN`, all four dimers are evaluated and checked against
   `step.mean_quality` and `step.mean_overlap`.

### 7.4 Cooperative Event-Loop Yielding (`_async_helpers.py` & GUI Integration)

`run_cooperative_analysis(steps, cancel_event=..., yield_interval=...)` drives
an `_iter_analyse()` iterator on a single-threaded `asyncio` loop:

- Performs one initial `await asyncio.sleep(0.001)`
  (`ASYNC_YIELD_SLEEP_SECONDS`) before starting work unless `cancel_event` is
  already set.
- Records `last_yield = time.monotonic()` and, at each yielded `(done, total)`
  checkpoint where `done < total` and not cancelled, sleeps `0.001` s only once
  `time.monotonic() - last_yield >= yield_interval` (default `0.02` s).
- Because yields occur strictly at step and search-chunk boundaries (and never
  after the final step `done == total`), `yield_interval` is a *minimum* spacing
  between yields rather than a hard preemption ceiling if an individual chunk
  exceeds `yield_interval`.
- In the Flet GUI
  ([`designer_1d_view.py`](../src/amplifyp/gui/views/designer_1d/designer_1d_view.py)
  and
  [`designer_2d_view.py`](../src/amplifyp/gui/views/designer_2d/designer_2d_view.py)),
  desktop and server runtimes execute the synchronous constructor on a daemon
  thread (falling back to the event loop if thread creation raises
  `RuntimeError`), whereas the single-threaded Pyodide/WebAssembly web build
  awaits `create_async(...)` directly on the event loop.

______________________________________________________________________

## 8. Algorithmic Complexity Summary

Let `N` be the template length, `M` the number of primers, `L` the maximum
primer length, `F` and `R` the total forward and reverse origins found across
all primers (`O_tot = F + R` for a single primer, `O_p` the maximum per-primer
origin count), `A` the number of predicted amplicons of mean length `L_amp`, `D`
the number of retained primer dimers, `V` the IUPAC redundancy fold of a primer,
and `K_f`, `K_r` the number of 1D/2D truncation steps:

| Operation                                 | Time Complexity                                                                    | Auxiliary Space Complexity                                   | Concrete Implementation Mechanism                                                                                                 |
| :---------------------------------------- | :--------------------------------------------------------------------------------- | :----------------------------------------------------------- | :-------------------------------------------------------------------------------------------------------------------------------- |
| `Repliconf.search()` (1 primer)           | `O(N · L)`                                                                         | `O(N + L + O_tot)`                                           | `@lru_cache` `L × 256` lookup table, lazy `template_seq` byte scan, C-level `translate`/`find` `3'` pre-filter & suffix-max prune |
| `PCR.predict_amplicons()` (`M` primers)   | `O(M · N · L + F · R + A · L_amp)`                                                 | `O(N + M · L + F + R + A · L_amp)`                           | Shared cached template bytes, inline `DirIdx` score caching (no `template_seq` build), `DNA.concat_slices()`                      |
| `calculate_dimer_stats()` (1 primer pair) | `O(L²)`                                                                            | `O(L)` (ASCII fast path) / `O(1)` (fallback)                 | Cached `256 × 256` `BasePairWeightsTbl.ascii_lut` with pre-encoded `bytes` inner `zip` scan                                       |
| `PrimerDimerGenerator.analyse_primers()`  | `O(M² · L² + D log D)`                                                             | `O(M² + D)`                                                  | Memoisation by ordered `(s_1, s_2)` uppercase sequence pairs                                                                      |
| `calculate_tm()` (either model)           | `O(L)`                                                                             | `O(L)` (canonical symmetry check) / `O(1)` (Lander/Amplify4) | Pre-keyed dinucleotide tuple tables `_NN_THERMO_DATA_TUPLE` & `_IUPAC_NN_THERMO_DATA_TUPLE`, log-space redundancy scaling         |
| `calculate_tm_range()` (SantaLucia/Owcz.) | `O(V · L)` (`V ≤ 4096`) / `O(L)` (`V > 4096`)                                      | `O(V + L)` (`V ≤ 4096`) / `O(L)` (`V > 4096`)                | Exact `itertools.product` enumeration up to `4,096`; 4-state `O(L)` Gibbs free-energy DP bounds above the cap                     |
| `PrimerDesigner1D` (`K_f` steps)          | `O(K_f · L²)` (or `O(K_f · (L² + N · L))` with template)                           | `O(K_f + N + L)`                                             | Early self-dimer pruning skips `Repliconf` scan on failed candidates; chunked `iter_search()` cancellation                        |
| `PrimerDesigner2D` (`K_f × K_r` grid)     | `O(K_f · K_r · L²)` (or `O((K_f + K_r) · N · L + K_f · K_r · (L² + O_p))` w/ tpl.) | `O(K_f · K_r)` (plus `O(N + (K_f + K_r) · O_p)` w/ template) | Per-primer `origin_cache` (`≤ K_f + K_r` scans) & `rev_dimer_cache`, `O(1)`/two-pointer amplicon counting, `MAX` short-circuit    |
