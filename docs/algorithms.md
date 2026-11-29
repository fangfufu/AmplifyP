# AmplifyP Core Algorithms Guide

This document describes the mathematical models, biophysical assumptions,
scoring matrices, coordinate conventions, and algorithmic optimisations that
power **AmplifyP**'s core library (`src/amplifyp/`).

AmplifyP is a cross-platform Python re-implementation and extension of William
Engels's **Amplify 4** software [1, 2]. It preserves Amplify 4's empirically
validated heuristics for polymerase chain reaction (PCR) priming, amplicon
efficiency estimation, and primer dimer detection, while adding modern
nearest-neighbour melting temperature thermodynamics [3, 4], exact
floating-point scoring (alongside an optional Amplify 4 compatibility mode), and
1D/2D truncation-based primer design engines.

## Overview of the Computational Pipeline

```mermaid
flowchart LR
    T["Template DNA<br/>(Linear or Circular)"] --> RC["Repliconf<br/>(Strand Padding & Search)"]
    P["Primers<br/>(5' to 3', IUPAC)"] --> RC
    RC --> RO["ReplicationOrigin<br/>(Primability, Stability, Quality)"]
    RO --> AG["AmpliconGenerator & PCR<br/>(Product Assembly & Q-Score)"]

    P --> PD["PrimerDimerGenerator<br/>(3'-Extendable Antiparallel Scoring)"]
    P --> TM["Melting Temperature (Tm)<br/>(SantaLucia/Owczarzy & Amplify 4)"]

    PD --> D1["PrimerDesigner1D<br/>(1D Terminal Truncation)"]
    RC -. "Optional origin filter" .-> D1
    PD --> D2["PrimerDesigner2D<br/>(2D Pairwise Truncation Grid)"]
    RC -. "Optional amplicon count filter" .-> D2
```

| Algorithmic Component                     | Core Module                                                                                                                        | Primary Classes / Functions                                                                                                               |
| :---------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------- | :---------------------------------------------------------------------------------------------------------------------------------------- |
| Sequence representation & IUPAC codes     | [`dna.py`](../src/amplifyp/dna.py)                                                                                                 | `DNA`, `Primer`, `Nucleotides`, `DNAType`, `DNADirection`                                                                                 |
| Directed template coordinates             | [`dir_idx.py`](../src/amplifyp/dir_idx.py)                                                                                         | `DirIdx`, `DirIdxDb`                                                                                                                      |
| Scoring tables & biophysical parameters   | [`settings.py`](../src/amplifyp/settings.py)                                                                                       | `BasePairWeightsTbl`, `LengthWiseWeightTbl`, `ReplicationSettings`, `PrimerDimerSettings`, `TMSettings`                                   |
| Replication origin evaluation             | [`origin.py`](../src/amplifyp/origin.py)                                                                                           | `ReplicationOrigin`, `calculate_origin_quality`, `Amplify4FwdOrigin`, `Amplify4RevOrigin`                                                 |
| Template padding & sliding-window search  | [`repliconf.py`](../src/amplifyp/repliconf.py)                                                                                     | `Repliconf`, `OriginContextAlignment`                                                                                                     |
| Amplicon synthesis & `Q`-score estimation | [`amplicon.py`](../src/amplifyp/amplicon.py)                                                                                       | `Amplicon`, `AmpliconGenerator`, `AmpliconQuality`, `AmpliconRanking`, `min_positive_q_score`, `sort_amplicons`                           |
| Reaction orchestration                    | [`pcr.py`](../src/amplifyp/pcr.py)                                                                                                 | `PCR`, `PrimerBinding`                                                                                                                    |
| Self-dimer & cross-dimer hybridisation    | [`dimer.py`](../src/amplifyp/dimer.py)                                                                                             | `PrimerDimer`, `DimerAlignment`, `PrimerDimerGenerator`, `calculate_dimer_stats`, `generate_primer_dimer`                                 |
| Melting temperature (`Tm`) models         | [`melting.py`](../src/amplifyp/melting.py)                                                                                         | `calculate_tm`, `calculate_tm_range`, `calculate_tm_santalucia_1998_owczarzy_2008`, `calculate_tm_lander_amplify4`, `TmMethod`, `TmRange` |
| 1D & 2D truncation primer design          | [`primer_designer_1d.py`](../src/amplifyp/primer_designer_1d.py), [`primer_designer_2d.py`](../src/amplifyp/primer_designer_2d.py) | `PrimerDesigner1D`, `PrimerDesigner2D`, `PrimerDimers2D`, `FilterMetric`                                                                  |

______________________________________________________________________

## 1. Sequence Representation and IUPAC Degeneracy

### 1.1 Nucleotide Alphabets and Validation

AmplifyP strips standard ASCII/Unicode whitespace and escaped whitespace
sequences (`\n`, `\r`, `\t`) via `clean_sequence()` on construction whilst
preserving character case for display (`DNA.seq`) and caching an uppercase
representation (`DNA.seq_upper`, aliasing `DNA.seq` directly when already
uppercase) for case-insensitive equality, hashing, and scoring. `DNA` also
lazily caches its uppercase ASCII bytes (`DNA.seq_upper_bytes`), complement
string (`DNA.complement_seq`), and uppercase complement ASCII bytes
(`DNA.comp_upper_bytes`), and constructs derived slices and concatenated
products through internal validated fast paths (`_from_validated`,
`concat_slices`) to avoid redundant validation.

Valid characters are partitioned in `Nucleotides` according to their IUPAC
ambiguity class:

| Code | Class      | Represented Bases | Complement | Degeneracy Fold | Allowed in `Primer` | Allowed in `DNA` (`LINEAR` / `CIRCULAR`) |
| :--- | :--------- | :---------------- | :--------- | :-------------: | :-----------------: | :--------------------------------------: |
| `G`  | `SINGLE`   | G                 | `C`        |        1        |         Yes         |                   Yes                    |
| `A`  | `SINGLE`   | A                 | `T`        |        1        |         Yes         |                   Yes                    |
| `T`  | `SINGLE`   | T                 | `A`        |        1        |         Yes         |                   Yes                    |
| `C`  | `SINGLE`   | C                 | `G`        |        1        |         Yes         |                   Yes                    |
| `M`  | `DOUBLE`   | A or C (amino)    | `K`        |        2        |         Yes         |                   Yes                    |
| `R`  | `DOUBLE`   | A or G (purine)   | `Y`        |        2        |         Yes         |                   Yes                    |
| `W`  | `DOUBLE`   | A or T (weak)     | `W`        |        2        |         Yes         |                   Yes                    |
| `S`  | `DOUBLE`   | C or G (strong)   | `S`        |        2        |         Yes         |                   Yes                    |
| `Y`  | `DOUBLE`   | C or T (pyrim.)   | `R`        |        2        |         Yes         |                   Yes                    |
| `K`  | `DOUBLE`   | G or T (keto)     | `M`        |        2        |         Yes         |                   Yes                    |
| `V`  | `TRIPLE`   | A, C, or G        | `B`        |        3        |         Yes         |                   Yes                    |
| `H`  | `TRIPLE`   | A, C, or T        | `D`        |        3        |         Yes         |                   Yes                    |
| `D`  | `TRIPLE`   | A, G, or T        | `H`        |        3        |         Yes         |                   Yes                    |
| `B`  | `TRIPLE`   | C, G, or T        | `V`        |        3        |         Yes         |                   Yes                    |
| `N`  | `WILDCARD` | G, A, T, or C     | `N`        |        4        |         Yes         |                   Yes                    |
| `-`  | `GAP`      | Alignment gap     | `-`        |        —        |         No          |                   Yes                    |

> [!NOTE]
> Although `DNA` templates accept all 15 IUPAC nucleotide codes plus `-` on
> construction, the replication origin weight table (`Nucleotides.TEMPLATE`)
> defines non-zero columns only for `G`, `A`, `T`, `C`, and `N`. Any gap (`-`)
> or multi-base IUPAC symbol on the template evaluates to a pairwise match score
> of `0.0` during origin scanning.

### 1.2 Strand Directionality, Redundancy, and Base Composition

- **Primer Orientation**: Every `Primer` enforces `DNAType.PRIMER` and
  `DNADirection.FWD` (`5' → 3'`), including across transforms such as
  `.reverse()` and `.complement()`. On a `DNA` instance, calling `.reverse()` or
  `.complement()` inverts its `DNADirection` (`FWD ↔ REV`), whilst calling
  `.reverse_complement()` applies both inversions and therefore preserves the
  original strand direction flag (`5' → 3'`).
- **Primer Redundancy (`Primer.redundancy_fold` &
  `Primer.redundant_base_count`)**: For a degenerate primer of length `L` with
  uppercase bases `b_0, b_1, ..., b_{L-1}`, `redundant_base_count` counts the
  positions where `b_k ∉ {G, A, T, C}`, and `redundancy_fold` gives the number
  of unique oligonucleotide species in an equimolar synthesis pool:

```math
\text{Redundancy Fold} = \prod_{k=0}^{L-1} d(b_k), \qquad
d(b) = \begin{cases}
4 & \text{if } b = \text{N}, \\
3 & \text{if } b \in \{\text{V, H, D, B}\}, \\
2 & \text{if } b \in \{\text{M, R, W, S, Y, K}\}, \\
1 & \text{if } b \in \{\text{G, A, T, C}\}.
\end{cases}
```

- **GC and AT Ratios**: `DNA.count_cg()` (and `DNA.ratio_cg()`) counts `C`, `G`,
  and the strong 2-fold code `S` (`C/G`), whilst `DNA.count_at()` (and
  `DNA.ratio_at()`) counts `A`, `T`, and the weak 2-fold code `W` (`A/T`). Other
  ambiguous codes (`M`, `R`, `Y`, `K`, `V`, `H`, `D`, `B`, `N`) are excluded
  from both numerators because their hydrogen-bond class is undetermined.

______________________________________________________________________

## 2. Template Padding and Coordinate Geometry

### 2.1 Biological Rationale for Boundary Padding

In experimental PCR, a primer frequently carries a `5'` sequence tail that does
not match the template—such as a restriction endonuclease site, an adapter
overhang, or a cloning homology arm—whilst its `3'` region anneals cleanly near
the end of a linear template and primes synthesis. Conversely, on a circular
template (such as a plasmid or mitochondrial genome), a primer binding site may
straddle the arbitrary coordinate origin where base `N - 1` wraps back to base
`0`.

To discover both overhanging linear binding sites and origin-crossing circular
binding sites in a single uniform scan without special-casing boundary slices,
`Repliconf` defines two padded search strands (materialised lazily as strings on
`template_seq` when needed, or assembled directly as uppercase ASCII byte
buffers during scanning), where `N = len(template)` and `L = len(primer)`
(rejecting primers whose length changes under uppercase normalisation with a
`ValueError`).

### 2.2 Pre-Processed Sense and Antisense Search Strands

Let `T` denote the `5' → 3'` sense strand of the template (`len(T) = N`),
`comp(·)` denote base-by-base Watson–Crick complementation (without reversal),
and `L = len(P)` denote the primer length:

1. **Linear (or Primer) Template**:
   - `template_seq[FWD] = ("-" * L) + T` — prepends `L` gap characters (`-`) to
     the `5'` end of the sense strand.
   - `template_seq[REV] = comp(T) + ("-" * L)` — appends `L` gap characters to
     the `3'` end of the complemented sense strand (yielding the antisense
     strand ordered `3' → 5'` from left to right).
   - Both padded strands have length `N + L`, yielding `(N + L) - L + 1 = N + 1`
     candidate window start indices `i ∈ {0, 1, ..., N}`.
2. **Circular Template** (for `L > 0`):
   - `template_seq[FWD] = T[-L:] + T` — wraps the last `min(L, N)` bases of `T`
     onto the `5'` end.
   - `template_seq[REV] = comp(T) + comp(T)[:L]` — wraps the first `min(L, N)`
     bases of `comp(T)` onto the `3'` end.
   - Both padded strands have length `N + min(L, N)`: for normal primers
     (`L ≤ N`), this equals `N + L` and yields `N + 1` candidate start indices
     `i ∈ {0, 1, ..., N}` (if `L > N`, `range()` spans `max(0, 2N - L + 1)`
     positions).

### 2.3 Unifying Forward and Reverse Search via `3' → 5'` Indexing

DNA polymerase initiates synthesis exclusively from the primer's `3'-OH`
terminus. Consequently, positional weights must always be anchored at the `3'`
end (`k = 0`) regardless of primer length `L`. AmplifyP achieves this by
reversing the primer once (`p_rev = P[::-1]`, so `p_rev[0]` is the `3'`-most
primer base and `p_rev[L - 1]` is the `5'`-most primer base) and evaluating
**sequence identity** against the two pre-processed strands:

- **Forward (`DNADirection.FWD`) Search**: A forward primer anneals to the
  antisense (`3' → 5'`) strand, meaning its `5' → 3'` sequence is **identical**
  to the local `5' → 3'` sense strand `T`. At candidate index `i`, the window
  `template_seq[FWD][i : i + L]` is read in reverse (`seq_idx = i + L - 1 - k`
  for `k = 0, ..., L - 1`), aligning the `3'` end of the sense window with
  `p_rev[0]`.
- **Reverse (`DNADirection.REV`) Search**: A reverse primer anneals to the sense
  (`5' → 3'`) strand in antiparallel `3' ← 5'` orientation, meaning its
  `3' → 5'` reversed sequence `p_rev` is **complementary** to the sense
  strand—and therefore **identical** to `template_seq[REV]`. At candidate index
  `i`, the window `template_seq[REV][i : i + L]` is read left-to-right
  (`seq_idx = i + k` for `k = 0, ..., L - 1`), aligning `template_seq[REV][i]`
  directly with `p_rev[0]`.

### 2.4 Interpretation of `DirIdx` Coordinates

Because `template_seq[FWD]` is shifted right by `L` padding characters whereas
`template_seq[REV]` starts unshifted at `T[0]`, the recorded index `i` in
`DirIdx(direction, i)` has a clean geometric meaning in 0-based unpadded
template coordinates `T[0 .. N - 1]`:

- For a **Forward origin** `start = DirIdx(FWD, i)`: the forward primer binds
  `T[i - L : i]` (with `L - i` bases overhanging past `T[0]` if `i < L`), so `i`
  is the **first template base immediately downstream (`3'`) of the forward
  primer**.
- For a **Reverse origin** `end = DirIdx(REV, j)`: the reverse primer binds
  `T[j : j + L]` (with `(j + L) - N` bases of its `5'` tail overhanging past
  `T[N - 1]` if `j > N - L`), so `j` is the **template position paired with the
  reverse primer's `3'`-most base**—i.e. one past the last internal template
  base upstream of the reverse primer.

Therefore, for any non-wrapping amplicon between `start = DirIdx(FWD, i)` and
`end = DirIdx(REV, j)` with `i < j`, the internal amplified template sequence
between the two primers is simply the Python slice **`T[i : j]`**!

```text
Example: Linear template T = "ACCTCCTAGGAGGTTT" (N = 16), primer P = "CCT" (L = 3)

0-based T index:        0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15
Sense T (5'->3'):       A C C T C C T A G G  A  G  G  T  T  T

template_seq[FWD]:  - - - A C C T C C T A G  G  A  G  G  T  T  T
FWD index:          0 1 2 3 4 5 6 7 ...
                        [C C T]                 -> FWD hit at i = 4 (binds T[1:4])
                              [C C T]           -> FWD hit at i = 7 (binds T[4:7])

template_seq[REV]:        T G G A G G A T C C  T  C  C  A  A  A  -  -  -
REV index:                0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
                                        [C C  T]          -> REV hit at j = 7  (3'<-5' binds T[7:10])
                                              [C  C  T]   -> REV hit at j = 10 (3'<-5' binds T[10:13])

Amplicon (i = 4, j = 7):  P ("CCT") + T[4:7] ("CCT") + rev_comp(P) ("AGG") = "CCTCCTAGG" (9 bp)
```

______________________________________________________________________

## 3. Replication Origin Scoring

At each candidate position, `ReplicationOrigin` evaluates a primer sequence
`p_0, p_1, ..., p_{L-1}` (indexed `3' → 5'`) against an equal-length target
slice `t_0, t_1, ..., t_{L-1}` (already oriented to match `3' → 5'` sense
identity).

### 3.1 Pairwise Nucleotide Match Matrix (`DEFAULT_BASE_PAIR_WEIGHTS`)

Base-pair compatibility `S(p, t)` is defined by a `15 × 5` matrix mapping primer
bases (rows) against template bases `G`, `A`, `T`, `C`, `N` (columns), with gap
`-` (and any unrecognised template byte) assigned `0`:

| Primer Base (`p`) | Possible Bases | `t = G` | `t = A` | `t = T` | `t = C` | `t = N` | `t = -` | Row Max `M(p)` |
| :---------------: | :------------- | ------: | ------: | ------: | ------: | ------: | ------: | -------------: |
|        `G`        | G              |     100 |       0 |       0 |       0 |      30 |       0 |            100 |
|        `A`        | A              |       0 |     100 |       0 |       0 |      30 |       0 |            100 |
|        `T`        | T              |       0 |       0 |     100 |       0 |      30 |       0 |            100 |
|        `C`        | C              |       0 |       0 |       0 |     100 |      30 |       0 |            100 |
|        `M`        | A, C           |       0 |      70 |       0 |      70 |      30 |       0 |             70 |
|        `R`        | A, G           |      70 |      70 |       0 |       0 |      30 |       0 |             70 |
|        `W`        | A, T           |       0 |      70 |      70 |       0 |      30 |       0 |             70 |
|        `S`        | C, G           |      70 |       0 |       0 |      70 |      30 |       0 |             70 |
|        `Y`        | C, T           |       0 |       0 |      70 |      70 |      30 |       0 |             70 |
|        `K`        | G, T           |      70 |       0 |      70 |       0 |      30 |       0 |             70 |
|        `V`        | A, C, G        |      50 |      50 |       0 |      50 |      30 |       0 |             50 |
|        `H`        | A, C, T        |       0 |      50 |      50 |      50 |      30 |       0 |             50 |
|        `D`        | A, G, T        |      50 |      50 |      50 |       0 |      30 |       0 |             50 |
|        `B`        | C, G, T        |      50 |       0 |      50 |      50 |      30 |       0 |             50 |
|        `N`        | G, A, T, C     |      30 |      30 |      30 |      30 |      30 |       0 |             30 |

Notice the role of the row maximum `M(p) = max_b S(p, b)`:

- When a degenerate primer base matches one of its intended nucleotides on the
  template (for example, `M` against `A`), `S(M, A) = 70` equals `M(M) = 70`, so
  the site can still achieve a `1.0` normalised score—meaning a degenerate
  primer pool is **not** penalised relative to a non-degenerate primer when an
  individual molecule in the pool matches the target.
- Conversely, an ambiguous base carries less weight (`70`, `50`, or `30` vs
  `100`) in the weighted sum relative to unambiguous bases within the same
  primer, so a mismatch at an unambiguous `3'` base penalises the score more
  sharply than a mismatch at an `N` position.
- When the **template** contains an unknown base `N` paired against a standard
  primer base (e.g. `G`), `S(G, N) = 30 < M(G) = 100`, appropriately discounting
  the match due to template sequence uncertainty.

### 3.2 Primability (`primability`)

**Primability** (`P ∈ [0, 1]`) models the ability of DNA polymerase to initiate
strand extension from the primer's `3'` end. It is a position-weighted ratio of
achieved pairwise match scores to the maximum attainable score for that primer:

```math
P = \frac{\sum_{k=0}^{L-1} m_k \cdot S(p_k, t_k)}{\sum_{k=0}^{L-1} m_k \cdot M(p_k)}
```

(returning `0.0` if the denominator is zero), where `k = 0` is the `3'`-most
base and `m_k` is looked up in `DEFAULT_MATCH_WEIGHTS` (`LengthWiseWeightTbl`):

| `3'` Offset `k`     |   0 |   1 |   2 |   3 |   4 |   5 |   6 |   7 |   8 |   9 |  10 |  11 |  12 |  13 |  14 | `≥ 15` (Default) |
| :------------------ | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | ---------------: |
| `1`-Based `3'` Pos. |   1 |   2 |   3 |   4 |   5 |   6 |   7 |   8 |   9 |  10 |  11 |  12 |  13 |  14 |  15 |           `≥ 16` |
| Match Weight `m_k`  |  30 |  20 |  10 |  10 |   9 |   9 |   8 |   7 |   6 |   5 |   5 |   4 |   3 |   2 |   1 |                1 |

Because `m_0 = 30` and `m_1 = 20`, the terminal two bases at the `3'` end carry
as much weight (`50`) as fifty bases in the `5'` tail (`k ≥ 14`), capturing the
severe experimental sensitivity of Taq and proofreading polymerases to `3'`
terminal mismatches.

### 3.3 Duplex Stability (`stability`)

**Stability** (`Z ∈ [0, 1]`) models the overall structural and co-operative
base-stacking strength of the primer–template duplex. Rather than weighting
positions by distance from the `3'` end, it partitions all matching positions
(`S(p_k, t_k) > 0`) into maximal contiguous **runs** `R_1, R_2, ..., R_G`
separated by mismatches or gaps (`S(p_k, t_k) == 0`).

Let `ℓ_g = |R_g| ≥ 1` denote the length of contiguous matching run `g`. Each run
multiplies its internal base-pair score sum by a run-length weight `r_{ℓ_g - 1}`
from `DEFAULT_RUN_WEIGHTS`, normalised against a single unbroken run of length
`L`:

```math
Z = \frac{\sum_{g=1}^{G} r_{\ell_g - 1} \sum_{k \in R_g} S(p_k, t_k)}{r_{L - 1} \sum_{k=0}^{L-1} M(p_k)}
```

(returning `0.0` if the denominator is zero).

| Contiguous Run Length `ℓ` | 0-Based Key `ℓ - 1` | Run Weight `r_{ℓ - 1}` |
| :-----------------------: | :-----------------: | ---------------------: |
|             1             |          0          |                    100 |
|             2             |          1          |                    150 |
|             3             |          2          |                    175 |
|             4             |          3          |                    182 |
|      `≥ 5` (Default)      |        `≥ 4`        |                    186 |

Isolated single-base matches (`r_0 = 100`) contribute barely half as much per
base (`100 / 186 ≈ 53.8%`) as contiguous duplex stretches of five or more base
pairs (`r_4 = 186`), reflecting the thermodynamic requirement for uninterrupted
nearest-neighbour base stacking.

> [!IMPORTANT]
> **Amplify 4 Source vs Documentation Note**: The stability equation above is a
> direct port of Amplify 4's Swift implementation, which differs from the
> simplified equation described in the original Amplify 4 `README`. Preserving
> the exact run-group accumulation from Amplify 4's source code guarantees
> identical origin predictions on Amplify 4 benchmark reactions.

### 3.4 Cutoff Filtering, Origin Quality, and Amplify 4 Compatibility Mode

During `Repliconf.search()`, a candidate position is accepted as a valid
replication origin if and only if it **strictly** exceeds both configured
cutoffs:

```math
P > c_P \quad \text{and} \quad Z > c_Z
```

where the defaults are `c_P = 0.80` (`DEFAULT_PRIMABILITY_CUTOFF`) and
`c_Z = 0.40` (`DEFAULT_STABILITY_CUTOFF`).

Once accepted, primability and stability are combined by
`calculate_origin_quality()` (exposed on `ReplicationOrigin.quality`) into a
single **origin quality** score `q` rescaled against the cutoff sum
`C = c_P + c_Z`:

- **Standard Floating-Point Mode (`amplify4_compatibility_mode = False`,
  default)**:

```math
q = \begin{cases}
\dfrac{P + Z - (c_P + c_Z)}{2 - (c_P + c_Z)} & \text{if } c_P + c_Z \neq 2, \\[8pt]
0.0 & \text{if } c_P + c_Z = 2.
\end{cases}
```

- **Amplify 4 Compatibility Mode (`amplify4_compatibility_mode = True`)**:
  Amplify 4 stored primability and stability as integer percentages (`0`–`100`)
  before computing origin quality. When compatibility mode is enabled, AmplifyP
  truncates both scores to two decimal places prior to combining them:

```math
P_{\text{amp4}} = \frac{\text{trunc}(100 P)}{100}, \qquad
Z_{\text{amp4}} = \frac{\text{trunc}(100 Z)}{100}, \qquad
q_{\text{amp4}} = \frac{P_{\text{amp4}} + Z_{\text{amp4}} - (c_P + c_Z)}{2 - (c_P + c_Z)}
```

For any origin passing the cutoffs (when `c_P + c_Z < 2`), `q ∈ (0, 1]`, with
`q = 1.0` achieved only when `P = 1.0` and `Z = 1.0`. If `ReplicationOrigin` is
evaluated directly on a sub-cutoff site, `q` can be zero or negative.

For visual alignment rendering (`ReplicationOrigin.binding_strength_str`), let
`S_max = max_{p, t} S(p, t)` (`100` under default weights). Each aligned pair
`(p_k, t_k)` renders as:

- `|` if `S(p_k, t_k) ≥ S_max` (exact canonical base match),
- `:` if `0 < S(p_k, t_k) < S_max` (degenerate or `N` match),
- `' '` (space) if `S(p_k, t_k) == 0` (mismatch or gap).

### 3.5 Sliding-Window Search Optimisations

Because `Repliconf.search()` executes up to `2(N + 1)` window evaluations of
length `L`—and is invoked repeatedly during multiplex PCR and 1D/2D primer
truncation sweeps—it includes five key optimisations:

1. **Precomputed ASCII Lookup Tables (`_get_scoring_tables`)**: An
   `@lru_cache(maxsize=128)` helper keyed on the reversed uppercase primer
   sequence and an immutable content snapshot of the replication settings
   (`_SettingsWrapper`, hashing the `cache_key()` values of `base_pair_scores`,
   `match_weight`, and `run_weights`, plus `primability_cutoff`) precomputes
   both denominators (`prim_denom`, `stab_denom`), a length-`L` `run_weights`
   tuple, and `score_pairs` pairing each 256-entry lookup table
   `k_lookup[ascii_code] = (m_k * S(p_k, b), S(p_k, b))` (populated for both
   uppercase and lowercase ASCII codes of `Nucleotides.TEMPLATE`) with its
   remaining-weight bound `rem_max[k]`. Keying settings by content rather than
   object identity lets separately constructed but equal settings share cached
   tables.
2. **Lazy `template_seq` and Direct Byte-Buffer Scan**: `Repliconf.template_seq`
   is a lazy `@cached_property` and is not allocated during `search()` or
   `iter_search()`. Instead, `_get_template_bytes(direction)` builds the padded
   uppercase ASCII `bytes` buffer directly from `DNA.seq_upper_bytes` and
   `DNA.comp_upper_bytes` (cached once on `template` and shared across all
   primers), allowing the inner loop to index `k_lookup[seq_bytes[seq_idx]]`
   directly by integer byte value with `step = -1` (`FWD`) or `step = +1`
   (`REV`), avoiding per-window string slicing, reversal allocations, case
   conversion, and dictionary hashing.
3. **C-Level First-Position Pre-Filter and Remaining-Weight Pruning**: From
   `raw_req = primability_cutoff · prim_denom`, the cached tables derive a
   conservative pruning threshold
   `prim_req = raw_req - 1e-12 · |raw_req| - 1e-12` (so floating-point rounding
   cannot prematurely prune borderline sites whilst the final acceptance test
   `primability > prim_cutoff` remains exact) and a 256-byte translation table
   `k0_mask` mapping template bytes whose `3'`-most contribution
   `m_0 · S(p_0, b)` plus `rem_max[0]` reaches `prim_req` to `0x01` (and all
   others to `0x00`). When `0x01` is absent from `k0_mask`, both strands are
   skipped immediately; when at most two of `A`, `C`, `G`, `T` pass
   (`good_acgt_count <= 2`), each chunk filters its anchor slice in C via
   `bytes.translate(k0_mask)` and `bytes.find(b"\x01")`. Inside the inner loop,
   `rem_max[k]` stores the suffix sum of maximum achievable per-position
   primability scores over `Nucleotides.TEMPLATE` for positions `j > k`,
   aborting a window as soon as `prim_num + rem_max[k] < prim_req`.
4. **Inline Score Caching on `DirIdx`**: Accepted origins store their computed
   `primability` and `stability` directly inside frozen `@dataclass(slots=True)`
   `DirIdx` instances (with `compare=False` so coordinate equality and hashing
   remain purely positional). During amplicon generation, `AmpliconGenerator`
   passes these cached scores straight to `calculate_origin_quality()`—skipping
   both `ReplicationOrigin` instantiation and `template_seq` materialisation—and
   `Repliconf.origin()` likewise forwards them to avoid redundant rescoring.
5. **Chunked Cooperative Execution (`iter_search`)**: The scan is exposed as
   `iter_search(chunk_size=4096)` (where `chunk_size` must be a positive
   non-boolean integer), which evaluates at most `chunk_size` candidate
   positions per strand before yielding, so single-threaded callers (such as a
   Flet event loop running in WebAssembly) can flush progress and process
   cancellation requests between chunks. `search()` simply consumes the iterator
   to completion.

______________________________________________________________________

## 4. Amplicon Prediction and Quality Scoring

### 4.1 Single-Primer and Multiplex Origin Pairing

`PCR` creates one `Repliconf` per added primer (enforcing unique primer names
and case-insensitive sequences) and registers all configurations with
`AmpliconGenerator`. Because every `Repliconf` searches **both** `FWD` and `REV`
strands, `AmpliconGenerator.get_amplicons()` evaluates the full Cartesian
product of all discovered forward origins `(fwd_conf, start)` and all discovered
reverse origins `(rev_conf, end)` across the entire primer pool. This naturally
predicts:

- Standard two-primer amplicons (`fwd_conf != rev_conf`),
- Single-primer amplicons (`fwd_conf == rev_conf`) where inverted-repeat sites
  allow one oligonucleotide to prime both strands, and
- Off-target or multiplex products arising from secondary binding sites.

### 4.2 Linear vs Circular Product Assembly

Given `start = DirIdx(FWD, i)` and `end = DirIdx(REV, j)` on template `T` of
length `N`:

1. **Direct (Non-Wrapping) Product (`i < j`, Linear or Circular Template)**:
   - Valid on both `DNAType.LINEAR` (or `DNAType.PRIMER`) and
     `DNAType.CIRCULAR`.
   - Product sequence: `P_fwd + T[i : j] + rev_comp(P_rev)`, marked
     `circular = False`.
2. **Origin-Wrapping Product (`i ≥ j` on `DNAType.CIRCULAR`)**:
   - Valid only when `T.type == DNAType.CIRCULAR` (skipped on non-circular
     templates because divergent or abutting `3'` ends cannot amplify
     exponentially across free ends).
   - Product sequence wraps across coordinate `0`:
     `P_fwd + T[i:] + T[:j] + rev_comp(P_rev)`, marked `circular = True`.
   - Note that when `i == j` on a circular template, synthesis traverses the
     entire plasmid circumference (`T[i:] + T[:i]`, internal length `N`).

Both branches assemble the linear product via `DNA.concat_slices()` using the
cached `Repliconf.rev_comp_primer` property, avoiding intermediate `DNA` slice
allocations and re-validation.

> [!NOTE]
> The synthesised product always incorporates the exact primer sequences `P_fwd`
> and `rev_comp(P_rev)` at its `5'` and `3'` ends rather than the underlying
> template bases at the binding sites. This matches experimental PCR, where
> primer mismatches and `5'` overhang tails become fixed into exponentially
> amplified daughter strands.

### 4.3 Amplicon Quality Score (`Q`), Tiers, and Ranking

Let `L_int` denote the inter-primer template length
(`len(product) - len(P_fwd) - len(P_rev)`), and let `q_fwd` and `q_rev` denote
the `ReplicationOrigin.quality` scores at `start` and `end`. AmplifyP defines
the amplicon quality score `Q` (`q_score`) following Amplify 4:

```math
Q = \begin{cases}
\dfrac{L_{\text{int}}}{(q_{\text{fwd}} \cdot q_{\text{rev}})^2} & \text{if } q_{\text{fwd}} \cdot q_{\text{rev}} \neq 0, \\[8pt]
+\infty & \text{if } q_{\text{fwd}} \cdot q_{\text{rev}} = 0.
\end{cases}
```

Key properties of `Q`:

- **Lower `Q` indicates higher predicted amplification efficiency.**
- When both primers match perfectly (`q_fwd = q_rev = 1.0`), `Q = L_int` (the
  internal fragment length in base pairs).
- Suboptimal priming (`q < 1`) inflates `Q` via an inverse-square penalty
  `(q_fwd · q_rev)^{-2}`, modelling how poor annealing efficiency compounds
  across thermal cycles, whilst longer fragments proportionally increase `Q` due
  to polymerase extension time and processivity constraints.

`Amplicon` classifies `Q` into five qualitative tiers (`AmpliconQuality`):

| `Q` Score Interval | Tier (`AmpliconQuality`) | Verbose Gel Interpretation                                         |
| :----------------- | :----------------------- | :----------------------------------------------------------------- |
| `Q < 300`          | `good`                   | `good amplification`                                               |
| `300 ≤ Q < 700`    | `okay`                   | `okay amplification`                                               |
| `700 ≤ Q < 1500`   | `moderate`               | `moderate amplification`                                           |
| `1500 ≤ Q < 4000`  | `weak`                   | `weak amplification — might be visible on an agarose gel`          |
| `Q ≥ 4000`         | `very weak`              | `very weak amplification — probably not visible on an agarose gel` |

When **Relative `Q`** display is enabled, `min_positive_q_score(amplicons)`
finds `Q_min = min { Q > 0 : Q finite }`; if such a `Q_min` exists, it computes
`Q_eff = (Q / Q_min) · 100` (normalising the best product in the reaction to
`100.000`). Otherwise (when **Relative `Q`** is disabled or no positive finite
`Q` exists), `Q_eff = Q`. Qualitative tier labels evaluate `Q_eff` against the
standard `Q` thresholds above, and amplicon bar heights in the PCR diagram scale
smoothly over `[1.0, 8.0]` px via an exponential decay curve:

```math
h(Q_{\text{eff}}) = \begin{cases}
8.0 & \text{if } Q_{\text{eff}} \le 0, \\[4pt]
1.0 + 7.0 \exp\!\left(-\dfrac{Q_{\text{eff}}}{800}\right) & \text{if } 0 < Q_{\text{eff}} < +\infty, \\[8pt]
1.0 & \text{if } Q_{\text{eff}} \text{ is non-finite}.
\end{cases}
```

Predicted amplicons can be ordered via `sort_amplicons` under three
lexicographic `AmpliconRanking` modes:

1. `Position, then length` (default): `(start.index, len(product), q_score)`
2. `Quality score`: `(q_score, start.index, len(product))`
3. `Position, then quality`: `(start.index, q_score, len(product))`

______________________________________________________________________

## 5. Primer Dimer Hybridisation Analysis

### 5.1 Biological Rationale: `3'`-Extendable Dimers

Two primers in solution can transiently hybridise either to another copy of the
same oligonucleotide (**self-dimer**) or to a different primer
(**cross-dimer**). However, a transient hybrid only sequesters polymerase and
generates competing artefact amplicons when at least one primer's **`3'-OH`
terminus** is base-paired against the partner strand so DNA polymerase can
extend it (`5' → 3'`). Alignments where only the `5'` regions overlap—leaving
unannealed `3'` single-stranded tails on both strands—cannot be extended by
polymerase.

Accordingly, AmplifyP (following Amplify 4) evaluates only **`3'`-extendable
antiparallel alignments**.

### 5.2 `3'`-Extendable Sliding Alignment (`calculate_dimer_stats`)

Given uppercase primer sequences `s_1` of length `n_1` and `s_2` of length
`n_2`, AmplifyP evaluates every antiparallel alignment where **at least one
primer's `3'` terminus is base-paired against the partner strand**:

- All `min(n_1, n_2)` mutual `3'`-to-`3'` overlaps (where both `3'` ends lie
  within the overlap), and
- All `|n_1 - n_2|` internal alignments where the entire shorter primer anneals
  against the longer primer (the shorter primer's `3'` end is paired and
  extendable, whilst the longer primer's `3'` end overhangs unpaired).

Pure `5'`-to-`5'` overlaps (where neither `3'` end is paired) are excluded.
Parameterised by the 0-based position `p` of `s_1`'s `3'` terminus
(`s_1[n_1 - 1]`, oriented `3' → 5'`) relative to `s_2`'s `5'` terminus
(`s_2[0]`, oriented `5' → 3'`), the evaluated positions are
`p ∈ {min(0, n_2 - n_1), ..., n_2 - 1}` when `n_2 > 0` (totalling
`max(n_1, n_2)` positions; negative `p` values occur when `n_1 > n_2` and
`s_1`'s `3'` end overhangs left of `s_2`'s `5'` end whilst `s_2`'s `3'` end is
paired internally inside `s_1`):

```text
s2 (5'->3'):   5'- G T G G G T A T C A C A A A T T T G G G -3'   (n2 = 20)
                           |   | | | | | | | |   |               (p = 8, overlap = 12)
s1 (3'->5'):           3'- G G G T T T A A A C A C T A T G G G T G -5'
```

At alignment position `p`, let `r_1 = max(0, -p)` and `r_2 = max(0, p)`. The
antiparallel overlap length is:

```math
\omega(p) = \min(n_1 - r_1,\, n_2 - r_2)
```

and the dimer quality score `D(p)` sums pairwise interaction weights `W` across
the `ω(p)` overlapping base pairs:

```math
D(p) = \sum_{u=0}^{\omega(p) - 1} W\bigl(s_1[n_1 - 1 - r_1 - u],\, s_2[r_2 + u]\bigr)
```

The optimal alignment selects `p*` maximising `D(p)`:

- **Tie-Breaking towards `3'`–`3'` Overlap**: The scan updates `best_pos = p`
  whenever `D(p) ≥ best_quality`. Because `p` increases monotonically from
  `min(0, n_2 - n_1)` to `n_2 - 1` (corresponding to increasing constant index
  sum `c = i + j = (n_1 - 1) + p` from `min(n_1, n_2) - 1` to `n_1 + n_2 - 2`),
  ties favour larger `c`—the shorter, more `3'`-proximal overlap where **both**
  primers' `3'` ends lie near the duplex boundary and can prime bilateral
  extension.
- **Symmetry and Reordering (`generate_primer_dimer`)**:
  - Because both `(s_1, s_2)` and `(s_2, s_1)` scan the exact same
    `max(n_1, n_2)` index sums `c ∈ [min(n_1, n_2) - 1, n_1 + n_2 - 2]` in the
    same tie-breaking order—summing each duplex's base-pair weights in opposite
    directions—`calculate_dimer_stats` is **strictly symmetrical** in exact
    arithmetic (and for integer weights such as `DEFAULT_PRIMER_DIMER_WEIGHTS`)
    under any symmetric weight matrix (`W(a, b) = W(b, a)`): both orientations
    yield the same `quality`, the same `overlap`, the same physical alignment
    `(n_1 - 1) + p_1 = (n_2 - 1) + p_2`, and reversed `binding_strength_str`
    (the identical duplex rotated 180°). Under floating-point arithmetic with
    fractional symmetric weights, however, reversing the argument order sums the
    same terms in reverse order and may produce slightly different results (and
    potentially alter near-ties) due to summation rounding.
  - When `reorder = True` (default in `PrimerDimerGenerator` and
    `PrimerDesigner1D`), the shorter primer is placed as `s_1` (`n_1 ≤ n_2`) so
    `p` is always non-negative. When `n_1 == n_2` and `s_1 != s_2`, both
    `(s_1, s_2)` and `(s_2, s_1)` are evaluated and the strictly higher-scoring
    orientation is retained (relevant for custom asymmetric weight matrices).
  - When `reorder = False` (used in `PrimerDesigner2D`), `p1` is retained as
    `primer_1` and `p2` as `primer_2` without swapping, whilst still evaluating
    all `max(n_1, n_2)` `3'`-extendable alignments symmetrically.
- **ASCII Lookup Fast Path (`BasePairWeightsTbl.ascii_lut`)**: For ASCII inputs
  (with `n_1 ≤ len(s_1)` and `n_2 ≤ len(s_2)`), both `calculate_dimer_stats()`
  and `PrimerDimer.binding_strength_str` query a lazily built, cached
  `256 × 256` immutable tuple table (`ascii_lut`, invalidated on mutation and
  defaulting unknown characters to `0.0`). `calculate_dimer_stats()` pre-encodes
  reversed `s_1` and `s_2` to ASCII `bytes` and evaluates the negative-`p`
  (`range(start_pos, 0)`) and non-negative-`p` (`range(n_2)`) windows with
  byte-slice `zip` loops; non-ASCII inputs fall back to character indexing on
  `BasePairWeightsTbl` (treating missing keys as `0.0`).

### 5.3 Pairwise Primer Dimer Weight Matrix (`DEFAULT_PRIMER_DIMER_WEIGHTS`)

Unlike `DEFAULT_BASE_PAIR_WEIGHTS` (which scores sense-strand identity and
assigns `0` to mismatches), `DEFAULT_PRIMER_DIMER_WEIGHTS` is a symmetric
`15 × 15` matrix that directly scores **antiparallel Watson–Crick
complementarity** between two `5' → 3'` primer bases, balancing hydrogen-bond
stabilisation against steric mismatch penalties:

- Canonical `G:C` / `C:G` pair (3 hydrogen bonds): **`+30`**
- Canonical `A:T` / `T:A` pair (2 hydrogen bonds): **`+20`**
- Canonical non-complementary mismatch (`G:G`, `G:A`, `G:T`, `A:A`, `A:C`,
  `T:T`, `T:C`, `C:C`): **`-20`**
- IUPAC degenerate bases: rounded expected values over all equiprobable
  canonical base pairs represented by the two symbols (for example, `G` vs `Y`
  `{C, T}` averages `+30` and `-20` to **`+5`**; `A` vs `W` `{A, T}` averages
  `+20` and `-20` to **`0`**; `N` vs `N` averages `(60 + 40 - 240) / 16 = -8.75`
  to **`-9`**).

| `W` | `G` | `A` | `T` | `C` | `M` | `R` | `W` | `S` | `Y` | `K` | `V` | `H` | `D` | `B` | `N` |
| :-: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| `G` | -20 | -20 | -20 |  30 |   5 | -20 | -20 |   5 |   5 | -20 |  -3 |  -3 | -20 |  -3 |  -8 |
| `A` | -20 | -20 |  20 | -20 | -20 | -20 |   0 | -20 |   0 |   0 | -20 |  -7 |  -7 |  -7 | -10 |
| `T` | -20 |  20 | -20 | -20 |   0 |   0 |   0 | -20 | -20 | -20 |  -7 |  -7 |  -7 | -20 | -10 |
| `C` |  30 | -20 | -20 | -20 | -20 |   5 | -20 |   5 | -20 |   5 |  -3 | -20 |  -3 |  -3 |  -8 |
| `M` |   5 | -20 |   0 | -20 | -20 |  -8 | -10 |  -8 | -10 |   3 | -12 | -13 |  -5 |  -5 |  -9 |
| `R` | -20 | -20 |   0 |   5 |  -8 | -20 | -10 |  -8 |   3 | -10 | -12 |  -5 | -13 |  -5 |  -9 |
| `W` | -20 |   0 |   0 | -20 | -10 | -10 |   0 | -20 | -10 | -10 | -13 |  -7 |  -7 | -13 | -10 |
| `S` |   5 | -20 | -20 |   5 |  -8 |  -8 | -20 |   5 |  -8 |  -8 |  -3 | -12 | -12 |  -3 |  -8 |
| `Y` |   5 |   0 | -20 | -20 | -10 |   3 | -10 |  -8 | -20 |  -8 |  -5 | -13 |  -5 | -12 |  -9 |
| `K` | -20 |   0 | -20 |   5 |   3 | -10 | -10 |  -8 |  -8 | -20 |  -5 |  -5 | -13 | -12 |  -9 |
| `V` |  -3 | -20 |  -7 |  -3 | -12 | -12 | -13 |  -3 |  -5 |  -5 |  -9 | -10 | -10 |  -4 |  -8 |
| `H` |  -3 |  -7 |  -7 | -20 | -13 |  -5 |  -7 | -12 | -13 |  -5 | -10 | -11 |  -6 | -10 |  -9 |
| `D` | -20 |  -7 |  -7 |  -3 |  -5 | -13 |  -7 | -12 |  -5 | -13 | -10 |  -6 | -11 | -10 |  -9 |
| `B` |  -3 |  -7 | -20 |  -3 |  -5 |  -5 | -13 |  -3 | -12 | -12 |  -4 | -10 | -10 |  -9 |  -8 |
| `N` |  -8 | -10 | -10 |  -8 |  -9 |  -9 | -10 |  -8 |  -9 |  -9 |  -8 |  -9 |  -9 |  -8 |  -9 |

Visual bond symbols (`PrimerDimer.binding_strength_str`) classify each aligned
pair `(c_1, c_2)` against `symbol_threshold` (default `10.0`):

- `|` if `W(c_1, c_2) ≥ 10.0` (canonical `G:C` or `A:T` Watson–Crick pair),
- `:` if `0.0 ≤ W(c_1, c_2) < 10.0` (neutral or weak ambiguous pairing),
- `' '` (space) if `W(c_1, c_2) < 0.0` (repulsive mismatch).

### 5.4 Batch Evaluation, Memoisation, and Filtering

For `M` configured primers, `PrimerDimerGenerator.analyse_primers()` iterates
over all `M(M + 1) / 2` unordered pairs with replacement
(`itertools.combinations_with_replacement`), covering every self-dimer and
cross-dimer combination:

1. **Sequence-Pair Memoisation**: Results
   `(best_quality, best_pos, overlap_len)` are memoised by ordered uppercase
   sequence tuple `(s_1, s_2)`.
2. **Strict Threshold Filtering**: A dimer is reported if and only if
   `best_quality > threshold` (default `60.0`) **and**
   `overlap_len > min_overlap` (default `3`, requiring at least `4` overlapping
   base pairs). Notice that both inequalities are **strict** (`>`): a dimer with
   `quality == 60.0` or `overlap == 3` is excluded.
3. **Risk Ranking**: Retained dimers are sorted in descending order of
   `quality`.

______________________________________________________________________

## 6. Primer Melting Temperature (`Tm`) Models

AmplifyP provides two oligonucleotide melting temperature models in
`amplifyp.melting`, coordinated by `calculate_tm()`:

```mermaid
flowchart TD
    Start["calculate_tm(primer, settings, method)"] --> CheckMethod{"method ==<br/>LANDER_AMPLIFY4?"}
    CheckMethod -- Yes --> Amp4["calculate_tm_lander_amplify4()<br/>5x5 Amplify 4 Matrix (G, A, T, C, N)"]
    CheckMethod -- No --> CheckLen{"Length < 2?"}
    CheckLen -- Yes --> Zero["Return 0.0"]
    CheckLen -- No --> CheckBases{"All bases in 15 IUPAC codes<br/>and non-zero thermo terms?"}
    CheckBases -- No --> Fallback{"fallback_to_amplify4<br/>enabled?"}
    Fallback -- Yes --> Amp4
    Fallback -- No --> Err["Raise InsufficientThermodynamicDataError"]
    CheckBases -- Yes --> SL["SantaLucia (1998) Nearest-Neighbour<br/>1 M Na+ Baseline Tm (IUPAC Averaged)"]
    SL --> Salt["Free [Mg2+] = max(0, [Mg2+] - [dNTP])<br/>R_salt = sqrt([Mg2+]_free) / [Mon+]"]
    Salt --> Regime{"[Mg2+]_free == 0<br/>or R_salt < 0.22?"}
    Regime -- Yes --> Mono["SantaLucia (1998)<br/>Monovalent Entropy Correction"]
    Regime -- No --> Mg["Owczarzy et al. (2008) Eq. 16<br/>Divalent Mg2+ Reciprocal-Tm Correction"]
```

### 6.1 SantaLucia (1998) + Owczarzy et al. (2008) Model (Default)

`calculate_tm_santalucia_1998_owczarzy_2008()` computes duplex melting
temperature using unified DNA nearest-neighbour parameters [3] combined with
monovalent and divalent cation corrections [4]. For sequences of length `N < 2`,
it returns `0.0` directly without falling back to Amplify 4. It supports all 15
standard IUPAC primer codes (`A`, `C`, `G`, `T`, `M`, `R`, `W`, `S`, `Y`, `K`,
`V`, `H`, `D`, `B`, `N`), raising `InsufficientThermodynamicDataError` only for
non-IUPAC inputs or zero thermodynamic values/denominators.
(`TMSettings.dnap_conc` is retained for configuration compatibility and is not
used by either `Tm` model.)

#### Step 1: Nearest-Neighbour Enthalpy (`ΔH°`) and Entropy (`ΔS°`) at `1 M Na⁺`

Total standard-state enthalpy `ΔH°` (in `cal/mol`) and entropy `ΔS°` (in
`cal/(K·mol)`) are accumulated from terminal initiation terms, an optional
palindromic symmetry penalty, and the `N - 1` adjacent `5' → 3'` dinucleotide
steps (for degenerate IUPAC bases, terminal and dinucleotide values are averaged
uniformly across the expanded `ACGT` possibilities):

1. **Terminal Initiation Corrections** (applied independently to the `5'` base
   `s_0` and `3'` base `s_{N-1}`):
   - Terminal `G` or `C`: `+100 cal/mol` (`+0.1 kcal/mol`) to `ΔH°` and
     `-2.8 cal/(K·mol)` to `ΔS°`.
   - Terminal `A` or `T`: `+2300 cal/mol` (`+2.3 kcal/mol`) to `ΔH°` and
     `+4.1 cal/(K·mol)` to `ΔS°`.
2. **Self-Complementarity Symmetry Correction**:
   - For strictly canonical (`ACGT`) primers equal to their own reverse
     complement (`S == rev_comp(S)`), `-1.4 cal/(K·mol)` is added to `ΔS°` and
     the strand concentration symmetry divisor is set to `k_sym = 1`; otherwise
     `k_sym = 4` (standard two-state heteroduplex assumption).
3. **Nearest-Neighbour Dinucleotide Steps (`NN_THERMO_DATA`, SantaLucia 1998)**:

| `5'→3'` Step | Complementary Step | `ΔH°` (`cal/mol`) | `ΔS°` (`cal/(K·mol)`) |
| :----------: | :----------------: | ----------------: | --------------------: |
| `AA` / `TT`  |    `TT` / `AA`     |             -7900 |                 -22.2 |
|     `AT`     |        `AT`        |             -7200 |                 -20.4 |
|     `TA`     |        `TA`        |             -7200 |                 -21.3 |
| `CA` / `TG`  |    `TG` / `CA`     |             -8500 |                 -22.7 |
| `GT` / `AC`  |    `AC` / `GT`     |             -8400 |                 -22.4 |
| `CT` / `AG`  |    `AG` / `CT`     |             -7800 |                 -21.0 |
| `GA` / `TC`  |    `TC` / `GA`     |             -8200 |                 -22.2 |
|     `CG`     |        `CG`        |            -10600 |                 -27.2 |
|     `GC`     |        `GC`        |             -9800 |                 -24.4 |
| `GG` / `CC`  |    `CC` / `GG`     |             -8000 |                 -19.9 |

#### Step 2: Baseline `1 M Na⁺` Melting Temperature

With gas constant `R = 1.987 cal/(K·mol)` and equimolar per-species
oligonucleotide strand concentration
`C_T = (dna_conc / redundancy_fold) × 10⁻⁹ M` (default total `dna_conc = 50 nM`;
non-positive inputs fall back to `50 nM`, and `ln(redundancy_fold)` is summed in
log space as `∑ ln d(b_k)` to avoid overflow on long degenerate primers), the
baseline melting temperature in Kelvin at `1 M Na⁺` is:

```math
T_{m,\text{1M}} = \frac{\Delta H^\circ}{\Delta S^\circ + R \ln(C_T / k_{\text{sym}})}
```

#### Step 3: Free Magnesium Chelation and Cation Regime Selection

Deoxynucleotide triphosphates (`dNTP`s) chelate divalent magnesium ions (`Mg²⁺`)
in an approximately `1:1` stoichiometric complex. AmplifyP converts millimolar
settings into molar concentrations (clamping negative inputs to `0`) and deducts
`[dNTP]` from total `[Mg²⁺]` to obtain free magnesium:

```math
[\text{Mon}^+] = \max(0,\, c_{\text{mono}}) \times 10^{-3}, \qquad
[\text{Mg}^{2+}]_{\text{free}} = \max\bigl(0,\, \max(0, c_{\text{div}}) - \max(0, c_{\text{dNTP}})\bigr) \times 10^{-3}
```

(defaults: `c_mono = 50.0 mM`, `c_div = 1.5 mM`, `c_dNTP = 0.0 mM`). Next, the
Owczarzy et al. (2008) cation ratio `R_salt` determines whether monovalent or
divalent counterions dominate duplex stabilisation:

```math
R_{\text{salt}} = \begin{cases}
999.0 & \text{if } [\text{Mon}^+] \approx 0, \\[6pt]
\dfrac{\sqrt{[\text{Mg}^{2+}]_{\text{free}}}}{[\text{Mon}^+]} & \text{otherwise.}
\end{cases}
```

#### Step 4: Salt-Corrected Melting Temperature

- **Monovalent-Only or Monovalent-Dominant Regime (`[Mg²⁺]_free ≈ 0` or
  `R_salt < 0.22`)**: Applies the SantaLucia (1998) phosphate-backbone entropy
  correction (for `[Mon⁺] > 0`; if both `[Mg²⁺]_free ≈ 0` and `[Mon⁺] == 0`,
  `T_m = T_{m,1M}`):

```math
\Delta S_{\text{corr}} = \Delta S^\circ + 0.368 (N - 1) \ln[\text{Mon}^+], \qquad
T_m (\text{K}) = \frac{\Delta H^\circ}{\Delta S_{\text{corr}} + R \ln(C_T / k_{\text{sym}})}
```

- **Mixed or Magnesium-Dominant Regime (`[Mg²⁺]_free > 0` and
  `R_salt ≥ 0.22`)**: Applies Owczarzy et al. (2008) Equation 16 to the
  reciprocal melting temperature using expected IUPAC GC fraction `f_GC`:

```math
\frac{1}{T_m (\text{K})} = \frac{1}{T_{m,\text{1M}}}
+ a + b \ln[\text{Mg}^{2+}]_{\text{free}}
+ f_{\text{GC}}\bigl(c + d \ln[\text{Mg}^{2+}]_{\text{free}}\bigr)
+ \frac{1}{2(N - 1)}\Bigl(e + f \ln[\text{Mg}^{2+}]_{\text{free}} + g\bigl(\ln[\text{Mg}^{2+}]_{\text{free}}\bigr)^2\Bigr)
```

with empirical constants `a = 3.92 × 10⁻⁵`, `b = -9.11 × 10⁻⁶`,
`c = 6.26 × 10⁻⁵`, `d = 1.42 × 10⁻⁵`, `e = -4.82 × 10⁻⁴`, `f = 5.25 × 10⁻⁴`, and
`g = 8.31 × 10⁻⁵` `K⁻¹`. (AmplifyP uses Equation 16 directly across the entire
`R_salt ≥ 0.22` domain rather than switching to the competitive-binding
interpolation coefficients for `0.22 ≤ R_salt < 6.0`.)

Finally, temperature is converted to degrees Celsius:
`T_m (°C) = T_m (K) - 273.15`.

#### Step 5: Degenerate Primer `Tm` Range (`calculate_tm_range`)

For degenerate primers,
`calculate_tm_range(primer, settings, method, fallback_to_amplify4, max_variants=4096)`
returns a `TmRange(min_tm, mean_tm, max_tm, is_approximate, variant_count)`:

- **Lander / Amplify 4 (or Amplify 4 Fallback)**: Returns a single point
  estimate (`min_tm = mean_tm = max_tm`, `is_approximate = False`,
  `variant_count = 1`).
- **Short (`N < 2`) or Non-Degenerate (`ACGT` Only) Primers**: Short primers
  return `0.0` with `is_approximate = False` (and `variant_count` equal to the
  IUPAC product if valid, else `1`). Canonical `ACGT` primers run a single
  SantaLucia/Owczarzy evaluation (`variant_count = 1`,
  `is_approximate = False`).
- **Exhaustive Enumeration (`variant_count ≤ max_variants`, default `4,096`)**:
  Enumerates every concrete `ACGT` expansion via `itertools.product`, evaluates
  each variant with `_calculate_tm_sl_owczarzy_core()` at the equimolar
  per-species concentration (`dna_conc / variant_count`, including per-variant
  self-complementarity checks), and returns the exact `min`, arithmetic `mean`,
  and `max` (`is_approximate = False`).
- **Dynamic-Programming Bounds (`variant_count > max_variants`)**: Computes
  `mean_tm` via the IUPAC-averaged core, sets reference temperature
  `T_ref = max(200.0, mean_tm + 273.15)` K, and runs `O(L)` dynamic programming
  (`_select_dp_sequence()`) over the IUPAC choices at each position to select
  the canonical sequence maximising standard free energy
  `ΔG°(T_ref) = ΔH° - T_ref ΔS°` (weakest-binding) and the canonical sequence
  minimising `ΔG°(T_ref)` (strongest-binding), accounting for both terminal
  initiation terms and adjacent dinucleotide steps. Evaluating both concrete
  sequences at equimolar per-species concentration yields `weakest_tm` and
  `strongest_tm`, returning `min_tm = min(weakest_tm, mean_tm)`, `mean_tm`, and
  `max_tm = max(strongest_tm, mean_tm)` with `is_approximate = True`.

### 6.2 Legacy Lander / Amplify 4 Model

`calculate_tm_lander_amplify4()` is a faithful port of `Primer.calcTm` from
Amplify 4 (derived from Breslauer et al., 1986 [5] parameters as used in early
Primer / Amplify software). It returns `0.0` for empty sequences (`N < 1`).

For each adjacent `5' → 3'` dinucleotide `(x, y) = (s_i, s_{i+1})`, it looks up
**`table[y, x]`** (row = next base `y`, column = current base `x`) in two
customisable `5 × 5` matrices defined over `G`, `A`, `T`, `C`, `N`:

| `DEFAULT_AMPLIFY4_TM_ENTHALPY` (`[y, x]`) | `x = G` | `x = A` | `x = T` | `x = C` | `x = N` |
| :---------------------------------------: | ------: | ------: | ------: | ------: | ------: |
|                  `y = G`                  |     110 |      78 |      58 |     119 |      94 |
|                  `y = A`                  |      56 |      91 |      60 |      58 |      81 |
|                  `y = T`                  |      65 |      86 |      91 |      78 |      78 |
|                  `y = C`                  |     111 |      65 |      56 |     110 |     105 |
|                  `y = N`                  |      65 |      86 |      60 |      78 |      78 |

| `DEFAULT_AMPLIFY4_TM_ENTROPY` (`[y, x]`) | `x = G` | `x = A` | `x = T` | `x = C` | `x = N` |
| :--------------------------------------: | ------: | ------: | ------: | ------: | ------: |
|                 `y = G`                  |     266 |     208 |     129 |     278 |     220 |
|                 `y = A`                  |     135 |     240 |     169 |     129 |     168 |
|                 `y = T`                  |     173 |     239 |     240 |     208 |     215 |
|                 `y = C`                  |     267 |     173 |     135 |     266 |     210 |
|                 `y = N`                  |     173 |     239 |     169 |     208 |     215 |

With initiation entropy offset `108.0`, scaling factor `-0.1`, strand
concentration `c_dna` in `nM` (default `50.0`; non-positive values fall back to
`50.0`), and monovalent salt `c_mono` in `mM` (default `50.0`; non-positive
values fall back to `50.0`):

```math
\Delta H_{\text{amp4}} = -0.1 \sum_{i=0}^{N-2} H_{\text{tbl}}(s_{i+1}, s_i), \qquad
\Delta S_{\text{amp4}} = -0.1 \left(108.0 + \sum_{i=0}^{N-2} S_{\text{tbl}}(s_{i+1}, s_i)\right)
```

```math
T_m (^\circ\text{C}) = \frac{1000 \cdot \Delta H_{\text{amp4}}}{\Delta S_{\text{amp4}} + 1.987 \ln\!\left(\dfrac{c_{\text{dna}}}{4 \times 10^9}\right)}
- 273.15 + 16.6 \log_{10}\!\left(\frac{c_{\text{mono}}}{1000}\right)
```

> [!WARNING]
> The Lander / Amplify 4 model ignores divalent `[Mg²⁺]` and `[dNTP]`
> concentrations, and its `5 × 5` tables cover `{G, A, T, C, N}` only. Primers
> containing 2-fold or 3-fold IUPAC degenerate codes (`M`, `R`, `W`, `S`, `Y`,
> `K`, `V`, `H`, `D`, `B`) raise `InsufficientThermodynamicDataError` under
> Lander / Amplify 4, whereas the default SantaLucia / Owczarzy model supports
> all 15 standard IUPAC codes directly.

______________________________________________________________________

## 7. Truncation-Based Primer Design

### 7.1 Biological Motivation

When designing primers anchored at a fixed genomic coordinate—such as a start or
stop codon, a splice junction, a cloning boundary, or an allele-specific locus—a
single extra nucleotide at the free end of a primer can create a `3'` palindrome
that causes severe self-dimerisation or cross-dimerisation. AmplifyP's 1D and 2D
designers systematically evaluate progressive single-base terminal truncations
to find primer lengths that minimise dimerisation risk whilst preserving target
specificity on the template.

`DNA.generate_truncations(min_length, direction)` produces
`L_0 - min_length + 1` uppercase candidate strings from initial length `L_0`
down to `min_length`:

- `DNADirection.FWD` (`seq[:-1]` per step): trims bases from the **`3'` end**,
  keeping the `5'` anchor fixed.
- `DNADirection.REV` (`seq[1:]` per step): trims bases from the **`5'` end**,
  keeping the `3'` anchor fixed.

### 7.2 1D Primer Truncation (`PrimerDesigner1D`)

Given an input `DNA` sequence of length `L_0` and target minimum length
`min_length`, `PrimerDesigner1D` generates `K = L_0 - min_length + 1` candidate
primers `P_0, P_1, ..., P_{K-1}` (using `mode = DNADirection.FWD` by default, or
`DNADirection.REV` if requested):

1. **Self-Dimer Evaluation and Early Dimer Pruning**: Computes
   `d_s = generator.generate_primer_dimer(P_s, P_s)` for each candidate `P_s`
   and immediately checks the configured non-strict upper bounds (`≤`):

   - `d_s.quality ≤ threshold` (if `threshold` is set),
   - `d_s.overlap ≤ max_overlap` (if `max_overlap` is set).

   Candidates failing either dimer bound are discarded immediately, skipping any
   template origin scan.

2. **Optional Chunked Template Specificity Check**: For surviving candidates
   when `template` is supplied, runs
   `Repliconf(template, P_s, replication_settings).iter_search()` (yielding and
   polling `cancel_event` after each search chunk) and computes total binding
   sites across both strands:
   `origin_count = len(origin_db.fwd) + len(origin_db.rev)`. Candidates are
   retained only if `max_origin_count` is `None` or
   `origin_count ≤ max_origin_count` (`max_origin_count` requires `template` to
   be provided and must be non-negative).

3. **Optimal Step Selection (`best_score`)**: Returns `(step_idx, quality)`
   minimising self-dimer `quality` among retained candidates (ties preserve the
   earliest retained step, i.e. the longest primer; raises `RuntimeError` if no
   candidates are retained).

### 7.3 2D Pairwise Primer Truncation (`PrimerDesigner2D`)

Given forward candidate `fwd_dna` (length `L_f`, minimum `fwd_min_length`) and
reverse candidate `rev_dna` (length `L_r`, minimum `rev_min_length`),
`PrimerDesigner2D` generates `K_f = L_f - fwd_min_length + 1` forward
truncations via `DNADirection.FWD` (`3'` trimming) and
`K_r = L_r - rev_min_length + 1` reverse truncations via `DNADirection.REV`
(`5'` trimming), evaluating the `K_f × K_r` Cartesian grid of `(P_f, P_r)` pairs
using per-primer caching and short-circuit pruning:

1. **Per-Primer Self-Dimer Caching and `FilterMetric.MAX` Early Pruning**:

   - Forward self-dimer `d_ff = generate_primer_dimer(P_f, P_f, reorder=False)`
     is evaluated once per forward truncation (`K_f` calls total). Under
     `FilterMetric.MAX` (default), if `d_ff` alone exceeds `threshold` or
     `max_overlap`, both the forward template scan and the entire row of `K_r`
     reverse pairings are skipped (whilst still advancing `done` progress and
     polling `cancel_event`).
   - Reverse self-dimer `d_rr = generate_primer_dimer(P_r, P_r, reorder=False)`
     is computed lazily and cached in `rev_dimer_cache` at most once per reverse
     truncation (`≤ K_r` calls total). Under `FilterMetric.MAX`, any failing
     `d_rr` skips its template scan and both cross-dimer evaluations on every
     subsequent row.

2. **Cached Template Origin Scans and Combinatorial Amplicon Pruning**: When
   `template` is supplied, `PrimerDesigner2D` does **not** instantiate
   `AmpliconGenerator` or assemble product sequences. Instead, it scans each
   unique uppercase primer sequence lazily via `Repliconf.iter_search()` and
   caches `(F_P, R_P, C_self(P))` in `origin_cache` (at most `K_f + K_r`
   template scans total instead of `2 · K_f · K_r`), where `F_P` and `R_P` are
   the sorted forward and reverse origin index lists and `C_self(P)` is the
   single-primer amplicon count:

   - On **circular** templates: `C_self(P) = |F_P| · |R_P|`.
   - On **linear** (or primer) templates:
     `C_self(P) = |{(s, e) ∈ F_P × R_P : s < e}|`, computed in
     `O(|F_P| + |R_P|)` time via a linear two-pointer sweep
     (`_count_linear_amplicons`).

   For each surviving pair `(P_f, P_r)`:

   - If `P_f.seq_upper == P_r.seq_upper`: `amplicon_count = C_self(P_f)`
     (deduplicating identical primers).
   - Otherwise on a **circular** template:
     `amplicon_count = (|F_f| + |F_r|) · (|R_f| + |R_r|)`.
   - Otherwise on a **linear** template:
     `amplicon_count = C_self(P_f) + C_self(P_r) + count_linear(F_f, R_r) + count_linear(F_r, R_f)`.

   Any pair producing **zero amplicons** (`amplicon_count < 1`) or exceeding
   `max_amplicon_count` (`amplicon_count > max_amplicon_count`) is immediately
   discarded before computing the two cross-dimers `d_fr` and `d_rf`.

3. **Four Dimer Alignments (`PrimerDimers2D`)**: Each surviving pair evaluates
   four ordered calls to `generate_primer_dimer(..., reorder=False)` (reusing
   the cached `d_ff` and `d_rr` self-dimers and computing the two cross-dimers):

   - `fwd_fwd`: forward self-dimer (`P_f` vs `P_f`),
   - `rev_rev`: reverse self-dimer (`P_r` vs `P_r`),
   - `fwd_rev`: cross-dimer with `P_f` as `primer_1` and `P_r` as `primer_2`,
   - `rev_fwd`: cross-dimer with `P_r` as `primer_1` and `P_f` as `primer_2`.

   Because `calculate_dimer_stats` scans all `max(len(P_f), len(P_r))`
   `3'`-extendable alignments regardless of primer order, `fwd_rev` and
   `rev_fwd` are strictly symmetrical in exact arithmetic (and for integer
   weights such as `DEFAULT_PRIMER_DIMER_WEIGHTS`) under any symmetric weight
   matrix—yielding the same quality, same overlap, and the same physical duplex
   rotated 180°—whilst fractional symmetric weights may produce slightly
   different results due to floating-point summation rounding when primer order
   is reversed, and custom asymmetric weights preserve distinct evaluations.

4. **Aggregate Metric (`FilterMetric`) and Filtering**:

   - `FilterMetric.MAX` (default, worst-case bottleneck):

     ```math
     Q_{\text{step}} = \max(q_{ff},\, q_{rr},\, q_{fr},\, q_{rf}), \qquad
     O_{\text{step}} = \max(\omega_{ff},\, \omega_{rr},\, \omega_{fr},\, \omega_{rf})
     ```

     Under `MAX`, each of `d_ff`, `d_rr`, `d_fr`, and `d_rf` is checked against
     `threshold` and `max_overlap` as soon as it is computed (skipping `d_rf` if
     `d_fr` fails), which is mathematically identical to checking `Q_step` and
     `O_step` after all four alignments.

   - `FilterMetric.MEAN` (arithmetic mean across all four interactions):

     ```math
     Q_{\text{step}} = \frac{q_{ff} + q_{rr} + q_{fr} + q_{rf}}{4}, \qquad
     O_{\text{step}} = \frac{\omega_{ff} + \omega_{rr} + \omega_{fr} + \omega_{rf}}{4}
     ```

   Pairs exceeding `threshold` (`Q_step > threshold`) or `max_overlap`
   (`O_step > max_overlap`) are excluded, and `best_score` identifies the
   retained pair with the lowest `Q_step` (preserving the earliest retained pair
   on ties).

5. **Cooperative Cancellation & Progress Reporting**: Both `PrimerDesigner1D`
   and `PrimerDesigner2D` poll an optional `threading.Event` (`cancel_event`)
   before each step and after every `Repliconf.iter_search()` chunk during
   template scans—retaining already-evaluated candidates and setting
   `aborted = True` if cancelled—and invoke `on_progress(done, total)` after
   each candidate or pair.

### 7.4 Cooperative Async Execution (`create_async`)

Both designers additionally expose an async classmethod `create_async(...)`
accepting the same arguments as the synchronous constructor plus
`yield_interval` (default `0.02` s). It builds the instance, then drives the
identical `_iter_analyse(...)` step generator through the shared
`amplifyp._async_helpers.run_cooperative_analysis` loop. After an initial yield
before starting work (unless already cancelled), the helper checks elapsed
monotonic time at each step boundary while `done < total`—including during
chunked template origin searches—and yields control back to the running asyncio
event loop (via a minimal `0.001` s sleep) only when at least `yield_interval`
seconds have elapsed since the previous yield. Because yields occur only at step
boundaries, a single step taking longer than `yield_interval` delays the next
yield, so callers must not treat `yield_interval` as an upper bound on
event-loop responsiveness; the final step (`done == total`) also does not yield.
Even so, yielding at step boundaries lets single-threaded runtimes such as
Pyodide/WebAssembly flush UI progress and service `cancel_event` without
spawning an OS thread. The returned instance is a fully completed (or aborted)
designer, indistinguishable from a synchronously constructed one.
`yield_interval` must be a non-boolean finite, non-negative number, otherwise a
`ValueError` is raised. The GUI runs designer analyses in a background daemon
thread on desktop/server runtimes (falling back to the event loop if thread
creation raises `RuntimeError`) and via `create_async` on the Flet event loop in
the (single-threaded) web build.

______________________________________________________________________

## 8. Algorithmic Complexity Summary

Let `N` be the template length, `M` the number of primers, `L` the maximum
primer length, `F` and `R` the total forward and reverse origins found across
all primers (`O_tot = F + R` for a single primer, `O_p` the maximum per-primer
origin count), `A` the number of predicted amplicons of mean length `L_amp`, `D`
the number of retained primer dimers, `V` the IUPAC redundancy fold of a primer,
and `K_f`, `K_r` the number of 1D/2D truncation steps:

| Operation                                 | Time Complexity                                                                    | Auxiliary Space Complexity                                   | Key Optimisation                                                                                                                 |
| :---------------------------------------- | :--------------------------------------------------------------------------------- | :----------------------------------------------------------- | :------------------------------------------------------------------------------------------------------------------------------- |
| `Repliconf.search()` (1 primer)           | `O(N · L)`                                                                         | `O(N + L + O_tot)`                                           | `lru_cache` `L × 256` lookup table, lazy `template_seq` byte scan, C-level `translate`/`find` 3' pre-filter & suffix-max pruning |
| `PCR.predict_amplicons()` (`M` primers)   | `O(M · N · L + F · R + A · L_amp)`                                                 | `O(N + M · L + F + R + A · L_amp)`                           | Shared cached template bytes, inline `DirIdx` score caching (no `template_seq` build), `DNA.concat_slices()`                     |
| `calculate_dimer_stats()` (1 primer pair) | `O(L²)`                                                                            | `O(L)` (ASCII fast path) / `O(1)` (fallback)                 | Cached `256 × 256` `BasePairWeightsTbl.ascii_lut` with pre-encoded `bytes` inner `zip` scan                                      |
| `PrimerDimerGenerator.analyse_primers()`  | `O(M² · L² + D log D)`                                                             | `O(M² + D)`                                                  | Memoisation by `(s_1, s_2)` uppercase sequence pairs                                                                             |
| `calculate_tm()` (either model)           | `O(L)`                                                                             | `O(L)` (canonical symmetry check) / `O(1)` (Lander/Amplify4) | Pre-keyed dinucleotide tables `_NN_THERMO_DATA_TUPLE` & `_IUPAC_NN_THERMO_DATA_TUPLE`                                            |
| `calculate_tm_range()` (SantaLucia/Owcz.) | `O(V · L)` (`V ≤ 4096`) / `O(L)` (`V > 4096`)                                      | `O(V + L)` (`V ≤ 4096`) / `O(L)` (`V > 4096`)                | Exact variant enumeration up to `4,096`; `O(L)` free-energy dynamic-programming bounds above the cap                             |
| `PrimerDesigner1D` (`K_f` steps)          | `O(K_f · L²)` (or `O(K_f · (L² + N · L))` with template)                           | `O(K_f + N + L)`                                             | Early self-dimer pruning skips `Repliconf` scan on failed candidates; chunked `iter_search()` cancellation                       |
| `PrimerDesigner2D` (`K_f × K_r` grid)     | `O(K_f · K_r · L²)` (or `O((K_f + K_r) · N · L + K_f · K_r · (L² + O_p))` w/ tpl.) | `O(K_f · K_r)` (plus `O(N + (K_f + K_r) · O_p)` w/ template) | Per-primer `origin_cache` (`≤ K_f + K_r` scans) & `rev_dimer_cache`, `O(1)`/two-pointer amplicon counting, `MAX` short-circuit   |

______________________________________________________________________

## 9. References

1. Engels, W. R. (1993). Contributing software to the internet: the Amplify
   program. *Trends in Biochemical Sciences*, 18(11), 448–450.
   <https://www.cell.com/trends/biochemical-sciences/abstract/0968-0004(93)90148-G>
2. Engels, W. R. *Amplify 4* source repository.
   <https://github.com/wrengels/Amplify4>
3. SantaLucia, J., Jr. (1998). A unified view of polymer, dumbbell, and
   oligonucleotide DNA nearest-neighbor thermodynamics. *Proceedings of the
   National Academy of Sciences*, 95(4), 1460–1465.
   <https://doi.org/10.1073/pnas.95.4.1460>
4. Owczarzy, R., Moreira, B. G., You, Y., Behlke, M. A., & Walder, J. A. (2008).
   Predicting stability of DNA duplexes in solutions containing magnesium and
   monovalent cations. *Biochemistry*, 47(19), 5336–5353.
   <https://doi.org/10.1021/bi702363u>
5. Breslauer, K. J., Frank, R., Blöcker, H., & Marky, L. A. (1986). Predicting
   DNA duplex stability from the base sequence. *Proceedings of the National
   Academy of Sciences*, 83(11), 3746–3750.
   <https://doi.org/10.1073/pnas.83.11.3746>
