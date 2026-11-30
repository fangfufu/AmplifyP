# AmplifyP Core Algorithms

This document presents the abstract mathematical models, biophysical
assumptions, scoring matrices, optimisation objectives, and asymptotic
complexity behind **AmplifyP**. It is written independently of software
architecture and language-level details; for Python module mappings, data
structures, lookup-table optimisations, cooperative execution, and implemented
complexity, see the
[Algorithms Implementation Guide](algorithms_implementation.md).

AmplifyP builds upon and extends William Engels's **Amplify 4** [1, 2],
preserving its empirically calibrated scoring models for polymerase chain
reaction (PCR) priming, amplicon efficiency, and primer dimerisation whilst
incorporating nearest-neighbour melting temperature thermodynamics [3, 4] and
1D/2D terminal-truncation primer design.

## Overview of the Mathematical Model

```mermaid
flowchart LR
    T["Template DNA T<br/>(Linear or Circular)"] --> G["Boundary-Extended Strands<br/>(T+, T-)"]
    P["Primers P<br/>(5' to 3', IUPAC)"] --> G
    G --> RO["Replication Origin Scoring<br/>(Primability P, Stability Z, Quality q)"]
    RO --> AM["Amplicon Pairing & Assembly<br/>(Product Sequence & Q-Score)"]

    P --> PD["Primer Dimer Analysis<br/>(3'-Extendable Antiparallel Score D, Overlap ω)"]
    P --> TM["Melting Temperature (Tm)<br/>(SantaLucia/Owczarzy & Amplify 4)"]

    PD --> D1["1D Primer Design<br/>(Single-Primer Truncation)"]
    RO -. "Optional binding-site bound" .-> D1
    PD --> D2["2D Primer Design<br/>(Pairwise Truncation Grid)"]
    RO -. "Optional amplicon-count bound" .-> D2
```

______________________________________________________________________

## 1. Sequences, Topologies, and IUPAC Ambiguity

### 1.1 Alphabets and Degeneracy

DNA sequences are strings over the canonical nucleotide alphabet
$`\Sigma_4 = \{\text{G}, \text{A}, \text{T}, \text{C}\}`$, extended to the
15-symbol IUPAC ambiguity alphabet $`\Sigma_{15}`$. Each symbol
$`b \in \Sigma_{15}`$ represents a non-empty subset $`E(b) \subseteq \Sigma_4`$
of canonical nucleotides with degeneracy $`d(b) = |E(b)| \in \{1, 2, 3, 4\}`$.
Templates and padded search strands may additionally contain the gap symbol `-`,
which is excluded from primer sequences.

| Symbol $`b`$ | Class    | Expansion $`E(b)`$ | Complement $`\bar{b}`$ | Degeneracy $`d(b)`$ |
| :----------: | :------- | :----------------- | :--------------------: | :-----------------: |
|     `G`      | Single   | `{G}`              |          `C`           |          1          |
|     `A`      | Single   | `{A}`              |          `T`           |          1          |
|     `T`      | Single   | `{T}`              |          `A`           |          1          |
|     `C`      | Single   | `{C}`              |          `G`           |          1          |
|     `M`      | Double   | `{A, C}`           |          `K`           |          2          |
|     `R`      | Double   | `{A, G}`           |          `Y`           |          2          |
|     `W`      | Double   | `{A, T}`           |          `W`           |          2          |
|     `S`      | Double   | `{C, G}`           |          `S`           |          2          |
|     `Y`      | Double   | `{C, T}`           |          `R`           |          2          |
|     `K`      | Double   | `{G, T}`           |          `M`           |          2          |
|     `V`      | Triple   | `{A, C, G}`        |          `B`           |          3          |
|     `H`      | Triple   | `{A, C, T}`        |          `D`           |          3          |
|     `D`      | Triple   | `{A, G, T}`        |          `H`           |          3          |
|     `B`      | Triple   | `{C, G, T}`        |          `V`           |          3          |
|     `N`      | Wildcard | `{G, A, T, C}`     |          `N`           |          4          |
|     `-`      | Gap      | $`\emptyset`$      |          `-`           |          —          |

Watson–Crick complementation $`b \mapsto \bar{b}`$ satisfies
$`E(\bar{b}) = \{\bar{x} : x \in E(b)\}`$, where $`\bar{\text{G}} = \text{C}`$,
$`\bar{\text{C}} = \text{G}`$, $`\bar{\text{A}} = \text{T}`$, and
$`\bar{\text{T}} = \text{A}`$.

### 1.2 Strand Polarity and Transformations

Every sequence $`X = (x_0, x_1, \dots, x_{n-1})`$ is written in `5' → 3'`
chemical polarity unless stated otherwise. Three elementary involutions act on
sequences:

- **Complement**:
  $`\text{comp}(X) = (\bar{x}_0, \bar{x}_1, \dots, \bar{x}_{n-1})`$ (preserves
  positional order; inverts polarity `5' → 3'` ↔ `3' → 5'`).
- **Reverse**: $`\text{rev}(X) = (x_{n-1}, \dots, x_1, x_0)`$ (reverses
  positional order and polarity).
- **Reverse complement**:
  $`\text{revcomp}(X) = \text{rev}(\text{comp}(X)) = (\bar{x}_{n-1}, \dots, \bar{x}_0)`$
  (preserves `5' → 3'` polarity and represents the antiparallel complementary
  strand).

Primers are always oriented `5' → 3'`. Templates are classified as either
**linear** (free `5'` and `3'` termini) or **circular** (base $`N - 1`$
covalently joined to base $`0`$, as in plasmids and circular genomes).

### 1.3 Degenerate Pool Redundancy and Base Composition

For a primer $`P = (b_0, b_1, \dots, b_{L-1})`$ of length $`L`$ over
$`\Sigma_{15}`$:

- **Redundant base count**: the number of ambiguous positions
  $`|\{k : d(b_k) > 1\}|`$.
- **Redundancy fold**: the cardinality of the Cartesian expansion
  $`\Omega(P) = E(b_0) \times E(b_1) \times \cdots \times E(b_{L-1})`$,
  representing the number of distinct canonical oligonucleotide species in an
  equimolar degenerate synthesis pool:

```math
V(P) = |\Omega(P)| = \prod_{k=0}^{L-1} d(b_k)
```

Two distinct base-composition ratios appear in AmplifyP:

1. **Unambiguous hydrogen-bond composition** (sequence reporting): counts only
   symbols whose hydrogen-bond class is certain—`{G, C, S}` for GC content and
   `{A, T, W}` for AT content—dividing by $`L`$.
2. **Expected IUPAC GC fraction** (thermodynamic divalent-salt correction):
   averages the probability that each position resolves to `G` or `C` under
   uniform expansion:

```math
f_{\text{GC}}(P) = \frac{1}{L} \sum_{k=0}^{L-1} \frac{|E(b_k) \cap \{\text{G}, \text{C}\}|}{d(b_k)}
```

______________________________________________________________________

## 2. Strand Geometry and Coordinate Conventions

### 2.1 Boundary-Extended Search Strands

In PCR, a primer carrying an unaligned `5'` tail (such as a restriction site or
sequencing adapter) can still prime near the boundary of a linear template, and
a primer on a circular template can anneal across the coordinate seam between
indices $`N - 1`$ and $`0`$. Both boundary geometries are unified by
constructing two extended search strands for a template $`T`$ of length $`N`$
and primer $`P`$ of length $`L`$ (for $`L > 0`$):

- **Forward search strand** $`T^+`$ (`5' → 3'` sense orientation):

```math
T^+ = \begin{cases}
(-)^L \cdot T & \text{if } T \text{ is linear}, \\[4pt]
T[N - \min(L, N) : N] \cdot T & \text{if } T \text{ is circular}.
\end{cases}
```

- **Reverse search strand** $`T^-`$ (`3' → 5'` antisense orientation):

```math
T^- = \begin{cases}
\text{comp}(T) \cdot (-)^L & \text{if } T \text{ is linear}, \\[4pt]
\text{comp}(T) \cdot \text{comp}(T)[0 : \min(L, N)] & \text{if } T \text{ is circular}.
\end{cases}
```

Here $`(-)^L`$ denotes $`L`$ consecutive gap symbols and $`\cdot`$ denotes
concatenation. For $`L \le N`$ (and for all linear templates), both $`T^+`$ and
$`T^-`$ have length $`N + L`$, yielding $`N + 1`$ candidate window coordinates
$`i \in \{0, 1, \dots, N\}`$ (if $`L > N`$ on a circular template,
$`\max(0, 2N - L + 1)`$ coordinates are defined).

### 2.2 `3'`-Anchored Reduction to Sequence Identity

DNA polymerase initiates synthesis solely from the primer's `3'-OH` terminus.
Index the primer from `3'` to `5'` as:

```math
p_k = P[L - 1 - k], \qquad k = 0, 1, \dots, L - 1
```

so $`p_0`$ is always the `3'`-most nucleotide regardless of $`L`$.

- A **forward primer** anneals to the antisense strand, so its `5' → 3'`
  sequence matches the local sense strand $`T^+`$. At coordinate $`i`$,
  extracting the window $`T^+[i : i + L]`$ in reverse aligns its `3'` end with
  $`p_0`$:

```math
t_k^{+} = T^{+}[i + L - 1 - k], \qquad k = 0, 1, \dots, L - 1
```

- A **reverse primer** anneals antiparallel (`3' ← 5'`) to the sense strand
  $`T`$, so its `3' → 5'` sequence $`(p_0, \dots, p_{L-1})`$ is complementary to
  $`T`$—and therefore identical to $`T^-`$ read left-to-right at coordinate
  $`j`$:

```math
t_k^{-} = T^{-}[j + k], \qquad k = 0, 1, \dots, L - 1
```

Both strands are thus evaluated by the exact same `3' → 5'` identity scoring
function on $`(p, t)`$.

### 2.3 Geometric Interpretation of Template Coordinates

Because $`T^+`$ is shifted right by $`L`$ positions (when $`L \le N`$) whereas
$`T^-`$ begins unshifted at $`T[0]`$, the window indices have an exact geometric
meaning in 0-based unpadded template coordinates $`T[0 \dots N - 1]`$:

- A **forward origin** at index $`i`$ represents a primer bound to
  $`T[i - L : i]`$ (with $`\max(0, L - i)`$ bases overhanging past $`T[0]`$ on a
  linear template or wrapping onto the `3'` end on a circular template). Thus
  $`i`$ is the **first template base strictly downstream (`3'`) of the forward
  primer**.
- A **reverse origin** at index $`j`$ represents a primer bound to
  $`T[j : j + L]`$ (with $`\max(0, j + L - N)`$ bases overhanging past
  $`T[N - 1]`$ or wrapping onto $`T[0]`$). Thus $`j`$ is the **template position
  paired with the reverse primer's `3'` terminus**.

Consequently, for any non-wrapping amplicon with $`i < j`$, the inter-primer
template segment is exactly the half-open slice $`T[i : j]`$.

```text
Template T (5'->3'):  0   1   2   3   4   5   6   7   8   9
                      A   C   C   T   C   C   T   A   G   G
Forward primer (i=4):     [C   C   T]->
                                       |<-- T[4:7] -->|
Reverse primer (j=7):                                 <-[T   C   C] (3'<-5', binds T[7:10])
```

______________________________________________________________________

## 3. Replication Origin Scoring

At each candidate site, an aligned `3' → 5'` primer
$`p = (p_0, \dots, p_{L-1})`$ and target window $`t = (t_0, \dots, t_{L-1})`$
are evaluated for **primability** (polymerase initiation potential),
**stability** (duplex base-stacking strength), and combined **origin quality**.

### 3.1 Pairwise Nucleotide Match Matrix

Base compatibility $`S(p, t)`$ is specified over primer symbols
$`p \in \Sigma_{15}`$ and template symbols
$`t \in \{\text{G}, \text{A}, \text{T}, \text{C}, \text{N}\}`$, with
$`S(p, t) = 0`$ for gaps (`-`) and any other template symbols outside
$`\{\text{G}, \text{A}, \text{T}, \text{C}, \text{N}\}`$. Define each row's
maximum attainable score as $`M(p) = \max_b S(p, b)`$:

| Primer $`p`$ | $`E(p)`$ | $`t = \text{G}`$ | $`t = \text{A}`$ | $`t = \text{T}`$ | $`t = \text{C}`$ | $`t = \text{N}`$ | $`t = \text{-}`$ | Row Max $`M(p)`$ |
| :----------: | :------- | ---------------: | ---------------: | ---------------: | ---------------: | ---------------: | ---------------: | ---------------: |
|     `G`      | G        |              100 |                0 |                0 |                0 |               30 |                0 |              100 |
|     `A`      | A        |                0 |              100 |                0 |                0 |               30 |                0 |              100 |
|     `T`      | T        |                0 |                0 |              100 |                0 |               30 |                0 |              100 |
|     `C`      | C        |                0 |                0 |                0 |              100 |               30 |                0 |              100 |
|     `M`      | A, C     |                0 |               70 |                0 |               70 |               30 |                0 |               70 |
|     `R`      | A, G     |               70 |               70 |                0 |                0 |               30 |                0 |               70 |
|     `W`      | A, T     |                0 |               70 |               70 |                0 |               30 |                0 |               70 |
|     `S`      | C, G     |               70 |                0 |                0 |               70 |               30 |                0 |               70 |
|     `Y`      | C, T     |                0 |                0 |               70 |               70 |               30 |                0 |               70 |
|     `K`      | G, T     |               70 |                0 |               70 |                0 |               30 |                0 |               70 |
|     `V`      | A, C, G  |               50 |               50 |                0 |               50 |               30 |                0 |               50 |
|     `H`      | A, C, T  |                0 |               50 |               50 |               50 |               30 |                0 |               50 |
|     `D`      | A, G, T  |               50 |               50 |               50 |                0 |               30 |                0 |               50 |
|     `B`      | C, G, T  |               50 |                0 |               50 |               50 |               30 |                0 |               50 |
|     `N`      | G,A,T,C  |               30 |               30 |               30 |               30 |               30 |                0 |               30 |

Normalising against $`M(p)`$ confers three mathematical properties:

1. **Zero penalty for valid degenerate matches**: whenever $`t \in E(p)`$,
   $`S(p, t) = M(p)`$, so a fully compatible site attains a normalised score of
   $`1.0`$ regardless of primer degeneracy.
2. **Reduced influence of ambiguous positions**: because $`M(p)`$ decreases with
   degeneracy ($`100 \to 70 \to 50 \to 30`$), a mismatch at an unambiguous
   nucleotide penalises the weighted score more strongly than a mismatch at an
   ambiguous position.
3. **Discounting template uncertainty**: an unknown template base `N` paired
   with a canonical primer base scores $`30 < 100 = M(p)`$, reflecting genuine
   sequence uncertainty.

### 3.2 Primability

**Primability** $`P(p, t) \in [0, 1]`$ quantifies the likelihood that DNA
polymerase can extend from the primer's `3'` terminus. It is a `3'`-weighted
ratio of achieved base-pair scores to maximum attainable scores:

```math
P(p, t) = \frac{\sum_{k=0}^{L-1} m_k \, S(p_k, t_k)}{\sum_{k=0}^{L-1} m_k \, M(p_k)}
```

(defined as $`0`$ if the denominator is zero), using Amplify 4's positional
match weights $`m_k`$:

| `3'` Offset $`k`$    |   0 |   1 |   2 |   3 |   4 |   5 |   6 |   7 |   8 |   9 |  10 |  11 |  12 |  13 |  14 | $`\ge 15`$ |
| :------------------- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | ---------: |
| Match Weight $`m_k`$ |  30 |  20 |  10 |  10 |   9 |   9 |   8 |   7 |   6 |   5 |   5 |   4 |   3 |   2 |   1 |          1 |

Because $`m_0 + m_1 = 50`$, the two `3'`-terminal bases carry the same weight as
fifty bases in the `5'` tail ($`k \ge 14`$), modelling the acute sensitivity of
DNA polymerases to `3'`-terminal mismatches.

### 3.3 Duplex Stability

**Stability** $`Z(p, t) \in [0, 1]`$ quantifies the overall base-stacking
strength of the primer–template duplex without `3'` positional bias. Partition
the set of matching indices $`\{k \in \{0, \dots, L - 1\} : S(p_k, t_k) > 0\}`$
into maximal contiguous runs $`R_1, R_2, \dots, R_G`$ separated by mismatches or
gaps ($`S(p_k, t_k) = 0`$), with run lengths $`\ell_g = |R_g| \ge 1`$. Each
run's internal score sum is weighted by a monotonically increasing, saturating
run-length factor $`r(\ell)`$ and normalised against an unbroken match of length
$`L`$:

```math
Z(p, t) = \frac{\sum_{g=1}^{G} r(\ell_g) \sum_{k \in R_g} S(p_k, t_k)}{r(L) \sum_{k=0}^{L-1} M(p_k)}
```

(defined as $`0`$ if the denominator is zero), where the default run weights
are:

| Contiguous Run Length $`\ell`$ |   1 |   2 |   3 |   4 | $`\ge 5`$ |
| :----------------------------: | --: | --: | --: | --: | --------: |
|     Run Weight $`r(\ell)`$     | 100 | 150 | 175 | 182 |       186 |

An isolated single-base match ($`r(1) = 100`$) contributes
$`100 / 186 \approx 53.8\%`$ as much per base as a contiguous duplex helix of
five or more base pairs ($`r(5) = 186`$), capturing the co-operative
thermodynamics of uninterrupted nearest-neighbour base stacking.

> [!NOTE]
> This run-group stability equation matches Amplify 4's source code rather than
> the simplified approximation described in Amplify 4's original README.

### 3.4 Cutoff Filtering and Origin Quality

A candidate site is accepted as a valid replication origin if and only if both
scores **strictly** exceed their respective cutoffs:

```math
P > c_P \quad \text{and} \quad Z > c_Z
```

with default thresholds $`c_P = 0.80`$ and $`c_Z = 0.40`$.

Accepted origins are summarised by a single rescaled **origin quality** score
$`q`$:

```math
q(P, Z) = \begin{cases}
\dfrac{P + Z - (c_P + c_Z)}{2 - (c_P + c_Z)} & \text{if } c_P + c_Z \neq 2, \\[8pt]
0 & \text{if } c_P + c_Z = 2.
\end{cases}
```

Whenever $`c_P + c_Z < 2`$, every accepted origin maps onto $`q \in (0, 1]`$,
reaching $`q = 1`$ if and only if $`P = 1`$ and $`Z = 1`$.

In optional **Amplify 4 compatibility mode**, $`P`$ and $`Z`$ are truncated
towards zero to two decimal places before evaluating $`q`$ (replicating Amplify
4's integer-percentage arithmetic):

```math
P_{\text{amp4}} = \frac{\text{trunc}(100 P)}{100}, \qquad
Z_{\text{amp4}} = \frac{\text{trunc}(100 Z)}{100}, \qquad
q_{\text{amp4}} = q(P_{\text{amp4}}, Z_{\text{amp4}})
```

______________________________________________________________________

## 4. Amplicon Prediction and Quality Scoring

### 4.1 Origin Pairing and Product Assembly

For a reaction with $`M`$ primers $`\{P^{(1)}, \dots, P^{(M)}\}`$, let
$`\mathcal{F}`$ be the set of all accepted forward origins $`(P_f, i, q_f)`$ and
$`\mathcal{R}`$ be the set of all accepted reverse origins $`(P_r, j, q_r)`$
across the entire primer pool. Every pair
$`((P_f, i, q_f), (P_r, j, q_r)) \in \mathcal{F} \times \mathcal{R}`$ is
tested—naturally encompassing two-primer products ($`P_f \neq P_r`$),
single-primer products ($`P_f = P_r`$ on inverted repeats), and multiplex
off-target products—according to template topology ($`N = |T|`$):

1. **Non-Wrapping Product ($`i < j`$, Linear or Circular Template)**:

```math
A = P_f \cdot T[i : j] \cdot \text{revcomp}(P_r), \qquad L_{\text{int}} = j - i
```

2. **Origin-Wrapping Product ($`i \ge j`$, Circular Template Only)**:

```math
A = P_f \cdot T[i : N] \cdot T[0 : j] \cdot \text{revcomp}(P_r), \qquad L_{\text{int}} = N - i + j
```

When $`i = j`$ on a circular template, synthesis traverses the entire
circumference ($`L_{\text{int}} = N`$). Pairs with $`i \ge j`$ on a linear
template cannot amplify exponentially across free ends and produce no amplicon.

In both cases, the assembled sequence incorporates the exact primer sequences
$`P_f`$ and $`\text{revcomp}(P_r)`$ at its ends rather than the original
template bases, reflecting the fixation of primer mismatches and `5'` tails into
exponentially amplified daughter molecules.

### 4.2 Amplicon Quality Score (`Q`) and Relative Normalisation

Following Amplify 4, the predicted amplification efficiency of an amplicon with
inter-primer template length $`L_{\text{int}}`$ and flanking origin qualities
$`q_f, q_r`$ is scored by:

```math
Q = \begin{cases}
\dfrac{L_{\text{int}}}{(q_f \, q_r)^2} & \text{if } q_f \, q_r \neq 0, \\[8pt]
+\infty & \text{if } q_f \, q_r = 0.
\end{cases}
```

- **Lower $`Q`$ signifies stronger predicted amplification.**
- Perfect priming ($`q_f = q_r = 1`$) yields $`Q = L_{\text{int}}`$.
- Imperfect priming incurs an inverse-square penalty $`(q_f q_r)^{-2}`$,
  modelling the exponential compounding of reduced annealing efficiency over PCR
  cycles, whilst $`L_{\text{int}}`$ penalises longer fragments linearly with
  polymerase extension demands.

Qualitative gel-visibility tiers partition $`Q`$ into five regimes:

| $`Q`$ Interval        | Qualitative Tier |
| :-------------------- | :--------------- |
| $`Q < 300`$           | Good             |
| $`300 \le Q < 700`$   | Okay             |
| $`700 \le Q < 1500`$  | Moderate         |
| $`1500 \le Q < 4000`$ | Weak             |
| $`Q \ge 4000`$        | Very weak        |

For relative comparison across a reaction's predicted amplicon set
$`\mathcal{A}`$, define:

```math
Q_{\min} = \min \{ Q(a) : a \in \mathcal{A},\; 0 < Q(a) < +\infty \}
```

When such a $`Q_{\min}`$ exists, the **relative $`Q`$-score** rescales the
strongest product to $`100`$:

```math
Q_{\text{rel}}(a) = 100 \cdot \frac{Q(a)}{Q_{\min}}
```

______________________________________________________________________

## 5. Primer Dimer Hybridisation

### 5.1 `3'`-Extendable Antiparallel Alignment Space

Two primers in solution (two copies of the same sequence for a **self-dimer**,
or two distinct sequences for a **cross-dimer**) generate competing PCR
artefacts only when at least one primer's `3'-OH` terminus is base-paired
against the partner strand so that DNA polymerase can extend it. Pure
`5'`-to-`5'` overlaps leave both `3'` ends unpaired and are non-extendable.

Given two `5' → 3'` primer sequences $`s_1`$ (length $`n_1`$) and $`s_2`$
(length $`n_2`$), align $`s_1`$ antiparallel (`3' → 5'`) against $`s_2`$
(`5' → 3'`). Parameterise every alignment by the 0-based shift $`p`$ of the `3'`
terminus of $`s_1`$ ($`s_1[n_1 - 1]`$) relative to the `5'` terminus of $`s_2`$
($`s_2[0]`$). The set of all `3'`-extendable alignments (when $`n_1, n_2 > 0`$)
is:

```math
p \in \bigl\{\min(0, n_2 - n_1),\, \dots,\, n_2 - 1\bigr\}
```

totalling $`\max(n_1, n_2)`$ alignments:

- $`\min(n_1, n_2)`$ mutual `3'`-to-`3'` overlaps (both `3'` termini lie inside
  the duplex), and
- $`|n_1 - n_2|`$ internal alignments (the entire shorter primer anneals inside
  the longer primer, leaving the shorter primer's `3'` end extendable).

Equivalently, each alignment pairs indices $`(a, b)`$ of $`(s_1, s_2)`$
satisfying constant index sum $`c = a + b = (n_1 - 1) + p`$ across
$`c \in \{\min(n_1, n_2) - 1, \dots, n_1 + n_2 - 2\}`$.

### 5.2 Overlap Length, Score, Tie-Breaking, and Symmetry

At shift $`p`$, let $`r_1 = \max(0, -p)`$ and $`r_2 = \max(0, p)`$. The
antiparallel overlap length and alignment score are:

```math
\omega(p) = \min(n_1 - r_1,\, n_2 - r_2)
```

```math
D(p) = \sum_{u=0}^{\omega(p) - 1} W\bigl(s_1[n_1 - 1 - r_1 - u],\, s_2[r_2 + u]\bigr)
```

where $`W(a, b)`$ is the pairwise antiparallel complementarity weight. The
optimal alignment maximises $`D(p)`$ with tie-breaking towards larger $`p`$
(equivalently larger $`c`$):

```math
D^* = \max_{p} D(p), \qquad p^* = \max \arg\max_{p} D(p)
```

Favouring larger $`p`$ selects the shorter, more `3'`-proximal overlap on ties,
where both `3'` ends sit nearer the duplex boundary and are more likely to prime
bilateral extension.

**Exact Symmetry**: Because the constant-sum range
$`c \in [\min(n_1, n_2) - 1,\, n_1 + n_2 - 2]`$ and its tie-breaking direction
are symmetric in $`(n_1, n_2)`$, whenever $`W(a, b) = W(b, a)`$ swapping
$`(s_1, s_2)`$ leaves $`D^*`$, $`\omega(p^*)`$, and the physical duplex
alignment $`c^* = (n_1 - 1) + p_1^* = (n_2 - 1) + p_2^*`$ strictly invariant in
exact arithmetic (corresponding to a 180° rotation of the same duplex).

### 5.3 Pairwise Complementarity Weight Matrix

Unlike replication-origin scoring (which scores sense-strand identity and clamps
mismatches to $`0`$), primer dimer scoring directly evaluates antiparallel
Watson–Crick hydrogen bonding against steric mismatch penalties:

- Canonical `G:C` / `C:G` pair (3 hydrogen bonds): **`+30`**
- Canonical `A:T` / `T:A` pair (2 hydrogen bonds): **`+20`**
- Non-complementary canonical mismatch: **`-20`**
- IUPAC degenerate pair $`(a, b)`$: rounded expected value over equiprobable
  canonical expansions $`E(a) \times E(b)`$:

```math
W(a, b) \approx \frac{1}{d(a)\,d(b)} \sum_{x \in E(a)} \sum_{y \in E(b)} W(x, y)
```

The resulting symmetric `15 × 15` default matrix is:

| $`W`$ | `G` | `A` | `T` | `C` | `M` | `R` | `W` | `S` | `Y` | `K` | `V` | `H` | `D` | `B` | `N` |
| :---: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
|  `G`  | -20 | -20 | -20 |  30 |   5 | -20 | -20 |   5 |   5 | -20 |  -3 |  -3 | -20 |  -3 |  -8 |
|  `A`  | -20 | -20 |  20 | -20 | -20 | -20 |   0 | -20 |   0 |   0 | -20 |  -7 |  -7 |  -7 | -10 |
|  `T`  | -20 |  20 | -20 | -20 |   0 |   0 |   0 | -20 | -20 | -20 |  -7 |  -7 |  -7 | -20 | -10 |
|  `C`  |  30 | -20 | -20 | -20 | -20 |   5 | -20 |   5 | -20 |   5 |  -3 | -20 |  -3 |  -3 |  -8 |
|  `M`  |   5 | -20 |   0 | -20 | -20 |  -8 | -10 |  -8 | -10 |   3 | -12 | -13 |  -5 |  -5 |  -9 |
|  `R`  | -20 | -20 |   0 |   5 |  -8 | -20 | -10 |  -8 |   3 | -10 | -12 |  -5 | -13 |  -5 |  -9 |
|  `W`  | -20 |   0 |   0 | -20 | -10 | -10 |   0 | -20 | -10 | -10 | -13 |  -7 |  -7 | -13 | -10 |
|  `S`  |   5 | -20 | -20 |   5 |  -8 |  -8 | -20 |   5 |  -8 |  -8 |  -3 | -12 | -12 |  -3 |  -8 |
|  `Y`  |   5 |   0 | -20 | -20 | -10 |   3 | -10 |  -8 | -20 |  -8 |  -5 | -13 |  -5 | -12 |  -9 |
|  `K`  | -20 |   0 | -20 |   5 |   3 | -10 | -10 |  -8 |  -8 | -20 |  -5 |  -5 | -13 | -12 |  -9 |
|  `V`  |  -3 | -20 |  -7 |  -3 | -12 | -12 | -13 |  -3 |  -5 |  -5 |  -9 | -10 | -10 |  -4 |  -8 |
|  `H`  |  -3 |  -7 |  -7 | -20 | -13 |  -5 |  -7 | -12 | -13 |  -5 | -10 | -11 |  -6 | -10 |  -9 |
|  `D`  | -20 |  -7 |  -7 |  -3 |  -5 | -13 |  -7 | -12 |  -5 | -13 | -10 |  -6 | -11 | -10 |  -9 |
|  `B`  |  -3 |  -7 | -20 |  -3 |  -5 |  -5 | -13 |  -3 | -12 | -12 |  -4 | -10 | -10 |  -9 |  -8 |
|  `N`  |  -8 | -10 | -10 |  -8 |  -9 |  -9 | -10 |  -8 |  -9 |  -9 |  -8 |  -9 |  -9 |  -8 |  -9 |

### 5.4 Pool Screening Criteria

Given a pool of $`M`$ primers, all $`M(M + 1) / 2`$ unordered pairs with
replacement (every self-dimer and cross-dimer) are evaluated. A dimer is flagged
if and only if it **strictly** exceeds both configured thresholds:

```math
D^* > \tau_D \quad \text{and} \quad \omega(p^*) > \omega_{\min}
```

with defaults $`\tau_D = 60`$ and $`\omega_{\min} = 3`$ (requiring at least 4
overlapping base pairs). Flagged dimers are ranked in descending order of
$`D^*`$.

______________________________________________________________________

## 6. Primer Melting Temperature (`Tm`) Thermodynamics

AmplifyP implements two oligonucleotide melting temperature models: a modern
nearest-neighbour thermodynamic model with monovalent and divalent salt
corrections (default), and a legacy model preserving Amplify 4's original
calculations.

### 6.1 SantaLucia (1998) + Owczarzy et al. (2008) Model (Default)

For a primer $`P = (s_0, s_1, \dots, s_{N-1})`$ over $`\Sigma_{15}`$, sequences
shorter than two nucleotides ($`N < 2`$) are defined to have
$`T_m = 0\,^\circ\text{C}`$. For $`N \ge 2`$, point melting temperature
estimation proceeds in four stages, extended in a fifth stage to range
estimation for degenerate pools.

#### 1. Standard-State Enthalpy (`ΔH°`) and Entropy (`ΔS°`) at `1 M Na⁺`

Canonical terminal initiation terms
$`(\Delta H_{\text{init}}, \Delta S_{\text{init}})`$ (in $`\text{cal/mol}`$ and
$`\text{cal/(K}\cdot\text{mol)}`$ respectively) depend on the terminal base
pair:

- Terminal `G` or `C`: $`\Delta H_{\text{init}} = +100`$,
  $`\Delta S_{\text{init}} = -2.8`$.
- Terminal `A` or `T`: $`\Delta H_{\text{init}} = +2300`$,
  $`\Delta S_{\text{init}} = +4.1`$.

Canonical `5' → 3'` nearest-neighbour dinucleotide steps
$`(\Delta H_{\text{nn}}, \Delta S_{\text{nn}})`$ follow SantaLucia's (1998)
unified DNA parameter set [3].

| `5'→3'` Step | Complementary Step | $`\Delta H_{\text{nn}}`$ (`cal/mol`) | $`\Delta S_{\text{nn}}`$ (`cal/(K·mol)`) |
| :----------: | :----------------: | -----------------------------------: | ---------------------------------------: |
| `AA` / `TT`  |    `TT` / `AA`     |                                -7900 |                                    -22.2 |
|     `AT`     |        `AT`        |                                -7200 |                                    -20.4 |
|     `TA`     |        `TA`        |                                -7200 |                                    -21.3 |
| `CA` / `TG`  |    `TG` / `CA`     |                                -8500 |                                    -22.7 |
| `GT` / `AC`  |    `AC` / `GT`     |                                -8400 |                                    -22.4 |
| `CT` / `AG`  |    `AG` / `CT`     |                                -7800 |                                    -21.0 |
| `GA` / `TC`  |    `TC` / `GA`     |                                -8200 |                                    -22.2 |
|     `CG`     |        `CG`        |                               -10600 |                                    -27.2 |
|     `GC`     |        `GC`        |                                -9800 |                                    -24.4 |
| `GG` / `CC`  |    `CC` / `GG`     |                                -8000 |                                    -19.9 |

For degenerate IUPAC symbols, terminal initiation and nearest-neighbour terms
are averaged uniformly over their canonical expansions ($`X \in \{H, S\}`$):

```math
\overline{\Delta X}_{\text{init}}(b) = \frac{1}{d(b)} \sum_{x \in E(b)} \Delta X_{\text{init}}(x), \qquad
\overline{\Delta X}_{\text{nn}}(b_1, b_2) = \frac{1}{d(b_1)\,d(b_2)} \sum_{x \in E(b_1)} \sum_{y \in E(b_2)} \Delta X_{\text{nn}}(x, y)
```

For strictly canonical ($`\Sigma_4`$) self-complementary palindromes
($`P = \text{revcomp}(P)`$), a symmetry entropy penalty
$`\Delta S_{\text{sym}} = -1.4\;\text{cal/(K}\cdot\text{mol)}`$ and
concentration divisor $`k_{\text{sym}} = 1`$ apply; otherwise
$`\Delta S_{\text{sym}} = 0`$ and $`k_{\text{sym}} = 4`$ (two-state
heteroduplex):

```math
\Delta H^\circ = \overline{\Delta H}_{\text{init}}(s_0) + \overline{\Delta H}_{\text{init}}(s_{N-1}) + \sum_{i=0}^{N-2} \overline{\Delta H}_{\text{nn}}(s_i, s_{i+1})
```

```math
\Delta S^\circ = \overline{\Delta S}_{\text{init}}(s_0) + \overline{\Delta S}_{\text{init}}(s_{N-1}) + \Delta S_{\text{sym}} + \sum_{i=0}^{N-2} \overline{\Delta S}_{\text{nn}}(s_i, s_{i+1})
```

#### 2. Baseline `1 M Na⁺` Melting Temperature

Let $`C_{\text{tot}}`$ be the total molar primer concentration (default
$`50\;\text{nM} = 5 \times 10^{-8}\;\text{M}`$; non-positive values default to
$`50\;\text{nM}`$). Under an equimolar degenerate pool, each concrete
oligonucleotide species has concentration $`C_T = C_{\text{tot}} / V(P)`$. With
gas constant $`R = 1.987\;\text{cal/(K}\cdot\text{mol)}`$, the standard-state
melting temperature in Kelvin is:

```math
T_{m,\text{1M}} = \frac{\Delta H^\circ}{\Delta S^\circ + R \ln(C_T / k_{\text{sym}})}
```

#### 3. Magnesium Chelation and Counterion Regime

Deoxynucleotide triphosphates (`dNTP`s) chelate divalent magnesium ions
($`\text{Mg}^{2+}`$) in an approximate `1:1` stoichiometric ratio. From
millimolar input concentrations $`c_{\text{mono}}`$, $`c_{\text{div}}`$, and
$`c_{\text{dNTP}}`$ (defaults $`50\;\text{mM}`$, $`1.5\;\text{mM}`$, and
$`0\;\text{mM}`$, clamped below at $`0`$), the molar free-ion concentrations
are:

```math
[\text{Mon}^+] = \max(0, c_{\text{mono}}) \times 10^{-3}, \qquad
[\text{Mg}^{2+}]_{\text{free}} = \max\bigl(0,\, \max(0, c_{\text{div}}) - \max(0, c_{\text{dNTP}})\bigr) \times 10^{-3}
```

The Owczarzy et al. (2008) [4] cation ratio determines the governing ionic
regime:

```math
R_{\text{salt}} = \begin{cases}
+\infty & \text{if } [\text{Mon}^+] = 0, \\[6pt]
\dfrac{\sqrt{[\text{Mg}^{2+}]_{\text{free}}}}{[\text{Mon}^+]} & \text{if } [\text{Mon}^+] > 0.
\end{cases}
```

#### 4. Salt-Corrected Melting Temperature

- **Monovalent-Only or Monovalent-Dominant
  ($`[\text{Mg}^{2+}]_{\text{free}} = 0`$ or $`R_{\text{salt}} < 0.22`$)**:
  applies the SantaLucia (1998) phosphate-backbone entropy correction when
  $`[\text{Mon}^+] > 0`$ (if both $`[\text{Mg}^{2+}]_{\text{free}} = 0`$ and
  $`[\text{Mon}^+] = 0`$, then $`T_m(\text{K}) = T_{m,\text{1M}}`$):

```math
\Delta S_{\text{corr}} = \Delta S^\circ + 0.368(N - 1)\ln[\text{Mon}^+], \qquad
T_m(\text{K}) = \frac{\Delta H^\circ}{\Delta S_{\text{corr}} + R \ln(C_T / k_{\text{sym}})}
```

- **Mixed or Magnesium-Dominant ($`[\text{Mg}^{2+}]_{\text{free}} > 0`$ and
  $`R_{\text{salt}} \ge 0.22`$)**: applies Owczarzy et al. (2008) Equation 16
  directly to the reciprocal melting temperature using the expected GC fraction
  $`f_{\text{GC}}(P)`$:

```math
\frac{1}{T_m(\text{K})} = \frac{1}{T_{m,\text{1M}}}
+ a + b \ln[\text{Mg}^{2+}]_{\text{free}}
+ f_{\text{GC}}(P)\bigl(c + d \ln[\text{Mg}^{2+}]_{\text{free}}\bigr)
+ \frac{1}{2(N - 1)}\Bigl(e + f \ln[\text{Mg}^{2+}]_{\text{free}} + g\bigl(\ln[\text{Mg}^{2+}]_{\text{free}}\bigr)^2\Bigr)
```

with empirical constants $`a = 3.92 \times 10^{-5}`$,
$`b = -9.11 \times 10^{-6}`$, $`c = 6.26 \times 10^{-5}`$,
$`d = 1.42 \times 10^{-5}`$, $`e = -4.82 \times 10^{-4}`$,
$`f = 5.25 \times 10^{-4}`$, and $`g = 8.31 \times 10^{-5}\;\text{K}^{-1}`$.

Finally, $`T_m(^\circ\text{C}) = T_m(\text{K}) - 273.15`$.

#### 5. Degenerate Primer Melting Temperature Range

A degenerate primer pool $`\Omega(P)`$ spans a distribution of melting
temperatures across its $`V(P)`$ concrete species (each at equimolar
concentration $`C_T = C_{\text{tot}} / V(P)`$):

- **Exact Enumeration ($`V(P) \le V_{\max}`$, default $`V_{\max} = 4096`$)**:
  every canonical sequence $`x \in \Omega(P)`$ is evaluated individually
  (including per-variant self-complementarity symmetry), yielding exact extrema
  and arithmetic mean:

```math
T_{\min} = \min_{x \in \Omega(P)} T_m(x), \qquad
T_{\text{mean}} = \frac{1}{V(P)} \sum_{x \in \Omega(P)} T_m(x), \qquad
T_{\max} = \max_{x \in \Omega(P)} T_m(x)
```

- **Linear-Time Dynamic-Programming Bounds ($`V(P) > V_{\max}`$)**: when
  exhaustive enumeration is intractable, $`T_{\text{mean}}`$ is computed from
  the IUPAC-averaged model above and defines a reference temperature
  $`T_{\text{ref}} = \max(200,\, T_{\text{mean}} + 273.15)\;\text{K}`$. Because
  Gibbs free energy at $`T_{\text{ref}}`$ decomposes additively along adjacent
  dinucleotides,

```math
\Delta G^\circ(x; T_{\text{ref}}) = \Delta G_{\text{init}}(x_0)
+ \sum_{i=0}^{N-2} \Delta G_{\text{nn}}(x_i, x_{i+1})
+ \Delta G_{\text{init}}(x_{N-1}), \qquad
\Delta G(\cdot) = \Delta H(\cdot) - T_{\text{ref}}\,\Delta S(\cdot)
```

the extremal canonical sequences over $`\Omega(P)`$ satisfy the
dynamic-programming recurrences over $`b \in E(s_i)`$, initialised with
$`\Phi_0^{\text{weak}}(b) = \Phi_0^{\text{strong}}(b) = \Delta G_{\text{init}}(b)`$:

```math
\Phi_i^{\text{weak}}(b) = \max_{a \in E(s_{i-1})} \bigl[\Phi_{i-1}^{\text{weak}}(a) + \Delta G_{\text{nn}}(a, b)\bigr]
+ \mathbb{I}_{i = N - 1}\,\Delta G_{\text{init}}(b)
```

```math
\Phi_i^{\text{strong}}(b) = \min_{a \in E(s_{i-1})} \bigl[\Phi_{i-1}^{\text{strong}}(a) + \Delta G_{\text{nn}}(a, b)\bigr]
+ \mathbb{I}_{i = N - 1}\,\Delta G_{\text{init}}(b)
```

Maximising $`\Delta G^\circ`$ yields the weakest-binding sequence
$`x_{\text{weak}}`$, whilst minimising $`\Delta G^\circ`$ yields the
strongest-binding sequence $`x_{\text{strong}}`$. Evaluating both concrete
sequences at concentration $`C_T = C_{\text{tot}} / V(P)`$ yields the
approximate bounds $`T_{\min} = \min(T_m(x_{\text{weak}}),\, T_{\text{mean}})`$
and $`T_{\max} = \max(T_m(x_{\text{strong}}),\, T_{\text{mean}})`$.

### 6.2 Legacy Lander / Amplify 4 Model

For backwards compatibility with Amplify 4, AmplifyP retains a Breslauer et al.
(1986) [5] nearest-neighbour formulation defined over
$`\{\text{G}, \text{A}, \text{T}, \text{C}, \text{N}\}`$ (returning
$`0\,^\circ\text{C}`$ for empty sequences). For each adjacent `5' → 3'`
dinucleotide $`(x, y) = (s_i, s_{i+1})`$, enthalpy and entropy increments are
indexed as $`[y, x]`$ (row = next base $`y`$, column = current base $`x`$):

| $`H_{\text{tbl}}[y, x]`$ | $`x = \text{G}`$ | $`x = \text{A}`$ | $`x = \text{T}`$ | $`x = \text{C}`$ | $`x = \text{N}`$ |
| :----------------------: | ---------------: | ---------------: | ---------------: | ---------------: | ---------------: |
|     $`y = \text{G}`$     |              110 |               78 |               58 |              119 |               94 |
|     $`y = \text{A}`$     |               56 |               91 |               60 |               58 |               81 |
|     $`y = \text{T}`$     |               65 |               86 |               91 |               78 |               78 |
|     $`y = \text{C}`$     |              111 |               65 |               56 |              110 |              105 |
|     $`y = \text{N}`$     |               65 |               86 |               60 |               78 |               78 |

| $`S_{\text{tbl}}[y, x]`$ | $`x = \text{G}`$ | $`x = \text{A}`$ | $`x = \text{T}`$ | $`x = \text{C}`$ | $`x = \text{N}`$ |
| :----------------------: | ---------------: | ---------------: | ---------------: | ---------------: | ---------------: |
|     $`y = \text{G}`$     |              266 |              208 |              129 |              278 |              220 |
|     $`y = \text{A}`$     |              135 |              240 |              169 |              129 |              168 |
|     $`y = \text{T}`$     |              173 |              239 |              240 |              208 |              215 |
|     $`y = \text{C}`$     |              267 |              173 |              135 |              266 |              210 |
|     $`y = \text{N}`$     |              173 |              239 |              169 |              208 |              215 |

With initiation entropy offset $`108.0`$, scaling factor $`-0.1`$, strand
concentration $`c_{\text{dna}}`$ in `nM` (default $`50`$), and monovalent salt
$`c_{\text{mono}}`$ in `mM` (default $`50`$; non-positive values fall back to
$`50`$):

```math
\Delta H_{\text{amp4}} = -0.1 \sum_{i=0}^{N-2} H_{\text{tbl}}(s_{i+1}, s_i), \qquad
\Delta S_{\text{amp4}} = -0.1\left(108.0 + \sum_{i=0}^{N-2} S_{\text{tbl}}(s_{i+1}, s_i)\right)
```

```math
T_m(^\circ\text{C}) = \frac{1000\,\Delta H_{\text{amp4}}}{\Delta S_{\text{amp4}} + 1.987 \ln\!\left(\dfrac{c_{\text{dna}}}{4 \times 10^9}\right)}
- 273.15 + 16.6 \log_{10}\!\left(\frac{c_{\text{mono}}}{1000}\right)
```

This legacy model accounts only for monovalent salt (ignoring
$`[\text{Mg}^{2+}]`$ and $`[\text{dNTP}]`$) and is restricted to
$`\{\text{G}, \text{A}, \text{T}, \text{C}, \text{N}\}`$ (2-fold and 3-fold
IUPAC codes are unsupported).

______________________________________________________________________

## 7. Truncation-Based Primer Design

When a primer is anchored to a fixed locus (such as a codon boundary, splice
site, or cloning junction), adjusting the length of its free terminus by a few
bases can eliminate severe `3'`-extendable primer dimers whilst maintaining
template specificity.

### 7.1 Progressive Terminal Truncation Families

Given an initial candidate sequence $`X`$ of length $`L_0`$ and minimum length
$`L_{\min} \le L_0`$, progressive single-base truncations generate
$`K = L_0 - L_{\min} + 1`$ candidates indexed by truncation step
$`s \in \{0, 1, \dots, K - 1\}`$:

- **`3'`-end trimming (fixed `5'` anchor)**: $`P_s = X[0 : L_0 - s]`$
- **`5'`-end trimming (fixed `3'` anchor)**: $`P_s = X[s : L_0]`$

### 7.2 1D Single-Primer Design

For each candidate $`P_s`$ ($`s = 0, \dots, K - 1`$), evaluate its optimal
self-dimer score $`D_s = D^*(P_s, P_s)`$ and overlap
$`\omega_s = \omega^*(P_s, P_s)`$. When a template $`T`$ is supplied, also count
total accepted replication origins across both strands:

```math
O(P_s) = |\mathcal{F}(P_s)| + |\mathcal{R}(P_s)|
```

Subject to whichever non-strict upper bounds ($`\le`$) are enabled—dimer score
$`\tau_D`$, overlap $`\omega_{\max}`$, and binding-site count $`O_{\max}`$—the
feasible set is:

```math
\mathcal{S}_{1\text{D}} = \bigl\{s \in \{0, \dots, K - 1\} : D_s \le \tau_D,\; \omega_s \le \omega_{\max},\; O(P_s) \le O_{\max}\bigr\}
```

The optimal single-primer truncation minimises self-dimer risk, breaking ties in
favour of the longest primer (smallest $`s`$):

```math
s^* = \min \arg\min_{s \in \mathcal{S}_{1\text{D}}} D_s
```

### 7.3 2D Pairwise Primer Design

Given a forward candidate $`X_f`$ (`3'`-trimmed into $`K_f`$ candidates
$`\{P_f^{(u)}\}`$) and a reverse candidate $`X_r`$ (`5'`-trimmed into $`K_r`$
candidates $`\{P_r^{(v)}\}`$), 2D design evaluates the $`K_f \times K_r`$
Cartesian grid of pairs $`(P_f, P_r)`$.

#### 1. Four Pairwise Dimer Interactions and Aggregation Metrics

Each pair $`(P_f, P_r)`$ induces four ordered primer dimer evaluations:

- Forward self-dimer $`(P_f, P_f)`$ with score $`q_{ff}`$ and overlap
  $`\omega_{ff}`$,
- Reverse self-dimer $`(P_r, P_r)`$ with score $`q_{rr}`$ and overlap
  $`\omega_{rr}`$,
- Forward-against-reverse cross-dimer $`(P_f, P_r)`$ with score $`q_{fr}`$ and
  overlap $`\omega_{fr}`$,
- Reverse-against-forward cross-dimer $`(P_r, P_f)`$ with score $`q_{rf}`$ and
  overlap $`\omega_{rf}`$.

Under exact arithmetic with a symmetric weight matrix $`W`$, $`q_{fr} = q_{rf}`$
and $`\omega_{fr} = \omega_{rf}`$; keeping both ordered evaluations preserves
generality under custom asymmetric weight matrices. The four interactions are
aggregated under either a worst-case (`MAX`) or average (`MEAN`) metric:

- **Worst-case (`MAX`, default)**:

```math
Q_{\text{pair}} = \max(q_{ff},\, q_{rr},\, q_{fr},\, q_{rf}), \qquad
\Omega_{\text{pair}} = \max(\omega_{ff},\, \omega_{rr},\, \omega_{fr},\, \omega_{rf})
```

- **Arithmetic mean (`MEAN`)**:

```math
Q_{\text{pair}} = \frac{q_{ff} + q_{rr} + q_{fr} + q_{rf}}{4}, \qquad
\Omega_{\text{pair}} = \frac{\omega_{ff} + \omega_{rr} + \omega_{fr} + \omega_{rf}}{4}
```

#### 2. Combinatorial Amplicon-Count Specificity Constraint

When a template $`T`$ is supplied, let $`F_f, R_f`$ and $`F_r, R_r`$ denote the
sets of accepted forward and reverse origin indices for $`P_f`$ and $`P_r`$,
respectively. Define the linear-template non-wrapping pair count:

```math
N_<(A, B) = |\{(i, j) \in A \times B : i < j\}|
```

and the single-primer amplicon count:

```math
C_{\text{self}}(P) = \begin{cases}
|F_P| \cdot |R_P| & \text{if } T \text{ is circular}, \\
N_<(F_P, R_P) & \text{if } T \text{ is linear}.
\end{cases}
```

Then the exact number of predicted amplicons for the pair $`(P_f, P_r)`$
(deduplicating identical sequences when $`P_f = P_r`$) is:

```math
A(P_f, P_r) = \begin{cases}
C_{\text{self}}(P_f) & \text{if } P_f = P_r, \\
(|F_f| + |F_r|)(|R_f| + |R_r|) & \text{if } P_f \neq P_r \text{ and } T \text{ is circular}, \\
C_{\text{self}}(P_f) + C_{\text{self}}(P_r) + N_<(F_f, R_r) + N_<(F_r, R_f) & \text{if } P_f \neq P_r \text{ and } T \text{ is linear}.
\end{cases}
```

Whenever a template is supplied, feasible pairs must amplify at least one
product ($`A(P_f, P_r) \ge 1`$) and, if an upper bound $`A_{\max}`$ is
configured, satisfy $`A(P_f, P_r) \le A_{\max}`$.

#### 3. Constrained Selection Objective

The feasible grid subset is:

```math
\mathcal{S}_{2\text{D}} = \bigl\{(u, v) : Q_{\text{pair}}(u, v) \le \tau_D,\; \Omega_{\text{pair}}(u, v) \le \omega_{\max},\; 1 \le A(P_f^{(u)}, P_r^{(v)}) \le A_{\max}\bigr\}
```

(enforcing only active constraints). The optimal primer pair $`(u^*, v^*)`$
minimises $`Q_{\text{pair}}(u, v)`$ over $`\mathcal{S}_{2\text{D}}`$, breaking
ties lexicographically by $`(u, v)`$ (preserving the earliest, longest forward
and reverse truncations).

______________________________________________________________________

## 8. Algorithmic Complexity

Let $`N`$ be the template length, $`M`$ the number of primers, $`L`$ the maximum
primer length, $`F`$ and $`R`$ the total accepted forward and reverse origins
across all primers ($`O_{\text{tot}} = F + R`$ for a single primer; $`O_p`$ the
maximum origin count for any single primer), $`A`$ the number of predicted
amplicons of mean length $`L_{\text{amp}}`$, $`D`$ the number of flagged primer
dimers, $`V`$ the IUPAC redundancy fold of a primer ($`V_{\max}`$ the
enumeration cap, default $`4096`$), and $`K_f, K_r`$ the number of 1D/2D
truncation steps:

| Operation                                      | Time Complexity                                                                                | Space Complexity                                               | Algorithmic Basis                                                                                                      |
| :--------------------------------------------- | :--------------------------------------------------------------------------------------------- | :------------------------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------- |
| Origin scan (single primer)                    | $`O(N L)`$                                                                                     | $`O(N + L + O_{\text{tot}})`$                                  | Evaluates $`\le 2(N + 1)`$ length-$`L`$ windows across extended strands $`T^+`$ and $`T^-`$                            |
| Amplicon prediction ($`M`$ primers)            | $`O(M N L + F R + A L_{\text{amp}})`$                                                          | $`O(N + M L + F + R + A L_{\text{amp}})`$                      | Origin scans for all primers, $`\mathcal{F} \times \mathcal{R}`$ pairing, and product assembly                         |
| Pairwise dimer alignment                       | $`O(L^2)`$                                                                                     | $`O(1)`$                                                       | Scans all $`\max(n_1, n_2)`$ `3'`-extendable shifts, summing $`\le \min(n_1, n_2)`$ pairs per shift                    |
| Pool dimer screening ($`M`$ primers)           | $`O(M^2 L^2 + D \log D)`$                                                                      | $`O(D)`$                                                       | Evaluates $`M(M + 1)/2`$ unordered pairs with replacement and sorts flagged dimers                                     |
| Point melting temperature ($`T_m`$)            | $`O(L)`$                                                                                       | $`O(1)`$                                                       | Single pass over $`L - 1`$ adjacent dinucleotides (plus linear palindrome symmetry check on canonical primers)         |
| Degenerate $`T_m`$ range                       | $`O(V L)`$ ($`V \le V_{\max}`$) / $`O(L)`$ ($`V > V_{\max}`$)                                  | $`O(L)`$                                                       | Exhaustive expansion over $`\Omega(P)`$ up to $`V_{\max}`$; 4-state Gibbs free-energy dynamic programming above it     |
| 1D primer truncation ($`K_f`$ steps)           | $`O(K_f L^2)`$ (no template) / $`O(K_f(L^2 + N L))`$ (with template)                           | $`O(K_f)`$ (plus $`O(N + L)`$ with template)                   | Self-dimer evaluation per truncation step, plus optional template origin count                                         |
| 2D primer truncation ($`K_f \times K_r`$ grid) | $`O(K_f K_r L^2)`$ (no template) / $`O((K_f + K_r) N L + K_f K_r(L^2 + O_p))`$ (with template) | $`O(K_f K_r)`$ (plus $`O(N + (K_f + K_r) O_p)`$ with template) | At most $`K_f + K_r`$ origin scans, $`O(1)`$ circular or $`O(O_p)`$ two-pointer linear amplicon counting, and 4 dimers |

These bounds describe the algorithms without caching or pruning. For the cost of
the actual implementation (worst case versus typical case, memoisation
conditions, measured scaling, and memory), see
[Algorithms Implementation Guide §8](algorithms_implementation.md#8-implemented-complexity-and-memory-behaviour).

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
