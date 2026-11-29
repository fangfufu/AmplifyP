# AmplifyP GUI — Input View

The **Input View** is the main configuration interface in AmplifyP. It allows
you to specify the target DNA template sequence, configure DNA topology, and
manage the list of primers used for PCR simulation and primer dimer analysis.

The window is split horizontally into a **Template Panel** on the left and a
**Primer List Panel** on the right, separated by an interactive, draggable
vertical divider.

![Input View](images/input_view.png)

## Template Panel (Left Panel)

The left panel provides controls for entering, formatting, and manipulating the
target DNA template sequence.

- **Sequence Input & Auto-Cleaning**:
  - Multiline monospace text field for entering or editing sequence data.
  - Automatic filtering: Whitespace characters (spaces, tabs, line breaks, and
    literal `\n` / `\t` / `\r` escape sequences) are stripped automatically.
    Valid base characters include standard DNA nucleotides (`A`, `T`, `C`, `G`),
    IUPAC degenerate/ambiguous bases (`M`, `R`, `W`, `S`, `Y`, `K`, `V`, `H`,
    `D`, `B`, `N`), and gap characters (`-`). Any other character (e.g. numbers
    or punctuation) is left in place and rejected when running PCR or Designer
    template checks.
- **Dynamic Line Number Gutter**:
  - The left-hand gutter displays the 0-based starting base index for each row
    (the number of bases preceding that row, starting at `0`).
  - Line numbers update dynamically as sequence text or wrapping length changes.
  - Gutter width scales automatically based on the number of digits in the
    template sequence length.
- **Bases Per Line & Wrap Control**:
  - **Wrap Selector**: A popup menu in the status bar allows choosing the number
    of bases displayed per line (preset options from 10 to 100 in steps of 10,
    **Auto**, or **Fit to window**).
  - **Auto Wrapping**: When set to **Auto**, the wrap length is calculated
    dynamically based on available panel width up to 100 bases in steps of 10.
  - **Fit to Window Wrapping**: When set to **Fit to window**, the text input
    box extends to the width of the divider and relies on native text autowrap
    without injecting extra linebreaks, and the base number gutter is turned
    off.
  - **Horizontal Scrollbar**: Automatic text wrapping at window borders is
    disabled in favour of horizontal scrolling to maintain strict visual
    alignment when using fixed widths.
- **Topology Toggle**:
  - **Circular Checkbox**: Toggle the template topology between **Linear** and
    **Circular**. Circular topology is essential for simulating plasmid PCR,
    allowing predicted amplicons to wrap around origin base 1.
- **Sequence Casing Controls**:
  - **Upper**: Converts currently selected bases in the template sequence to
    upper case.
  - **Lower**: Converts currently selected bases in the template sequence to
    lower case.
  - *(Note: If no text is selected when clicking upper or lower case buttons, a
    notification prompt appears).*
- **Template File Operations**:
  - **Load**: Opens a file picker to import a template sequence from a plain
    text file (`.txt`).
  - **Save**: Saves the current template sequence to a plain text file (`.txt`).
  - **Copy**: Copies the selected bases (or the whole template when nothing is
    selected) to the system clipboard without linebreaks (whitespace removed).
  - **Clear**: Clears the template sequence text field.
  - **Copy Shortcut**: While the template sequence field is focused, pressing
    **Ctrl+C** (or **Cmd+C** on macOS) copies the selected bases — or the whole
    template if nothing is selected — to the clipboard without linebreaks,
    instead of the raw editor selection.
- **Status Bar**:
  - Located at the bottom of the template box, displaying sequence metadata:
    - **Total Bases**: Shows total cleaned sequence length (e.g.,
      `Total Bases: 1500`) when the text box is not focused.
    - **Insertion Point**: Displays current cursor position (e.g.,
      `Insertion Point After Base: 450`) when focused without selection.
    - **Selected Range**: Displays base index range (e.g.,
      `Selected Bases: 120 - 250`) when text is highlighted.
    - **Bases per Line Menu**: Shows current wrap setting with popup menu
      trigger.

## Primer List Panel (Right Panel)

The right panel manages the list of primers used for PCR simulation and dimer
checking.

### Interactive Primer Table

The table comprises the following columns:

- **Drag Handle**: Drag icon for live drag-and-drop row reordering.
- **Active Checkbox**: Checkbox to include or exclude individual primers from
  simulation.
  - **Header Checkbox**: Tri-state checkbox in the table header to toggle all
    primers active or inactive at once.
- **Name Column**: Multiline editable text field for primer identification. The
  column width can be resized by dragging the vertical divider in the header.
- **Sequence Column**: Monospace text field for primer sequence entry (5' → 3').
  Whitespace is automatically cleaned and the sequence is validated.
- **Melting Temperature ($T_m$) Column** *(Optional)*:
  - Enabled when the **Show primer temperature column** option is enabled in
    Settings.
  - Displays calculated $T_m$ (°C) in real time for each sequence (or `-` when
    it cannot be calculated).
  - Text can be colour-coded dynamically based on the active $T_m$ colour
    scheme.

### Row Selection & Reordering

- **Single-Click Selection**: Clicking a row container (such as its drag handle
  or outer area) toggles that row in the selection set (allowing multi-row
  selection) and focuses its name field when selecting; clicking an
  already-selected row whose text fields are not focused deselects it and clears
  focus. Clicking directly inside a row's text field focuses that field and
  selects only that row (unless it is already part of the selection).
- **Double-Click Range Selection**: Double-click a row to toggle its selection
  and set an anchor, then double-click a second row to toggle the selection
  state of the rows between them (anchor row excluded, second row included).
- **Live Drag-and-Drop**: Click and drag the drag handle to move single rows or
  contiguous highlighted blocks up or down in real time.
- **Header Reordering Controls**:
  - **Move Up** (up-arrow icon) / **Move Down** (down-arrow icon): Moves
    selected primer row(s) up or down by one position.
- **Auto-Append Row**: Pressing **Enter** inside the **Sequence** field of the
  final row automatically appends a new empty row once that row has both a
  non-empty name and a valid sequence (no validation errors).
- **Keyboard Navigation**:
  - **Tab / Shift+Tab**: Move between the name and sequence fields, and across
    primer rows.
  - **Arrow Right / Arrow Left**: At a field boundary, jump between the name and
    sequence fields of the focused row.
  - **Arrow Up / Arrow Down**: Navigate between primer rows.
  - **Enter**: Submits and syncs the current field (saving state on web, and
    appending a new empty row when pressed in the final row's Sequence field).
  - **Ctrl+V / Cmd+V**: Pasting TSV, CSV, or raw sequence lines directly into a
    name or sequence field inserts the primers starting at that row.

### Toolbar Actions

Located at the top of the Primer List Panel, split into file actions beside the
**Primers** title and editing actions on the row below:

- **Load**: Imports primers from CSV (`.csv`), TSV (`.tsv`), or text (`.txt`)
  files expecting `Sequence, Name[, Description]` columns. Valid imported
  primers are inserted as **active** (invalid entries as **inactive**).
- **Save**: Exports all filled primers to a TSV file (`primers.tsv`) in
  `Sequence\tName` format.
- **Rev Comp**: Calculates and replaces the sequence of all highlighted primers
  with their reverse complement sequence (disabled until at least one row is
  highlighted).
- **Clear**: Resets the primer list to a single empty row.
- **Copy**: Copies highlighted (or currently focused) primers to the system
  clipboard in TSV format (`Name\tSequence`).
- **Paste**: Pastes primers from the system clipboard starting below the
  selected row position or at the end of the list. Supports `Name\tSequence`,
  `Name,Sequence`, or single sequence/name lines. Pasted primers follow the
  **Auto-activate new valid primer** setting (default **on**): complete, valid
  entries are inserted as **active** when enabled, or **inactive** when disabled
  or incomplete/invalid.
- **Add**: Inserts a new empty primer row below the currently selected or
  focused row (or at the end if none is selected).
- **Delete**: Deletes highlighted primers (disabled until at least one row is
  highlighted).

### Primer Information & Analysis Panel

Clicking or focusing a primer displays a detailed analysis card (positionable at
the top or bottom of the list via Settings). By default (when fixed-height mode
is disabled), the panel is only shown while the focused primer has a non-empty
cleaned sequence, and can be hidden with the close button in its header (which
also clears the row focus). Two additional Settings options affect it:

- **Auto-activate new valid primer** (default on): Newly added or pasted primers
  are automatically ticked active once both a non-empty name and a valid
  sequence are entered.
- **Fixed height primer info box** (default off): Locks the panel to a fixed
  height so it remains visible with a *"Primer: -"* placeholder instead of
  collapsing when no primer is focused.

Panel contents:

- **Header & Sequence**: Displays primer name (falling back to the sequence if
  unnamed), length in nucleotides (`nt`), and full sequence (5' → 3').
- **Melting Temperature**: Displays $T_m$ as `Tm = {value:.2f}°C` (showing the
  maximum variant $T_m$ and exact or `approx.` min–max range for degenerate
  IUPAC primers, with approximation used above 4,096 variants), or `Tm = N/A`
  when it cannot be calculated. Hovering over the $T_m$ cell in the primer table
  also shows a range and variant-count tooltip for degenerate primers.
- **Base Composition**: Displays the overall AT percentage (e.g. `45.0% AT`).
- **Degeneracy & Redundancy**: Displays redundant IUPAC base count and
  calculated redundancy fold.
- **Self-Dimer Analysis**: Performs real-time self-dimer prediction. A visual
  dimer alignment card is rendered within the info panel when the dimer's
  overlap exceeds the minimum overlap setting and its quality score exceeds the
  threshold setting.

### Validation & Error Warnings

- While editing, sequence-format validation runs in real time and flags illegal
  base characters. Empty name/sequence and duplicate name/sequence checks run
  when you attempt to open the PCR or Primer Dimer views.
- Rows with errors are highlighted with a coloured row background, and a tooltip
  on the row describes the problem (e.g. *"The DNA sequence contains invalid
  characters: ..."*, *"Duplicate primer name"*, *"Duplicate primer sequence"*,
  *"Name cannot be empty"*, *"Sequence cannot be empty"*).
- **Run Validation Dialogues**: Attempting to open the PCR or Primer Dimer views
  while active primers are invalid shows a dialogue instead of switching views:
  > *"Invalid Primers — One or more selected primers are invalid, have empty
  > names/sequences, or have duplicate names/sequences."*

## Layout & Panel Resizing

- **Central Divider**: Drag the vertical divider bar between the left and right
  panels to adjust relative panel widths (minimum 200 px width per panel).
- **Column Resizing**: Drag the vertical divider between the Name and Sequence
  header columns to resize column proportions. Column ratios scale
  proportionally on window resize.
- **Primer Info Panel Resizing**: When the primer information panel is visible,
  drag the horizontal divider bar between the primer list and the info panel to
  adjust its height. When **Fixed height primer info box** is ticked in
  Settings, the chosen height is persisted across primer selections and
  sessions; when unticked, selecting another primer automatically resizes the
  panel to fit its contents.

______________________________________________________________________

[Return to GUI Manual Index](README.md)
