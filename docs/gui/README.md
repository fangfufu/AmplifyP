# AmplifyP GUI User Manual

This user manual provides detailed guidance for using the graphical user
interface (GUI) of **AmplifyP**.

AmplifyP is a cross-platform application for simulating polymerase chain
reactions (PCR), predicting amplicons, evaluating primer dimers, and designing
candidate primers. It is a modern Python rewrite of the **Amplify 4** Mac
program by William Engels, supporting Linux, Windows, macOS, and web browsers.

<table>
  <tr>
    <td width="33%" align="center">
      <b>Template & Primer Management</b>
    </td>
    <td width="33%" align="center">
      <b>Primer Binding Site & Amplicon</b>
    </td>
    <td width="33%" align="center">
      <b>Primer Dimer Analysis</b>
    </td>
  </tr>
  <tr>
    <td width="33%" align="center">
      <img src="images/input_view.png" alt="Input View" width="100%">
    </td>
    <td width="33%" align="center">
      <img src="images/pcr_view.png" alt="PCR Results View" width="100%">
    </td>
    <td width="33%" align="center">
      <img src="images/primer_dimer_view.png" alt="Primer Dimer Analysis" width="100%">
    </td>
  </tr>
</table>

## Top Header Bar

Every view shares a common header bar at the top of the window:

- **Application Title & Version**: Displays the **AmplifyP** name alongside the
  current application version in dimmed text. When a newer release is detected,
  the version text changes to `{current} (Update {new} available!)`, turns a
  prominent colour, and becomes clickable to open the GitHub releases page.
- **View Navigation Buttons**: `Input`, `PCR`, `Primer Dimers`, `Designer 1D`,
  `Designer 2D`, `Settings`, and `About`. The button for the currently active
  view is highlighted with filled primary styling, while inactive view buttons
  use a subdued secondary container tonal styling. The **PCR** and **Primer
  Dimers** buttons are always enabled; clicking them validates the input first
  and shows a dialogue if the requirements are not met:
  - **PCR** requires a non-empty template sequence and at least one active,
    valid primer (*"Template Required"* / *"Primers Required"* / *"Invalid
    Primers"* dialogues).
  - **Primer Dimers** requires at least one active, valid primer; no template
    sequence is needed.
- **Action Buttons**: `Clear all`, `Save all`, and `Load all` rendered as
  outlined buttons, separated from the navigation buttons by a vertical divider.
  These buttons and the divider are only visible while the **Input** view is
  active.
  - **Clear all**: Prompts for confirmation, clears the template sequence,
    resets template topology to linear, and resets the primer list to a single
    empty row.
  - **Save all**: Exports the current template sequence, topology, and primer
    list to a YAML state file (default `amplify_gui_state.yaml`).
  - **Load all**: Imports a template sequence, topology, and primer list from a
    previously saved YAML state file (any `settings` section in the file is
    ignored; use the `--state` CLI option to load settings on startup).

## Documentation by View

The user manual is divided into dedicated guides for each view in the interface:

1. **[Input View](input_view.md)**: Manage DNA template sequences (supporting
   linear and circular topologies), sequence validation and cleaning, and primer
   lists (adding, editing, toggling active status, computing reverse
   complements, and importing/exporting CSV, TSV, or plain text files).
2. **[PCR View](pcr_view.md)**: View interactive sequence maps displaying primer
   binding sites with directionality and match strength indicators, predicted
   amplicon fragment bars with quality scores ($Q$), circular wraparound
   amplicons, and detailed breakdown cards.
3. **[Primer Dimers View](primer_dimer_view.md)**: Analyse potential
   self-dimerisation and cross-dimerisation risks across active primers, inspect
   base-pairing alignment structures, and review the highest-scoring candidate
   dimer pairs.
4. **[Designer 1D View](designer_1d_view.md)**: Perform single-sequence 1D
   primer truncation analysis on a candidate primer sequence to evaluate
   self-dimer quality scores and overlap lengths at varying lengths, identify
   optimal primer lengths, and optionally count template binding sites.
5. **[Designer 2D View](designer_2d_view.md)**: Perform pairwise 2D primer
   truncation matrix analysis for forward and reverse primer pairs across length
   combinations to minimise self-dimer and cross-dimer risks, and optionally
   filter pairs by predicted amplicon count against the template.
6. **[Settings & Preferences](settings_view.md)**: Customise algorithm cutoffs,
   thermodynamic parameters ($T_m$ calculation methods, salt concentrations,
   reagent concentrations), application themes, and operational preferences.
7. **[About View](about_view.md)**: Displays the application name, version,
   repository link, commit identifier, licence, and attributions.

## Command Line Options

AmplifyP can be launched from the command line with options to configure window
dimensions, load pre-saved state files, run in web browser mode, or
automatically export view screenshots.

When running from source or using the command line launcher, pass arguments as
follows:

```bash
python src/main.py [OPTIONS]
```

as a Python module:

```bash
python -m amplifyp [OPTIONS]
```

or with the compiled binary executable:

```bash
amplifyp [OPTIONS]
```

### Available Arguments

| Option                     | Short | Description                                                                               |
| :------------------------- | :---- | :---------------------------------------------------------------------------------------- |
| `--state <PATH>`           | `-f`  | Path to a YAML state file (input and optional settings) to load automatically on startup. |
| `--auto-close`             |       | Automatically quit the application after rendering completes (requires `--state`).        |
| `--screenshots`            | `-s`  | Save PNG screenshots of views on load (requires `--state`).                               |
| `--screenshots-dir <DIR>`  |       | Target directory path where saved PNG screenshots are stored (default: `./screenshots`).  |
| `--window-width <PIXELS>`  |       | Set initial application window width in pixels (default: `1280` on desktop).              |
| `--window-height <PIXELS>` |       | Set initial application window height in pixels (default: `720` on desktop).              |
| `--web`                    |       | Launch application in web browser mode rather than desktop window mode.                   |
| `--port <NUMBER>`          |       | Port number for web browser mode (default: `34521`).                                      |
| `--version`                | `-V`  | Display the AmplifyP version and git SHA, and exit.                                       |
| `--help`                   | `-h`  | Display command help message and exit.                                                    |

### Usage Examples

- **Set application window size**:

  ```bash
  python src/main.py --window-width 1280 --window-height 800
  ```

- **Launch in web browser mode**:

  ```bash
  python src/main.py --web
  ```

- **Load a pre-saved YAML state file**:

  ```bash
  python src/main.py --state saved_session.yaml
  ```

- **Automated screenshot export and auto-close**:

  ```bash
  python src/main.py --state saved_session.yaml --screenshots --screenshots-dir ./screenshots --auto-close
  ```
