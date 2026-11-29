---
trigger: always_on
---

# GitHub MathJax Compatibility

When writing LaTeX math in Markdown files (including fenced `math` blocks and
inline math), follow GitHub's MathJax constraints and this repository's
`mdformat` formatting setup:

## Inline Math Delimiters

- Always wrap inline LaTeX math in GitHub's dollar-backtick delimiter
  `$` + backtick ... backtick + `$` (for example, `` $`Q_{\text{pair}}(u, v)`$ ``
  or `` $`\mathcal{S}_{2\text{D}}`$ ``) rather than plain `$...$`.
  - Plain `$...$` conflicts with both GitHub's underscore/italic parsing and
    `mdformat` (which escapes `_`, `\`, and `*` and line-wraps inside `$...$`).
  - Backtick-wrapped `` $`...`$ `` passes raw TeX directly to MathJax on GitHub
    whilst preventing `mdformat` from modifying the contents.
- Avoid raw `|` characters inside `` $`...`$ `` within Markdown table cells
  (GFM interprets `|` as a column separator); use `\lvert ... \rvert` instead.
- Keep Markdown headings free of math delimiters so GitHub's auto-generated
  section anchor links remain clean and stable.

## Allowed Macros

- Do not use `\operatorname` or `\operatorname*` (GitHub rejects them with
  `The following macros are not allowed: operatorname`).
- Use `\text{...}` or `\mathrm{...}` for custom operator names (for example,
  `\text{trunc}(x)` or `\text{comp}(T)`), and built-in operators such as
  `\max`, `\min`, `\arg\max`, and `\arg\min` for subscripted limits.
- Avoid other GitHub-restricted MathJax macros such as `\underset`, `\mathop`,
  `\colorbox`, and `\fcolorbox`.
