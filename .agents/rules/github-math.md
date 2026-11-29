---
trigger: always_on
---

# GitHub MathJax Compatibility

When writing LaTeX math in Markdown files (including fenced `math` blocks and
inline math), only use macros supported by GitHub's MathJax renderer:

- Do not use `\operatorname` or `\operatorname*` (GitHub rejects them with
  `The following macros are not allowed: operatorname`).
- Use `\text{...}` or `\mathrm{...}` for custom operator names (for example,
  `\text{trunc}(x)` or `\text{comp}(T)`), and built-in operators such as
  `\max`, `\min`, `\arg\max`, and `\arg\min` for subscripted limits.
- Avoid other GitHub-restricted MathJax macros such as `\underset`, `\mathop`,
  `\colorbox`, and `\fcolorbox`.
