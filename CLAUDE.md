# Project guide

Project-specific instructions for agents working in this repository.

This file is written to both `CLAUDE.md` and `AGENTS.md` and kept in
lock-step. The two files exist because Claude Code and Codex CLI look for
different filenames, but they should never drift in content. Any divergence is
a bug. Update both together.

## Typography (manuscript.typ, supplement.typ, cover-letter.md)

- **Em dash: the literal character `—`, closed (no surrounding spaces).**
  Written as `word—word`, never `word — word` and never `word -- word`.
  Typst would also accept `---`, but we do not use it: this file is edited by
  agents and tooling for which `---` reads as a markdown rule or YAML
  delimiter, and `--` is already in legitimate use as the en dash in numeric
  ranges, so the shorthands are one keystroke from silent corruption.
- **En dash: `--`**, for ranges only (`2.8--5.5`, `0.7--1.5×`).
- Figures are produced only by the R/ggplot2 scripts through
  `analysis/theme_lewontin.R` (vector PDF, 180 mm, one shared Spectral clade
  palette). Do not hand-edit figure PNGs, and do not embed PNGs in the
  manuscript.
- `results/vgp500/v1/psmc/` is 359 GB of run output and is gitignored; never
  `git add -A results/`.
