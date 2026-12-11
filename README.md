# DMST World Model (`dmst-wm`)

Math and physics world models for Dynamical Motif Systems Theory (DMST) and Relational Causal Density (RCD), part of the [Dynamical Motif Systems Institute](https://dmsinstitute.org).

## Contents

- **`DMST_WM/`** — Science and mathematics world model in WMFS format (definitions, observations, and hypotheses).
- **`Physics_WM/`** — World model tracking the RCD action and discrete gravity/matter derivations.
- **`RCD_SPEC.md`** — Working specification and derivation notes for Relational Causal Density.
- **`DERIVATION_TARGETS.md`** — Target derivations and falsification criteria.
- **`scripts/`**, **`sim/`** — Numerical simulations and verification scripts for RCD models (`rcd_v3`, `rcd_v4`, etc.).
- **`creative_ai/`** — Supporting experiments and scripts.
- **`tools/general_knowledge/`** — Helper scripts for building math, physics, and computer-science Wikipedia-cited WMFS records.

## Checking the world models

Use the reference WMFS checker from [`world-model`](https://github.com/dmsinstitute/world-model):

```bash
python3 /path/to/world-model/tools/wmfs.py check DMST_WM
python3 /path/to/world-model/tools/wmfs.py check Physics_WM
```

## Status

Work in progress. Claims in `DMST_WM/` and `Physics_WM/` carry explicit provenance and derivation status; unchecked hypotheses are reported as such by `wmfs.py check`.

Private source links are omitted from the public records.

## License

Code (`scripts/`, `sim/`, `tools/`, `creative_ai/`) is licensed under Apache-2.0 (`LICENSE`). World-model records and writing (`DMST_WM/`, `Physics_WM/`, `*.md`) are licensed under CC-BY-4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)).
