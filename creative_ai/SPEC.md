# Creative AI, first experiment: positive geometry → dynamical systems

Status: draft spec, 2026-12-08. Nothing built or run yet. WM records it rests on: `ca80fd9a` (two modes of creativity), `ed58cd52` (creativity = novel + integrating), `483aa16c` (reasoning tests connections stepwise), `466fa325` (working RCD = indirect / direct relations), `f4d41335` (mathlib creativity test).

## Goal

David's direction (2026-12-08): work in differential geometry and positive geometry, and try to apply positive geometry to a broader class of dynamical systems.

The concrete research target: positive geometries (polytopes, the positive Grassmannian, amplituhedron-like regions) carry a unique *canonical form*, and recent work derives differential equations from them. The clearest case is *kinematic flow* (Arkani-Hamed, Baumann, Hillman, Joyce, Lee, Pimentel, 2023–24), where the differential equations for cosmological correlators follow from combinatorics of graph tubings. The question for the system: **which other dynamical systems are canonical-form flows of some positive geometry, and what does that buy?**

Candidate target classes, in order:
1. **Positive linear systems** (Metzler matrices; flows preserving the nonnegative orthant).
2. **Toric / mass-action dynamical systems** from chemical reaction network theory (Craciun, Dickenstein, Shiu, Sturmfels, *Toric dynamical systems*, 2009), where positivity, Birch's theorem and moment maps already link dynamics to toric geometry.
3. **Gradient and Hamiltonian flows on polytopes** (e.g. Toda / moment-map flows).

## Architecture (the DMST loop)

| Part | DMST role | Implementation |
|---|---|---|
| World model | the graph of known definitions, lemmas and their dependencies | a curated library: mathlib's manifold and convex-geometry parts, plus hand-entered statements from the positive-geometry and CRN literature, each tagged with its source |
| Directed creativity | long jumps aimed at a target, off the obvious path | an LLM gets a target statement plus concepts sampled from *distant* parts of the library graph (graph distance ≥ k) and proposes bridging definitions or lemmas |
| Exploratory creativity | no target; keep pieces that integrate | a fixed share (e.g. 10%) of proposals have no target; valid ones that raise integration enter a stepping-stone library |
| Reasoning | small verified steps toward the goal | decompose a target into sub-lemmas; check each; keep the best N partial states (N = working-memory number) |
| Integration score | usefulness = integration | ΔRCD on the library graph (working definition: indirect / direct relations, pairs 2–6 steps apart counted once) plus shortening of existing derivations |

## Verification (honest, by class)

Mathlib covers smooth manifolds, vector bundles and convex sets, but not positive geometries, canonical forms or kinematic flow. So verification is graded, and every result carries its class, never upgraded silently:

1. **Lean-checked:** the statement and proof compile against mathlib.
2. **Symbolically checked:** verified by computer algebra (SymPy or Sage), e.g. a canonical form's residues, or that a proposed differential system is satisfied.
3. **Numerically checked:** holds on random instances to stated tolerance, with the test script and seeds recorded.
4. **Unchecked conjecture.**

## Evaluation (fix before running)

- **Stage 1, rediscovery:** remove a known result from the library (e.g. the kinematic-flow equations for a small graph, or Birch's theorem for toric systems) and see whether the system recovers it. Known weakness: the LLM has read these papers, so rediscovery is contaminated. It therefore only counts as an *ablation* comparison (full system vs the same LLM without distance sampling, without the integration score, without the stepping-stone library), never as evidence of creativity by itself.
- **Stage 2, new statements:** count statements in target classes 1–3 that reach at least the symbolic class, are not found in the literature (searched and recorded), and integrate (positive ΔRCD). Report all of them, including failures.
- **Pass criterion for the DMST claim:** the full system beats every ablation on both stages, with the same compute budget, on the same targets. Otherwise the claim fails for this setup.

## Fixed before running

Library contents and version hashes; the distance threshold k; N; the exploratory share; the LLM and its settings; compute and API budget; the stage-1 held-out results; the stage-2 literature-search procedure.

## Practical

- Lean 4 and Lake are installed (`~/.elan`); the FEL Lean project (`World_Model/lean`) pins mathlib `v4.33.0-rc1` but mathlib is not downloaded yet. Its prebuilt cache needs several GB, and `/home` has about 11 GB free, so free space first or put the cache on the One Touch drive.
- No training: the LLM is used through an API.
- Results go into the DMST WM only as observations with their verification class.
