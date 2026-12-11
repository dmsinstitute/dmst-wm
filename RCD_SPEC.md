# RCD spec sheet (draft 0.37)

2026-11-12, drafted by Claude. Nothing here is adopted. Not yet in the WM. **Section 11 is the 0.2 update and supersedes sections 6 and 9 where they differ. Section 12 is the 0.3 update (matter, gauge, where the numbers come from).**

**Naming (David 2026-11-12): the D0 quantity is not called RCD.** It is **the action A** (A = ±χ, the rule picks with e^(ΔA)/Z). "RCD" is kept for the complexity measure, which section 11 proposes to derive from A at higher levels. Where section 11 says "D0 RCD" or "RCD = ±χ", read A.

Tags: **[D]** David's position. **[T]** published theorem or result. **[C]** Claude's inference or proposal. **[checked]** run in `scripts/rcd_v3/spec_checks.py` (sections 2 to 5), `scripts/rcd_v3/axiom_checks.py` (section 11) or `scripts/rcd_v3/dirac_checks.py` (section 12). "From memory" means I did not re-check the source today.

## 1. What RCD has to do [D]

1. **Selection rule:** fundamental awareness picks the next rewrite with probability e^(ΔRCD)/Z, with no temperature.
2. **Complexity:** low for pure order and for pure noise.
3. **Integration:** an object or mind is a whole whose RCD exceeds its parts'.
4. **Physics:** spacetime, GR, quantum theory and the Standard Model should follow from it.

The same definition should work at every level (D0, D1, D2 and up).

## 2. Three results that fix what RCD is

### 2.1 The rule defines a statistical ensemble, and RCD is half its action [C, checked]

Assume every rewrite has a reverse rewrite (merge and diverge as each other's reverse). Then for *any* RCD:

- If rewrites fire at rate e^(ΔRCD), the long-run probability of network C is exactly proportional to **e^(2·RCD(C))**.
- In the per-step form (pick one rewrite with probability e^(ΔRCD)/Z), it is proportional to e^(RCD(C)) × Σ e^(RCD(C')) over the networks C' one rewrite away. That is the same thing up to a local factor.
- Verified to machine precision on all 64 networks of 4 points.

So **RCD = −S/2**, where S is the Euclidean action (in units of ħ) of whatever the network represents. "No temperature" then means RCD is measured in units of ħ, which is a unit and not a free parameter. Deriving known physics means: 2·RCD must become minus the Euclidean action of gravity plus the Standard Model at large scales.

Condition: Σ e^(2·RCD) over networks of a given size must be finite. If not, the process runs away (see 2.3).

### 2.2 The rule is also a quantum theory [T for the general mapping: Castelnovo et al. 2005; C for applying it here; checked]

The same process is equivalent to a Hamiltonian H = sum over rewrite pairs of a projector. Every off-diagonal entry is −1. Its lowest state has energy 0 and amplitude **ψ₀(C) = e^(RCD(C))**, so |ψ₀|² is the long-run distribution in 2.1.

- **RCD is the logarithm of the vacuum amplitude.** Born probabilities for networks come out exactly. In equilibrium this gives no Born-rule deviation for integrated systems. A deviation would need irreversible rewrites or a process out of equilibrium.
- **Reflection positivity along the rewrite sequence is automatic** in the rate form (every second step in the per-step form). The optional constraint `feca7dec7532` then holds along rewrite time with nothing extra to prove.
- **Risk: H has no sign problem.** In 2+1 dimensions, chiral phases provably cannot have such a Hamiltonian [T: Golan, Smith, Ringel 2020]. The Standard Model is chiral, and its Euclidean weight is not positive. No theorem covers 3+1 dimensions [C], but this is the main risk of the positive-weights route.

### 2.3 Local and additive means "weighted motif counts", and unrestricted counts collapse [T + C, checked]

If a rewrite changes RCD only through relations near it [D: "must be local"] and RCD adds over unrelated parts, then RCD = Σ w_m × (number of motifs of type m), for small motifs m.

With unrestricted rewrites, e^(2·RCD) is then an **exponential random graph model**, a well-studied family. Known results:

- Plain subgraph counts are "degenerate": the ensemble collapses onto near-empty, near-complete or bipartite-like graphs [T: Chatterjee and Diaconis 2013].
- Weights that **alternate in sign and decay** with motif order avoid this [T: Snijders et al. 2006; a 2013 sparse-graph analysis says the signs must alternate].

The same collapse appears in every count form tested so far:

| Form | Structure that runs away |
|---|---|
| v1, v2 | hub with bare leaves; two linked hubs |
| Clique counts with Regge weights | complete 3-part graph: 838 per point at 60 points, 3351 at 120 |
| Interval counts with Benincasa-Dowker weights | one hub (bow tie): 572 per point at 256 points, growing with size |

Two lessons. Weights should alternate and decay. And the models that actually produce geometry (dynamical triangulations) do it by **restricting which rewrites are allowed**, not by tuning the weights. So the definitions of merge and diverge matter as much as the RCD formula.

## 3. Requirements

| # | Requirement | Source | Status |
|---|---|---|---|
| R1 | Depends only on pure relations, not on labels | D | fixed |
| R2 | Adds over unrelated parts | D | fixed |
| R3 | Local: a rewrite changes RCD only through nearby relations | D | fixed; forces the count form (2.3) |
| R4 | Every rewrite has a reverse | D (2026-11-12) | needed for 2.1 and 2.2; current merge/diverge can't create relations (PRIORITIES item 2) |
| R5 | No runaway: Σ e^(2·RCD) finite at each size | C | fails for v1, v2 and both physics count forms on unrestricted networks |
| R6 | Weights alternate in sign with motif order, and decay | T | which weights is open |
| R7 | Pure order and pure noise score low; complete graph scores 0 or less | D | met by several forms (section 5) |
| R8 | Rock: whole barely above parts. Brain: far above | D | open |
| R9 | Hubs may score high | D | allowed, not required |
| R10 | 2·RCD becomes −(curvature + cosmological term) at large scale | physics | if a 4D geometric phase exists, these are the only possible leading local terms (Lovelock), so GR's form is not a strong constraint on the weights |
| R11 | A 4D spacetime-like phase exists at the chosen weights | physics | the hard one. Shown numerically only for causal dynamical triangulations (CDT) |
| R12 | Reflection positivity along physical time | D, optional | automatic along rewrite time (2.2); along a time direction inside the network it needs layering, shown for CDT |
| R13 | Lorentz invariance at large scale | physics | depends on the reading (section 4) |
| R14 | Same definition at every level | D | open |
| R15 | Gauge fields and matter | physics | counts alone can't carry them (section 7) |

## 4. First decision: what the network is

2.1 and 2.2 hold in all three readings. They differ in what "the sequence of distinctions" means.

| Reading | The network is | The rewrite sequence is | RCD must equal | What is known | Cost |
|---|---|---|---|---|---|
| **P: sampled history** | a whole 4D history | how awareness generates the history; physical time is a direction inside the network | −½ × the 4D Euclidean action. Can be strictly local | The only route with working examples: lattice Yang-Mills (including the 2026 existence proof) and CDT's 4D de Sitter phase | "The sequence of distinctions is time" must change |
| **S: evolving space** | space at one moment | physical time | log of the vacuum amplitude = −½ × a 3D action | Hořava's "detailed balance" gravity is this construction (from memory) | A local RCD gives non-relativistic scaling. A relativistic vacuum needs RCD with long-range, power-law terms. Hořava gravity has known problems |
| **H: growth** | spacetime as a growing order | physical time (births) | the growth weight | Growth that ignores labels and spectators can depend only on a newborn's total and direct ancestors [T: Rideout and Sorkin 2000, from memory]. Limits of such models are always semiorders, which are essentially one-dimensional [T: Brightwell and Georgiou 2010] | Must give up one of those two conditions. No positive result exists |

**Recommendation [C]: P.** It is the only reading where positive weights are known to produce both 4D spacetime and gauge fields, and it allows R3 as written.

## 5. Candidate forms and how they scored [checked, except rows 1-2 from earlier threads]

| Form | What it counts | Result |
|---|---|---|
| David's current (1/L², cutoff 6) | paths between unlinked pairs | dense random scores highest; every added link raises it |
| v1, v2 | indirect pairs at shortest distance, v2 weighted by specificity | pass order, noise, rock vs brain; hub runaway under growth |
| Compression: a·direct + b·indirect, a<0<b | direct and implied relations | this is exactly the Rideout-Sorkin percolation growth weight; the chain (pure order) is its maximum; grows one-dimensional |
| Interval counts, 4D Benincasa-Dowker weights: N − N₁ + 9N₂ − 16N₃ + 8N₄ | related pairs by number of points between | per point: chain 1.0, no relations 1.0, lattice 4⁴ −54, layered random −31, flat 4D sprinkle −0.4 ± 0.7, one hub +572. Gives curvature by construction. Unbounded with positive weights |
| Clique counts, 4D Regge weights: 2π·triangles − 13.18·(5-cliques) | cliques by size | per point: empty, ring, lattice, tree, star 0; random 1.3; modular 7.2; small-world 14; complete −1.2 million; complete 3-part unbounded |

Notes:
- The 2D weights applied to a 4D sprinkle give −7.2 per point, against 0.1 on a 2D sprinkle. Dimension is built into interval weights.
- The Regge form passes order, noise and rock vs brain as is. It fails R5, gives hubs 0, and ranks a near-regular small-world ring above the modular graph.

## 6. Proposed form (v3) [C]

Start from the one count form known to give 4D spacetime with positive weights, then try to remove what it puts in by hand.

**Structure.** Points and symmetric relations. Each point has a layer (its birth step). Relations join points in the same or adjacent layers. Motifs are cliques.

**Rewrites.** The layered Pachner moves: a small set of local replacements, each with a reverse, that keep the gluing rule (every 4-clique face belongs to exactly two 5-cliques). They create and remove points and relations, and any two valid networks are connected by them [T: Pachner]. This would be the D0 definition of merge and diverge.

**Formula.**

RCD = ½ [ (κ₀ + 6Δ)·points − κ₄·(5-cliques) − Δ·(2·N₄₁ + N₃₂) ]

N₄₁ and N₃₂ count 5-cliques split 4+1 and 3+2 across two layers. By counting identities this equals a·triangles − b·(5-cliques), the Regge form in section 5.

**What it inherits [T: CDT].** Positive weights. A reflection-positive transfer matrix. A 4D de Sitter-like phase at weights of order 1 (for example κ₀ = 2.2, Δ = 0.6). Each rewrite changes RCD by a bounded amount, so the rule is well-posed with no temperature.

**What it puts in by hand.** Dimension 4, the gluing rule, the layering, and three free weights (they set Newton's constant, the time/space asymmetry and the cosmological constant).

**What would be David's own result.** Showing that one RCD principle forces those inputs. Tests 3 and 4 below start on that.

## 7. What each piece of known physics needs

- **GR:** comes with any 4D geometric phase (R10). The weight ratios are Newton's constant and the cosmological constant.
- **Quantum theory:** from 2.2, or from reflection positivity along the layer direction.
- **Gauge fields:** unlabeled counts cannot carry them. Either each relation carries a symmetry element, with RCD_gauge = (β/2)·Σ over small loops of the agreement around the loop (Wilson's form, which is what the Yang-Mills proof uses), or gauge fields emerge from motif structure (string-nets, from memory). No derivation from unlabeled relations is known.
- **Fermions and chirality:** see the risk in 2.2. This is the place the positive-weights option is most likely to fail.
- **Dimension:** an input in every known approach. Two candidate selectors, both from memory: 4 is the largest dimension where curvature and the cosmological term are the only local terms (Lovelock); and a two-way distinction with complex amplitudes has a 3D state space (von Weizsäcker; Müller and Masanes).
- **Constants:** the weights are the constants of nature. The uniqueness claim needs them fixed by a fixed point, which is open in CDT.

## 8. Tests, in order

0. **Done:** `scripts/rcd_v3/spec_checks.py` (2.1, 2.2, section 5).
1. **Decide** the reading and the rewrite set (section 9).
2. **2D warm-up.** Layered moves in 2D with RCD = ½(κ₀·points − λ·triangles). Exact answers are known (Ambjørn and Loll, from memory), so this validates the engine on a laptop.
3. **First new experiment.** Allow one forbidden rewrite (a gluing that breaks the rule) at a penalty weight. Find whether the geometric phase survives, and at what penalty. This tests whether the restrictions can come from RCD itself.
4. **Search for an unrestricted form that doesn't collapse.** Alternating, geometrically decaying weights on shared-partner counts for unlinked pairs (the closest published statistic to David's "indirect relations"). Pass: suite ordering kept and no runaway under growth.
5. **If reading H is kept:** growth runs with the interval form and v2. Record the prediction first (collapse to a hub or to one dimension). Measure dimension and interval counts against sprinklings.
6. **Labels,** then fermions.

## 9. Open decisions for David

Answered 2026-11-12: decision 1 is **P** (the network can be a whole 4D history), and unlimited relations per point is fine. The current list is in 11.7.

1. Reading P, S or H?
2. Restricted rewrites (Pachner-type) as the D0 definition of merge and diverge?
3. The rule uses the change in *total* RCD; the density (÷ points + relations) is only for comparing regions. Agreed?
4. May a relation carry a symmetry element?
5. Keep strictly positive weights, given the chirality risk?
6. Is dimension an input, or must it be derived?
7. One RCD for all levels, or the physics form at D0 and a complexity form above it?

## 9a. Round 2: independent chains, fermions, dimension (2026-11-12) [C unless tagged]

Written alongside section 11 by a different thread; read 11 first. This section is consistent with 11.2 (overlap additivity) only if independent chains are part of the state, as below.

**"Credit independent chains" = matter.** Count independent chains as spanning trees τ(G). By Kirchhoff's theorem, τ = det of the graph Laplacian, the partition function of a free fermion on the network. Summing over trees makes the weight non-local, which breaks 11.2. Keeping the tree in the state (network plus one spanning tree, each scored by local counts) keeps 11.2, and summing over trees gives back τ. So the open question "credit independent chains?" (raised by Claude in the v1/v2 work, not by David) becomes "do networks carry spanning-tree decorations?", and those decorations are the simplest matter. [checked, `scripts/rcd_v4/trees_check.py`] Per point, log τ depends almost only on the number of relations: 6-regular lattice 1.67, random 6-regular 1.68, modular 1.93, random with the same counts 1.95; trees, stars and hubs 0. So it does not separate order from noise, consistent with 11.4: complexity is not the D0 quantity.

**Why this matters for 11.6 item 2 (the two numbers a and Δ).** Tree decorations change which phases exist without tuning curvature weights:
- In 2D, triangulations decorated with a spanning tree are a different universality class from undecorated ones [T: c = −2 Liouville gravity].
- In 3D, triangulations decorated with a pair of spanning trees have a new phase between crumpled and branched polymer, with hints of a continuous transition [T: Budd and Németh 2025]. **Corrected in 29.2: the plain tree-pair weight keeps the old two phases; the new phase needs two extra couplings.**
- In 4D Euclidean dynamical triangulations, the vertex "measure term" (which log τ resembles at leading order) is the extra coupling along which the Hausdorff dimension approaches 4 [T: Asaduzzaman and Catterall 2022, 4.06 ± 0.64], though not at zero curvature weight.

So the test to add to 11.8: run the equal-weight rule (χ only) with spanning-tree decorations, 2D first, then 4D, and see whether matter replaces a and Δ.

**Fermions.** Kähler-Dirac fermions live directly on simplicial networks, with no frame fields [T: Catterall, Laiho, Unmuth-Yockey 2018]. Their anomaly requires fermions in sets of 8 Dirac = 16 Majorana [T]. One Standard Model generation with a right-handed neutrino is 16 Weyl fermions; that this is the same 16 is Claude's inference. The known route from such fermions to a chiral theory is symmetric mass generation, and some of those lattice models have positive weights (Ayyar and Chandrasekharan, from memory). This is the best-known way past the chirality risk in 2.2.

**Candidate reading for 4 (11.6 item 1).** The uniform spanning forest on the d-dimensional lattice is one connected tree exactly when d ≤ 4 [T: Pemantle 1991; equivalently, two random walks meet infinitely often only up to d = 4]. Conjecture: if integration (the whole is held together by independent chains at every scale) is required, dimension is at most 4; entropy pushes dimension up (the crumpled phase), so 4 is the marginal point. This would get 4 from the definition of integration. Untested on dynamical networks.

## 10. Corrections to what Claude said earlier in the thread

- "A fixed 6-step cutoff would break relativity" was wrong as stated. Anything built only from the order is Lorentz invariant, and the Benincasa-Dowker action itself stops at 3 points between. What relativity rules out is a bounded number of relations per point, and only in readings S and H.
- "GR forces the Benincasa-Dowker weights" holds only for interval counts. For clique counts the weights are 2π and 10·arccos(1/4). See R10.
- "Locality conflicts with the GR constraint" holds in readings S and H, not in P.

## Sources

- Castelnovo, Chamon, Mudry, Pujol, stochastic matrix form: https://arxiv.org/abs/cond-mat/0502068
- Golan, Smith, Ringel, intrinsic sign problem: https://arxiv.org/pdf/2005.05566
- Chatterjee and Diaconis, exponential random graph models: https://arxiv.org/pdf/1102.2650
- Sparse-graph degeneracy and alternating signs: https://arxiv.org/pdf/1310.4160.pdf
- Brightwell and Georgiou, continuum limits of sequential growth: https://researchonline.lse.ac.uk/id/eprint/27619
- CDT review (action, phases): https://arxiv.org/pdf/1905.08669
- CDT transfer matrix (κ₀ = 2.2, Δ = 0.6): https://arxiv.org/pdf/1403.5940
- CDT reflection positivity statement: https://arxiv.org/pdf/2408.07808v2
- Generalized causal set operators: https://ar5iv.arxiv.org/html/1403.1622
- Pemantle / uniform spanning forest: https://arxiv.org/pdf/math/0107140
- Euclidean dynamical triangulations revisited (measure term): https://arxiv.org/abs/2207.12642
- Kähler-Dirac fermions on dynamical triangulations: https://arxiv.org/pdf/1810.10626
- Kähler-Dirac anomaly: https://ar5iv.labs.arxiv.org/html/1806.07845
- Self-assembly of geometric space from random graphs: https://arxiv.org/pdf/1901.09870
- Tree-decorated triangulations in 3D: https://arxiv.org/abs/2507.01604

## 11. Update 0.2: what the axioms force

Target: show that RCD is the only measure with (1) invariance, (2) recursion, (3) additivity over unrelated parts and (4) a natural unit.

### 11.1 The four axioms alone leave infinitely many forms [T, elementary]

A measure is invariant and adds over unrelated parts **if and only if** it is

RCD = Σ over connected motifs m of w_m × (number of copies of m in the network),

and the weights w_m are then unique. Any weights work.

- *Proof.* A connected motif lies inside one part, so its count adds over unrelated parts. Conversely, fix the weights one motif at a time, smallest first, so that the sum agrees with RCD on every connected network (a network contains exactly one copy of itself). The difference then adds over unrelated parts and is zero on connected networks, so it is zero everywhere.
- So the count of relations, of triangles, of 2-step paths, v1, and David's path count all satisfy (1) and (3). "Count every level" and "one distinction = 1" do not say how the levels combine, so (2) and (4) as stated do not pick the weights. **The target theorem is false as stated.** It needs one more condition.

### 11.2 One more condition forces the form [T + C, checked]

**Step 1: overlap additivity.** Strengthen (3) from unrelated parts to overlapping parts: if no relation joins a point only in part A to a point only in part B, then RCD(whole) = RCD(A) + RCD(B) − RCD(shared part). In words: shared structure counts once. An action built from simplex counts has this property, as any integral does.

- **Equivalent statement:** what an entity adds to RCD depends only on the entities it is directly related to and the relations among them. So this is locality at one step. It is the assumption that cuts against "RCD has to do with indirect relations": under it, indirect relations matter only through the alternating sum below.

Then only fully linked sets carry weight:

RCD = Σ_k c_k × f_k, where f_k = number of fully linked sets of k+1 points (points, relations, triangles, 4-cliques, ...).

- *Proof.* A network that is not fully linked has two unrelated points x and y. Take A = everything but y and B = everything but x. The condition gives RCD(G) = RCD(G−x) + RCD(G−y) − RCD(G−x−y). Repeating this, RCD is fixed by its values on fully linked networks of each size. Clique counts satisfy the condition, and a sum Σ c_k f_k can match any such values, so these sums are all the solutions.
- Checked: χ below satisfies overlap additivity in 300 of 300 random cases; the 2-step path count fails in 214 of 300.

**Step 2: the weights.** Three separate conditions each give the same answer, c_k = (−1)^k × c_0:

| Route | Condition | Source |
|---|---|---|
| A | A fully linked set of any size scores the same as one point. This is David's "a fully linked graph scores 0", read as "nothing beyond one point". It is also what merge does to such a set. | D; solved exactly for sizes 1 to 8 |
| B | Recursion: make every fully linked set a point, relate two of them when one contains the other, and score again. The score must not change. | C; the map on the counts has eigenvalues 1, 2, 6, 24, ..., so exactly one weighting survives [T: arXiv 1202.0663] |
| C | In place of step 1: RCD is a sum over points of a function of each point's immediate (one-step) surroundings, and any network with one point related to everything scores the same. | T: Forman 2000; Levitt 1992 for the version with "unchanged by deformation" |

**Result.** With the unit c_0 = 1:

**RCD = ±χ, where χ = points − relations + triangles − 4-cliques + 5-cliques − ...**

χ is the Euler characteristic of the network's fully linked sets. There is no free weight. The axioms do not fix the overall sign.

Two facts about it [checked]:
- **Drawing a relation between u and v changes χ by χ(what u and v already share) − 1.** Sharing nothing gives −1. Sharing one point, or a fully linked set, gives 0. Sharing k mutually unrelated points gives k − 1.
- **Link to David's RC.** χ = (separate pieces) − (independent loops) + (enclosed cavities) − ... An independent loop is an indirect relation that fully linked sets do not account for. RC counts every path between unlinked pairs; χ counts each independent one once. So the alternating signs are what removing the double counting looks like.

### 11.3 What this form does

**On unrestricted networks it cannot work, for any weights [T + checked].** For any RCD = Σ c_k f_k run on all networks of N points there are only two kinds of outcome:
- **Noise,** if only points and relations carry weight. The result is a random network at some density.
- **Dense layers** (multi-part networks), if triangles or anything larger carry weight. A k-clique count grows as N^k, against N² for the log of the number of networks, so the largest cliques decide. If their weight is negative they are avoided, and almost every network without (k+1)-cliques is k-part [T: Kolaitis, Prömel, Rothschild 1987]. This is the graph version of the Kleitman-Rothschild entropy problem. If it is positive the rule runs away onto complete multi-part networks.

For χ itself: complete k-part networks with 5 points per part have χ = 1 − (−4)^k, which is −16.8 million at 60 points. Run on 24 points from no relations, +χ ends as a complete 3-part network (sizes 9, 8, 7) and −χ as a dense 2-layer network. This explains the table in 2.3: the collapse was never a matter of bad weights. **With positive weights, R5 can only be met by restricting which networks are allowed.** For motif counts that are not clique counts this is the usual behaviour [T: Chatterjee and Diaconis] and what every form tested did, but it is not proven in general.

**On 4D networks that obey the gluing rule it is GR's action, forced [T, checked].** If every 4-clique lies in exactly two 5-cliques (and the surroundings of every smaller set are sphere-like), every clique count is fixed by three numbers: points, 5-cliques and χ. Checked on six networks, including published counts for CP² and K3. So on such networks

2·RCD = a·points − b·(5-cliques) + c·χ, and nothing else is possible.

These are the curvature term, the cosmological term and the topological term. With layers there is one more independent count (5-cliques split 4+1 or 3+2), which gives exactly the v3 formula in section 6. **So v3's formula is not a choice. It is the only overlap-additive measure on that kind of network.** What is put in by hand is the kind of network and the numbers a, b and Δ.

**The exact axioms give the topological term only.** Route A, B or C sets a = b = Δ = 0. χ does not change under any rewrite that keeps the gluing rule, so the rule becomes "every allowed rewrite is equally likely", and all the physics is in which rewrites are allowed.
- In 2D this is enough, because in 2D the curvature term *is* χ (Gauss-Bonnet). Equal weights on layered 2D triangulations give the solved 2D CDT model with dimension 2 [T: Ambjørn and Loll 1998, from memory]. Without layers they give the Brownian map, dimension 4 [T: Le Gall; Miermont 2013, from memory].
- In 4D it is not. Equal weights without layers give the crumpled phase [T, from memory]. With layers, the de Sitter phase needs Δ above about 0.35 at κ₀ = 2.2 [T: CDT review, checked today], and the published phase diagram has no de Sitter phase at Δ = 0 for any κ₀ [from memory].
- So **a and Δ measure how far RCD departs from "a fully linked set scores the same as one point"**. b only decides whether the history grows or shrinks; at a given size the shapes depend on a and Δ alone. That leaves two numbers (a and Δ), or one without layers.

**Histories given as orders (causal-set style) [checked].** Use chains in place of cliques. At 240 points: chain 1; flat 2D sprinkle about 100 (range −101 to 416); flat 4D sprinkle about 350; 2 random layers −7,000; 3 layers (Kleitman-Rothschild) +97,000; 4 layers −1.3 million; against ln(number of orders) ≈ 10,000. Either sign runs away onto layers. So this kinematics needs restricting too, and no restriction is known there that gives 4D.

### 11.4 Consequences for the requirements

- **R2** becomes overlap additivity, if David accepts step 1.
- **R6:** the signs alternate, forced. They do not decay.
- **R7 and R8 cannot be met by the D0 form [C].** A weighted clique count has a nonzero average on random networks unless every weight is zero, so it is not low on noise. And 2.1 already makes RCD minus half the action, which is not a complexity measure. So "complexity = RCD", integration, and rock vs brain have to be a second, derived quantity, or step 1 is rejected and then nothing is forced (11.1). One function does not do both jobs.
- **R14:** if fundamental histories have weight e^(2·RCD), a coarse description X has weight Σ of e^(2·RCD) over the histories it covers. So the rule holds at every coarser level with RCD_eff(X) = ½ ln of that sum. Higher-level RCD is then computed, not defined. With χ alone it is half the log of the number of histories, which fits David's "higher RCD means a larger future state space".
- **Old decision 7** (one RCD for all levels?) is answered by the two points above.

### 11.5 Proposed D0 definitions of merge and diverge [C]

- **Merge:** two related entities become one whose relations are the union of theirs (edge contraction).
- **Diverge:** one entity becomes two related entities; each of its relations goes to one half or to both (vertex split).
- They are each other's reverse (R4).
- **Universality holds:** every connected network on n points comes from one on n−1 points by one diverge, because contracting any relation of a connected network leaves a connected network. So everything connected is reachable from a single entity. This fixes PRIORITIES item 2.
- David's current diverge (both halves keep everything, no relation between them) is the special case that cannot build chains.
- The gluing rule is then a restriction on which merges and diverges are allowed. χ is unchanged by all of those.

### 11.6 What is still open

1. **The kind of network.** Why the gluing rule, why layers, why 5-cliques at the top (dimension 4). In DMST terms: a boundary has exactly two sides; every chain between two points has the same number of steps; and no reading yet for 4. All three are inputs in every known approach.
2. **Two numbers,** a and Δ. A fixed point of coarse-graining is the only known way to get them without choosing, and it is open in CDT.
3. **Gauge fields, fermions, chirality:** unchanged from section 7.

### 11.7 Decisions for David (replaces section 9)

1. Accept overlap additivity ("shared structure counts once", equivalently "what an entity adds depends only on what it is directly related to")? Yes forces the form in 11.2. No leaves the infinite family in 11.1. **David 2026-11-12: Yes.**
2. If yes: accept that the D0 RCD is an action and not the complexity measure, with complexity and integration derived at higher levels? **David 2026-11-12: "Action is good."** Accepted.
3. Merge and diverge as in 11.5, restricted to the ones that keep the gluing rule? **David 2026-11-12: undecided; the meaning has shifted from his original idea of RCD.** Also: "action was the goal anyway for a physics derivation."
4. Still open from section 9: may a relation carry a symmetry element; keep strictly positive weights given the chirality risk; is dimension an input.

### 11.8a Result of test 1 (2026-11-12) [checked, `scripts/rcd_v3/run_2d.py`]

Equal weights over allowed rewrites (the forced action in 2D), up to 14,400 points. Dimension from mean distance ~ V^(1/d) and from the plateau of S(r):

| Network | Mean-distance fit | S(r) plateau | Known value |
|---|---|---|---|
| No layers (sphere, flips) | 3.49 | 3.2, rising with size | 4 (finite-size estimates at these sizes are typically about 3.5) |
| Layers, rings = layers = √V | 2.16 | 2.3 | 2 |
| Layers, twice as many layers | 2.01 | 2.2 to 2.4 | 2 |

Passes: the engine gives two different geometries, and the layered one is 2-dimensional. The layered mean-distance fit is partly fixed by holding layers ∝ √V; the S(r) plateau is not.

Tree-decorated case (9a), sphere networks weighted by their number of spanning trees, 225 to 900 points, against the same sizes without trees: mean-distance fit 2.61 with trees vs 3.29 without; S(r) peaks later and lower with trees. Known: 3.56 vs 4. Direction matches (matter lowers the dimension); sizes are too small for the values. This is the direction 4D needs, since the 4D equal-weight phase is crumpled (dimension too high).

Prior evidence against "matter replaces the two numbers" (checked 2026-11-12): in 3D, tree-decorated triangulations reach the new triple-tree phase only at tuned negative couplings, and its geometries look planar, not 3D (Budd and Németh 2025). In 4D, adding U(1) gauge fields gave a "crinkled" phase with Hausdorff dimension about 4 but spectral dimension about 1.7, no continuous transition, and it is widely judged a lattice artifact (around 1999 to 2001). A 4D tree run is not scheduled: high cost, low odds.

### 11.8 Next tests

1. 2D engine with 11.5's merge and diverge and equal weights; check dimension 2 with layers and 4 without. This is the first full run of the rule.
2. Old test 3: replace the ban on forbidden gluings by a penalty and find where the geometric phase is lost.
3. 4D with layers at (a, Δ) from the CDT literature, then scan toward a = Δ = 0 to see how far the forced form is from the working one.

### Sources added in 0.2

- Forman, Euler characteristic as the unique locally determined invariant constant on cones: Discrete Comput. Geom. 23 (2000) 485-488
- Levitt, unique locally determined homotopy invariant: https://link.springer.com/doi/10.1007/BF02187824
- Subdivision and Stirling numbers: https://arxiv.org/pdf/1202.0663
- Locally determined functions that are linear in the counts: https://arxiv.org/pdf/1408.2351
- Kolaitis, Prömel, Rothschild: https://www.ams.org/tran/1987-303-02/S0002-9947-1987-0902790-6/
- CDT phases, Δ ≈ 0.35 at κ₀ = 2.2: https://arxiv.org/pdf/1905.08669

## 12. Update 0.3 (2026-11-13): restrictions that give one class for all the standard actions

Proposal by Claude, nothing adopted. Checks: `scripts/rcd_v3/dirac_checks.py`. "A" is the bottom-level action (11's ±χ). Summary: every standard action comes from one object, the network's own incidence operator D, and the only numbers left are whole numbers.

### 12.1 What the exact axioms select [T + C]

On a 4D gluing-rule network, overlap additivity allows three terms: points, 5-cliques, χ. These are volume, curvature and the topological term, the discrete form of Lovelock's theorem (the only local gravity actions with second-order equations in 4D) [T, from memory: Lovelock 1971; Hadwiger's theorem with Lipschitz-Killing curvatures]. Their weights scale with the lattice length ℓ as Λℓ⁴, ℓ²/G and a pure number. The unit axiom ("one distinction = 1", no free number) keeps the only scale-free one, χ. So the exact axioms select the scale-free part of the action, and a and b carry a scale. They have to be produced by something, not set.

### 12.2 Restrictions and what each forces

| # | Restriction | Forces | Status |
|---|---|---|---|
| R1 | **Kind of network by recursion:** the neighbours of any entity form a network of the same kind, one dimension down. Base: one distinction (two unrelated points). | The gluing rule, for some dimension d (Knill's d-graphs). | [C]; definition is [T] |
| R2 | **Every clique is an entity and carries a state** (a number), whose sign flips under an odd relabeling of its points. | The only relabeling-invariant coupling between neighbouring levels is "is a face of" with its sign: the map d. D = d + d*. | [checked]: 1 free constant per level |
| R3 | **The state's action is one-step, invariant, with no number:** ⟨ψ, Dψ⟩. | A Kähler-Dirac field. In flat 4D it is 4 Dirac fermions, 16 components per point [T, from memory: Becher-Joos 1982]. The sign rule in R2 is the exchange sign of fermions. | [T] |
| R4 | **Relations may carry a symmetry element, and invariance holds at each point separately.** | Only products around loops count; the smallest loop is the triangle. The spectrum of D contains the triangle sum, which is the Wilson action, which becomes Yang-Mills [T: Wilson 1974]. | [checked] |
| R5 | **Level independence:** the network's effective action is the sum over the states it carries (11.2's rule). | Weight of a network = det(D)^n for n fields. This produces a·points − b·5-cliques with computed a, b (Sakharov's induced gravity, 1967), and induces the R4 term. | [checked] for a, b; [T] in the continuum |
| R6 | **Level independence of the R4 term.** Its strength changes by s^(d−4) when zooming out by s. | d = 4 is the only dimension where the symmetry-element term has no scale. | [T], classical |
| R7 | **The weight must be well defined on every allowed network** (no anomaly). | Kähler-Dirac fields come in pairs, giving 16 Majorana fermions in flat 4D (Butt, Catterall et al. 2021). One Standard Model generation with a right-handed neutrino is 16 Weyl fermions; the link is an inference. | [T] + [C] |

Layers: the weak form of "the sequence of distinctions is time" (every point has a moment; relations exist only within a moment or between neighbouring moments) is exactly the layer rule. [C]

### 12.3 The class

**A[network, U, ψ] = θ·χ + Σ over n fields of ⟨ψ, D_U ψ⟩**

D_U is D with the symmetry elements U on relations. Summing over ψ: P(network, U) ∝ e^(2θχ) · det(D_U)^n.

- χ is the level-signed part of D's spectrum: Σ_k (−1)^k Tr f(L_k) = f(0)·χ for every f, L = D² [T: Knill 2013; checked to 1e-13]. It is also the index of D, and the anomaly of the field in R3 is proportional to it. So 11's forced action and this section's fields are the same object.
- The unsigned part carries the shape. Any additive function of D's spectrum is Tr f(D) (elementary), and on a 4D space with internal symmetry Tr f(D) is known to give gravity + Yang-Mills + Higgs terms (Chamseddine-Connes 1996, from memory). f = ln is what R5 gives (Andrianov-Lizzi 2010: the bosonic spectral action is induced by the fermion action).
- Numbers left: n (whole), the symmetry group, θ. No a, b.

### 12.4 Computed [checked]

- Level-signed sum = χ on 20 random networks, 4 functions: error 1e-13.
- R2: invariant maps from k-clique to (k+1)-clique states on 6 points: exactly 1 with sign. Without sign 2 to 3, and 1 if also local.
- R4: SU(2) elements on relations: spectrum unchanged under a separate relabeling at every point (5e-15); Tr L³ = network part − 6·Σ_triangles Re tr(loop product) (2e-12).
- R5 on 4D sphere networks (180 to 856 5-cliques, 4.8 to 13.6 5-cliques per point): ln(weight of one field) = **5.37·points + 5.17·5-cliques + 10.5**, R² = 0.99998. So one field acts like a = 5.4 (5.4 to 5.6 across shapes), plus a small shape-dependent remainder. A real (half) field gives 2.7.
- The level-signed version of the same weight equals ln(points) − ln(5-cliques) exactly (2e-12): no shape information. Same pattern as χ: signed = topological, unsigned = dynamics.
- For comparison [from memory, not re-checked]: unlayered 4D networks change from crumpled to branched near a ≈ 2.6; layered ones have the de Sitter phase for a between about 2 and 4.5 at Δ > 0. So fields give the right sign and size in whole-number steps. They do not produce Δ at this level, and n = 1 probably overshoots without it.
- 9a's spanning trees are the level-0 part of this weight.

### 12.5 Not derived

1. Whether a 4D spacetime phase exists at the induced values. Decisive, untested. 11.8a's prior evidence (crinkled phase) still stands against the unlayered case.
2. Δ (time/space asymmetry).
3. The symmetry group, three generations, the Higgs. Lead only: the R3 field has 16 = 4×4 components, and Pati-Salam (which contains the Standard Model) is built on the same 16.
4. Chirality: the R3 field is not chiral. The known route is symmetric mass generation, unproven for this case (2.2's risk is unchanged).
5. R1 does not fix d; R6 does, but only if R4 is accepted.

### 12.6 Decisions for David

**David 2026-11-13: all four accepted for now.** "Still minimal. They can be optimized away later maybe." So R1 to R7 and the layer rule are working assumptions, each a candidate for later removal or derivation.

1. R1: is "the neighbours of any entity form a network of the same kind, one dimension down" acceptable as the kind of network?
2. R2/R3: do entities at every level carry a state with a sign?
3. R4: may relations carry a symmetry element? (old section 9 item 4)
4. Layers as the weak form of "the sequence is time"?

### 12.7 Next tests

1. Fit the shape-dependent remainder of the field weight to local counts (relations per point, triangles per relation). If it fits, a 4D run needs no determinants. **Run 2026-11-13 [checked]:** the remainder after the straight-line fit has rms 6.7; adding three local sums (ln of relations per point, triangles per relation, 4-cliques per triangle) brings it to 1.6. Preliminary: 20 networks, 6 fitted numbers. Repeat with more and larger networks before relying on it.
2. Layered 4D engine at bare a = Δ = 0 with n fields. The decisive test, and the large build.
3. Cheaper first: 2D layered and unlayered with fields on every level, to check the engine against the known c = −4 values.

### 12.8 Result of test 2 (2026-11-13): layered 4D with fields, bare a = Δ = 0 [checked, small sizes]

Engine `scripts/rcd_v3/cdt4.py` (exact field weight det(L1)·det(L3) tracked through every rewrite; proposal ratios checked by brute force; tracked ln W error 1e-9; 0 numerical failures). Drivers `cdt4_drv.py`, `cdt4_ana.py`, `cdt4_levels.py`. 8 moments, 800 5-cliques, about 2,400 sweeps per field run (4,700 for n = 2); one run at 1,600 with only 280 sweeps.

| Run | N0/N4 | N4/N41 | neighbouring-moment correlation |
|---|---|---|---|
| n = 1 field | 0.171 | 1.17 | −0.12 |
| n = 1, started in the de Sitter-phase network | 0.172 | 1.15 | −0.29 |
| n = 1 at 1,600 | 0.164 | 1.07 | −0.27 |
| n = 2 | 0.184 | 1.11 | −0.40 |
| no field, a = 5.37, Δ = −0.113 (fit of one field) | 0.175 | 1.14 | −0.26 |
| no field, a = 5.0, Δ = 0.6 (known phase A) | 0.178 | 1.17 | −0.17 |
| n = ½ | 0.122 | 1.79 | +0.22 |
| n = ½, started in the de Sitter-phase network | 0.119 | 1.84 | +0.19 |
| no field, a = 2.69, Δ = −0.057 (fit of half a field) | 0.123 | 1.78 | +0.13 |
| no field, a = 2.2, Δ = 0.6 (known de Sitter phase) | 0.114 | 2.09 | +0.36 |
| no field, a = 2.2, Δ = −0.1 | 0.112 | 1.93 | +0.35 |

1. **The field acts as its local fit.** Each field run matches the no-field run at a = 5.37n, Δ = −0.115n (bootstrap ±0.04, ±0.05) and forgets its starting network. The non-local remainder does not move the ensemble at this size.
2. **n ≥ 1 is phase A** (moments uncorrelated, N41 dominant): same numbers as the known phase-A point. Not spacetime. **Test 2 fails for whole numbers of fields.**
3. **n = ½** sits at a ≈ 2.7 with Δ slightly negative. From memory the de Sitter phase at that a needs Δ above roughly 0.2 to 0.3, so this is outside it; 800 5-cliques cannot separate the Δ = 0.6 and Δ = −0.1 comparison runs, so this is read off the known phase diagram, not measured.
4. **No level produces Δ.** ln det'(d_k* d_k) per level, 54 networks: (a, Δ) = (1.68, −0.01), (3.01, −0.06), (0.94, −0.06), (−0.41, −0.01) for k = 0..3, Δ errors 0.01 to 0.04. Reaching a in 1 to 4.5 with Δ > 0.2 needs about 7 or more fields with mixed signs (e.g. 3, 0, −4, −½). Nothing natural.

Limits: sizes are far below the literature's (tens of thousands and up); phase boundaries are from memory; the 4-sphere-with-poles setup differs from the usual periodic one.

Consequence: the class in 12.3 produces a with the right sign but too large for n ≥ 1, and Δ ≈ 0. What is missing is something that makes time-like and space-like relations count differently. Candidates: (i) the R4 symmetry elements (untested here); (ii) unequal weight for the field's time-like and space-like steps, which is one number unless derived; (iii) dropping fixed layers for a causal structure where the asymmetry is built in.

### Sources added in 0.3

- Knill, McKean-Singer formula in graph theory: https://arxiv.org/pdf/1301.1408
- Butt, Catterall, Pradhan, Toga, anomalies and symmetric mass generation for Kähler-Dirac fermions: https://arxiv.org/abs/2101.01026
- Andrianov, Lizzi, bosonic spectral action induced from anomaly cancellation: https://arxiv.org/pdf/1001.2036
- Huijse, Schoutens, supersymmetric lattice fermions and independence complexes (Witten index = Euler characteristic): https://arxiv.org/abs/0903.0784
- CDT phases: https://arxiv.org/pdf/2401.09399
- From memory, not opened: Lovelock 1971; Sakharov 1967; Wilson 1974; Becher-Joos 1982; Chamseddine-Connes, "The spectral action principle" (1996).


## 13. Update 0.4 (2026-11-13): the math route, starting from the action [C unless tagged]

David 2026-11-13: "you don't even need a network if you're just starting with an action. Now start with the math stuff." Simulation is stopped (12.8). This section starts from the action and derives what it can on paper.

### 13.1 The starting object

An action needs something to be a function of. The minimal thing is the table of relations itself: a finite symmetric matrix D (entry = relation between two entities), with a level sign γ (even/odd level, γD = −Dγ). A network is the special case where D is the "is part of" map of 12.2. Nothing below uses the gluing rule, layers or a dimension.

### 13.2 Theorem: the class of actions [proved here, elementary; identities checked to 1e-15]

Assume
- (I) **No preferred basis:** F(UDU*) = F(D) for every unitary U. Stronger than relabeling invariance (permutations only); it says entity states can be mixed.
- (II) **Additivity:** F(D1 ⊕ D2) = F(D1) + F(D2) for unrelated parts.
- (III) **No scale:** changing the unit of D (D → sD) changes F only by a multiple of the size.

Then **F(D) = n·ln|det′ D| + θ·χ + (multiples of the size and of the total number of holes)**, det′ = product of non-zero eigenvalues.

Proof. By (I) diagonalize; by (II) F = Σ f(λ_i) with f(λ) = F of the 1×1 matrix (λ). By (III) f(sx) − f(x) = g(s) for x ≠ 0, so g(st) = g(s) + g(t), g = n·ln, and f(x) = n·ln|x| + c± for x ≷ 0. γ pairs +λ with −λ, so c± only count size. Zero modes: f(0) may depend on γ, giving dim ker on even levels ± dim ker on odd levels = total holes and χ (index of D). ∎

Consequences:
- Replaces "shared structure counts once" (11.2) and R2, R3, R5 (12.2) by (I). χ and the field weight come out together.
- n·ln|det D| is exactly the result of summing over a sign-flipping field with action ⟨ψ, Dψ⟩ (Berezin integral) [T]. Fermions are not added; they are what the n-term is. n < 0 is an ordinary (boson) field.
- (III) shifts F by n·ln s × size. So the weight of the size (cosmological) term is a choice of unit, not a physical number. **Corrected in 27.5: when the size can change, this term is the cosmological constant, and level independence on flat space fixes it.**
- Not fixed by the theorem: n, θ, and which D are allowed (old "kind of network" question).

### 13.3 Large-scale expansion [T: heat-kernel coefficients, Gilkey; Sakharov 1967; re-derived here by hand]

Assume D at large scale is a Dirac-type operator on a smooth 4D space with a symmetry connection (curvature F), cut off at length ℓ. Dimension is read from the spectrum (number of eigenvalues below Λ grows as Λ^d). ln det D = −½ ∫_{ℓ²} dt/t Tr e^(−tD²), Tr e^(−tD²) = (4πt)^(−2)(a0 + t·a2 + t²·a4 + …).

Per field of 12.2 (all levels; 16 components):
- a0 = 16·Vol → size term, weight ∝ 1/ℓ⁴ (unit-dependent by 13.2).
- a2 = (16/6 − 4)∫R = −(4/3)∫R. The 4 is the trace of the curvature term over 1-, 2-, 3-forms (1 + 2 + 1). Same as 4 Dirac fermions, 4·(4/6 − 1): cross-check passed.
- So ln W ⊃ + n/(24π²ℓ²) ∫R. **Einstein's action with G > 0, 1/(16πG) = n/(24π²ℓ²), ℓ = 0.46·√n Planck lengths** (factor depends on the cutoff shape).
- a4 ⊃ (1/3 − 1)·tr F² per Dirac fermion: **Yang-Mills**, coefficient ∝ ln(ℓ_obs/ℓ). Gives 1/e²(μ) = (1/6π²)·ln(Λ/μ) per unit-charge Dirac fermion, the textbook value: cross-check passed. This log is the scale-free term (R6: only in d = 4).
- a4 also has curvature-squared terms (same log).

So the forms of the gravity, Yang-Mills and fermion actions follow from 13.2 plus "D looks like smooth 4D with a symmetry". [T]

### 13.4 What the numbers say [C, estimates]

1. Gravity: right sign, cutoff at about the Planck length. Good.
2. Size term: with G fixed as above the natural vacuum energy is Planck-sized (Λ ≈ 3/ℓ²), the standard cosmological-constant problem. 13.2's unit freedom moves it but does not explain the observed value.
3. Forces: with no separate Yang-Mills term the strength at the cutoff is 1/g² = 0 and everything is induced. One-loop, Standard Model content, Λ = Planck mass: 1/α = 31 at the electron mass (75 from fermions alone; the W lowers it). Observed 137. Too strong by about 4.
4. Colour and weak forces cannot be induced by the log at all: their own self-interaction outweighs the fermions (b0 = 7 for colour), giving 1/g² < 0. They need the constant (non-log) part at the cutoff, about 1/g² ≈ 3.6 for each group (1/α ≈ 45 at the Planck scale, from memory). That constant is cutoff-dependent, i.e. it is set by the actual D at small scale. Known relatives: induced QCD (Hasenfratz 1992; Kazakov-Migdal 1992), from memory.
5. If fields come in complete sets of 16 (12.2 R7), the induced constant is the same for all three groups: equal strengths at the cutoff, as observed approximately. [C]

### 13.5 Gaps, in order

1. Where the symmetry comes from (13.3 assumes it). Candidate: the freedom left in D under (I) applied locally.
2. Which group; why three sets; left/right asymmetry; Higgs. Algebra, no simulation.
3. The size of the cutoff constant in 13.4 item 4.
4. Why D looks like smooth 4D at all. Not reachable on paper.


## 14. Update 0.5 (2026-11-13): the open items of 13.5 [C unless tagged; checks in `scripts/rcd_v3/symmetry_checks.py`]

### 14.1 Where the symmetry comes from: derived [proved, elementary; checked 5e-15]

Let every entity carry n numbers instead of one, and apply 13.2 (I) at each entity separately: no preferred basis among its n numbers. Then
- each relation becomes an n×n block; by the unit axiom (every relation has size 1) the block is a unitary matrix;
- a separate basis change g_i at every entity sends the block U_ij to g_i U_ij g_j*, and F is unchanged.

That is exactly a U(n) symmetry field on relations with invariance at each point: **R4 is no longer an assumption, and the group is tied to the number of fields n.** It is the part of (I) that survives once D is sparse (which entities are related is kept fixed). If a block is not required to have size 1, its positive part is an extra ordinary field on the relation (Higgs-like); the unit axiom removes it at the bottom level.

### 14.2 Which group and which particles: partly derived

Inputs: the field of 12.2 lives on all levels of a 4D network; the well-definedness condition R7 needs the fields in pairs, i.e. **4 sign-flipping numbers per clique**.

1. By 14.1 the local symmetry is U(4) = SU(4) × U(1).
2. At large scale the 16 components per point carry two more symmetries that keep the level sign: su(2) + su(2) [checked: 6 generators real, 8 complex]. They come from the 4D directions themselves, not from extra numbers.
3. On the even levels one su(2) acts only on left-handed components and the other only on right-handed ones [checked].
4. So the 16 fermions are **(4, 2, 1) left-handed + (4, 1, 2) right-handed under SU(4) × SU(2) × SU(2)**. This is one generation of the Pati-Salam model (quarks and leptons with a right-handed neutrino; lepton = fourth colour), which contains the Standard Model. Same result as Catterall 2023 [T], reached here from 13.2 + 14.1.
5. Induced strengths: each of the three groups sees the same amount of matter (index sum 2 per generation), so all three forces start equal at the cutoff. Check against data (one-loop running of measured values to the Planck mass, my arithmetic): weak 1/α = 49, colour 52. Within 6%. Hypercharge (33) is a mixture in Pati-Salam and depends on where SU(4) × SU(2)_R breaks.

### 14.3 Where it is stuck

1. **The two SU(2)s are not independent force fields.** They come from the 4D directions, so in curved space their field is gravity's own connection, and in flat space they are global. The weak force needs an independent field. (Related known fact: this field couples to gravity as forms, not as spinors; Banks, Dothan, Horn 1982, via Catterall.)
2. **Left/right asymmetry needs half the field removed** (keep the sign-flipping numbers of one kind on even levels and the other kind on odd levels). With the SU(4) field switched on, that half-field's weight is not always positive (Catterall, Lattice 2024: sign problem). A rule of the form P ∝ e^(ΔA) needs positive weights. This is 2.2's risk, now concrete. The unreduced field is positive but left/right symmetric.
3. **Strength.** With no separate force term the forces start infinitely strong at the cutoff, and with few fields that confines everything at the Planck scale. Data need 1/g² ≈ 4 there (1/α ≈ 50). Either many more fields than the known particles (a lattice result suggests of order ten times more per colour; de Forcrand, Kim, Unger 2013, number not re-checked), or a force term with its own number.
4. Breaking SU(4) × SU(2)_R down to the Standard Model, the Higgs, and three generations: nothing derived.
5. Unchanged: why D looks like smooth 4D; the size term.

### Sources added in 0.5

- Catterall, lattice regularization of reduced Kähler-Dirac fermions: https://arxiv.org/abs/2311.02487
- Butt, Catterall et al., anomalies and symmetric mass generation: https://arxiv.org/abs/2101.01026
- de Forcrand, Kim, Unger, conformality in many-flavour lattice QCD at strong coupling: https://arxiv.org/abs/1208.2148


## 15. Update 0.6 (2026-11-13): David's answers to 14.3, made precise [C unless tagged; checks at the end of `symmetry_checks.py`]

David's answers [D]: (A1) internal states are internal, "freely spinnable within itself", maybe mixing the dynamics-space layers more; (A2) could the removed half be like antimatter; (A3) force could come from graph-rewrite space as opposed to relation space; (B1) signed bottom-level weights are acceptable; (B3) multiplicity yes, part of the iterated dynamics-space idea.

### 15.1 D is built from add-a-point and remove-a-point [proved; checked exactly]

On all sets of points, let a_v† add point v to a set and a_v remove it (with the ordering sign). Let P keep only the sets that are cliques. Then **D = P · Σ_v (a_v† + a_v) · P**.
- Without P the spectrum is ±√N for every network: no shape. All shape is in P, i.e. in which points are mutually related.
- (a_v† + a_v)² = 1 and different points anticommute. Two applications return to the start with the sign structure of a spinor. This is the 720° idea in David's notes (2026-11-10), with add/remove a point in the role of diverge/merge. Whether David's merge/diverge are these operators is open (11.5).
- The two combinations a† − a and a† + a are the two sets of operators behind 14.2: one gives spin, the other the two internal SU(2)s.

### 15.2 A1: the internal SU(2)s do mix levels [checked]

Their generators connect levels k and k ± 2 (and k to k). So "internal spin = mixing levels" is correct for them. Still open: they are exact only at large scale; making them exact and independent at each point needs relations that reach across two levels. Not yet constructed.

### 15.3 A2: the removed half [T + checked]

- The full field's weight is |w|², with w the weight of the kept half; the removed half contributes the complex conjugate. Example: ring with loop element e^(iφ): w = 1 − e^(iφ) [checked].
- The removed half is the mirror of the kept half: same charges, opposite handedness. Equivalently, antimatter with left and right swapped. Ordinary antimatter is already inside the kept half.
- Options: (i) with B1 accepted, drop the mirror and use w. Cost: 2.2's derivation of the Born rule from positive weights no longer applies as stated. (ii) Keep both halves with shared force fields: positive, but mirror particles are not observed, so they must be made heavy (Catterall's route, unproven). (iii) Mirror half with its own force fields ("mirror matter", a known dark-matter proposal): not positive either.

### 15.4 A3: force from rewrite space = reading S of section 4 [T for each step; assembled here]

Take the network as space at one moment (3D), with symmetry elements on relations, and the rule's steps as time. Stationary weight: det(D_U)^n.
1. The rule on the symmetry elements is a diffusion in rewrite space. Its Hamiltonian is (motion in rewrite space)² + (slope of A)² (2.2). The first part is the electric term. It is not in A at all: it comes from rewriting.
2. For N massless two-component fields of unit charge in 3D, ln det = −(N/32) Σ_p |B(p)|²/|p| at second order (loop integral π/8) [checked].
3. A weight of the form exp(−(1/e²) Σ |B|²/|p|) is exactly the squared vacuum wave function of Maxwell's theory in 3+1 dimensions, and the diffusion that has it as stationary state is exactly Maxwell's Hamiltonian, with ω ∝ |p| [T, elementary: harmonic oscillators].
4. So **light comes out relativistic, with strength a pure number: α = 8/(πN)**. No cutoff, no separate force term, no infinity at the smallest scale. This removes 14.3 item 3 in form.
5. Number: the known particles give N = Σ charge² = 16, so 1/α ≈ 6 against 137. Needs N ≈ 350 unit charges. B3's multiplicity is the natural place for this, not yet quantified. Valid at leading order in 1/N.
6. **Cost: gravity.** The same construction gives gravitons with ω ∝ p² (from the local curvature term) or p³ (from the scale-free part), not ω ∝ p. A local 3D theory cannot produce the |p| kernel that flat-space gravity needs. Reading P (4D history) had the opposite problem: gravity's form came out, force strength did not.
7. Lead, speculative: a |p|³ kernel is the form of gravity's wave function at long wavelengths in an expanding (de Sitter) universe, and "wave function of the universe = determinant of a free field on space" is the form of the known de Sitter duality (Maldacena 2002; Anninos, Hartman, Strominger 2011; from memory). Then n would scale as (Hubble length / Planck length)².

### 15.5 Stuck

1. Gravity in reading S (15.4 item 6), or force strength in reading P (14.3 item 3). One of the two readings has to be repaired, or they have to be combined.
2. Multiplicity: what the iterated dynamics space gives as a count.
3. Independent SU(2) fields (15.2).


## 16. Update 0.7 (2026-11-13): gravity from rewrite space; the Standard Model group from layers [C unless tagged]

David [D]: gravity maybe as rewrite-space curvature; multiplicity from motif counts (no route to a number like 350 yet); level-skipping relations allowed; goal is something new, minimal axioms later; expanding universe is fine.

### 16.1 Histories are geodesics of rewrite space [T: Onsager-Machlup, Maupertuis-Jacobi; assembled here]

For the rule with small steps, the probability of a path x(t) through rewrite space is exp(−½∫(ẋ² + |∇A|²)dt) times an endpoint factor. Minimizing over the path and its duration: **the most probable history between two states is the shortest path in rewrite space, with length element |∇A|·ds** (ds = rewrite-step distance; a ΔA-type correction drops out for small noise). This is the conjecture in David's notes (2026-11-10: "the optimal path is a geodesic in this space", explaining least action), proved under the rule.

### 16.2 What that gives for gravity [T: Baierlein-Sharp-Wheeler 1962; Hořava 2009; Hojman-Kuchař-Teitelboim 1976]

- General relativity itself has this form: Einstein's equations are the geodesics of the space of 3D geometries with length element √(R − 2Λ)·ds (BSW). So "gravity = geometry of rewrite space" is literally a known formulation of GR.
- With A = the 3D network's own terms (size and curvature, both produced by ln det, 13.3), |∇A|² = Λ₃² + Λ₃·R + curvature². At long wavelengths the factor is (constant + R): Einstein's form with a cosmological constant, and gravity waves with ω ∝ p. **This corrects 15.4 item 6**, where I left out the size term. **Withdrawn in 29.3: the size term does not give relativistic gravity waves; 15.4 item 6 stands.**
- One number stays free: λ, how a rewrite that changes the size of space counts against one that changes its shape. GR has λ = 1. A rule with positive probabilities needs λ < 1/3, which gives an expanding universe (Λ > 0) but disagrees with observation in other ways (wrong cosmological strength of gravity). With signed weights (B1) λ = 1 is allowed.
- What forces λ = 1 and removes the curvature² terms: **path independence**. If local rewrites at different places give the same result in either order, including the bookkeeping of where "now" is, the only consistent rule is GR's (HKT). In rewrite-space terms: the closed loops made by reordering distant rewrites carry no net effect. This is a flatness condition on rewrite space, and David's additivity axiom ("independent regions evolve independently") is its weak form. Known relative: "causal invariance implies general covariance" in the Wolfram model (Gorard 2020, from memory).
- Not shown: that the network rule satisfies path independence exactly. It is a condition to impose or check, not yet a result.

### 16.3 The Standard Model group from layers [checked; the algebra is T: Baez-Huerta 2009; the link to layers is C and was not found in a literature search]

Take one 5-clique. By 15.1 its internal states are its sub-cliques: all 32 subsets of its 5 points.
- "No preferred basis among the 5 points" is U(5). The subsets by size (1, 5, 10, 10, 5, 1) are exactly the SU(5) multiplets of one generation of quarks and leptons with antiparticles. [T]
- Layers (12.2) split the 5 points between two neighbouring moments, either 4 + 1 or 3 + 2. Basis changes among points of the same moment only:
  - **3 + 2 gives S(U(3) × U(2)), which is exactly the Standard Model group** SU(3) × SU(2) × U(1), including its correct global form. [T for the group identity]
  - 4 + 1 gives SU(4) × U(1).
- The sub-cliques of a 3 + 2 five-clique with an even number of points carry exactly the charges of one generation: Q, u^c, d^c, L, e^c and a right-handed neutrino (the empty set). [checked] Odd number of points: the antiparticles. So the level sign = matter versus antimatter, which is David's A2 in this picture.
- Hypercharge of a clique with a points in the 3-part and b in the 2-part: Y = b/2 − a/3. Quark doublets, anti-up quarks and positrons sit on relations; lepton doublets and anti-down quarks on 4-cliques.

Open problems with it:
1. Rotating the 5 points of a 5-clique among themselves also moves them in space, so in the plain network this symmetry is not independent of geometry (same as 14.3 item 1). Fix to try: David's relational operator (notes, Definitions 4): each irreducible motif becomes one entity with its own internal copy of its parts, joined to neighbours through interface entities. Then each 5-clique has its own internal frame, and 14.1 gives an independent symmetry field on the interfaces (shared 4-cliques).
2. In that version a clique shared by k five-cliques appears k times. That is a multiplicity from motif counts (David's item 2): 32 states × 9 to 12 five-cliques per point (12.8 runs) ≈ 300 to 400 states per point, Σ charge² ≈ 96 to 128. 15.4 needs about 350. Same order; not a derivation.
3. Spin: one field's 16 components cannot be both a spinor and a full generation. Spin needs two more states per entity (128 = 2⁷ in total), or a second field.
4. Three generations: nothing.

### Sources added in 0.7

- Baez, Huerta, The algebra of grand unified theories: https://arxiv.org/abs/0904.1556
- Hojman, Kuchař, Teitelboim, Geometrodynamics regained (1976); discussion in https://arxiv.org/abs/gr-qc/0405022 and https://arxiv.org/abs/1409.0105
- From memory, not opened: Baierlein, Sharp, Wheeler 1962; Hořava, Quantum gravity at a Lifshitz point (2009); Gorard 2020.


## 17. Update 0.8 (2026-11-13): the Standard Model group from rewrites of 3D space [C unless tagged]

David [D]: the relational operator means what 16.3 needs; motifs are points in the next higher dynamics space; for spin, try the iterated dynamics space with the second field being the graph-rewrite space per level.

### 17.1 A 5-clique is a rewrite of 3D space [T: Pachner 1991]

Space at one moment is a 3D network (top cliques: 4 points). Its elementary rewrites are exactly:
- **flip (2 ↔ 3):** two 4-cliques sharing a triangle become three 4-cliques sharing a relation. Points involved: the 3 of the triangle + the 2 apexes = **3 + 2**.
- **point move (1 ↔ 4):** a point is added inside a 4-clique, or removed. Points involved: **4 + 1**.

Each rewrite is the same thing as gluing one 5-clique onto space. So:
- A 4D history = 3D space + its rewrites, and the 5-cliques are the entities of rewrite space. Readings P and S of section 4 are the same object seen at two levels. David's "second field on the rewrite space" is the top level of the 4D field.
- The 3 + 2 and 4 + 1 splits of 16.3 do not need the layer rule. They are the two kinds of rewrite.
- **The Standard Model group is the symmetry of the flip**: basis changes among the 3 interchangeable triangle points and among the 2 interchangeable apexes, S(U(3) × U(2)). Colour = the three triangle points. Weak isospin = the two apexes. The flip is the only rewrite that keeps the number of points fixed.
- The point move has SU(4) × U(1): the three colours plus one more ("lepton as fourth colour" in form).
- Promotion from permutations (S3 × S2) to unitary groups is 13.2 (I) applied to the five point-modes. Assumption, not derived.

### 17.2 Dimension [T for the counting]

Rewrites of d-dimensional space involve d + 2 points, split k + (d + 2 − k). d = 2: 4 points (3+1, 2+2). d = 3: 5 points (4+1, 3+2). d = 4: 6 points (5+1, 4+2, 3+3). **Only 3D space has a 3 + 2 rewrite.** With the Standard Model group as input, this ties 3 colours + 2 weak states to 3 space dimensions: colours + weak = space dimension + 2. One coincidence so far, not a derivation of d = 3.

Iterating: rewrites of a d-dimensional network are (d + 1)-dimensional cliques. Each iteration of dynamics space adds one dimension. Why the tower stops at 3 + 1 is open (R6 and 9a item 3 are the candidates).

### 17.3 Charges [checked]

- Electric charge is additive over points: each triangle point carries −1/3, one apex +1, the other apex 0. Charge of a clique = sum over its points. (This is the standard 5 of SU(5): three down-type colours, positron, antineutrino.)
- Sub-cliques created by the flip: the apex relation (positron-type), three triangles (up-quark colours), three 4-cliques (anti-down colours). Destroyed: the triangle and the two 4-cliques (the lepton doublet's two states).
- All three force strengths start equal at the smallest scale (complete sets, as 14.2 item 5). Against data at the Planck mass: weak 49.5, colour 52.4, hypercharge 33.3 in SU(5) units. Weak and colour agree to 6%; hypercharge is off by a third. This is the standard failure of plain SU(5) and is not fixed here. Point moves contribute to colour and not to weak, which pushes in the observed direction (colour > weak); not computed.

### 17.4 Spin: David's rewrite-space field [counting only]

Give each rewrite one more two-state mode: fired / not fired (the "same, merged, diverged" attachment of the dynamical operator in David's notes, reduced to two states). Its three operators (fire + undo, their difference, and the fired-or-not sign) are the Pauli matrices: a spin-1/2, turning by 720° to return. Then states per rewrite = 2⁶ = 64 = 2 spin states × (16 + 16bar): exactly one left-handed generation and its antiparticles. The count fits. Not shown here: that this two-state mode turns under rotations of space, which is what makes it spin. **Shown under conditions in section 18.**

### 17.5 Status

- Solid: 17.1's identification, the group identity, the charge table.
- Coincidence level: that this is why the world has this group. One match (3 + 2), with consequences that reproduce SU(5) unification, including its known hypercharge miss.
- Literature: two searches found the algebra (Baez-Huerta) but no link to Pachner moves or to layers. Not a thorough search.
- Open: (1) an explicit operator for the "rewrite as entity" model, to compute its large-scale particle content; (2) spin (17.4); (3) what breaks the apex symmetry (the weak force is broken in nature; the two apexes of a flip are equivalent); (4) three generations; (5) hypercharge strength.

### Sources added in 0.8

- Pachner moves background: https://arxiv.org/abs/1701.05144 ; https://arxiv.org/abs/1708.02231

## 18. Update 0.9 (2026-11-13): the fired / not-fired mode is spin-1/2 in 3D space [mechanism is T; checked in `scripts/rcd_v3/spin_checks.py`; reading the two states as a rewrite is C]

David [D]: test 17.4's missing step, that the mode turns when space is rotated.

### 18.1 Setting

Reading S of section 4: the network is space, the rule's steps are time. Sites are the places where a rewrite can fire, in a regular arrangement. Each site has the two states fired / not fired. The generator of steps H keeps total weight (needs the signed weights of 14.3 B1). Passing to a neighbouring site acts on the two states by an arbitrary 2×2 matrix; no spin is put in. In momentum space H(p) = d0(p) + d(p)·σ, with σ1 = fire + undo, σ2 = their difference, σ3 = the fired-or-not sign.

### 18.2 Result [T: Nielsen-Ninomiya 1981, 1983; Volovik 2003; Hořava 2005, all from memory; checked]

- The two states cost the same where d(p) = 0: three conditions. In 3D space there are three momenta, so the solutions are isolated points, and they survive any small change of the coupling. Near one, d = J q and H = σ·(J q): a massless particle with two states (a Weyl fermion).
- **Rotating the direction of motion q by R (measured with the particle's own g = JᵀJ) is the same as turning the two-state mode by U(R), and U for a full turn is −1.** Only orbital turning + half the mode's turning is conserved. So the mode is that particle's spin-1/2.
- Checked on 60 random 3D models: 45 have such points (2 to 14 each). At 74 of them: cone form to 0.03%; rotation identity to 0.3% at distance r and 0.03% at r/10 (exact in the limit); the mode returns times −1.0000 when the direction of motion is turned once around; flux ±1 at 74 of 74.
- **Only in 3D.** 2D (40 models): d never vanishes without tuning. 4D: the zeros are curves (followed for length 8 with |d| < 1e-14), so no particle with a cone. In general an N-state mode gives point particles in N² − 1 space dimensions; two states ↔ 3. With 17.2 this is the second independent pointer to 3 space dimensions.
- Many-entity form: fired = occupied, not fired = empty; a fired rewrite hops, and neighbouring pairs fire or undo together. The particle is then a mixture of "a fired rewrite" and "a missing one", and the mixing index is the spin. This is the structure of superfluid helium-3 A [T: Volovik]. Checked: 39 of 40 random models have the points.

### 18.3 Conditions and limits

1. **Needs reading S with amplitudes.** In the 4D-history picture with a general (not weight-keeping) operator, a two-state mode vanishes on surfaces, not at points. [C, elementary]
2. **All three operators must appear in the coupling.** 15's "add a point + remove a point" form has only fire and undo; alone it gives lines of zeros in 3D, not points. The third term is the hopping of a fired rewrite.
3. **Left and right come in equal numbers.** Handedness (sign of det J) summed to zero in every model (Nielsen-Ninomiya). 64 = 2 × (16 + 16bar) per pair of points is left/right symmetric. 14.3's left/right problem is unchanged.
4. **Each point has its own J, so its own speed** (fastest/slowest within a model: median 1.7). One light speed for all particles is not derived. Known argument that interactions pull the speeds together at large scales [T, from memory: Chadha-Nielsen 1983]; not checked.
5. **The cone can tip over** if the coupling shifts both states equally (d0). Fully random coupling: an ordinary cone at 31% of points. Hopping the same in both directions: 336 of 336.
6. **Regular arrangement assumed.** Known to survive weak irregularity [T, from memory]; not shown on a network with no regular structure.
7. The number of such points is even and depends on the coupling (2 to 14). Copies of the particle come for free, but nothing fixes the count at three.
8. Lead, not developed: J varies from place to place, and that variation acts on the particle exactly as gravity does (a frame field) [T: Volovik; Froggatt-Nielsen]. This is a concrete form of David's "gravity as rewrite-space curvature" (16.1).

### 18.4 Status

17.4's gap is closed under conditions 1, 2 and 6. The mechanism is known physics; what is ours is reading the two states as fired / not fired. Still open from 17.5: the explicit "rewrite as entity" operator (which decides whether condition 2 holds), what breaks the apex symmetry, three generations, hypercharge strength; and left/right asymmetry (item 3 above).

### Sources added in 0.9 (from memory, not opened)

- Nielsen, Ninomiya, "Absence of neutrinos on a lattice" (1981); "The Adler-Bell-Jackiw anomaly and Weyl fermions in a crystal" (1983).
- Volovik, "The Universe in a Helium Droplet" (2003).
- Hořava, "Stability of Fermi surfaces and K theory" (2005), arXiv:hep-th/0503006.
- Froggatt, Nielsen, "Origin of Symmetries" (1991). Chadha, Nielsen, "Lorentz invariance as a low energy phenomenon" (1983).

## 19. Update 0.10 (2026-11-13): the two relations between rewrites, and a place for left/right asymmetry [C unless tagged; checks in `scripts/rcd_v3/rewrite_checks.py`]

David [D]: two rewrites may be related either way for now (sharing parts, or one having to happen before the other).

### 19.1 The two relations [elementary; checked]

A rewrite replaces the 4-cliques around a clique τ (its inputs) by the 4-cliques around a new clique S (its outputs). τ and S together are its 5 points.

- **Before/after.** In one history, two rewrites share a 4-clique exactly when one made it and the other used it. So inside a history "share a 4-clique" and "one must happen before the other" are the same relation. Every rewrite has 5 such links, k in and 5 − k out (k = 1 to 4). Rewrite space carries a direction of time with no layer rule.
- **17.1's split restated:** a rewrite's 5 points divide into those facing an input and those facing an output. For the flip that is the 3 + 2 (colour / weak) split.
- **Alternatives.** Two rewrites available at the same moment either share an input, or would create the same new clique, or can be done in either order with the same result. Proof for the first case: if b's τ lies inside a's 5 points it lies in one of a's inputs. Checked on a random history (480 rewrites, 117,170 pairs): 3,170 share an input, 346 would create the same clique, 113,654 commute, 0 exceptions.
- The third case is the kinematic half of 16.2's path-independence condition: rewrites that do not compete commute. The half about weights is still open.

### 19.2 A regular flat history [checked; the counts are the Eulerian numbers, T]

A 4D grid cut into 5-cliques (Kuhn) and swept along its diagonal is a valid history of a 3D network. Per cell it has 24 rewrites: **1 point added, 11 flips 2 → 3, 11 flips 3 → 2, 1 point removed** (2D space: 1, 4, 1). So regular flat space-time is 22/24 flips, the rewrite whose symmetry is the Standard Model group (17.1).

### 19.3 What each relation contributes to the fired / not-fired mode (18.3 item 2)

Assume R2 and R3 for the mode: its state carries the exchange sign and the generator is one-step and quadratic. Then single firings drop out and the lowest terms are set by which joint states exist:

| Relation | Joint states (A, B) | Allowed term |
|---|---|---|
| A before B | 00, 10, 11 | both fire or both undo together |
| A or B (alternatives) | 00, 10, 01 | fired passes from one to the other |

- Before/after only, with a count term: massive, no cone (gap = the count term, 40 models).
- Before/after only, no count term: zeros are lines (followed for length 6), no cone.
- Alternatives only: no mixing of the two states, no spin.
- **Both: isolated spin-1/2 points in 37 of 40 random models.** So 18.3's condition 2 holds exactly when both relations are used, which is David's answer.
- Left = right in number in all 37 (Nielsen-Ninomiya). A regular arrangement in space cannot give the asymmetry, whatever the coupling. [T]

### 19.4 Left/right asymmetry: the present as a wall [mechanism T: Kaplan 1992, Callan-Harvey 1985, from memory; the reading is C; toy checked]

The theorem in 19.3 has one standard exit: particles bound to a wall inside a space with one more dimension. Rewrite space has that dimension (17.2: each iteration adds one), and it has a wall: **the present, between rewrites that have fired and rewrites that have not.**

- Toy: four states per rewrite, fired or not × even or odd sub-clique (17.4's 64 states with one point-mode instead of five). The five operators are fire + undo, their difference, add + remove a point, their difference, and the overall sign (fired-or-not × even-or-odd). The first four go with the four directions of the history; the overall-sign term changes sign at the present.
- Result: exactly two zero-cost states on the wall, forming one massless spin-1/2 particle of **one handedness**, speed 1 in all directions. The opposite handedness sits at the far end of the fired region, i.e. at the beginning of the history. Everything else costs 1 or more.
- Reversing which side is fired reverses the handedness: handedness is tied to the direction of time.

Not derived: (1) that the real arrangement of rewrites has the property the toy has (an odd winding number); (2) which operators go with which directions, with five point-modes instead of one; (3) that the overall-sign term really flips at the present; (4) it treats not-yet-fired rewrites as entities, which a full dynamics space allows but a strict present-only ontology does not obviously allow; (5) with symmetry fields switched on, such wall particles need their charges to balance (anomaly cancellation); one generation of 16 does balance [T], not checked here.

### 19.5 Status

- Solid: 19.1, 19.2.
- Conditional: 19.3 (needs R2/R3 for the mode and a regular arrangement).
- Proposal: 19.4. It is the first candidate in this spec for left/right asymmetry that keeps positive structure (no half-field removed by hand, cf. 14.3 item 2).
- Open: 19.4's five items; one light speed (18.3 item 4); apex symmetry breaking; three generations; hypercharge strength.

### Sources added in 0.10 (from memory, not opened)

- Kaplan, "A method for simulating chiral fermions on the lattice" (1992). Callan, Harvey, "Anomalies and fermion zero modes on strings and domain walls" (1985).


## 20. Update 0.11 (2026-11-14): the full operator on the regular flat history, with the present as a wall [C unless tagged; checks in `scripts/rcd_v3/wall_checks.py`, `weight_checks.py`]

David [D]: the actualized rewrite is something he had thought about before; rewrite space has a wall.

### 20.1 The real version of 19.4's toy

- No separate fire / undo mode is needed. Going from a 4-clique to the 5-clique that completes it *is* the rewrite firing, and that is already one of D's add-a-point steps (15.1). The toy's four operators are D's add / remove steps along the three directions of space and along the history. The toy's fifth operator is (level sign) × (actualized or not).
- Operator: **D + m·s·(level sign)**, s = +1 on actualized cliques, −1 on those not yet. m = 1 keeps every entry 0 or ±1 (an entity's relation to itself).
- Away from the wall every state costs at least m, on any network: (D + m·level sign)² = D² + m², because the level sign anticommutes with D. [proved, one line]
- Large-scale form (16 components) [checked]: the wall binds exactly 8 at zero cost. Of these, 4 have handedness +1 and turn only under one of 14.2's two internal SU(2)s; 4 have handedness −1 and turn only under the other. At the other wall (the beginning of the history) the pairing is reversed. So **the present carries exactly the half that 14.2 needs, and the mirror half sits at the beginning.** Nothing is removed by hand (14.3 item 2).

### 20.2 On the regular flat history: bound states and their rest energy [checked]

150 cliques per cell (1, 15, 50, 60, 24 by level). 16 bound states, 8 at the present and 8 at the beginning, within 1 to 2 moments of the wall; next state at 0.66 to 1.04 (m = 1).

| Rule for a clique with some points actualized and some not | Rest energies of the present's 8 states (m = 1) |
|---|---|
| counts as not actualized until complete | −0.41, −0.23 (×3), +0.21, +0.31 (×3): **massive** |
| carries no sign yet (s = 0) | 0 to 1e-14: **massless** |

- With the second rule the wall looks the same from both sides, and (level sign) × (reflection of the history about the present) anticommutes with the operator. That symmetry holds the eight states at zero. [proved for this grid]
- The first rule's rest energies fall as m² (0.07 to 0.12 at m = 0.5). So a wall many grid steps thick (small m) would also do, at the price of a small number.
- Not shown: an irregular network has no such reflection. There the rest energies are expected to be non-zero unless something else forbids them. The standard protection is that left and right carry different exact charges; here those charges are the two SU(2)s, which are not exact on a network (14.3 item 1).

### 20.3 Problem found: the 16 components do not share one speed [checked]

Spin-1/2 needs all components on one cone. On the regular flat history the 16 light components come in four groups by level, with E² = c·g(q) and the same g but different c:

| Inner product on a 5-clique's sub-cliques | c for level pairs (0,1), (1,2), (2,3), (3,4) | largest / smallest speed |
|---|---|---|
| unit: sub-cliques are orthogonal unit vectors (D with entries 0, ±1) | 8, 0.75, 0.222, 0.1 | 8.9 |
| each 5-clique holds its own copy, weights = number of 5-cliques containing the clique | 1, 0.233, 0.095, 0.05 | 4.5 |
| spread: each sub-clique's state is spread linearly over the 5-clique, all 5-cliques taken as regular (pure numbers) | 2, 1.867, 1.714, 1.6 | 1.12 |
| spread, using each 5-clique's actual shape in the grid (standard finite elements) | 1, 1, 1, 1 | 1.000 |

- **Correction to 12.2 R3 and 14.2:** "the field is 4 Dirac fermions in flat 4D" is true only with the right inner product. With entries 0, ±1 on a network of 5-cliques the four groups move at speeds up to 9 times apart, and the field is a set of antisymmetric-tensor fields, not spinors. (On a cubic grid the counts per level are symmetric and the problem does not show; that is why it was missed.)
- The inner product on a 5-clique's 32 states is therefore a physical input. Invariance under relabeling its 5 points leaves two constants per level. The spread rule [T: Whitney 1957; Dodziuk 1976] is one choice of them with no free number.
- The remaining 12% under the pure-number rule is the mismatch between "every relation has the same length" and this grid being flat: its 5-cliques cannot all be regular.
- Conjecture, not proved: level independence (the same form after subdividing a clique into smaller ones) forces the spread rule.

### 20.4 Wall + spread inner product [checked]

Second rule of 20.2, m = 1, ring of 16 moments (the present and the beginning 8 moments apart):

| Inner product | Rest energy | Speeds of the present's 8 states along one direction |
|---|---|---|
| unit | 0 | 0.35 to 2.31 (factor 6.6) |
| spread, actual shapes | below 1e-14 | within 1 to 2% of each other and of the spin-1/2 value along a grid direction and a generic direction; up to 16% along the grid diagonal |
| spread, all regular | below 1e-14 | within 6 to 8% of each other |

- The diagonal mismatch is at least partly because the beginning wall is close: it was 40% with the walls 6 moments apart and 16% at 8. A thicker wall (m = 0.5, walls 12 moments apart) gives 1% along a grid direction, 0.2% in a generic direction, 6% along the diagonal. Not pushed to the limit, so "one cone for all 8 states" is consistent with the runs but not shown exactly.
- With one cone, the 8 states are 4 two-state particles, 2 of each handedness, locked to the two SU(2)s as in 20.1.

### 20.5 Status

- Works in form: the present as a wall binds the left/right-asymmetric half, with the full operator and no extra mode.
- Two inputs it exposed, each with a natural candidate but neither derived: (1) partly actualized cliques carry no sign; (2) a sub-clique's state is spread over each 5-clique containing it, instead of D having entries 0, ±1. Input 2 changes what "one distinction = 1" means for D.
- Not solved: rest energies on an irregular network; the two SU(2)s are still tied to the directions of space (14.3 item 1); how this 16-component picture and 17's 32 states of a flip fit together; three generations; hypercharge strength; one light speed across different particles.
- The mechanisms are known (Kaplan 1992; finite-element inner products). What is ours is the reading: the present as the wall, and the two rules it needs.

### Sources added in 0.11 (from memory, not opened)

- Whitney, "Geometric Integration Theory" (1957). Dodziuk, "Finite-difference approach to the Hodge theory of harmonic forms" (1976). Arnold, Falk, Winther, "Finite element exterior calculus" (2006).

## 21. Update 0.12 (2026-11-14): a strong wall reduces the 4D-history field to the field of the present 3D network [proved here, elementary, unless tagged]

David [D]: for 20.5's two inputs, use whichever is more useful for now. Do math, not runs.

### 21.1 Setting

H = D + γ·(m₊ on fired cliques − m₋ on unfired ones), γ = level sign. Rule for the sign: a clique is **fired** if every 5-clique (rewrite) containing it has fired, **unfired** if none has, and carries **no sign** otherwise. D₀ = D restricted to the no-sign cliques.

### 21.2 Lemmas

1. **The no-sign cliques are exactly the cliques of the present 3D network** (the 4-cliques shared by a fired and an unfired 5-clique, with their sub-cliques). Proof: by R1 the 5-cliques around a clique are linked through shared 4-cliques containing it. If one is fired and one is not, somewhere along the chain a fired one meets an unfired one, and the 4-clique they share is in the present. The converse is immediate.
2. **Fired and unfired cliques are never joined by D, and a no-sign clique is joined to signed ones only by adding a point.** Proof: adding a point to a clique can only shrink the set of 5-cliques containing it.
3. **Signed cliques cost at least m.** (D_fired + m₊γ)² = D_fired² + m₊², because γ anticommutes with D on any set of cliques.

### 21.3 Theorem

For |E| < min(m₊, m₋), E is an energy of H exactly when it is an energy of

H_eff(E) = D₀ − B₊ᵀ (D_fired + m₊γ − E)⁻¹ B₊ − B₋ᵀ (D_unfired − m₋γ − E)⁻¹ B₋,

with B± the part of D joining the present to fired / unfired cliques (Schur complement; lemma 3 makes the inverses exist). Expanding in 1/m:

**H_eff = D₀ − (1/m₊) Σ_fired x γ_x |∂x⟩⟨∂x| + (1/m₋) Σ_unfired x γ_x |∂x⟩⟨∂x| + O(1/m²)**, where ∂x is the part of x's boundary lying in the present.

- When every such x has one face in the present, the correction is a number on each clique: γ·(n_past/m₊ − n_future/m₋), n = the number of ways to complete the clique by one more point on that side.
- In general it also has terms from "chords": cliques whose points are all still present but which are themselves in the past (every rewrite leaves the clique it destroyed behind as one).

### 21.4 Consequences

1. **Strong wall (m → ∞): the field of the whole history is exactly the field of the present network, with that network's own operator D₀.** m drops out. For the field, readings P and S of section 4 are the same theory. This replaces 20.2's rule for partly actualized cliques: the field lives on the cliques of the present.
2. **No rest energy on any network.** D₀ anticommutes with γ exactly, regular or not. Its zero-cost states are the independent holes of the present network [T: discrete Hodge theorem, Eckmann 1945]. This closes 20.5's "rest energies on an irregular network" in the strong-wall limit.
3. **One speed.** With the spread inner product (20.3), D₀ converges to the continuum operator d + d* of the geometry the network defines, wherever that geometry is smooth [T: Dodziuk 1976; Dodziuk-Patodi 1976, from memory]. All 8 components then share one cone. With entries 0, ±1 they do not (20.3). So the spread rule is adopted as the working inner product.
4. **Where rest energy can come from.** The first correction keeps the level (it commutes with γ), which is the form of a mass term [T: Becher-Joos]. So at first order a rest energy is an imbalance between how a clique was completed in the past and how it can be completed in the future. It vanishes when the two sides balance and m₊ = m₋. Lead only: this is the slot a Higgs-like field would occupy. Not developed.
5. **What this deflates.** The present's 8 components are the ordinary large-scale content of a 3D network's field: 2 left-handed and 2 right-handed two-state particles [T: Susskind 1977, from memory]. "Left turns under one SU(2), right under the other" (20.1) is the standard property of two massless flavours. The wall gives no net handedness. So the weak force's left/right asymmetry is still open and now rests entirely on (a) making the two SU(2)s independent forces (14.3 item 1) and (b) breaking one of them. What 20 does settle is 14.3 item 2: nothing has to be removed by hand, because a 3D network carries half the components of a 4D history.

### 21.5 Numbers that came out before the run was stopped (regular flat history, ring of 12 moments)

Consistent with 21.3: the present has 104 cliques per cell (4, 28, 48, 24 by level) and D₀ has 8 zero-cost states (1, 3, 3, 1). With m₊ = m₋ the 16 lightest states of the full operator have rest energy below 1e-12. With m₋ = 2m₊ the rest energy is 0.146 at m₊ = 32 and 0.037 at m₊ = 128, i.e. proportional to 1/m. `scripts/rcd_v3/present_checks.py` (not run to the end).

### 21.6 Status

- Proved: 21.2, 21.3 and consequences 1, 2, 4. Consequence 3 is a cited theorem with a smoothness condition.
- Working choices (David: whichever is useful): the field lives on the present network; spread inner product. **Changed in 29.4: wall of ordinary strength, not the strong-wall limit.**
- Open, in order: (1) the explicit "rewrite as entity" operator, with each rewrite keeping its own copy of its 5 points, so that the internal symmetry is a field of its own and not tied to the directions of space (17.5 item 1, 14.3 item 1); (2) what breaks the right-handed SU(2) and the apex symmetry; (3) three generations; (4) hypercharge and force strength.

### Sources added in 0.12 (from memory, not opened)

- Eckmann, "Harmonische Funktionen und Randwertaufgaben in einem Komplex" (1945). Dodziuk, Patodi, "Riemannian structures and triangulations of manifolds" (1976). Susskind, "Lattice fermions" (1977).

## 22. Update 0.13 (2026-11-14): the "rewrite as entity" operator, on paper [C unless tagged; no runs]

David [D]: go; is anything new or interesting yet?

### 22.1 The operator

- Rewrite network (19.1): points = rewrites (5-cliques of the history), relations = shared 4-cliques.
- Each rewrite σ keeps its own copy of its five points: V_σ = C⁵. Its states are its 32 sub-cliques, Λ(V_σ).
- Inside σ: D_σ = add a point + remove a point = a(w_σ) + a†(w_σ), with w_σ = the sum of its five points. D_σ² = 5.
- Across a relation ρ (σ before σ'): W_ρ : V_σ → V_σ' identifies the four shared points and sends σ's unshared point to σ' unshared point. T_ρ passes a sub-clique of the shared 4-clique from one copy to the other.
- **D_R = Σ_σ D_σ + Σ_ρ (T_ρ + T_ρ†).** With trivial W and strong T the copies of a clique merge and D_R is the D of the original network.
- Under a basis change g_σ ∈ U(5) at each rewrite, W_ρ → g_σ' W_ρ g_σ⁻¹ and w_σ → g_σ w_σ. So the internal symmetry becomes a field of its own: one U(5) element on each relation of rewrite space (14.1 applied one level up).

### 22.2 Algebra of one rewrite [T: Baez-Huerta 2009 and standard Clifford algebra; the readings are C]

1. Add / remove for the five points generate every operator on the 32 states (Clifford algebra on 10 directions). Pairs of them generate Spin(10). The level sign splits 32 = 16 + 16bar (17.3).
2. For a flip (3 + 2 points), by what is allowed:
   - mixing points of the same role, number of points kept: U(3) × U(2) = the Standard Model group and B − L;
   - also creating or removing pairs within a role: Spin(6) × Spin(4) = SU(4) × SU(2) × SU(2), Pati-Salam.
   So 14.2's Pati-Salam and 17's Standard Model are one structure, and Standard Model = Pati-Salam ∩ U(5).
3. **Left weak force = mixing the two apexes. Right weak force = creating / removing the apex relation, which is the flip itself firing.** Its doublets are (relation not created, relation created). Basis changes of points never change the number of points, so 13.2 (I) applied to points gives a left weak force and no right one. This needs even sub-cliques to have one handedness (item 5).
4. An SU(5) symmetry can break through an adjoint field in exactly two ways: 3 + 2 (Standard Model) and 4 + 1 (SU(4) × U(1)) [T: Li 1974, from memory]. These are the two rewrites of 3D space. In general, rewrites of d-dimensional space ↔ breaking patterns of SU(d + 2). A rewrite's split into destroyed and created clique plays the role of that field.
5. Add the fired mode as a sixth mode obeying R2's sign rule. The 64 states are (fired doublet on even sub-cliques) ⊗ 16 ⊕ (fired doublet on odd sub-cliques) ⊗ 16bar. The operators commuting with Spin(10) are generated by exactly three anticommuting ones: e1 = fire + undo, e2 = their difference, e3 = the total level sign (points and fired mode together), with e1 e2 e3 = i × (level sign of the points). So H = Σ p_i e_i is a massless spin-1/2 particle in exactly three directions, left-handed on even sub-cliques and right-handed on odd ones: one generation with its antiparticles, handedness included. Same algebra as gravity-GUT unification [T: Nesti-Percacci 2009]. Condition: e3 is the total level sign (20.1's wall term). With the fired mode's own sign in its place there is no handedness.

### 22.3 Limits [proved, elementary, unless tagged]

1. **Joined rewrites have no exact continuous symmetry.** Each of a rewrite's five points faces a different neighbour (the one relation that does not contain it), and D_σ singles out w_σ. Nothing in U(5) fixes five separate lines and their sum. So 17.1's U(3) × U(2) is exact only for a rewrite on its own; for joined rewrites it can hold only on average (an emergent symmetry). 17.1's promotion step was marked as an assumption; this is where it fails as an exact statement.
2. **The 3 + 2 splits of neighbouring flips do not match.** A 2 → 3 flip sees the four points it shares with a successor as 2 weak + 2 colour; a 2 → 3 successor sees them as 1 weak + 3 colour. They match only when kinds alternate and the second flip destroys the relation the first created. A history in which every split matches is one where points come in two kinds, with 3 + 2 in every 5-clique. The regular flat history is not one (cells 2134 and 2314 are both 2 → 3 and adjacent).
3. The regular flat history is 5-colourable (every 5-clique has one point of each colour, colour = time mod 5), so its U(5) field is trivial. In general, carrying a rewrite's five points around a triangle returns them unchanged if an even number of 5-cliques surround the triangle and swaps the two outer points if odd [T: Joswig 2002, from memory]. The field's resting value is a permutation, with flux on the odd triangles.
4. Item 5 of 22.2 is the form near one point. On a regular arrangement both orientations occur (18.3 item 3), so handedness in the full spectrum is still not derived.
5. A rewrite's U(5) contains the rotations of the 5-clique itself (its four directions are the point-modes orthogonal to w_σ). So this symmetry is an enlargement of gravity's frame symmetry, not something separate from space. 14.3 item 1 is solved in form only.

### 22.4 Is any of this new [assessment; three searches on 2026-11-14 plus the two of 17.5]

- All the algebra is known.
- Not found: reading SU(5)'s five basis vectors as the five points of a rewrite; the two rewrites as the two breaking patterns; the right weak force as firing. Baez has the 3 + 2 splitting of C⁵, with no link to triangulations.
- It is a dictionary, not a result: no number and no prediction beyond those of SU(5) / SO(10) unification, including the hypercharge miss (17.3). And 22.3 shows the dictionary does not give the Standard Model group as a large-scale symmetry by itself.
- It becomes a result if (a) something makes the split the same everywhere (22.3 item 2), or (b) it yields a number.

### 22.5 Open

1. What gives points two kinds, 3 + 2 in every 5-clique. Asked David.
2. Doubling (22.3 item 4).
3. Unchanged: three generations; hypercharge and force strength; what breaks the apex symmetry.

### Sources added in 0.13

- Nesti, Percacci, "Chirality in unified theories of gravity": https://arxiv.org/abs/0909.4537
- Baez, This Week's Finds 253: https://math.ucr.edu/home/baez/week253.html ; Baez, Huerta: https://arxiv.org/abs/0904.1556
- From memory, not opened: Li, "Group structure of the spontaneously broken gauge theories" (1974); Joswig, "Projectivities in simplicial complexes and colorings of simple polytopes" (2002).

## 23. Update 0.14 (2026-11-14): kinds of points from motif types [proved here, elementary, unless tagged; no runs]

David [D]: kinds can come from motif types. Several motifs of one type and several of another show up as several kinds of points in the next higher space.

### 23.1 What kinds fix

Suppose every point has a kind, X or Y, and every 5-clique has 3 X-points and 2 Y-points. Then:
- Two 5-cliques sharing a 4-clique see its four points the same way (2 X + 2 Y, or 3 X + 1 Y). 22.3 item 2 is solved: the split is the same everywhere.
- Carrying a 5-clique's points around a triangle (22.3 item 3) can only swap two points of the same kind. The resting value of the U(5) field lies inside U(3) × U(2).
- So the split field of 22.2 item 4 is constant, and the Standard Model group is the part of U(5) that the kinds leave unbroken.

### 23.2 No-go: the split cannot be the flip's own [proved]

**Claim.** There is no history in which every 5-clique has 3 X + 2 Y and every rewrite's destroyed and created cliques are its X-triangle and its Y-relation (in either order).

Proof. Take a triangle f with 2 X-points and 1 Y-point. The 5-cliques around f form a ring (R1), f + p_i + p_{i+1}, and each needs one more X and one more Y, so the p_i alternate in kind. In each of these 5-cliques, the two 4-cliques containing f are f + (an X-point), which is 3 X + 1 Y, and f + (a Y-point), which is 2 X + 2 Y. If the rewrite destroys its X-triangle, its inputs are the 3 X + 1 Y cliques and its outputs the 2 X + 2 Y ones; if it destroys its Y-relation, the reverse. Either way one of the two is an input and the other an output. So every rewrite in the ring has one ring-neighbour before it and one after it: the ring is a closed loop in "before". A history has none. ∎

Consequences:
- 22.3 item 2's "matching" histories do not exist. Colour and weak cannot be "what a flip destroys" and "what it creates" throughout a history.
- **Colour and weak have to be properties of the points (kinds), not of what a rewrite does.** 17.1's reading (colour = the triangle of a flip, weak = its apexes) can hold only for those rewrites whose own split happens to agree with the kinds. 22.2 item 3's "right weak force = the flip firing" is limited in the same way; in general the right weak doublet is (Y-relation absent, Y-relation present) in a sub-clique.
- With kinds, a 5-clique can be any rewrite (1 → 4, 2 → 3, 3 → 2, 4 → 1), whatever its kinds.

### 23.3 What kinds require of the lower level

- No 4-clique is all X and no triangle is all Y. So the X-points form a **2D network** and the Y-points a **1D network**, and every 5-clique is **one triangle of the first joined to one relation of the second**.
- In the tower of dynamics spaces: a 4D network made from two lower levels must pair dimensions that add to 3 (joining adds one). The choices are 2D with 1D, giving 3 + 2 and the Standard Model group, or 3D with 0D, giving 4 + 1 and SU(4) × U(1). These are again 22.2 item 4's two patterns. In D dimensions of space the pairings are (D − 1 − k, k).
- Such networks exist and can be regular and local. Example: the regular flat history, with kind set by the moment: three moments of X, two of Y, repeating (any five consecutive moments then hold 3 X + 2 Y, and each 5-clique has one point in each of five consecutive moments).
- Taking every motif type as its own kind (point, relation, triangle, 4-clique, 5-clique as the points of the next space, related when one is part of another) gives five kinds, exactly one of each in every 5-clique [T: barycentric subdivisions are balanced]. That gives consistent labels on any network but no 3 + 2 grouping. A 3 + 2 needs two types with three and two per 5-clique, as above.

### 23.4 Not fixed

1. Points of one kind in a 5-clique still each face a different neighbour (22.3 item 1). U(3) × U(2) is exact only if nothing else distinguishes them, so it still holds on average at best.
2. Handedness (22.3 item 4).
3. No number. Still a dictionary (22.4), now with a sharper condition: the history is woven from a 2D level and a 1D level.

### 23.5 Open

Why the 4D level would pair the 2D level with the 1D level (and not 3D with 0D), and what makes points of one kind exactly interchangeable. Asked David.

## 24. Update 0.15 (2026-11-14): the Higgs and mass terms, and a scorecard of the standard actions [C unless tagged; computed by hand; no runs]

David [D]: getting the actions is the main thing; work on that.

### 24.1 The operator of one rewrite, complete [algebra exact]

States of a rewrite: its 32 sub-cliques × fired or not (22.2 item 5), 64 in all. Two families of operators anticommute with each other and within themselves:

- **three "direction" operators** e1, e2, e3 (fire + undo, their difference, total level sign). They commute with every mixing of the points.
- **ten "point" operators**: add + remove each of the five points, and their differences. For a vector φ of five complex numbers, Φ(φ) = add the combination φ of points + remove it. Φ(φ)² = |φ|².

So the general operator is **H = Σ p_i e_i + Φ(φ), with H² = p² + |φ|²**: a spin-1/2 particle of mass |φ| in three directions. In 22.1's operator, Φ(φ) is the "is part of" term inside a rewrite's own copy, D_σ, with φ = w_σ.

### 24.2 Φ(φ) is the mass (Yukawa) term, and φ is the Higgs field [T for the algebra: Clifford multiplication by the 10 of Spin(10), 16·16·10; the identification with D_σ is C]

- Φ(φ) takes even sub-cliques (left-handed, 16) to odd ones (16bar). Paired with "wedge to the full 5-clique" it is exactly the three mass couplings of SU(5) unification: 10·10·5 (up-type quarks), 10·5bar·5bar (down-type quarks and charged leptons), 1·5bar·5 (neutrinos), all from one field φ and its conjugate, with fixed relative strength.
- Under U(5) at each rewrite φ turns as the five points do (22.1), so it is a field. With kinds (23), φ = (φ_X, φ_Y): three colour components and two weak components. **φ_Y has exactly the Higgs field's charges**: no colour, weak doublet, hypercharge +1/2 (adding one Y-point).
- **What breaks the apex symmetry (17.5 item 3): "is part of" itself.** Any non-zero φ_Y picks one combination of the two Y-points. The mixings of points that leave it fixed are colour and one more rotation, which is electromagnetism. The rest of the weak force is broken. Nothing has to be added.
- One further term is allowed by SU(5): the empty sub-clique ↔ the full 5-clique. It is a mass for the right-handed neutrino alone (the empty sub-clique), which is what makes ordinary neutrinos light in the standard see-saw argument. Lead only.

### 24.3 The Higgs action from the same determinant [T: heat-kernel expansion; Nambu-Jona-Lasinio 1961; Bardeen-Hill-Lindner 1990. Coefficients re-derived by hand and checked against BHL's 144 GeV]

With H² = −∇² + |φ|² + (slope of Φ) + (field-strength term), the expansion of n·ln|det| used in 13.3 gives, per Dirac-equivalent fermion, with L = ln(cutoff² / scale²):

(1 / 16π²) · [ −2·cutoff²·|φ|² + L·( |Dφ|² + |φ|⁴ ) ]

- So φ gets a kinetic term, a quartic self-coupling and a negative mass-squared term, all from the fermion term, with no number put in. One generation counts as 8 Dirac-equivalents (16 two-component fermions, all of mass |φ|).
- Fixed ratios at this order (fermion loops only): quartic coupling = 2 × (mass coupling)², so **Higgs mass = 2 × fermion mass**.
- Size, with the cutoff at the Planck mass and the observed Higgs value put in: fermion mass 88 GeV and Higgs mass 175 GeV if one generation carries the coupling; 51 and 101 if all three do equally. Observed: top quark 173, Higgs 125. The same formula with only the top quark gives BHL's 144.

### 24.4 What is wrong or missing in 24.2 and 24.3

1. **All four members of a generation get the same mass at the smallest scale.** Bottom ≈ tau is roughly right after the known running (predicted ratio about 2.4 at low energy, observed 2.35) [T, from memory]. Top = bottom is wrong by a factor of about 40.
2. **Higgs mass / top mass**: 2 at this order; about 1.1 with the full known corrections [T: BHL]; observed 0.72.
3. **The Higgs value sits at the cutoff** unless the negative mass term is cancelled to 17 digits. In network terms: inside a rewrite, "is part of" would have to be about 10⁻¹⁷ times weaker than passing between rewrites. This is the standard hierarchy problem, not solved.
4. **The colour part φ_X must vanish**, or colour is broken. In 22.1's operator w_σ has equal components on all five points, so this fails as written. It is the standard doublet-triplet problem of SU(5), not solved.
5. Regime: the reading needs rewrites to keep their own copies. In the opposite limit (copies merged, 22.1) the same term D_σ becomes the kinetic operator of 12 and 20, and there is no Higgs. Which regime the rule gives is dynamics.
6. Handedness (22.3 item 4), exact symmetry (23.4 item 1) and three generations are unchanged.

### 24.5 Scorecard: the standard actions from A = n·ln|det D| + θ·χ

All rows assume the network looks like smooth 4D space at large scales (13.5 item 4).

| Term | Where it comes from | Form | Numbers |
|---|---|---|---|
| Fermion (Dirac) action | built into ln det D (13.2) | derived; one speed needs the spread rule (20.3, 21.4) | none to check |
| Gravity (Einstein) | expansion of ln det D (13.3) | derived, right sign | length scale 0.46 Planck lengths per field |
| Vacuum energy | same | derived | Planck-sized; standard unsolved problem |
| Force fields (Yang-Mills) | symmetry elements on relations (14.1); F² appears scale-free only in 4D (13.3) | derived | weak ≈ colour to 6% at the Planck mass; hypercharge off by a third (17.3); overall strength needs far more matter than known (13.4, 15.4) |
| Which forces | two kinds of points, 3 + 2 (23) | conditional on kinds; exact only on average | none |
| Higgs field and its action | φ_Y, the weak-kind part of "is part of" inside a rewrite (24.2, 24.3) | derived in the own-copy regime | Higgs / top = 2 (observed 0.72); value at the cutoff |
| Mass (Yukawa) terms | Φ(φ) (24.2) | derived, all three couplings | bottom ≈ tau roughly right; top = bottom wrong by 40 |
| Electromagnetism left unbroken | follows from any non-zero φ_Y (24.2) | derived | none |
| Left/right asymmetry | fired mode under the sign rule (22.2 item 5) | form near one point only; doubling unsolved | none |
| Three generations | nothing | none | none |

### 24.6 Open, in order

1. Why φ_X vanishes (24.4 item 4). Everything in 24 hangs on it.
2. Top ≠ bottom, and the Higgs / top ratio: both need a second source of mass or a second φ.
3. Unchanged: handedness, three generations, force strength, hierarchy.

### Sources added in 0.15 (from memory, not opened)

- Nambu, Jona-Lasinio, "Dynamical model of elementary particles based on an analogy with superconductivity" (1961). Bardeen, Hill, Lindner, "Minimal dynamical symmetry breaking of the standard model" (1990). Georgi, Glashow, "Unity of all elementary-particle forces" (1974). Chanowitz, Ellis, Gaillard, "The price of natural flavour conservation in neutral weak interactions" (1977), for bottom ≈ tau.

## 25. Update 0.16 (2026-11-14): the colour part of φ, the general mass term, and the first definite numbers [C unless tagged; by hand; no runs]

David [D]: keep working on it. (His question "anything new so far?" is answered in 25.5.)

### 25.1 Why the colour part of φ vanishes (24.6 item 1) [T: vacuum alignment, Peskin 1980 and Preskill 1981, from memory; applied here]

- With unit weights the potential of 24.3 depends only on |φ|², so the direction of φ is undecided.
- With kinds (23) only the symmetry elements of U(3) × U(2) exist on relations. A field that carries a charge gets a positive mass-squared term from each force it feels, in proportion to its charge under that force. At equal force strengths the colour part of φ gets 1.4 units and the weak part 0.9 (colour 4/3 + hypercharge 1/15; weak 3/4 + hypercharge 3/20).
- The fermion term of 24.3 is negative and the same for both. So the weak part turns negative first and takes a value; the colour part stays positive and stays at zero.
- Result: **φ_X = 0, φ_Y ≠ 0, because colour charge costs more than weak charge.** Colour stays unbroken, and the colour partner of the Higgs is automatically as heavy as the cutoff (0.5 units above zero when the weak part is tuned to zero). This is the standard answer to "why the weak force breaks and colour does not" in theories where the Higgs is made, not put in.
- Conditions: kinds are exact enough for the two parts to differ; φ is a field (the own-copy regime, 24.4 item 5); the fermion term lies between the two gauge terms, a window about 55% wide. The size of φ_Y is still the hierarchy problem.

### 25.2 The general mass term once kinds are present [algebra exact]

Put φ along the neutral Y-point y. The mass term adds or removes y. The 32 sub-cliques pair up as (c, c + y), and symmetry under U(3) × U(2) and under particle ↔ antiparticle leaves one free strength for each kind of c:

| c contains | pairs | particle | strength |
|---|---|---|---|
| nothing, or all three X-points and x | 2 | neutrino | c_ν |
| one X-point, or two X-points and x | 6 | down-type quark, 3 colours | c_d |
| x alone, or all three X-points | 2 | electron-type | c_e |
| two X-points, or one X-point and x | 6 | up-type quark, 3 colours | c_u |

- **Four strengths per generation, which is exactly the Standard Model's count.** The strength of "is part of" may depend on what the sub-clique already contains; these are 20.3's inner-product constants.
- Larger symmetry ties them: U(5) gives c_d = c_e (bottom = tau); unit weights give all four equal (24.4 item 1).
- So top ≠ bottom is allowed once kinds break U(5). It is not predicted. With a single φ the ratio up : down would also be the same in every generation, which is wrong (observed about 0.5, 13 and 40), so generations must enter the weights.

### 25.3 First definite numbers, and they miss [T: Bardeen-Hill-Lindner 1990, from memory]

The action has no separate Higgs term, so the Higgs's motion term vanishes at the cutoff. That is the "composite Higgs" condition, and with it the top and Higgs masses are outputs. If only the known particles exist up to the Planck scale: **top ≈ 218 GeV and Higgs ≈ 239 GeV. Observed: 173 and 125.**

- This is the first place the class makes a prediction that does not depend on a reading. It is wrong by 26% and by a factor of 1.9.
- The force terms miss in the same direction (13.4): with only the known particles, the weak and colour forces cannot come from matter at all.
- Both failures say the same thing: **the class needs more fields than the known particles**, by something like the known content several times over. More fields lower both predicted masses and raise the force terms. Whether one amount fixes both is not worked out. David's multiplicity from motif counts (15.5, 16.3) is the candidate source; it has not produced a count.

### 25.4 Remark: full join [proved, elementary]

If every X-triangle is joined to every Y-relation (X-moves and Y-moves commute), then on the cliques D = D_X + (level sign of X) · D_Y, the two parts anticommute, and D² = D_X² + D_Y². The 5-cliques are then arranged as the product of a 2D network and a 1D network: 3 dimensions, each 5-clique a triangular prism with 3 side faces (X) and 2 end faces (Y). This is too rigid for real space (no curvature except inside X), and for a general two-kind network (23.3's example) the arrangement is 4-dimensional. Recorded, not used.

### 25.5 Is anything new [answer to David]

No new result. Known: every term of 24.5 and its failures; the algebra of 22 and 24; 25.1; 25.3's numbers. Possibly new, as readings only: the five basic charges as the five points of a rewrite, with the two rewrites as the two breaking patterns; the Higgs field as the weights of "is part of" and the four mass strengths as its dependence on the sub-clique; right weak force as firing; 23.2's no-go. None of these is a prediction. The one real prediction (25.3) is the known composite-Higgs one, and it fails without extra fields.

### 25.6 Changes to the scorecard (24.5)

- Higgs field: colour part now explained (25.1), conditional.
- Mass terms: four strengths allowed (25.2); top = bottom no longer forced, nothing predicted.
- New row. Top and Higgs masses with known particles only: 218 and 239 against 173 and 125 (25.3).

### 25.7 Open, in order

1. Multiplicity: how many fields, from what. Both failed numbers and the force strength depend on it.
2. Handedness; three generations (now also needed for 25.2); what makes same-kind points interchangeable; hierarchy.

### Sources added in 0.16 (from memory, not opened)

- Peskin, "The alignment of the vacuum in theories of technicolor" (1980). Preskill, "Subgroup alignment in hypercolor theories" (1981).

## 26. Update 0.17 (2026-11-14): the hard part as an algebraic question [C unless tagged; the cited results are from memory, not re-opened]

David [D]: focus on the hard part: a rule for summing over geometries that produces spacetime. Can it be made an algebraic question?

### 26.1 Where the hard part sits

24.5's rows all assume spacetime. That half is known (Sakharov 1967; Chamseddine-Connes 1996). The hard half is (1) a well-defined sum over geometries, (2) smooth 4D spacetime as its output, (3) testable numbers. The network and the rule supply (1). (2) is open, and 12.8 failed it at small size.

### 26.2 Yes: two algebraic forms, which are one condition

1. **Path independence.** Rewrites form an algebra with known relations: rewrites that do not compete commute (19.1, proved), and competing ones satisfy fixed identities (for flips of 2D space, the five-step "pentagon" identity; for 3D space, its higher versions) [T: Pachner 1991; Penner's Ptolemy groupoid]. A rule is path independent when its weights respect those relations: any two sequences of rewrites between the same two networks get the same total weight. If the local steps of a theory of geometry are path independent, its large-scale form is Einstein's gravity, uniquely [T: Hojman-Kuchař-Teitelboim 1976] (16.2).
2. **Level independence** (David's axiom, 11.2): the weights reproduce themselves when a region is subdivided and summed over.
3. These are the same condition: a discrete sum keeps the symmetry behind path independence exactly when it does not depend on the subdivision [T: Bahr-Dittrich 2009; Dittrich 2012].

So "does the rule produce spacetime" becomes "do its weights satisfy these identities". That is algebra, with no statistics in it.

### 26.3 What is solved

| Case | Exact solutions of the identities | Result |
|---|---|---|
| 1D space (2D histories) | all found: matrix integrals, transfer matrix | 2D quantum geometry; our 2D results (11.8a) are instances |
| 2D space (3D histories) | all found: the 6j-type symbols | **exactly 3D quantum gravity** [T: Ponzano-Regge 1968; Turaev-Viro 1992; Witten 1988] |
| 3D space (4D histories) | families known (Crane-Yetter 1993 and later) | 4D theories with no gravitational waves |

- Exact solutions always give theories with no local waves ("topological"). In 3D that is correct, because 3D gravity has none. In 4D it is not.
- Our own exact pieces are of this kind: χ is unchanged by every rewrite (11), and among count actions a·points − b·5-cliques exact invariance forces a = b = 0 (adding a point changes the counts by 1 and 4; a 2 → 4 flip by 0 and 2). The level-signed determinant (12.4) is the other exact piece; it is the known topological invariant of this type [T: Reidemeister torsion; Schwarz 1978].
- So the exact axioms select the exactly solvable point, and that point has no gravity waves in 4D. This is 12.1's conclusion again, from the algebraic side.

### 26.4 The precise open question in 4D

4D gravity needs the identities to hold **at large scales only**, with the short-scale violation being the gravity waves. Known ways to say this:
- a fixed point of zooming out that is not exact at any finite scale (what CDT's second-order transition and "asymptotic safety" would be) [T, evidence only];
- **an exact solution plus a constraint**: 4D gravity is the wave-free theory with one condition added, namely that its field on triangles is built from a field on relations [T: Plebanski 1977]. Every 4D "spin foam" model is an attempt at this, and none has been shown to give spacetime.

Other algebraic forms, for the record: the sum over all 4D gluings is one tensor integral, solvable only in the limit dominated by tree-like networks, which is not spacetime [T: Gurau 2011; Gurau-Ryan 2013]; and the target itself is algebraic (a smooth space is characterised by conditions on its operator D) [T: Connes 2008].

### 26.5 Where our class stands

- Kinematic half of path independence: holds (19.1).
- Weights: each rewrite's weight is e^(ΔA) for one function A, so the product of weights along any path depends only on its ends. The bulk of a history then carries no weight of its own; all the weight is in how many histories there are and in the per-step normalisation 1/Z. So the rule as stated is of the exactly solvable (wave-free) type, with A acting as a boundary term. This matches Hořava's "detailed balance" construction [T: Hořava 2009] (16.2), which is known not to give Einstein's gravity without a further term.
- Lead [C]: the constraint in Plebanski's form says "states on triangles are built from states on relations". In this framework every higher clique is built from its points, and D ("is part of") is what ties the levels. So the class may already be of the "exact solution + constraint" form. Not shown.

### 26.6 Next, on paper

1. Write the rule's local steps as operators and compute what two competing flips give in each order, for the smallest cases. Find which weights in our class make the two orders agree, and what the leftover term is when they do not.
2. Check whether "higher states are built from lower ones" (D) acts as Plebanski's constraint on the exact solution with symmetry elements on relations.

### Sources added in 0.17 (from memory, not opened)

- Hojman, Kuchař, Teitelboim, "Geometrodynamics regained" (1976). Ponzano, Regge (1968). Turaev, Viro (1992). Witten, "2+1 dimensional gravity as an exactly soluble system" (1988). Crane, Yetter (1993). Plebanski, "On the separation of Einsteinian substructures" (1977). Bahr, Dittrich, "(Broken) gauge symmetries and constraints in Regge calculus" (2009). Gurau, Ryan, "Melons are branched polymers" (2013). Connes, "On the spectral characterization of manifolds" (2008). Schwarz, "The partition function of degenerate quadratic functional and Ray-Singer invariants" (1978).

## 27. Update 0.18 (2026-11-14): what exactly has to be derived for spacetime, and how far argument alone gets [C unless tagged; arguments only, no runs]

David [D]: no computations. Think of what exactly needs to be derived, and try that.

### 27.1 The statements needed

For the rule to give spacetime with Einstein's gravity, five statements have to hold. Given them, in four dimensions (R6), Einstein's equations with a cosmological term are the only possibility [T: Lovelock 1971; HKT 1976].

1. **No global order.** Which of two unrelated rewrites came first is not a fact.
2. **No preferred slicing** of a history into "space at one moment".
3. **Waves.** Change travels at a finite speed and can oscillate.
4. **Flat space is stationary.** Refining a flat region changes no weight.
5. **Roughness stays small.** Irregularity at the smallest scale does not grow into crumpling or branching.

### 27.2 Statement 1: derived

Premises: the rule depends only on the present state (1.1), and unrelated regions evolve independently (axiom 3, additivity). Then the waiting time for a region's next rewrite cannot depend on other regions or on how long it has waited. That is the defining property of independent memoryless clocks: every available rewrite r fires on its own clock at rate e^(ΔA_r). "Pick the next rewrite with probability e^(ΔA)/Z" is the same process listed one event at a time [T: jump chain of a Markov process]. The listing order of unrelated rewrites is not in the network, and only relations exist (the invariance premise), so it is not a fact. A history is the set of rewrites with their before/after order (19.1), not a sequence.

### 27.3 Statement 2: derived in form

- A history is then a 4D network with a before/after order and nothing else (17.1, 19.1). Its weight can depend only on that.
- Rewrites cannot change the topology of space [T: Pachner 1991]. So space never splits or branches in time. That is what the layer rule (12.2, one of the four provisional rules of 12.6) was needed for. **In the steps-as-time picture the layer rule can be dropped**: its job is done by a derived property, and no slicing is preferred.
- Caveat: whether a before/after order without layers gives a smooth phase is part of statement 5. Evidence from one study in 2+1 dimensions says it can [T: Jordan-Loll 2013, from memory].

### 27.4 Statement 3: forces signed weights [T: spectrum of a reversible Markov process]

If the rule's steps are what is experienced as time and the weights are plain probabilities from one function A, the process is reversible, and a reversible process only relaxes: every disturbance decays without oscillating. So no light, no gravity waves, no matter waves. The same generator with signed weights does give waves. So 14.3's signed weights (accepted by David) are required, not optional. **Withdrawn in 37.2: positive weights give waves by the standard reconstruction.** Path independence (16.2, 26.2) is then a further condition on those weights; 16.2's caveat about the size-versus-shape number stands.

### 27.5 Statement 4: the size term is the cosmological constant, and level independence fixes it

- 13.2 left one term free: a multiple of the size (the number of cliques), from the unit in which D is measured. 13.2 called it "a choice of unit, not a physical number". **Correction: once the size of the network can change, that term decides whether space grows, so it is the cosmological constant.** It is the one free number left in the class.
- Level independence (11.2) applied to a flat region: the same flat space at two zoom levels must have the same weight. That is statement 4, and it is one equation for the one free term. So the axiom fixes the unit of D.
- What is left of the count part of the action is then pure curvature: weight (a − b)/(1 + ρ) per field on (points − ρ·5-cliques), where a and b are 12.4's two numbers and ρ ≈ 0.049 is the flat-space ratio of points to 5-cliques [T: Regge 1961 for ρ]. From 12.4's values this is about **0.2 to 0.3 per field, with the right sign** for gravity. It is the difference of two fitted numbers, so it is rough.
- Caveats. (a) This is the same step every discrete approach takes when it tunes its volume term to the critical value; here an axiom gives the reason. (b) With fluctuations the condition also includes the count of networks, so the exact value of the unit is not the one above. (c) It gives a cosmological constant of exactly zero at large scales, not the small observed value.

### 27.6 Many fields make the sum classical [T: Tomboulis 1977; Smolin 1982, from memory]

The field term is n times a fixed functional; the count of networks does not grow with n. For large n the sum is dominated by networks at which the action is stationary. With 27.5 that includes flat space, and with 27.3 and 27.4 its small disturbances are Einstein's gravity waves. This is the third independent place where the class asks for many fields (13.4 force strength, 25.3 top and Higgs masses, and here).

### 27.7 Statement 5: what is left to derive

**With the unit fixed by 27.5 and enough fields, smallest-scale irregularity stays bounded.**

- Argument alone does not reach it. On networks with all relations equal there is no perfectly flat arrangement (4.77 5-cliques would have to fit around each triangle), so flat space is flat only on average, and whether the unavoidable roughness stays local depends on how many rough networks there are against how strongly the action disfavours them. That is a counting question.
- It is the statement every approach to quantum gravity is missing (26.1).
- What is known from others' simulations of layered models [from memory]: a smooth phase exists for curvature weight about 2 to 4.5. At 0.2 to 0.3 per field that is roughly 8 to 20 fields. The known particles amount to about 6 fields of this kind (a generation is 8 Dirac-equivalents, a field here is 4). Indicative only: those numbers are for layered models with a second parameter that 27.3 removes.

### 27.8 Status of the chain

axioms → local clocks (27.2) → history = ordered 4D network, no layers (27.3) → signed weights (27.4) → unit fixed, zero cosmological term, curvature weight positive (27.5) → many fields give the classical limit (27.6) → **[statement 5, open]** → Einstein's equations (Lovelock) → 24.5's scorecard.

Inputs still assumed: four dimensions (R6, needs R4), the gluing rule (R1), enough fields (multiplicity, 25.7 item 1). **29.1: this chain mixed two readings of the rule; read 29 before relying on it.**

### Sources added in 0.18 (from memory, not opened)

- Lovelock, "The Einstein tensor and its generalizations" (1971). Jordan, Loll, "Causal dynamical triangulations without preferred foliation" (2013). Tomboulis, "1/N expansion and renormalization in quantum gravity" (1977). Smolin, "A fixed point for quantum gravity" (1982). Regge, "General relativity without coordinates" (1961).

## 28. Update 0.19 (2026-11-14): statement 5 by argument [C unless tagged; arguments only, no runs]

David [D]: go.

### 28.1 What the field weight rewards [T: matrix-tree theorem; ln det = trace of ln]

For the lowest level (points and relations) the field weight is exact:

**weight = (number of points) × Π over points of (relations per point) × exp(− Σ_k R_k / k)**,

where R_k is the total chance that a random walk on the network is back at its starting point after k steps (walks stopped at one fixed point, which is the usual way of removing the zero mode).

- **First factor: evenness.** For a fixed total number of relations, the product is largest when every point has the same number (arithmetic-geometric mean). A crumpled network has a few points related to almost everything and many with few relations, so it is the most strongly suppressed.
- **Second factor: no returning.** Walks return often on tree-like networks and rarely in a space of several dimensions (the chance falls as k^(−d/2) for dimension d). A branched network is tree-like (its dimension by this measure is 4/3 [T]), so it is suppressed.
- With n fields both factors are raised to the power n.
- 12.7's fit found the first factor on every level, with total power about 4 ("the weight goes roughly as (relations per point)⁴"). This is what that term was.
- Curvature enters here too: negatively curved space lets walks escape faster. That is the count part of the weight (27.5) seen from this side.

So the two known ways a sum over networks fails, crumpling and branching, are each disfavoured by one factor of the field weight, more strongly the more fields there are.

### 28.2 The old 4D test, re-read

- 12.8 ran with D's entries 0, ±1 (unit 1). In that unit each field rewards a new point by about 5.4, and branching is what over-rewarding points produces. That was the failure reported.
- 13.2's size term is a multiple of the number of cliques, and that number is about 6 × (points + 5-cliques), so it contains the points. **Changing the unit of D therefore changes the reward per point, even at fixed volume.** I had treated the unit as affecting only the volume term. With the unit fixed by 27.5 the reward per point is 0.2 to 0.3 per field (same number as 27.5's curvature weight).
- So that failure came from the unit. It is not a failure of the class with the unit fixed.
- Not rescued: the layered run had a second problem, the time/space asymmetry (about −0.1 per field against a needed positive value). The unit does not touch it, because the size term treats both kinds of 5-clique alike. 27.3 removes layers, and without them that parameter does not exist in the same form. Whether its job still has to be done by something is open.
- The old run cannot be reused for the new unit; a rerun would be a simulation.

### 28.3 What statement 5 has become

**There is a number of fields above which evenness and non-returning win over the sheer number of uneven networks.**

- Direction: argued (28.1), for both failure modes, with the point reward no longer excessive (28.2). **Downgraded in 29.6.**
- The number itself is a counting question: how fast the number of uneven networks grows against the n-th power of the suppression. Argument alone does not give it. 27.7's rough range (8 to 20 fields) is the only estimate, and it rests on layered models.
- For very many fields the claim is the classical limit (27.6) and is safe in the usual sense: fluctuations fall as 1/n [T: Tomboulis 1977]. The open part is how low n can go.

### 28.4 What is left to derive, in order

1. Whether something must still do the job of the time/space asymmetry once layers are gone (28.2). This is the one place where the only test we have still says no.
2. The threshold number of fields (28.3).
3. Why there are that many fields (multiplicity; needed also for force strength and for the top and Higgs masses).
4. Inputs still assumed: four dimensions, the gluing rule.

### Sources added in 0.19 (from memory, not opened)

- Kirchhoff's matrix-tree theorem. Jonsson, Wheater, "The spectral dimension of the branched polymer phase of two-dimensional quantum gravity" (1998), for 4/3. McKay, "Spanning trees in regular graphs" (1983), for evenness maximising the tree count.

## 29. Update 0.20 (2026-11-14): the chain used two different weights for a history; sorting them out [C unless tagged; arguments only, no runs; three published results checked]

### 29.1 The problem

27.2 to 27.4 argued with the rule acting on the present 3D network (steps are time; section 4's reading S). 27.5 and 28 used numbers from the field weight of a whole 4D history (reading P, 12.4). These are different weights. Each case separately:

### 29.2 Case S: the rule sees only the present

- **Weight of a history** [elementary]: each available rewrite fires at rate e^(ΔA); summed over firing times, a history's weight is the product of the per-step normalisations. The history carries no weight of its own, so there is no time/space number at all.
- **Long-run weight of a present** is |det′D_Σ|^(2n). On a 3D network [proved here; checked by hand on the smallest 3-sphere]: |det′D| = (points) × (4-cliques) × (spanning trees × spanning trees of the dual)². So the present is weighted by (trees × dual trees)^(4n).
- **Published test at 4n = 1** [T: Budd and Németh 2025, arXiv:2507.01604]: the plain tree-pair weight keeps the old branched and crumpled phases with a first-order jump; their new phase appears only with two extra couplings at negative values. This corrects 9a.
- Continuum: the weight is 4n·ln det′Δ (scalar Laplacian) + local terms. The round 3-sphere is a local maximum of the scale-free part at fixed volume [T: Okikiolu 2001], but the local curvature term dominates at long wavelengths, so round space is a saddle unless that term is tuned to zero.

### 29.3 Case S fails for gravity

**37.5: it fails only inside the horizon; on the largest scales it is the correct late-time state of an expanding universe.**

- A disturbance's frequency comes from the second variation of the weight. ln det gives kernels in p² (local) and |p|³ (scale-free), never |p|. So **gravity waves have ω ∝ p² or p³: not relativistic.** A size term only adds a constant inside a perfect square; it gives no relativistic range inside the horizon. 16.2's second bullet is withdrawn and 15.4 item 6 stands. This is the known failure of Hořava's detailed-balance form, where the bare cosmological constant also comes out at least 60 orders too large [T: Vernieri, Sotiriou 2012, arXiv:1212.4402].
- Light is fine in this case (its kernel is ∝ |p|). 15.4's α = 8/(πN) belongs to this case and goes with it.
- So 27.4's "waves" holds for light but not for gravity under S. The strong-wall choice of 21 is exactly case S for the field.

### 29.4 Case P: a fired rewrite keeps a weight of its own

- If the fired past stays part of the state (David: actualized rewrites are entities; decision P), the weight of a history is (field weight of the 4D network)^n × a timing factor. On smooth histories the field weight gives Einstein's form with the right sign (13.3), which is the shape the present's vacuum weight needed in 29.3.
- **The wall must be of ordinary strength.** With wall strength m the past is a heavy field; its determinant keeps the covariant curvature term with a reduced coefficient (about 0.15 at m = 1, giving a length scale near 0.18√n Planck lengths, rough). As m → ∞ that term vanishes and case S returns. So 21's working choice changes to m of order 1: the past carries gravity's weight, the present carries the light states.
- Costs: (1) zero rest energy is no longer exact on irregular networks (21.4 item 2 holds only as m → ∞); the first correction (past/future imbalance) is back. (2) Memory reaches about one step: each rewrite's weight depends on how many rewrites surrounded the triangle it buries. This is still "only the present" if the state is the 4D network.
- 27.4 stands in this case: positive rates alone give only decaying correlations, so signed weights are still required.

### 29.5 The time/space number without layers (28.4 item 1)

- [proved, elementary] In an unlayered history every point is added once and removed once, so there are 2N0 point moves, and the flips 2→3 and 3→2 each number N4/2 − N0 (check: the regular flat history has 1 point, 24 rewrites per cell, so 11 + 11 flips, as 19.2). **So plain counts carry no third number; the layered Δ has no separate meaning here.**
- Its job, if it is needed, can only come from non-count terms: the field's evenness factor (28.1), or the timing factor (the number of orders in which the history could have been built, times the per-step normalisations; these roughly cancel, leaving a local, parameter-free weight on the before/after structure). The timing factor is the only place time and space differ without layers. Lead only.

### 29.6 The one published test of the evenness factor points the wrong way [T: Asaduzzaman, Catterall 2022, arXiv:2207.12642]

- They weight unlayered 4D networks by Π over points of q^β (q = 5-cliques at the point) and e^(κ·points). Critical line: β = 0.14 at κ = 2, 0 at 2.5, −0.13 at 3, down to −0.56 at 5. Along it the transition softens and the dimension approaches 4.06 ± 0.64 as κ grows. **The 4D-like end is at negative β.**
- Sign-flipping fields give positive β (28.1's first factor, exponent on degrees positive, roughly 2n to 4n). The unit of D can move the network onto the critical line (it shifts κ), but not to negative β. So on this evidence the class sits at the first-order end, away from 4D-like behaviour. Ordinary (boson) fields give negative β; a mixed content gives the difference. Lead only.
- Caveat: their networks have no before/after order. Whether the order (and the timing factor) changes this is unknown.
- Also: positive β rewards more points at fixed volume (Π q is largest with more, smaller q), which pushes toward branching. 28.1's "evenness suppresses crumpling" is right, but the same factor favours branching unless the unit offsets it.
- 28.3's "direction: argued" is downgraded to "argued for crumpling; against, on published evidence, for the 4D-like end".
- With the count of networks included (about 1.15 per 5-clique), 27.7's estimate moves from 8 to 20 fields to about 10 to 30. Least reliable number in the spec, and 29.6 undercuts the premise it rests on.

### 29.7 Status of the chain (replaces 27.8)

axioms → local clocks (27.2) → history = ordered 4D network, no layers (27.3) → signed weights (27.4) → fired rewrites keep weight, wall of ordinary strength (29.4) → Einstein's form on smooth histories (13.3) → **[open: do ordered unlayered histories with weight (field weight)^n × timing factor reach a smooth 4D phase? The nearest published test points the other way (29.6)]**.

Working choice for David to confirm: a fired rewrite keeps a weight of its own (wall of ordinary strength).

### Sources added in 0.20

- Budd, Németh, "Phases of tree-decorated dynamical triangulations in 3D": https://arxiv.org/abs/2507.01604
- Asaduzzaman, Catterall, "Euclidean dynamical triangulations revisited": https://arxiv.org/abs/2207.12642
- Okikiolu, "Critical metrics for the determinant of the Laplacian in odd dimensions", Ann. Math. 153 (2001): https://arxiv.org/abs/math/0103239
- Vernieri, Sotiriou, "Hořava-Lifshitz gravity with detailed balance": https://arxiv.org/abs/1212.4402

## 30. Update 0.21 (2026-11-14): a family that fixes three sign problems at once [C unless tagged; arguments only, no runs]

David [D]: the goal is the family of models that does everything correctly.

### 30.1 Three sign problems with one cause

With every level of the field fermion-type (n·ln|det D|, all levels weighted alike):
1. vacuum energy is Planck-sized (24.5);
2. the evenness term at points has the sign that sits at the wrong end of the only published unlayered test (29.6);
3. gravity has the right sign (13.3).
With levels alternating in sign and equal in size (the level-signed weight, 12.4), all local terms vanish: no vacuum energy, no evenness term, and no gravity. That is the topological point of 26.3, and the forced action χ is of this type.

### 30.2 The family: statistics set by level

D = d + d* is exactly the supercharge of supersymmetric quantum mechanics, with level parity as fermion number and χ as the Witten index [T: Witten 1982]. So give the field on k-cliques boson-type statistics for even k and fermion-type for odd k, with multiplicity m_k:

weight = θ·χ + Σ_k c_k ln det′ L_k(U),  c_k = −(−1)^k m_k  (c > 0 fermion-type, c < 0 boson-type).

Large-scale coefficients per level in 4D [T: Gilkey; k-forms have C(4,k) components and a1 = C(4,k)/6 − C(2,k−1) in units of curvature; the alternating sums of a0 and a1 vanish by the local index theorem]:
- vacuum energy ∝ Σ c_k C(4,k)
- gravity ∝ Σ c_k a1_k (right sign = negative here, the all-fermion value being −4/3)
- evenness exponent at points ∝ c0 (28.1: the level-0 determinant is Π(relations per point) × return terms) **Corrected in 34.1: the b part cancels exactly across levels, so the exponent that matters is −3t.**

Take the multiplicities symmetric under level reversal (m0 = m4 = a, m1 = m3 = b, m2 = c; the present-wall symmetry of 20.2). Then [elementary]:
- **vacuum energy zero ⟺ c = (4b − a)/3**
- **gravity right sign ⟺ b < a** (coefficient (2b − 2a)/3)
- **evenness exponent negative (the 4D-like end, 29.6) ⟺ points boson-type**: automatic.

All three hold for **m = (b + 3t, b, b − t, b, b + 3t), whole numbers b ≥ t ≥ 1**, for example (4, 1, 0, 1, 4) and (5, 2, 1, 2, 5).
- t = 0 is the topological point (equal sizes): the forced action. **Gravity's strength is proportional to t, the deformation away from it.** This is 26.4's "exact solution + deformation" in concrete form.
- Since the vacuum term cancels, the unit of D is no longer spent on it (27.5). It is free to put the network on the critical line (28.2), and boson-type points place that line at its 4D-like end.

### 30.3 Costs and limits

1. **Reinterprets R2/R3.** The sign under odd relabeling was read as fermion exchange for every level (12.2). Here level parity sets statistics. Needs David's decision. **David 2026-11-14: accepted ("sure, if it helps"). 31.1 realises it with no wrong-statistics fields.**
2. **It is close to known physics.** p-form fields with a scalar supercharge acting as d are the "twisted" lattice supersymmetry of Catterall, Kaplan and Ünsal [T, from memory]. With m_k unequal it is not exact supersymmetry: only the vacuum term balances. That the vacuum term cancels and gravity's does not is the known pattern of induced gravity with boson-fermion balance [T, from memory].
3. **Boson-type components on even levels must not show up as light particles** that are not observed. If they come with masses near the cutoff, fine. Not shown.
4. m_k are not derived; they are the family's whole-number parameters (b, t). David's motif counts are the candidate source. More components per level also raise the force terms and lower the composite top and Higgs masses (25.3), which is the direction both need.
5. The evenness argument uses the level-0 term only; other levels add evenness terms on relations and triangles, whose signs alternate too. 29.6's test had no before/after order.
6. Whether ordered unlayered histories reach smooth 4D is still open; the sign of the nearest evidence is now on our side, not proved.

### 30.4 The family as it stands

| Ingredient | Choice | Status |
|---|---|---|
| State | 4D network with before/after order, gluing rule; fired rewrites keep weight; wall of ordinary strength | 27.2–27.3, 29.4 |
| Kinds | two kinds of points, 3 + 2 per 5-clique (motif types) | 23 |
| Symmetry | U(5) per rewrite on relations; kinds leave U(3) × U(2) | 22, 23 |
| Weight | θχ + Σ c_k ln det′ L_k, c_k = −(−1)^k m_k, m = (b + 3t, b, b − t, b, b + 3t) | 30.2 |
| Unit of D | sets the critical line | 28.2, 30.2 |
| Weights are amplitudes | signed | 27.4 |
| Whole-number parameters | b, t (and θ) | open: what sets them |

Open, in order: (1) David's decision on 30.3 item 1; (2) whether the boson-type components are heavy; (3) smooth 4D; (4) handedness, three generations; (5) what sets b and t.

### Sources added in 0.21 (from memory, not opened)

- Witten, "Supersymmetry and Morse theory" (1982). Gilkey, "Invariance theory, the heat equation and the Atiyah-Singer index theorem" (1984). Catterall, Kaplan, Ünsal, "Exact lattice supersymmetry" (2009).

## 31. Update 0.22 (2026-11-14): what the family contains, and why its extra bosons are heavy [C unless tagged; arguments only, no runs]

David [D]: level parity may set statistics ("sure, if it helps"); the goal now is to get something, and conciseness comes later.

### 31.1 The family's fields, with no wrong-statistics fields [elementary]

A first-order field cannot mix levels of different statistics (its action would be odd), so the weight Σ c_k ln det′ L_k has to be read as fields with the right spin and statistics. Write c_k = n/2 + δ_k, where n Kähler-Dirac fields (the fermions of 12, first-order, all levels) give n/2 on every level, and δ_k are extra second-order fields on k-cliques: boson-type if δ_k < 0, wrong-statistics (ghost-like) if δ_k > 0.

- No ghosts on odd levels needs δ_odd = b − n/2 ≤ 0. Take **n = 2b**: then δ_odd = 0.
- Even levels: δ0 = δ4 = −(2b + 3t), δ2 = −(2b − t), all negative: ordinary bosons.

So the family is: **2b Kähler-Dirac fermion fields, plus (2b + 3t) scalar fields on points, (2b − t) fields on triangles (antisymmetric-tensor type), and (2b + 3t) scalar fields on 5-cliques.** Every field has the right statistics. Level parity decides only where the extra bosons live.

- **b counts generations.** Kähler-Dirac fields are anomaly-free in pairs and a pair has the component count of one generation with a right-handed neutrino (R7, inference). So n = 2b means b generations. **With three generations, b = 3 and the only remaining parameter is t = 1, 2 or 3.**
- Smallest member, b = t = 1: one generation + 5 scalars on points + 1 tensor field on triangles + 5 scalars on 5-cliques. (Withdrawn in 32.1: a single field on points already gives a 5 in every rewrite, so the count 5 is not the link.)
- Gravity's sign holds even if the bosons are weakened (31.2): the fermion part alone gives −(4/3)·b and the boson part adds (4b − 6t)/3; the total (2b − 2a)/3 = −2t is negative, and weakening the bosons moves it toward −(4/3)·b, which is also negative.

### 31.2 Why the extra bosons are heavy [standard naturalness reasoning, T; applied here, C]

On the present (the wall of 20 and 29.4):
- fermion-type states are held at zero mass by the index of D (exactly as m → ∞, approximately at ordinary m; 21.4, 29.4);
- symmetry fields on relations are held massless by local invariance (14.1);
- scalar and tensor fields have nothing holding them: a mass term is allowed by every symmetry and there is no index. So they take masses at the cutoff unless tuned.

**So the light spectrum is: fermions from the index, symmetry fields, and only those scalars that are tuned.** That is the structure of the Standard Model, where the one light scalar (the Higgs) is the tuned one, which is the hierarchy problem. 30.3 item 3 is answered by argument: the extra bosons do not appear at low energy.

What survives and what does not:
- The evenness sign survives: it comes from degrees of about 26 at each point, and a boson mass of order 1 in lattice units barely changes Π(degree + mass²).
- Gravity's sign survives (31.1).
- **The vacuum balance does not survive exactly:** heavy bosons leave a vacuum term of order (their mass)⁴, the standard problem of broken boson-fermion balance. The large-scale cosmological term is then set by level independence (27.5), as before. So 30.2's "the unit is free for the critical line" no longer holds; the unit is fixed by the vacuum condition, and where the network lands on the critical line becomes an output.

### 31.3 Family table update (replaces the Weight row of 30.4)

| Ingredient | Choice |
|---|---|
| Fermions | 2b Kähler-Dirac fields (b generations) |
| Bosons | (2b + 3t) on points, (2b − t) on triangles, (2b + 3t) on 5-cliques; heavy (31.2) |
| Parameters | b = 3 (observed), t ∈ {1, 2, 3}, θ |

### 31.4 Open, in order

1. Where the network lands on the critical line, now an output (31.2): smooth 4D.
2. Handedness (doubling), and whether b = 3 can be derived instead of observed.
3. Whether a rule that already has the scalar on points (24.2's φ, the Higgs) can be one of the 2b + 3t point scalars, tuned light.

## 32. Update 0.23 (2026-11-14): the Higgs is a point scalar of the family; handedness reduced to a known problem [C unless tagged; arguments only, no runs]

David [D]: go.

### 32.1 The Higgs is one of the family's point scalars [elementary]

- A field with one complex value per point, read inside one rewrite's own copy (22.1), is a vector of five values, one per point. Under the rewrite's U(5) it turns exactly as the five points do. **So every scalar field on points is automatically a 5 of each rewrite's U(5).** This is what 24.2 needed φ to be and did not supply.
- The coupling Σ_points φ(p) · (add p + remove p) inside each rewrite is allowed: fermion × fermion × boson is even under level-parity statistics (31.1), and it is invariant under U(5). It is exactly 24.2's mass term Φ(φ). So the family's point scalars give the Higgs field and its couplings to all three kinds of fermion, with the four strengths of 25.2.
- With kinds, vacuum alignment (25.1) gives the weak part a value and keeps the colour part at zero.
- The Higgs is then the one point scalar that is tuned light (31.2). The hierarchy problem is not solved, but it is located: one tuning among the 2b + 3t point scalars.

### 32.2 Handedness [T for the facts; the mapping is C]

- What the Standard Model needs is that the force fields act differently on left and right, not that one handedness is missing. The family already distinguishes them: the left weak force is a change of basis among points and is carried by the symmetry elements on relations; the right one changes the number of points and is not (22.2 item 3).
- The known obstacle: on a lattice each fermion comes with a mirror partner of the opposite handedness and the same charges (Nielsen-Ninomiya), which makes the forces act alike on both. The Kähler-Dirac pair of the family is exactly one generation plus its mirror.
- The most promising known way out is **symmetric mass generation**: give the mirror a mass through interactions among several fermions, without breaking any symmetry. It is known to be possible exactly when the content is free of all anomalies, which holds for 16 fermions per generation and fails for other counts [T: Wang-Wen 2013; Tong 2021; Butt-Catterall et al. 2021, from memory].
- The family has the ingredients: (i) 16 + mirror per generation; (ii) heavy bosons, whose exchange produces interactions among several fermions; (iii) a separate place for the mirror (the beginning of the history, 20.1). Not shown: that the interactions act on the mirror and not on the light half, and that they are strong enough there.

### 32.3 Three generations

Nothing derives b = 3. Anomaly cancellation works generation by generation, so it allows any b. Recorded as an input.

### 32.4 Scorecard rows changed (24.5)

| Term | Before | Now |
|---|---|---|
| Higgs field | φ assumed to be a field (24.2) | a point scalar of the family, automatically a 5 (32.1) |
| Left/right asymmetry | form near one point only | reduced to symmetric mass generation of the mirror, which the family's content permits (32.2) |
| Three generations | nothing | input b = 3 (32.3) |

### 32.5 Open, in order

1. Smooth 4D (where the network lands on the critical line).
2. Whether the heavy bosons' interactions gap the mirror half and not the light half.
3. What sets t.

## 33. Update 0.24 (2026-11-14): counting the family's numbers; nothing continuous is left free [C unless tagged; arguments only, no runs]

David [D]: go.

### 33.1 What level independence demands

Level independence (11.2) means the weights look the same after zooming out. For a sum over networks that is possible only in two places [T: standard for lattice models]:
1. **infinite volume**: the volume coupling at its critical value, so the network neither collapses nor runs away (the vacuum condition of 27.5 and 31.2);
2. **a continuous transition**: the remaining couplings on a line where the transition between phases is continuous. A first-order jump has no zoomed-out limit.

Condition 2 is one equation in the plane of the reward per point (κ) and the evenness exponent (β) of 29.6.

### 33.2 The family's numbers

- Continuous: the unit of D, and the wall strength m (29.4). θ multiplies χ and is inert at fixed topology.
- Whole numbers: b (generations), t.
- The unit shifts the volume coupling (and κ with it). It is fixed by condition 1.
- **m is the second continuous number.** It sets the masses of the heavy fields on both sides of the present (31.2), and so how much they add to κ and to β. Changing m moves the family continuously across the (κ, β) plane. **So condition 2 fixes m.** 29.4's "m of order 1" was a choice; it is now an output.

**Two conditions, two continuous numbers: nothing continuous is left free.** What remains is b = 3 (input), t, and θ (inert). This is "no free numbers" in the sense of "fixed, not chosen": the numbers exist, and the axioms set them.

Compare: CDT tunes the volume coupling and a second coupling by hand to reach its continuous line [T]. Here the same two conditions are met by the unit and the wall strength, both fixed by an axiom.

### 33.3 What this does not settle

1. **That a continuous transition exists where the family lands.** On the one published test the transition is first-order at small κ and softens as κ grows and β turns negative, with the dimension approaching 4 [T: Asaduzzaman-Catterall 2022]. The family's β is negative and large (about −(b + 3t) per unit at points, 30.2), which is the softening direction, but far outside the tested range. Their networks had no before/after order.
2. **t.** It moves the landing point; if a continuous region exists only beyond some β, t gets a lower bound, not a value.
3. That the heavy fields' masses equal m. Natural if one "relation to itself" term (20.1) serves every field; not derived.

### 33.4 Family table update (adds to 31.3)

| Number | Fixed by |
|---|---|
| unit of D | infinite volume (33.1 item 1) |
| wall strength m | continuous transition (33.1 item 2) |
| b | observed: 3 |
| t | open; lower bound at most (33.3 item 2) |
| θ | inert |

### 33.5 Open, in order

1. Whether a continuous transition exists in the direction the family points (33.3 item 1). This is now the single question on which smooth 4D rests.
2. Whether the heavy bosons gap the mirror half only (32.2).
3. What sets t.

## 34. Update 0.25 (2026-11-14): 4D spacetime defined precisely, and the family's geometry reduced to one functional [proved where tagged; otherwise C; no runs]

David [D]: can math alone give something new? Define 4D spacetime as something specific and try to derive it.

### 34.1 The family's whole geometric weight is t times one fixed functional [proved, elementary]

Write σ_k = det′(d_kᵀ d_k) and S_k = ln σ_k for k = 0..3. The non-zero spectrum of L_k = d_{k−1} d_{k−1}ᵀ + d_kᵀ d_k is the union of those of its two parts, so ln det′ L_k = S_{k−1} + S_k (with S_{−1} = S_4 = 0). Hence:
- **Σ_k (−1)^k ln det′ L_k = 0 identically**, on every network.
- The family's multiplicities are m = b·(1,1,1,1,1) + t·(3,0,−1,0,3). The b part has fully alternating signs, so it drops out of the weight exactly.
- What remains is **t·G, with G = (S_1 + S_2) − 3(S_0 + S_3).**
- By the matrix-tree theorem, S_0 = ln(N0 · spanning trees of the network) and S_3 = ln(N4 · spanning trees of the dual graph, 5-cliques joined through shared 4-cliques).
- Torsion identity (12.4, checked to 2e-12): S_0 − S_1 + S_2 − S_3 = ln(N0/N4). So G can also be written −4S_0 + 2S_1 − 2S_3 + ln(N0/N4).

Consequences:
- **b does not affect geometry at all.** It counts generations and nothing else.
- **t is G's overall strength.** It plays the role of 1/ħ: large t makes the sum classical. So every member of the family asks the same geometric question, the one about G.
- G's large-scale coefficients (30.2) are vacuum 0 and gravity −2: consistent.
- Exact for massless fields. With heavy bosons (31.2) the boson levels carry L_k + μ², and the identity holds only up to corrections of order μ².
- Correction to 30.2: the evenness exponent at points is −3t (from −3S_0), not −(b + 3t). Still negative.

### 34.2 Definition of 4D spacetime for this family

**Spacetime holds if, for large t, the networks that dominate the sum weighted by e^{tG} (stationary phase, with signed weights) coarse-grain to a smooth 4-manifold that solves the large-scale field equations of G.**

Steps:
1. Large t: the dominant networks are the stationary points of G. [T: stationary phase; standard] **Wrong for positive weights; see 36.2.**
2. Large-scale form of G: vacuum term 0, Einstein term with coefficient −2 (right sign), then curvature-squared and non-local terms. Smooth stationary geometries are therefore Ricci-flat at large scales: flat space and gravitational waves. [T: heat-kernel expansion, as 13.3]
3. **Open, and new mathematics if proved:** the stationary networks of G coarse-grain to smooth geometries. This is the precise conjecture on which "the family produces spacetime" rests.

### 34.3 What G says about step 3, by argument

- **Against:** G contains −3·ln(dual spanning trees). A stacked (branched) network has a tree as its dual graph, so its dual tree count is 1, the smallest possible. G therefore rewards branching strongly. **Wrong; corrected in 36.1.** And large t means a large induced gravity coefficient in lattice units, which in the known phase diagram of unlayered networks is the branched phase [T: Ambjørn, Jurkiewicz and others, from memory]. So "many fields make it classical" (27.6) also pushes toward branching.
- **For:** the evenness term (−3S_0, exponent −3t at points) is the one that moves the published transition toward its 4D-like end (29.6).
- Both effects grow in proportion to t. **So t drops out of the competition: whether the family lands on the 4D-like side depends on one pure number of G**, the ratio of its evenness exponent to its reward per point. On the published test the transition line has slope about −0.14 in those units at large κ [T: Asaduzzaman-Catterall 2022, read off their table]. The family lands near the line for all large t only if G's ratio matches it. **Corrected in 35.3: a more negative ratio is the crumpled side, not the 4D-like side; the family has to land on the line.**
- That number is a definite property of G on near-flat networks. Getting it is an exact calculation (how S_0..S_3 change under each rewrite of the regular flat history), not a statistical one. It has not been done.

### 34.4 Is any of this new

- 34.1's reduction is specific to this family and, as far as I know, new; each step is standard.
- 34.2's definition is precise and its step 3 is an open conjecture of a kind no approach has proved.
- 34.3 turns smooth 4D into one number of one functional. That is the most concrete form the question has had in this spec.

### 34.5 Open, in order

1. G's ratio of evenness exponent to point reward on near-flat networks (34.3), against the published slope.
2. Step 3 of 34.2 as a theorem.
3. Mirror gapping (32.2); corrections from heavy-boson masses to 34.1.

## 35. Update 0.26 (2026-11-14): G's response to rewrites of the flat grid, calculated exactly [checked; `scripts/rcd_v3/flat_moves.py`; no sampling]

David [D]: do the calculation of 34.3; calculations only, no simulations.

### 35.1 What was calculated

The regular 4D grid cut into 5-cliques, periodic with 4 points per direction (256 points, 6144 5-cliques). G = −3 ln det′L0 + ln det′L2 − 3 ln det′L4, exactly (sparse factorisation). For each rewrite available on the grid, and for every distinct rewrite available one step away from it (33 in all), the exact change of G, N0, N4 and L = Σ_points ln q.

### 35.2 Results [checked]

Per unit of t:
- **a 2→4 flip changes G by −1.78 to −1.82; adding a point (1→5) by −3.49 to −3.57.** On the grid itself only these two kinds of rewrite are available; 3→3 flips appear one step away and change G by about 0.04.
- So near flat space **G ≈ −0.89·N4 + (close to 0)·N0 + shape terms of a few hundredths per rewrite.** After the unit of D is set by the volume condition (33.1), each point is rewarded by about 0.9 − 1.7β per unit t.
- **The evenness exponent β is not well defined for G.** Pairs of rewrites that differ mainly in L give β from +0.15 (two point additions) to −0.64 (two 2→4 flips). A fit of all 33 changes to N0, N4 and L gives β = −0.25 with misfit as large as the effect (rms 0.044). Adding the same kind of sum over relations and triangles lowers the misfit only to 0.030, with unstable coefficients. **G's dependence on shape is not of the form Π q^β used in the published test.**

### 35.3 What it means

- The plan of 34.3 fails: G cannot be placed on the published phase diagram of Asaduzzaman and Catterall, because their one evenness term does not describe it. With the spread of β above, the ratio R = β/(κ − ν) lies between −0.32 and +0.23, on both sides of their line's slope (−0.14). Inconclusive.
- Correction to 34.3: below their line (more negative β) is the crumpled phase. The family has to land on the line itself.
- Limits: one grid size (4 points per direction); changes only to first order around flat space.
- **Consequence:** no published model has G's form, and first-order calculations around flat space cannot decide where G's networks end up. Deciding smooth 4D for this family needs either a simulation of G itself or a theorem about its stationary networks (34.2 step 3). Calculations of this kind cannot finish it.

### 35.4 Open, in order

1. 34.2 step 3 as a theorem (smooth 4D).
2. Mirror gapping (32.2).
3. What sets t; heavy-boson corrections to G (34.1).

## 36. Update 0.27 (2026-11-15): an attempt to finish; two errors found; where argument stops [C unless tagged; arguments only, no runs]

David [D]: try just finishing the derivation.

### 36.1 Error in 34.3: the dual graph is never a tree [proved, elementary]

In a closed 4D network every 4-clique lies in exactly two 5-cliques, so the dual graph has 5 neighbours at every node. It is not a tree for any network, stacked or not. Correct statement: the number of spanning trees of a 5-regular graph is at most about 4.407 per node (ln = 1.483) [T: McKay 1983, from memory], reached when there are no short cycles. A short dual cycle is a triangle with few 5-cliques around it. So −3S_3 rewards triangles with few 5-cliques around them (3 is the minimum; flat needs 4.77 on average). Stacked networks have the most such triangles, so the direction of 34.3's "against" stands, but its strength ("strongly", "smallest possible") was not shown.

### 36.2 Error in 34.2 step 1 and 27.6: large t does not select flat space if weights are positive [T: conformal-mode problem of Euclidean gravity, Gibbons-Hawking-Perry 1978, from memory]

- With positive weights e^{tG}, large t selects the **maxima** of G, not its stationary points. An Einstein term of the right sign has no maximum at flat space: stretching and squeezing volume locally (the conformal mode) raises the weight, more so at shorter wavelengths. So flat space is a saddle, and large t drives the network to maximal roughness at the smallest scale. This is the known origin of the crumpled and branched phases, and of the layered models' bad phase at large curvature weight.
- So "many fields make the sum classical" (27.6) and "t plays the role of 1/ħ" (34.1) are wrong as routes to smoothness when weights are positive. Classical behaviour at large scales never needed large t anyway: the Einstein term grows as (size/smallest length)², so it is large at any big scale for any t.
- Two cases follow:
  - **Weights are true phases (e^{iA}).** Then stationary points are what count, flat space and Einstein's waves follow from 34.2 step 2 by the standard argument, and the derivation is as complete as any path-integral derivation of gravity. What is unproved is what is unproved for everyone: that the oscillating sum over networks has a limit.
  - **Weights are positive (or positive with signs from the fermion part only).** Then smoothness can only come from a balance between G and the count of networks at moderate t. That is what the layered models' smooth phase is [T: Ambjørn, Jurkiewicz, Loll, from memory]. It is a counting fact. No stationary-point theorem can give it, so "34.2 step 3 as a theorem" does not exist in this case; only a simulation of G on ordered histories can decide it.
- Which case holds depends on what 14.3's signed weights are for the geometry part. Not settled in this spec. **Decision or derivation needed.** **Settled in 37.1-37.3: positive, and the process itself removes most of the problem.**

### 36.3 A lead on t (rough)

In the positive case the smooth phase of the layered models needs a reward per point of about 2 to 4.5 (27.7, from memory). 35.2 gives the family 0.65 to 2.0 per point per unit t. So t of a few fits, and large t does not. 31.1 already bounds t ≤ b = 3. Indicative only: layered numbers, and 35.2's spread.

### 36.4 Local order structure [proved, elementary]

In a history of rewrites every point, relation, triangle and 4-clique enters the present at exactly one rewrite and is buried by exactly one. Orient each 4-clique from its earlier 5-clique to its later one. Then among the 5-cliques around any sub-clique there is exactly one with all arrows pointing out (the one that created it) and exactly one with all pointing in (the one that buried it). Proof: a rewrite on cliques α ∪ β removes what contains α and creates what contains β; a 5-clique has all its 4-cliques through σ outgoing exactly when β ⊆ σ, i.e. when it creates σ. This is the unlayered local-causality condition of Jordan and Loll in every dimension of sub-clique, derived instead of imposed. It strengthens 27.3; it does not give smoothness.

### 36.5 Where argument stops

1. **Smooth 4D.** Reduced to the fork of 36.2. Phase weights: done to the standard of the field. Positive weights: decidable only by simulating G on ordered histories.
2. **Mirror gapping (32.2).** Whether a lattice model can give the Standard Model's handedness this way is an open research problem for everyone; the family meets the known necessary condition (16 per generation). Argument cannot close it.
3. **Three generations, t, the top and Higgs mass misses (25).** No lead beyond 36.3.

### 36.6 Open, in order

1. What the signed weights are for the geometry part (36.2).
2. If positive: a simulation of G on ordered histories (David has so far ruled simulations out).
3. Mirror gapping.

## 37. Update 0.28 (2026-11-15): second attempt, with free choices [C unless tagged; arguments only, no runs; sources from memory]

David [D]: work on the open problems; things are whatever you need them to be; just try.

### 37.1 Choices made

1. Weights are positive (probabilities), for geometry too.
2. The state is the history: fired rewrites keep their weight (29.4), each available rewrite fires on its own clock (27.2).
3. The direction of the steps is the "imaginary time" of standard field theory; experienced time is its real-time counterpart (37.2).

### 37.2 Positive weights do give waves [T: Osterwalder-Schrader 1973; Nelson 1973]

27.4 said a process with positive weights only relaxes, so signs are needed. That mixed two things. Every ordinary quantum theory, written as a sum over histories with positive weights, shows only decaying correlations along the history; the decay rates are the frequencies of its waves. The condition is that the weight of a history is the same read backwards (reflection symmetry) and local. Then a Hilbert space and a positive Hamiltonian exist, and a decay rate ∝ |p| is a light-speed wave. So signs are not needed for geometry or for boson-type fields; the only signs are the fermion ones. **Not shown: that the timing factor (29.2) is reflection-symmetric.** **Shown for the present-only rule in 39.1.**

### 37.3 What independent clocks exclude [elementary; assumes local correlations die off]

Rates e^(ΔA) are bounded, because ΔA per rewrite is bounded (35.2: about −1.8 to −3.6 per unit t). Then:
1. **Successive presents differ by local rewrites only.** The phase of the layered models where neighbouring moments are unrelated cannot occur.
2. **The size of the present changes by a bounded fraction per round of rewrites.** The phase where all volume sits at one moment cannot occur.
3. **The size of the present, V, obeys a diffusion:** over one round its change is a drift f(V) plus a sum of about V independent local changes, so the weight of a size history is exp(−(ΔV − f)²/(2σ²V)). This is the form (ΔV)²/V of Einstein's action for the size of space, with the stable sign. Layered simulations measure exactly this form and sign in their smooth phase [T: Ambjørn, Görlich, Jurkiewicz, Loll 2008]. Here it follows from the clocks. So 36.2's problem (stretching and squeezing volume is rewarded) cannot act along the direction of the steps.
4. Space does not branch in time (27.3).

So of the known ways a sum over 4D networks fails, the two that involve the time direction are excluded by the rule itself. Left: disorder inside the present.

### 37.4 What is left of statement 5

- **Crumpling** is one point collecting a finite fraction of all 5-cliques. For weights of the form (count around a point)^(−β) this is the "balls in boxes" problem: it happens only when the average number of 5-cliques per point is above a critical value, and never below it [T: Bialas, Burda, Johnston 1997]. G has β = 3t at points (34.1). So statement 5 becomes one inequality: **5-cliques per point at the landing point < the critical density.** The critical density needs the count of 3-sphere networks around a point; not evaluated.
- **Branching of the present.** In the layered models' smooth phase a single moment of space looks branched and the 4D geometry is still smooth [T, from memory]. So this alone does not disqualify.
- **Equal speed in the step direction and along the present** (the full 4D symmetry at large scales). Not derived. This is what remains of "smooth 4D".

### 37.5 The present-only rule is the late-time state of an expanding universe

29.3 found that a present-only weight gives gravity the kernel |p|³ instead of |p|, and called that a failure. Re-read:
- Level independence (11.2) for a pure number on a 3D present means equal variance per zoom level, which is a spectrum 1/p³, which is a kernel |p|³. So |p|³ is what the axiom demands of a present, and ln det supplies it.
- In Einstein's gravity with a positive cosmological constant, the state of space at late times is exactly of this form: local terms plus a scale-free |p|³ part, equal to the partition function of a scale-free 3D theory on that space [T: Maldacena 2002]. For free fermion-type scalars that partition function is a positive power of the determinant of the Laplacian, and it has been proposed as the exact late-time state of a 4D gravity theory [T: Anninos, Hartman, Strominger 2011]. The present's weight (trees × dual trees)^(4n) (29.2) is exactly a positive power of two such determinants.
- In that correspondence, **cosmic time is zoom level**, and level independence is the symmetry of the expanding universe.
- Inside the horizon the kernel has to turn into |p|. No present-only weight does that (29.3 stands there). The memory of the history (case P) is what supplies it.

So S is not a rival to P; it is P's largest-scale limit, and the two agree in form. Consequences:
1. **Prediction:** primordial fluctuations are scale-free. Observed: nearly (tilt 0.965 against 1).
2. The class wants net growth: a positive cosmological constant, equal to the excess of rewrites that add volume. 27.5's "exactly zero" was the special case of no growth. Its value is not derived.
3. Round space is a local peak of the scale-free part for fermion-type fields (Okikiolu, 29.2).
Caveats: the free-field version of that 4D theory has massless fields of every spin, not just gravity, and its late-time state is known to blow up in some directions [T: Anninos, Denef, Harlow 2012]. Interactions (the symmetry fields of 22) are needed for both.

### 37.6 Chain as it stands

axioms → local clocks (27.2) → history = ordered 4D network (27.3) → positive weights, waves by reconstruction (37.2) → no time-direction failures (37.3) → Einstein's form on smooth histories with weight t·G (34.1) → **[open: 37.4's inequality and equal speeds]** → Einstein's equations; and at the largest scales the scale-free late-time state (37.5).

### 37.7 Open, in order

1. Equal speeds in the step direction and along the present (37.4).
2. The critical density (37.4).
3. Reflection symmetry of the timing factor (37.2).
4. Mirror gapping (32.2).
5. The growth rate (cosmological constant); t; three generations.

## 38. Update 0.29 (2026-11-15): the family's weight is a ratio of tree counts, exactly [proved; theorem opened and read; checked by hand on the smallest 4-sphere; no runs]

David [D]: try getting a new result; make no mistakes.

### 38.1 Trees of each level [T: Duval, Klivans, Martin 2009, Theorem 1.3 and its definitions, read; Kalai 1983 as quoted there]

On a network, a **tree of level k** is a set of (k+1)-cliques, taken together with all smaller cliques, that (a) encloses nothing (no k-dimensional cycle) and (b) leaves at most finitely much unfilled one level down (H_{k−1} finite). Level 1 is an ordinary spanning tree: relations joining all points with no loop. τ_k is the number of level-k trees, each counted with weight |H_{k−1}(tree)|², which is 1 unless the tree contains a twisted piece (such as a projective plane, for k = 2). τ_k is a whole number.

Theorem (theirs): on a network with no holes below its top level, det′(d_{k−1}ᵀ d_{k−1}) = τ_k · τ_{k−1} / |H_{k−2}|².

### 38.2 Result, for a 4D network that is a sphere [proved]

H_{k−2} is trivial, so with 34.1's notation S_k = ln τ_k + ln τ_{k+1} for k = 0..3, where:
- τ_0 = N0 (a level-0 tree is one point);
- τ_1 = spanning trees of the network;
- τ_2 = level-2 trees (sets of triangles);
- τ_3 = spanning trees of the dual graph (follows by comparing with 34.1's S_3 = ln(N4 · dual trees));
- τ_4 = N4 (a level-4 tree is the network minus one 5-clique).

For any weights c_k on the levels:

**Σ_k c_k ln det′L_k = (c0 + c1) ln N0 + (c3 + c4) ln N4 + Σ_{j=1..3} (c_{j−1} + 2c_j + c_{j+1}) ln τ_j.**

Proof: ln det′L_k = S_{k−1} + S_k (34.1), so the sum is Σ_{k=0..3} (c_k + c_{k+1}) S_k; insert S_k = ln τ_k + ln τ_{k+1} and collect.

For the family, c = b(−1, 1, −1, 1, −1) + t(−3, 0, 1, 0, −3). The b part gives 0 in every coefficient. The t part gives:

**e^(tG) = [ τ_2 / (τ_1 · τ_3) ]^(2t) / (N0 · N4)^(3t).**

With the unit of D equal to u, multiply by u^(−2t(N0 + N4 − 2)) [ranks: r_1 + r_2 − 3r_0 − 3r_3 = N2 − 3N0 − 3N4 + 6, and N2 = 2N0 + 2N4 − 4 on a 4-sphere].

Checks:
- Torsion identity (34.1): S_0 − S_1 + S_2 − S_3 = ln N0 − ln N4. Follows at once.
- All levels fermion-type (c_k = ½ per field): |det′D| = N0 · N4 · (τ_1 τ_2 τ_3)². In 3D the same argument gives N0 · N3 · (τ_1 τ_2)², which is 29.2's identity.
- Smallest 4-sphere (6 points, all 5-cliques on them): every non-zero eigenvalue is 6, ranks 5, 10, 10, 5, so G = (20 − 30) ln 6 = −10 ln 6. Tree counts by Kalai's formula τ_k = 6^C(4,k): 6, 6⁴, 6⁶, 6⁴, 6. Formula: 2 ln(6⁶ / 6⁸) − 3 ln 36 = −10 ln 6. Agrees.

### 38.3 What it says

1. **The weight of a history is a ratio of whole numbers: counts of trees.** No real number enters except the unit u. This is the action as pure counting.
2. **Only three counts matter:** triangle trees are rewarded; point trees and 5-clique trees are penalised, equally. 36.1's two terms are the τ_1 and τ_3 factors.
3. **A level's weight enters only through c_{j−1} + 2c_j + c_{j+1}.** Alternating weights are invisible (34.1's cancellation, now in one line).
4. G is unchanged when the network is exchanged with its dual (points ↔ 5-cliques): τ_1 ↔ τ_3, and τ_2 keeps its value [Poincaré duality of the spectra].
5. Limits: needs the gluing rule (a proper network) and sphere topology; massless fields only (heavy bosons change it, 34.1). It restates G exactly; it does not decide smooth 4D. Any later proof or run about G is now a statement about three kinds of trees.

### Source added in 0.29

- Duval, Klivans, Martin, "Simplicial matrix-tree theorems", Trans. AMS 361 (2009): https://arxiv.org/abs/0802.2576

## 39. Update 0.30 (2026-11-15): the present-only rule and the 4D history weight are one theory, and the condition fixes A [proved on finite sets of presents; standard tools; no runs]

Goal: make a WM of the current situation, then work from there. WM: `Physics_WM/`.

Setting: a finite set of present networks connected by rewrites. Each rewrite has a positive step weight w, equal to that of its reverse. A is a function of the present only. Rates are w · e^(ΔA), each rewrite on its own clock (27.2).

### 39.1 Reading backwards [proved, elementary]

A history that passes through presents Σ_0, ..., Σ_k has weight e^(A(Σ_k) − A(Σ_0)) · (product of w) · exp(−∫V dt), where V(Σ) = Σ over available rewrites of w · e^(ΔA) is the total firing rate. Read backwards it visits the same presents for the same times, so only the end factor changes. Hence:
- the long-run weight of a present is e^(2A), and the process is reversible;
- its generator is a positive Hamiltonian, and decay rates are wave frequencies (37.2's condition holds exactly).
This closes 37.7 item 3 for the present-only rule. It fails in general if the rate of a rewrite depends on the past of the history (29.4's form), because V then looks backwards only.

### 39.2 The condition that makes it a 4D sum, and what it does to A [proved: Perron-Frobenius]

Let c(Σ) be any positive function of the present. **There is exactly one A, up to an added constant, with V(Σ) = λ · c(Σ) for every present**, and λ is fixed too. Proof: the condition reads Σ_Σ′ w(Σ, Σ′) e^(A(Σ′)) = λ c(Σ) e^(A(Σ)). With φ = √c · e^A this is the eigenvector equation of the symmetric positive matrix w/√(c c′), which has exactly one positive eigenvector.

Take c = size of the present (number of 4-cliques). Then the weight of a history is (product of w) · exp(−λ · ∫size dt) · end factors: a product over rewrites times a volume term. That is a 4D sum over histories with nothing that refers to the present.

**So: the present-only rule equals a 4D history sum exactly when every 4-clique of the present fires at the same average rate in every present. That condition has exactly one solution A for given step weights.** In that case e^A is the leading eigenvector: the weight of a present is the weighted number of long histories that end on it.

Consequences:
1. **A is not a free choice.** Given the step weights, 4D form fixes it. "Which action?" becomes "which step weights w?", and A is then computed, not postulated.
2. **S and P (29) are not two options.** P is S with this particular A. The memory that 29.4 put into the state is carried by A instead. 37.1 item 2 is replaced: the state is the present.
3. This A is non-local. Linear A (counts only) cannot satisfy the condition: with w = 1 the number of available flips varies with shape while the size does not [elementary].
4. David's first definition of the quantity was a count of paths. Here A = ln(number of histories ending on the present) is a count of paths one level up, in rewrite space.

Limits: finite sets of presents (a size cap); the infinite limit is not shown. w equal for a rewrite and its reverse is assumed. With fields, the fields are part of the present and w is local in them.

### 39.3 What it says about A = n · ln det [argued; standard relation from memory]

For a smooth 4D theory with positive cosmological constant, the scale-free part of ln(state of a late present) has strength (horizon area)/(Planck area) [T: Maldacena 2002 and the standard relation between the stress-tensor two-point strength and ℓ²/G]. For n free fields the strength of n · ln det is proportional to n. So **a present-only action n · ln det with n of order 10 describes a universe whose horizon is a few Planck lengths across** (29.4's 0.18√n is the same statement). The observed ratio is about 10^122. So n · ln det cannot be the fundamental A with n = number of particle fields. The A of 39.2 has the same scale-free form at large scales, but its strength is set by how close the growth rate λ is to critical, not by counting fields. Consistent with 37.5; replaces reading n there as the number of fields.

### 39.4 Open, in order

1. Which step weights w give a smooth 4D sum (the same open question as before, now about w).
2. The infinite-size limit of 39.2.
3. Mirror gapping; the growth rate; t; three generations.

## 40. Update 0.31 (2026-11-15): step weights from a distance in rewrite space [exact where tagged; arguments only, no runs]

David [D]: could the step weights be according to a metric in a rewrite space, for example RCD?

### 40.1 It fits with no extra assumption [exact, elementary]

A distance is symmetric, and symmetric step weights are the only thing section 39 assumed. Put w = e^(−d), with d the length of the step. Then the product of w along a history is e^(−length of the history). **The 4D action of a history is its length in rewrite space**, and A of a present is ln Σ over histories ending on it of e^(−length) (39.2). The 4D sum is local exactly when the length of a step depends only on the surroundings of the rewrite.

### 40.2 A distance that depends only on the kind of step is gravity's action [exact, given the gluing rule]

Assume presents are closed 3D networks obeying the gluing rule, so the rewrites are of two kinds with their reverses: 1 ↔ 4 (creates or removes a point) and 2 ↔ 3 (flip). Give them lengths a and b. For a history with N steps (N 5-cliques), n_14 point creations and n_41 removals:
- n_14 − n_41 = change in the number of points between the end presents, fixed by the ends;
- points of the 4D history = starting points + n_14.

So length = b·N + (a − b)(n_14 + n_41) = b·N − 2(b − a)·(points created) + (end term). The end term shifts A by a multiple of the number of points and nothing else. Hence

weight of a history = exp(κ0 · points − κ4 · 5-cliques), with κ4 = b and κ0 = 2(b − a).

This is the discrete Einstein action with cosmological term, the only local form possible on such networks (11.3). **Two step lengths = Newton's constant and the cosmological constant.** A positive curvature term needs b > a: creating a point is a shorter step than a flip. Lengths must be positive, so κ0 < 2κ4. With a = b the action is pure volume and A is ln of the plain number of histories.

Not new physics: it recovers the known discrete gravity action from the distance alone. Whether the sum is smooth is still open (39.4 item 1); sums of this two-number form over all 4D networks are known to crumple or branch [T: 4D dynamical triangulations, from memory], and the sum here differs from that one (histories are ordered and weighted by duration), with the effect not evaluated.

### 40.3 RCD as the distance [argued]

RCD is a function of one network, so "distance = RCD" has to mean: the length of a step is the RCD it adds to the 4D history network. Two cases.
1. **RCD local in the sense of 11.2 (shared structure counts once).** Then on gluing-rule networks RCD of a history is forced to a·points − b·5-cliques + c·χ (11.3), which is 40.2. So gravity's action is the only possibility, and A of the present is ln Σ e^(RCD of history): A at one level is computed from RCD one level up. This is a concrete form of the recursion axiom, running the opposite way from section 11's proposal.
2. **RCD the true complexity measure (low for order and for noise).** That cannot be a clique count (11.4), so step lengths are non-local and so is the 4D action. Standard physics would need this to reduce to case 1 at large scales. Not shown.

### 40.4 Link to known physics, and one limit [T from memory]

In the continuum, general relativity is geodesic motion in the space of 3-geometries (Baierlein, Sharp and Wheeler 1962; the DeWitt metric). So 40.1 is the discrete form of a known fact. But the DeWitt metric is not a true distance: the overall-size direction enters with the opposite sign. That is the same sign as the conformal-mode saddle of 36. A true distance (all lengths positive) is the positive-weights choice of 37, and inherits its open problem.

## 41. Update 0.32 (2026-11-15): the goal as algebra, and the rule rewritten as a 4D sum with a time label [exact where tagged; continuum reading argued, sources from memory; no runs]

David [D]: see if the goal can be described algebraically, then try getting to it. (26 did this for the earlier setting. This section does it for the setting of 39 and 40.)

Setting: as 39 and 40. Finite connected set of presents (closed 3D networks obeying the gluing rule), rewrites 1 ↔ 4 and 2 ↔ 3 with symmetric weights w, A as fixed in 39.2 with c = size (number of 4-cliques).

### 41.1 One matrix [exact, elementary]

Let W be the matrix on presents with entry w for each rewrite, and H = λ · size − W.
- H is symmetric, and it is a sum of local pieces, one per 4-clique of the present: H = Σ_x (λ − W_x).
- 39.2's condition is H e^A = 0. e^A is positive, so it is H's lowest state and H ≥ 0 (Perron-Frobenius).
- **The 4D sum over histories of total clock time T between two presents is exactly the matrix entry of e^(−TH)** (expand in W: each term is a product of w times exp(−λ ∫ size dt)).
- H's eigenvalues are the relaxation rates of the rule (39.1).

So the whole theory is one positive local matrix. This is the form of gravity with a matter clock, where a single summed Hamiltonian generates time and no point-by-point constraint is left [T: Brown-Kuchař 1995; Husain-Pawłowski 2012, from memory].

### 41.2 The goal, algebraically

Smooth relativistic 4D is three statements about H:
1. its lowest state e^A sits on extended presents (not crumpled, not branched);
2. its lowest excitations of wavelength ℓ have energy ∝ 1/ℓ, with one speed for all of them (not 1/ℓ² or 1/ℓ³);
3. there are two gravity excitations per wave vector.

A necessary test for 2 [T: Feynman's single-mode bound, valid because H ≥ 0 with lowest value 0]: the rate at wave number k is at most f(k)/(2 S(k)), where f is a one-step quantity (rate × squared change, local) and S(k) is the variance of the present's shape at wave number k under e^(2A). Shape is not conserved by rewrites, so f is constant at small k, and statement 2 needs **S(k) ∝ 1/k**. A present-only weight of the ln det kind gives 1/k³ (29.3, 37.5).

The other algebraic form (26.2): the local pieces, summed with arbitrary position-dependent factors, close under commutation into shifts along the present; then Einstein's gravity follows uniquely [T: Hojman-Kuchař-Teitelboim 1976]. Exact closure gives wave-free theories only (26.3). With a clock (41.1) only the uniform sum is needed.

### 41.3 The rule is a 4D sum with a time label on every 5-clique [exact; converse proved below]

Give each 5-clique σ of a history the clock time t_σ at which its rewrite fired. Then:
- ∫ size dt = Σ over 4-cliques of the history of (burial time − creation time) = Σ over pairs of adjacent 5-cliques of |t − t′| (36.4: each 4-clique is created once and buried once).
- With step lengths a and b (40.2) the product of w is exp(κ0 · points − κ4 · 5-cliques).

**So the weight of a history is exp(κ0 · points − κ4 · 5-cliques − λ · Σ_adjacent |t − t′|), times end factors.** Every term is local in 4D and none refers to a present.

Which (4D network, t) occur: exactly those where t has no critical point, meaning around every sub-clique exactly one 5-clique is earliest among its neighbours through that sub-clique (source) and exactly one is latest (sink).
- Histories have this property: 36.4.
- Converse. Sweep the 5-cliques in order of t. Let σ arrive with incoming 4-cliques those opposite the points of α ⊆ σ, and β = σ minus α. A face of σ lies in an incoming 4-clique exactly when it does not contain α. Faces containing α have σ as their source, so by uniqueness they are new. β has σ as its sink, so no 4-clique of the present outside σ contains β (its later 5-clique would contain β after the sink). So σ is glued onto the full surroundings of β in the present and creates α: a legal rewrite.

So the present, the rule and A have dropped out. What is left is a sum over 4D networks carrying one real function without critical points.

Free numbers: a, b, λ, and a fourth if c = size − ρ · points is used (points also live from one rewrite to another, so that term is 4D-local too; on closed 3D networks size and points are the only independent counts). One is the unit of t. So two or three pure numbers.

### 41.4 Continuum reading [argued; sources from memory]

- Σ_adjacent |t − t′| is the total variation of t. On a smooth 4D geometry it is ∝ ∫ |∇t| √g d⁴x, which does not depend on coordinates.
- "No critical point" is ∇t ≠ 0 everywhere, also coordinate-free.
- So the large-scale theory, **if a smooth phase exists**, is Einstein's gravity plus one scalar with action λ ∫ |∇t|. That scalar is known as the cuscuton [T: Afshordi, Chung, Geshnizjani 2007]: it has no waves of its own, it does not change the gravity waves, and its level surfaces are slices of constant mean curvature (zero here, i.e. no net growth, as 27.5). It is also the low-energy form of Hořava's gravity [T: Afshordi 2009], consistent with section 4's reading S.
- Consequence for 37.7 item 1 (equal speeds in the step direction and along the present): the weight has no preferred direction; the only directed object is ∇t, and a field of this kind does not alter the gravity waves. **So equal speeds holds in any smooth phase.** What was listed as the remainder of "smooth 4D" in 37.4 is reduced to the existence of the smooth phase.

### 41.5 Where the attempt stops

Not reached: that the sum of 41.3 has a smooth phase. It is now a fully specified counting problem: 4D gluing-rule networks with a function without critical points, weight as in 41.3, two or three numbers. Nearest known results: layered networks (t an integer layer label) show a smooth 4D phase in simulation [T: Ambjørn, Jurkiewicz, Loll]; networks with the source-sink condition and no layers were simulated in 3D only and showed an extended phase [T: Jordan, Loll 2013, from memory]. No proof exists for either. The total-variation term is not in those models; its effect is not evaluated.

### 41.6 Open, in order

1. A smooth phase of the sum in 41.3 (proof, or simulation if David allows one).
2. 41.4 as a derivation, not a reading: that the sum over t gives the cuscuton and nothing else at large scales.
3. The infinite-size limit of 39.2; mirror gapping; t; three generations.

## 42. Update 0.33 (2026-11-16): simulation of the sum of 41.3 at small size [checked: `scripts/rcd_v4/sum41/`; first simulation David allowed]

David [D]: how complex a sim? If under a few hours on this PC, do it.

**WITHDRAWN 2026-11-16 (see 43): the results and reading in 42.2 and 42.3 are not valid.** The sampler's answers depend on the number of walkers. At N = 100 with a strong ρ term, 20 walkers show no response (points stay at 26) while 200 and 2,000 walkers both give 36.6, the maximum. At N = 500 to 1,000 with 100 walkers the runs below were in the no-response regime: they sampled an almost unweighted random walk over presents, which is crumpled for every r. The check "100 against 300 walkers agree" was too weak to see this. The tiny-size validation stands. What 42 does establish: nothing about phases.

### 42.1 What was run

- The exact matrix of 41.1, M = c⁻¹W on closed 3D networks (simplicial 3-spheres), rewrites 1 ↔ 4 with weight r and 2 ↔ 3 with weight 1. So r = e^(b−a) and κ0 = 2 ln r. c = size × a factor that holds the size near N (standard volume fixing).
- Method: a population of presents under M with resampling. Walkers follow e^A; the surviving line of descent is one history drawn from the 4D sum. Size steering and stratified draws are importance sampling and leave the sum unchanged.
- **Validation:** at tiny size all presents were enumerated (10 classes) and the exact leading eigenvector computed; the simulation agrees to 0.07% (`exact_small.py`). 100 against 300 walkers at N = 500, r = 1 agree within noise.
- Runs: N = 500 with r = 0.3, 1, 3, 10, 30, 100; N = 1000 with r = 1, 10, 100. 400 sweeps before measuring, then 40 to 60 sweeps of history (about 29,000 and 39,000 5-cliques).
- Measured: spectral dimension (from return probability of a random walk on adjacent 5-cliques) and ball growth of the 4D history; the same for the presents. Reference values on known graphs of similar size: `reference_2026-11-16.txt`. Output: `results_2026-11-16.txt`.

### 42.2 Results [checked]

| r | 4D spectral dimension, short → long range | Reading |
|---|---|---|
| 0.3 to 10 | rises from about 2.5 to 4.3–4.8 with no plateau; larger at N = 1000 (4.85) than at N = 500 (4.3) | crumpled: no finite dimension |
| 30 | 1.45 → 2.4 | crossover |
| 100 | 1.2 → 1.5; ball growth exponent 1.5 | branched (tree-like; a random tree gives 1.2) |

- A flat 4D box of this size gives 3.3 to 3.8 at short range, **falling** at long range. No run shows that pattern.
- The presents are crumpled at every r: 0.09 to 0.13 points per 4-clique, one point lying in 9 to 13% of all 4-cliques, and mean distance growing only from 6.6 to 7.5 when N doubles.
- At large r the history is mostly a point created and then removed (96% of steps at r = 100). Those pairs are what make it tree-like.

### 42.3 What it means

- **No sign of an extended 4D phase in the two-length model.** It shows the same two phases as the sum over all 4D networks without any order condition: crumpled and branched, with a crossover near r = 30. The source-sink condition and the time label (41.3) did not change that at this size.
- Limits: very small sizes (published work uses 100 to 1000 times more); three points across the crossover; r = 100 at N = 1000 not fully settled (points still falling); dimension estimators at this size are crude. A narrow extended window between r = 10 and r = 100 is not excluded.
- Not scanned: the fourth number of 41.3 (c = size − ρ · points). It rewards points in the present, which is the direction away from the crumpled present found here.
- Also not tested: restricting to networks that are the full set of cliques of their relations (the simulation uses ordinary gluing, where four mutually related points need not form a 4-clique).

### 42.4 Open, in order

1. The ρ term, and a finer scan of r between 10 and 100, at the same sizes (about an hour each).
2. If still two phases: 41.3 with two lengths is not enough, and smooth 4D needs a further restriction or term (the layered models have one).
3. The rest of 41.6.

## 43. Update 0.34 (2026-11-23): the open questions of the graviton line answered, and the simulation redone [exact where tagged; simulation checked at present sizes up to 1,600; layering proposal C]

David [D] (2026-11-23): "so solve the open problems"; then "leave no open questions unanswered".

Between 42 and this section, intermediate draft notes (`rcd_*.md` and `*.tex`, 2026-11-20 to 11-23) were produced separately and not entered here. Their last open list (`rcd_unrestricted_curvature_and_clocks.md`, `rcd_infrared_clock_spectrum.tex`) had three items:
- (a) Do the two matter probes (incidence and changed-edge) keep different couplings at long wavelengths? That would block universal gravity. Or is there a common massless spin-2 pole with equal soft couplings?
- (b) The spatial tensor part of the probe mismatch, which their sum rule does not control.
- (c) Which phase the unrestricted sum is in.

This section answers each.

### 43.1 The probe mismatch is the Regge field equation [exact; checked]

Take a bulk edge e of a history, and let n_e be the number of 5-cliques containing it. Write θ = arccos(1/4), γ = 3θ − π, and δ_t for the deficit of triangle t.
- The link of e is a triangulated 2-sphere. Its vertices are the m_e triangles through e and its faces are the n_e 5-cliques. Euler's formula gives m_e = n_e/2 + 2. Hence Σ_{t⊃e} δ_t = 2π·m_e − 3θ·n_e = 4π − γ·n_e, that is **n_e − 4π/γ = −γ⁻¹ Σ_{t⊃e} δ_t**. Here 4π/γ = 15.46 is the edge degree of flat space, which no integer reaches.
- With all lengths 1, Schläfli's identity and Heron's formula give ∂I_R/∂(ℓ_e²) = (4√3)⁻¹ Σ_{t⊃e} δ_t, where I_R = Σ_t A_t δ_t is the Regge action.
- Together: **n_e − 4π/γ = −(4√3/γ)·E_e**, with E_e = ∂I_R/∂(ℓ_e²) the Regge field equation on edge e.

Checked on random 4-spheres with 6, 30 and 114 cells (`scripts/rcd_v4/sum41/regge_eom_check.py`). The largest errors are 2·10⁻¹⁴ for the Euler step and 2·10⁻⁸ against finite differences of the full Regge action.

So the incidence probe minus the changed-edge probe, at the normalization 2s₀ = 4π/γ, is Σ_e E_e·(d_eφ_I)(d_eφ_C). That is the discrete form of G^{μν}∂_μφ_I ∂_νφ_C. The curvature identity in the codex note is this identity, read edge by edge.

### 43.2 What that does to the soft couplings [argued; standard results]

Assume a smooth phase whose large-scale form is a local field theory with a massless spin-2, with the matter probes Lorentz invariant. 41.4 gives Einstein gravity plus a cuscuton. Both probes are blind to the time label in the bulk, since b_e = 2 for every bulk edge. Two arguments then apply.
1. A coupling proportional to the field equation has zero residue on an on-shell graviton, because the linear Einstein tensor of an on-shell wave is zero. A field redefinition g → g + c·∂φ∂φ removes it and adds only contact terms. Coarse-graining E_e·(∂φ)² gives a constant times (∂φ)², which the relative normalization absorbs, plus G^{μν}∂φ∂φ, R(∂φ)² and higher terms. All terms after the first vanish on a single on-shell graviton.
2. Independently, Weinberg's theorem [T: Weinberg 1964] says a Lorentz-invariant S-matrix with a massless spin-2 has equal soft couplings for every species.

Answers:
- **(a): in any smooth phase the common pole with equal soft couplings follows automatically, and the mismatch cannot block it.** A mismatch that survives at long wavelengths means that ensemble has no massless spin-2. That is what the restricted ensemble of `rcd_ir_filling_response.md` shows, since it has no filling pole, so the two results agree.
- **(b): the tensor part is the same field-equation operator, so its residue on the pole is zero after normalization.**
- The sign test (Euclidean Einstein exchange is not a positive covariance) is the conformal-mode sign of 36.2. The transverse-traceless part is positive. It is not an obstruction.

What is left is (c).

### 43.3 The simulation, redone [checked]; 42.2 and 42.3 are withdrawn

**Sampler (`sum43.cpp`).** At every step it lists every legal rewrite of each walker's present, so walker weights are exact matrix rows. A fitted guide (point degrees, relation degrees, size) only lowers the variance. The size is held in a window N ± 10 with c = size. An optional BLOCK setting lets each walker take several steps between resamplings; it is also checked exactly and was not used for the results.

**Checks:**
- Exact enumeration at tiny size: largest error 0.02%, and 0.04% with the ρ, degree and relation-degree terms.
- Walker counts agree: 200 against 1,000 at N = 100, and 50 against the 11-17 run at N = 400, r = 0.1. The 11-17 run's walker count is not stored in its files; the scripts of that day used 200.

**Runs.** The 11-17 runs (`out4/`, `out5/`) were not written up then; the 11-23 runs are in `out6/`. The table is `results_2026-11-23.txt`.

**Reference values** come from flat simplicial lattices with the same estimators (`reference2_2026-11-23.txt`). For a flat 4D history the walk dimension is 3.7, 4.0, 4.0, then drops at finite size. Flat 3D presents have mean distance 6.31 at 384 tetrahedra and 7.87 at 750.

Walk dimension of the 4D history by step range (10–20, 20–40, 40–80, 80–160, 160–320), and the presents:

| r | N | History walk dimension | Present mean distance | Points per 4-clique |
|---|---|---|---|---|
| 0.1 | 100 | 2.86 3.29 3.17 2.06 1.18 | 4.44 | 0.229 |
| 0.1 | 200 | 2.82 3.38 3.58 2.88 1.68 | 5.55 | 0.190 |
| 0.1 | 400 | 2.81 3.42 3.87 3.71 2.47 (50 walkers: 2.83 3.48 4.01 3.78 2.26) | 6.51 (6.49) | 0.156 (0.149) |
| 0.03 / 0.3 | 400 | 2.81 3.50 4.02 3.75 2.30 / 2.72 3.34 3.90 3.91 2.58 | 6.44 / 6.48 | 0.147 / 0.152 |
| 0.1 | 800 | 2.78 3.44 4.05 4.18 3.26 (replicate: 2.74 3.40 4.14 4.38 3.31) | 7.66 (7.75) | 0.129 (0.129) |
| 0.3 | 800 | 2.77 3.47 4.04 4.22 3.39 | 7.71 | 0.133 |
| 0.1 | 1600 | 2.83 3.51 4.23 4.56 3.79 | 9.27 (flat: about 10.1) | 0.117, still falling |
| 1 | 400 | 2.21 2.71 3.30 3.96 3.91 | 6.81 | 0.194 |
| 1 | 800 | 2.28 2.83 3.47 4.23 4.52 | 7.85 | 0.158 |
| 1, relation-degree term 3 | 800 | 2.63 3.31 3.92 4.18 3.65 | 7.96 | 0.158 |
| 10 | 800 | 1.40 1.49 1.65 1.87 2.14 | 8.54 | 0.223 |
| 100 | 400 | 1.29 1.28 1.21 1.13 1.07 | 8.21 | 0.299 |

Findings:
- **Small r (0.03 to 0.3): looks 4D at N = 400, then over-connects more at each larger size.** At N = 400 the history reads 4.0 at mid range and falls at long range, like a finite flat 4D slab. The presents match flat 3D in mean distance and ball growth, and r from 0.03 to 0.3 give the same numbers. At N = 800, three runs (two at r = 0.1, one at r = 0.3) read 4.18 to 4.38 at 80–160 steps, above anything flat 4D gives (at most 4.01). The presents fall behind flat distances (7.7 against about 8.0). Points per 4-clique keep falling with size (0.229, 0.190, 0.153, 0.129), and the largest point degree keeps rising (30, 42, 54, 68). That is the start of the pattern r = 1 shows one size earlier. The short range reads 2.8 throughout, below flat 4D's 3.7. At N = 1,600 (one run, 30 walkers) it reads 4.56, and points per 4-clique fall to 0.117.
- **r = 1: crumpled type at large scale.** The history passes 4 at long range and keeps rising with size (4.52 at N = 800, where flat space falls), which means long-range shortcuts. The relation-degree term pulls it back toward the extended pattern.
- **r ≥ 10: tree-like.** At r = 10 the history is tree-like at short range (1.4 to 2.1). At r = 100 it is a tree throughout (1.1 to 1.3; a random tree gives 1.2).
- **Growth rate per 4-clique, λ(N).** At r = 0.1 it is flat to 0.3% from N = 100 to 400 (1.349, 1.347, 1.349). For r ≥ 1 it falls with N (r = 1: 1.704, 1.673, 1.671, 1.654). So with c = size alone, r ≥ 1 favours small presents, while in the small-r region size is neutral to this accuracy.

**42.3's numbers were sampler artefacts, but its conclusion survives in a weaker form.** The corrected sum is 4D-like at small r and small size, and drifts toward crumpling as the size grows. **(c): no stable smooth phase of the two-length sum is seen.** Large r gives trees. Small r gives a 4D-looking window that closes with size, which is the known behaviour of 4D triangulation sums without layers [T: Euclidean dynamical triangulations, from memory]. The time label and source/sink condition of 41.3 delay the crumpling but do not stop it at these sizes. Because (a) and (b) reduce to (c), **the plain sum of 41.3 does not give a graviton.** A further restriction is needed. In published models the one that works is a layered, proper-time slicing [T: Ambjørn, Jurkiewicz, Loll]; 43.5 shows what it means for this rule.

### 43.4 Other items closed

- **Flag restriction (42.3, "not tested"): impossible with these moves.** No Pachner move has flag complexes at both ends, because the missing simplex already has all its edges. This is in `rcd_refoliation_and_matter.md` and was checked by the argument.
- **42.4 item 1 (ρ term, finer r scan): done with the new sampler.** It covered ρ, point-degree and relation-degree terms, and r from 0.03 to 100.
- **Infinite-size limit of 39.2: no size cap needed.** Finite-time bridges are unique without one (`rcd_unrestricted_curvature_and_clocks.md`). The λ(N) data above shows which sizes an uncapped vacuum favours.

### 43.5 Why it crumples, and the fix inside the rule

**Lifetimes [exact, and measured].** Each 4-clique of a history has a lifetime ℓ = t(burying 5-clique) − t(creating 5-clique), and 41.3's term λ·Σ_adjacent|Δt| is λ·Σ ℓ.
- A rewrite creates c four-cliques and buries 5 − c, the five faces of its 5-clique. In a steady present, creation equals burial, so the mean of c is 2.5 for any mix of rewrites. Little's law then gives **mean lifetime = N / 2.5 rewrites exactly, for every r**. That is 0.4 in units of N rewrites (measured 0.393 to 0.399).
- The spread is that of memoryless clocks. The measured sd/mean is 1.06 to 1.08 at r = 0.1 (N = 400 to 1,600), 1.12 at r = 1 and 1.4 to 1.5 at r ≥ 10. An exponential gives 1.00.
- **So the rule's time label is maximally noisy.** It has no memory, and every 4-clique's clock is independent of its age.

**Layering is zero spread [exact].** Take integer t with ℓ = 1 for every 4-clique. Then the present between layers k and k+1 consists exactly of the 4-cliques created at layer k. Every 4-clique of a present is rewritten once per layer, in disjoint local rewrites, so a layer is a synchronous update of the whole present. Conversely, a synchronous update gives ℓ = 1 everywhere.
- 39.2's condition (every 4-clique fires at the same *average* rate) is the stochastic form of this; layering is the exact form.
- The rule as stated updates asynchronously, one rewrite at a time on independent clocks. **The simulations say asynchronous update crumples.**

**The local term [C; continuum reading argued].** Add μ·Σ_4-cliques (ℓ − ℓ₀)² to the 4D weight of 41.3. It is as local as the other terms, and μ → ∞ gives layering.
- In a smooth geometry with time function t, ℓ is about ε·|∇t|, with ε the cell size. So the term reads μ'∫(|∇t| − c)²√g, which drives the lapse to a constant: time labels become proper time.
- That proper-time slicing is the ingredient by which layered triangulations, the one lattice sum known to give an extended 4D phase, differ from the unlayered ones [T: Ambjørn, Jurkiewicz, Loll 2004–05]. Their large-scale theory is studied as Hořava-type gravity with that slicing [T: Ambjørn, Görlich, Jordan, Jurkiewicz, Loll 2010, from memory].
- Together with 41.4, the time sector becomes λ|∇t| + μ'(|∇t| − c)², a cuscuton plus a khronon-type term.

**What it costs [exact].** A clock that depends on age is not memoryless. The state becomes the present plus the age of each 4-clique, so 39.1's present-only reversibility no longer holds; this is 29.4's case of a rate that depends on the past. In the layered limit the state is again the present alone. The layer-to-layer matrix is positive, so A is fixed by Perron–Frobenius as in 39.2, with the same size cap. The 4D weight stays local.

**Not established:**
- that this sum has a smooth phase (our histories share vertices across layers, unlike the published layered models);
- that matter sees one light cone with the slicing present, which Weinberg's argument of 43.2 needs. That is the known open question for layered models.

### 43.6 Limits, and the next step

- **The verdict on (c) rests on a size trend over a factor of 16 (N = 100 to 1,600).** It is not a proof. A narrow window at some r not scanned (r between 0.3 and 1, or with the ρ and relation-degree terms tuned together) is not excluded.
- **Next step: put the μ term of 43.5 into the sampler and rerun the same tests.** Ages become part of each walker's state. Then check whether the walk dimension stays at 4 as N grows.

Items outside this line were not attempted: mirror gapping, t, three generations, and 41.6 item 2 as a derivation.

## 44. Update 0.35 (2026-11-23): quantum gravity from David's own axioms (the growth reading) [exact where tagged, checked in `scripts/rcd_v4/growth/growth_checks.py`; the rest C or T from memory]

David [D] (2026-11-23): "Try getting quantum gravity starting from my actual ideas."

Sections 13 to 43 used reading P/S of section 4: a 3D network rewritten, with Pachner moves. That came from Claude's recommendation in section 4, not from David. His own statements (`CONTEXT.md`) are:
- awareness notices;
- noticing creates distinctions, which are relations;
- **the sequence of distinctions is time**;
- the next distinction is picked with e^(ΔRCD)/Z;
- RCD counts indirect relations by length, with a short cutoff;
- spacetime and the Born rule should come out.

That is reading H (growth): distinctions are only ever added. This section starts there.

### 44.1 The object [C, the one choice made]

A new distinction is related to the earlier distinctions it notices. "Came after, through noticing" is transitive, so the distinctions form a partial order grown one element at a time. FA's sequence is the order of noticing. The new element's past can be any down-set of what exists. This is a causal set grown sequentially [T: Rideout and Sorkin 2000].
- **Order plus count is geometry.** The order fixes the light cones, and the count fixes volume. For orders that approximate a spacetime, the two together determine its whole geometry [T: Hawking, King, McCarthy 1976; Malament 1977, from memory].
- **So "spacetime is the stable structure of the relations" is a theorem in this reading, not a hope.** That holds whenever the grown order is spacetime-like.

### 44.2 RCD's ingredients are gravity's action [T: Benincasa and Dowker 2010, from memory; identification C]

The causal-set action whose average over a curved spacetime is the Einstein–Hilbert action, ∫R, is, in 4D and up to a factor:

S = (points) − (direct relations) + 9·(relations with 1 distinction between) − 16·(with 2 between) + 8·(with 3 between).

These are RCD's ingredients: points, direct relations, and indirect relations weighted by distance with a short cutoff. The weights alternate in sign, which 2.3/R6 already required, instead of David's all-positive 1/L². So **gravity's action is a specific RCD**, RCD = −βS, with β set by the Planck length. On flat 4D it averages about 0 per point, and on a chain about +1 (section 5 table).

### 44.3 FA's rule is generally covariant exactly when Z depends only on the number of distinctions [proved here; checked]

Take RCD to be any function of the order. Call the rule covariant if every noticing order of the same final structure has the same probability, so that the order of noticing distinctions that cannot see each other is unobservable. Lorentz invariance needs this.

**Theorem.** The rule is covariant if and only if Z(C) = Σ_children e^(RCD(child) − RCD(C)) depends only on the size of C. Then

P_n(C) = L(C) · e^(RCD(C)) / Λ_n,

where L(C) is the number of noticing orders of C (its linear extensions) and Λ_n = Z_0·…·Z_(n−1).

*Proof.*
- **Z is equal on siblings.** A history's probability is e^(RCD(end) − RCD(start)) / Π Z(C_k). Two histories that add x then y, or y then x (unrelated, with the same pasts), reach the same order. So covariance gives Z(C+x) = Z(C+y) for any two children of any C.
- **All orders of one size are linked by sibling steps.** Any order that is not an antichain has a maximal element with a nonempty past. Swapping it for an isolated element is a sibling step that adds one isolated element. Repeating reaches the antichain in at most n steps.
- So Z is the same for every order of a size. The converse and the formula are immediate. ∎

**Checks** (exhaustive at n = 5: 357 noticing histories, 63 orders):
- a random RCD is not covariant (probabilities differ by up to 29× within one order);
- RCD = (direct relations)·ln p + (unrelated pairs)·ln q gives Z = 1, covariance to 1e-15, and P_n = L·e^RCD exactly. That RCD is transitive percolation, the standard growth model.

**Consequences:**
- **RCD is not free; it is fixed by the future.** Covariance makes e^RCD a harmonic function: Z_n·e^(RCD(C)) = Σ over children of e^(RCD(child)). That is the growth-reading twin of 39.2, where A was fixed by the step weights.
- **Covariant DMST rules are exactly the covariant growth measures of causal set theory.** Bell causality, which restricts those to Rideout–Sorkin models, is not needed, because RCD may be global.

### 44.4 The noticing-order entropy, and what it forces on RCD [exact for 2D; argued for d dimensions]

By 44.3, every structure is weighted by L(C), the number of orders in which it could have been noticed.
- **Pure noise (n mutually unrelated distinctions)** has L = n!.
- **A d-dimensional spacetime-like order** has height about n^(1/d) and width about n^((d−1)/d), so ln L ≈ (1 − 1/d)·n·ln n.
- **The gap is ≈ (1/d)·n·ln n in favour of noise.** Exact for the 2D light-cone grid (hook-length formula): the gap divided by n·ln n is 0.476, 0.483, 0.488, 0.490 at n = 100, 900, 10,000, 90,000, approaching 1/2.

**Hence any RCD that adds over parts** (every motif count, including S above) differs between noise and 4D by only O(n), so a covariant growth produces a cloud of unrelated distinctions. **David's requirement "RCD is low for noise" must hold superextensively**, by at least (1/4)·n·ln n in 4D.

The term of exactly that size is −ln L(C): minus the information FA's sequence adds beyond the structure. It is a compression quantity, close to the MDL reading of RCD in `CONTEXT.md`.
- With RCD = −ln L − βS, the weight of each structure at fixed size is e^(−βS): the causal-set sum over histories, each structure counted once.
- Such fixed-size ensembles are not exactly consistent from one size to the next, so this holds as a target, not as an exact growth process [C].
- **So the RCD forced by the axioms has two parts: a local part that is gravity's action, and a global part that measures how determined the order of noticing is.**

### 44.5 Where "quantum" comes from [C; T for the measure]

Growth never removes distinctions, so the reversibility used in 2.2 and 39.1 is absent. Real weights give a classical random spacetime.

The quantum version is the same rule with complex RCD: RCD = iS/ħ (minus ln L), with no temperature, as David requires. Then e^(ΔRCD) are amplitudes. **[Corrected in 46.1: pairing only histories that end in the same structure makes the phases drop out. The measure of an event is |Σ a(h)|² over all its histories.]** The probability of a set of outcomes pairs every two histories that end in the same structure: Σ a(h)·a(h')*. That is Sorkin's quantum measure [T: Sorkin 1994; quantum sequential growth, from memory]. **It is the concrete form of "the Born rule comes out of the rule":** the Born pairing is how two noticing histories with the same result combine.

The real version e^(−βS) is the analytic continuation that causal-set simulations use [T: Surya 2012].

### 44.6 A real RCD containing gravity's action cannot give spacetime [exact for these families; checked in `scripts/rcd_v4/growth/layer_checks.py`]

Two kinds of order have an action of size n², while spacetime-like orders have size n:
- **Three-layer orders** (n/4, n/2, n/4 elements, with random relations between neighbouring layers): almost every relation is direct, so S ≈ −n²/8. Measured S/n² is −0.122, −0.114, −0.118, −0.122 at n = 40 to 320. These are also the most numerous orders: about 2^(n²/4) of them [T: Kleitman and Rothschild 1975].
- **Bow-tie orders** (half the elements below one middle element, half above it): almost every pair has exactly one element between, so S ≈ +9n²/4. Measured +2.03, +2.14, +2.19, +2.22.
- **For comparison:** a chain or an antichain has about +1 per point, and flat 4D about 0 per point.

So with a real weight e^(−βS), three-layer orders win by e^(βn²/8)·2^(n²/4). With e^(+βS), bow-ties win by e^(9βn²/4). **No sign of a real β gives spacetime, with or without the −ln L term of 44.4.** FA's rule as literally stated, a real probability e^(ΔRCD)/Z, cannot produce spacetime once RCD contains gravity's action.

### 44.7 With complex RCD the three-layer orders cancel themselves [exact leading form; checked exactly at small outer layers]

Take RCD = iβS − ln L, the quantum rule of 44.5, where each order gets weight e^(iβS).
- **Leading form.** On three-layer orders, S = n − (relations between neighbouring layers) + (rare terms between the outer layers). Summing over all of them gives e^(iβn)·(1 + e^(−iβ))^P, with P = n²/4 pairs between neighbouring layers. Its size is (2|cos(β/2)|)^P.
- **The phases cancel the 2^(n²/4) entropy.** For |cos(β/2)| < 1/2 the family adds up to less than one order's weight, and for any β ≠ 0 it is far less than its count.
- **Exact check.** Every three-layer order with outer layers of 2 and a middle layer of B elements was summed with the full action, through a transfer over middle elements, which matches brute force at B = 4. The sum divided by the number of orders falls exponentially with B, by a factor of 0.33, 0.21 and 0.068 per middle element at β = π/2, 2π/3 and π. At B = 64 it is 10⁻²⁹, 10⁻³⁶ and 10⁻⁶⁹.
- **Rate.** The rate is set by the outer-layer pairs with few elements between them (exactly 1/16 per element at β = π), not by the leading form.
- This is the cancellation found for the same family in the causal-set literature [T: Loomis and Carlip 2018, from memory].

**Consequence [C]: in DMST, quantum amplitudes are not an extra postulate; spacetime needs them.** Real weights are dominated by n²-action orders. Complex weights let the most numerous non-spacetime orders cancel among themselves. "No temperature" then means RCD is measured in units of ħ, as an imaginary exponent.

### 44.8 What this reaches, and what is open

**Reached.** David's axioms, with the one choice of 44.1, give causal-set quantum gravity:
- spacetime from order plus count;
- Einstein's action as an RCD with alternating weights;
- covariance if and only if Z depends only on size;
- quantum theory as the same rule with complex weights.

**DMST-specific results:**
- the covariance theorem for FA's normalization (44.3);
- the noticing-order entropy and the −ln L term it forces into RCD (44.4);
- real weights cannot give spacetime and complex ones can cancel the main competitors (44.6, 44.7), so quantum theory is required, not assumed.

A literature search on the second has not been done.

**Open** (the central open problem of causal set theory, now DMST's):
- **whether the sum is dominated by 4D spacetime-like orders.** The three-layer family cancels (44.7). Still open:
  - other many-layer families, which are fewer but numerous [T: Prömel, Steger and Taraz 2001, from memory];
  - whether spacetime-like orders cancel among themselves too.

  In 2D the sum has a spacetime-like phase [T: Surya 2012; Glaser, O'Connor, Surya 2018]; a 4D phase has not been shown.
- whether matter, gauge fields and three generations come from the same rule.

**Compared with 13–43:**
- That route needed an added layering to avoid crumpling (43.5). In this one the order of noticing is built in, and it causes the opposite problem: the noise entropy of 44.4.
- That route has a Hilbert space and a Hamiltonian; this one has a quantum measure.
- Choosing between them is David's call; this section is the one that starts from his words.

## 45. Update 0.36 (2026-11-23): DMST-Q, the axioms changed as little as needed, and what they drive [exact where tagged, checked in `scripts/rcd_v4/growth/`; C or T from memory otherwise]

David [D] (2026-11-23): "change as minimally as needed and drive QG".

### 45.1 The axioms, with each change and what forces it

| # | Axiom | Status |
|---|---|---|
| Q1 | Awareness notices one distinction at a time; the sequence is time. | David's, unchanged |
| Q2 | A new distinction is related to the earlier ones it notices; relations compose. | the one modelling choice (44.1) |
| Q3 | The next distinction has **amplitude** e^(ΔRCD)/Z. | changed from "probability". Forced by 44.6: no real weight gives spacetime |
| Q4 | Z depends only on how many distinctions exist. | added. Forced by covariance, which Lorentz invariance needs (44.3) |
| Q5 | RCD = i·θ·Y − ln(number of noticing orders), with Y = (points)/ε − Σ over related pairs of f(k, ε). Here k is the number of distinctions between, f(k, ε) = (1−ε)^k·[1 − 9εk/(1−ε) + 8ε²k(k−1)/(1−ε)² − 4ε³k(k−1)(k−2)/(3(1−ε)³)], and 1/ε is the range in distinctions. | changed from all-positive 1/L² weights. Curvature needs weights of both signs [T: Benincasa and Dowker 2010]. A long range (ε ≤ 0.1) was needed by 45.5, a reason withdrawn in 46.2; at ε = 1 this is the short-range count of 44.2. The i is forced by 44.6, and −ln L by "low for noise" with covariance (44.4) |
| Q6 | **Replaced in 46.1:** the amplitude of an event is the sum of the amplitudes of its histories, and its measure is the squared size of that sum. (Was: pair histories that end in the same structure, Σ a(h)·a(h')*. That makes the phases drop out.) | David's "Born rule comes out", made precise; the replacement is forced by Q3 (46.1) |

Everything else David has said is kept. Q2's "relations compose" is the only addition that is not forced by a requirement.

There is one gap between Q4 and Q5. With Q5 exactly, Q4 holds only approximately (44.4), so making them exactly compatible adds size-dependent terms to RCD. Those terms are fixed by the future, as A was in 39.2.

### 45.2 Free relations cancel when |cos(θ/2)| < 1/2 [exact leading form; checked at small sizes]

Almost all orders of a given size get their numbers from free relations between neighbouring layers [T: Kleitman and Rothschild 1975; Prömel, Steger and Taraz 2001, from memory]. Switching one such relation on or off changes Y by exactly 1, because it is a direct relation, apart from rare terms between non-neighbouring layers. So θ is the phase of one free relation; in the short-range form (ε = 1) θ = β.
- **Per free relation, the two states together contribute 1 + e^(−iθ).** Their size is 2|cos(θ/2)|, against 2 for the count.
- **So a layered family with P free relations adds up to about (2|cos(θ/2)|)^P.** It vanishes as P grows exactly when |cos(θ/2)| < 1/2, which is the window θ ∈ (2π/3, 4π/3) modulo 2π. In the short-range form the action takes integer values, so only θ modulo 2π matters there.
- **Checks.**
  - Three layers, exact up to a middle layer of 64 (44.7).
  - All 4- to 6-layer families with small layers, exhaustive: (1,3,3,1), (2,2,2,2), (1,4,4,1), (2,3,3,2), (1,2,2,2,2,1), up to 16.8 million orders each. The sum divided by the count is 10⁻³ to 10⁻¹ and falls with size. At these small sizes the rare terms set the rate, not the leading form.
- **Single orders with a huge action, such as bow-ties, are harmless once weights are phases:** each contributes size 1.

### 45.3 The window fixes the size of one distinction [C; normalization checked against Benincasa and Dowker, arXiv:1001.2725 v4]

The paper (v4) gives the following:
- the action as S/ħ = N − N_1 + 9N_2 − 16N_3 + 8N_4, with N_1 the direct relations, times "a number of order one which in 4D is the ratio of l² to l_p²";
- the operator B = (4/(√6 l²))[…] in its eq. (2);
- the density ρ = l⁻⁴, so l⁴ of spacetime per distinction;
- l_p² = 8πGħ.

Matching ⟨Σ B(−1)⟩ → ρ∫R/2 (from the limit ⟨Bφ⟩ → □φ − Rφ/2, from memory) to the Einstein–Hilbert action (1/16πG)∫R gives **β = (4/√6)·(l/l_p)²** for the short-range form.
- The first window gives **l/l_p between 1.13 and 1.60**, that is **5.7 to 8.0 times √(Għ)**.
- Further windows repeat, with (l/l_p)² shifted by 3.85 each time.
- **That pins the distinction size only for the short-range form, which 45.5 rules out.** For the long-range form, by my recollection of its normalization (not checked), θ = (4/√6)·(l/l_p)²·ε². The window then ties l·ε to the Planck length, so l is larger than l_p by the range factor.

So the cancellation that removes non-spacetime orders also says one distinction is about one Planck volume. That is not an input. It is the first number DMST-Q produces.

### 45.4 What comes out at large scales, if spacetime-like orders dominate [argued; T for each ingredient]

- **Einstein's equations** [does not follow as argued; see 46.3]. On spacetime-like orders the action averages to the Einstein–Hilbert action [T: Benincasa and Dowker], so the stationary-phase histories of Σ e^(iβS) obey Einstein's equations, with G set by ℓ_p.
- **The size of the cosmological constant.** The number of distinctions is the 4-volume, and Q1 makes it FA's clock. Fixed-count sums are unimodular gravity, where Λ is conjugate to volume. The number-to-volume relation fluctuates by √n, which gives Λ ≈ 1/√V in Planck units: about 10⁻¹²⁰ today, the observed size. Sorkin predicted this before it was measured [T: Sorkin 1991; Ahmed, Dodelson, Greene, Sorkin 2004, from memory]. DMST-Q inherits it, because Q1 already says count = time.
- **Matter can live on the order.** Free quantum fields have a canonical vacuum on any such order [T: Johnston 2009; Sorkin 2011, the Sorkin–Johnston state]. Whether the rule itself makes matter is not shown.

### 45.5 The crux, measured: spacetime-like orders cancel with the short-range action, not with the long-range one [checked; `scripts/rcd_v4/growth/sprinkle_spread.py`, 12 sprinklings per point] [√n reading withdrawn in 46.2: a small-size effect; in 4D the spread grows like n^(3/4) or faster at every range]

Spacetime-like orders survive the phases only if their actions are close to each other. In that case e^(iθY) adds up instead of cancelling, and the loss is about e^(−θ²·var(Y)/2). Measured on orders sprinkled into a flat 4D diamond:

| Form | n = 250 | 500 | 1,000 | 2,000 | Grows like |
|---|---|---|---|---|---|
| short-range (ε = 1), spread of Y | 357 | 670 | 1,383 | 2,508 | **n** (1.3·n) |
| ε = 0.3 | 145 | 178 | 368 | 1,130 | about n |
| ε = 0.1 | 75 | 155 | 337 | 431 | **√n** (≈ 10·√n) |
| ε = 0.03 | 156 | 305 | 311 | 490 | **√n** (≈ 10·√n) |

- **The short-range action rules itself out.** A spread growing like n means a loss of e^(−Θ(n²)), the same as the three-layer families, so spacetime cancels with everything else.
- **The long-range action passes this test.** A spread growing like √n means a loss of only e^(−O(n)), while the free-relation families lose e^(−Θ(n²)).
- **So the gravity part of RCD must reach far.** Indirect relations are weighted over about 1/ε ≥ 10 distinctions between, with a weight that is positive at short distance, negative further out and decaying. That is close to David's original form (weights decaying with distance, cutoff around 6), except for the sign change. Q5 above is stated in this form.
- Range of the evidence: 12 orders per point and n ≤ 2,000. The spreads are good to about 20%, and the √n reading rests on ε = 0.1 and 0.03 only.

### 45.6 Does the action pick 4D? Spread on spacetime-like orders of other dimensions [checked, noisy; `scripts/rcd_v4/growth/dimension_spread.py`, output in `dimension_spread_2026-11-23.txt`] [reading withdrawn in 46.3: no spacetime-like class adds up in step, so the spread does not select 4D]

Here the same 4D long-range action is evaluated on orders sprinkled into flat d-dimensional diamonds. The table gives the spread of Y divided by √n; constant means the class survives the phases, and growing means it cancels. Each row lists n = 250, 500, 1,000, 2,000.

| d | ε = 0.1 | ε = 0.03 |
|---|---|---|
| 2 | 6.7, 6.4, 7.1, 6.2 | 7.7, 7.6, 8.0, 7.9 |
| 3 | 6.3, 5.7, 9.1, 15.6 | 4.6, 14.8, 7.3, 27.9 |
| 4 | 4.7, 7.5, 11.3, 15.7 | 9.6, 11.2, 9.7, 12.4 |
| 5 | 7.3, 12.9, 20.1, 19.3 | 11.3, 21.6, 35.4, 36.1 |

The ε = 0.1 rows disagree with 45.5's run at n = 2,000 (431 there, 704 here), so a single entry is good only to a factor of about 1.5.

**Reading [C]:**
- **5D-like orders spread fastest**, so they cancel more than 4D. That points the right way.
- **2D-like orders spread like √n**, so they survive as well as 4D. Between those two, the count decides: there are at most (n!)^(d−1) orders of dimension d, so 4D has room for about 2·n·ln n more entropy.
- **4D spreads like √n at ε = 0.03** in both runs. At ε = 0.1 this run looks closer to n.

**So the action plausibly favours 4D over 5D, and entropy favours 4D over 2D. Neither is shown.** Settling it needs about 10× more samples and larger n. With the vectorised code here, that is hours, not days.

### 45.7 Open, in order (superseded by 46.4)

1. **The crux, after 45.5 and 45.6: whether 4D wins among the classes that survive.**
   - Settled: free-relation families cancel (45.2), and the short-range action is ruled out (45.5).
   - Suggested, not shown: 5D cancels faster than 4D, and 4D has more entropy than 2D (45.6).
   - Not computed: the number of 4D-like orders. Curvature selection by stationary phase is argued only (45.4).
   - Next: about 10× the samples of 45.6, and n up to 8,000.
   - 2D evidence: there is a spacetime-like phase when the sum is restricted to 2D orders [T: Surya 2012; Glaser, O'Connor, Surya 2018].
   - Nothing is known for unrestricted 4D with phases, which has a sign problem for simulation.
2. Exact compatibility of Q4 and Q5 (45.1).
3. Pin down which window applies. The normalization is now checked; nothing yet singles out the first window.
4. Matter and generations from the same rule; the levels D1, D2.

## 46. Update 0.37 (2026-11-23): the pairing rule corrected; spacetime-like orders cannot add up in step [exact where tagged; checked in `scripts/rcd_v4/growth/`]

David [D] (2026-11-23): "Go" (the larger 4D-selection test offered at the end of 45).

This section has two results.
- **46.1 fixes an error in Q6.** The fix makes the cancellations of 44.7 and 45.2 count.
- **46.2 and 46.3 close the route by which 45.5 and 45.6 hoped the action would select 4D.**

### 46.1 Q6 as written made the phases do nothing; the fix is forced [proved; checked in `pairing_check.py`, output `pairing_check_2026-11-23.txt`]

- **The error.** Under Q4, every history that ends in the same structure C has the same amplitude, e^(RCD(C))/Λ_n (44.3). Q6 paired only histories that end in the same structure, so each phase met its own conjugate and dropped out. The measure of a structure was L(C)²·|e^(RCD(C))|²/|Λ_n|², and with Q5's −ln L that is the same for every order. Every order would be equally likely, three-layer orders would win, and 44.7 and 45.2 to 45.6 would have no effect.
- **It was also inconsistent.** I checked it exactly over all growth histories up to 5 distinctions, with complex percolation (p = 0.5 + 0.6i, covariant with Z = 1):
  - The total measure is 1, 1.22, 3.10, 8.92 and 34.8 at n = 1 to 5, not 1.
  - The event "the first three distinctions form a chain" has measure 0.372, 0.534 and 1.388 when evaluated at n = 3, 4 and 5. So it depends on when the question is asked.
- **The fix: the amplitude of an event is the sum of the amplitudes of all its histories, and its measure is the squared size of that sum.**
  - Why it is forced: Q3 makes the amplitudes of all histories of one length add to 1. Any pairing that splits histories into classes gives a total measure of Σ|class amplitude|². That equals |Σ class amplitudes|² = 1 for every RCD only if there is a single class.
  - The same check passes: the total measure is 1.0000 at every n, and the chain event is 0.3721 (= |p|⁴) at n = 3, 4 and 5, because continuations add to 1.
- **Reading [C].** FA's count of distinctions is the only fact all histories share. Any question about the structure gets |sum of amplitudes|². Measures add only where interference vanishes, and an event of measure about 0 does not happen [T: Sorkin's quantum measure and preclusion, from memory].
- **Consequence.** The family sums of 44.7 and 45.2 are now exactly the physical amplitudes, so their cancellation is real. The rule above replaces Q6 in 45.1 and the pairing sentence in 44.5.

### 46.2 In 4D the action's noise on spacetime-like orders grows like n^(3/4) or faster, at every range [derived; checked in `variance_scaling.py` and `variance_prediction.py`]

**Mechanism.** Boosts are unbounded. So in a 4D region of n distinctions, each distinction has about √n partners just off its light cone with few distinctions between them. Measured (`near_cone_pairs.py`): pairs with at most 3 between, per distinction, number 12, 19, 33 and 52 at n = 500 to 4,000.
- **Their average contribution cancels exactly in 4D.** Let g(x) = e^(−x)(1 − 9x + 8x² − 4x³/3), the average weight of a pair with x expected distinctions between. Then ∫x^(−1/2)·g(x) dx = 0, and that cancellation is what makes the Benincasa–Dowker action work. In 2D the matching integral also vanishes; in 3D and 5D it does not (−0.084 and +0.195).
- **Their noise does not cancel, because squares are positive.**
  - The pair term of the variance is V2 = Σ g(ε·μ)² over related pairs, where μ is the expected number between.
  - For a flat 4D diamond, V2 tends to **0.77·n^1.5·ε^(−1/2)** (derived). The constants are ∫x^(−1/2)·g² dx = 1.542 and a diamond integral of 4.38.
  - So at large ε·n the spread is at least about 0.9·n^(3/4)·ε^(−1/4) (leading order), and a longer range makes it larger, not smaller.
- **Any action that sums a weight of the count between over related pairs has this noise.** A nonzero weight has a nonzero Poisson average. A pair just off the light cone looks locally like any short pair (Lorentz invariance), so no local rule can leave those pairs out [argued].

**Checked.** 200 orders per point up to n = 2,000, 120 at 4,000 and 60 at 8,000 (`runs_variance_2026-11-23.sh`; raw output in `out/`; summaries in `variance_scaling_2026-11-23.txt` and `variance_table_2026-11-23.txt`). The spread of Y on orders sprinkled into a flat 4D diamond:

| Range | n = 250 | 500 | 1,000 | 2,000 | 4,000 | 8,000 | Slope, last three sizes |
|---|---|---|---|---|---|---|---|
| ε = 1 (short-range) | 366 | 820 | 1,606 | 2,826 | 4,906 | 9,804 | 0.90 |
| ε = 0.1 | 80 | 175 | 378 | 819 | 1,503 | 2,610 | 0.84 |
| ε = 0.03 | 135 | 236 | 399 | 780 | 1,567 | 3,269 | 1.03 |
| √n growth from the first ε = 0.1 entry, for comparison | 80 | 113 | 160 | 226 | 320 | 453 | 0.50 |

- At every range, the slope at the largest sizes is 0.8 to 1.06, never the 0.5 of √n. At ε = 0.1, the spread divided by √n is 5.0, 7.8, 11.9, 18.3, 23.8 and 29.2.
- In every run of every dimension the variance is at least the measured pair term V2 (ratio 1.3 to 334).
- The measured V2 rises toward the derived limit: 75% of it at ε = 1 and n = 8,000, and less at longer range, where the limit needs ε·n ≫ 1.
- Each spread is good to about 10%.

- **45.5's √n reading was a small-size effect.** It rested on ε·n ≤ 200, and it is withdrawn.
- **Other dimensions.** The derived limits are n^0.5 (times a log) in 2D, n^0.75 in 4D, n^0.83 in 3D and n^1.1 in 5D. In 3D and 5D the average does not cancel, which adds a larger term.
  - The measured slopes over n = 2,000 to 8,000 are 0.51–0.76 (2D), 0.71–0.80 (3D), 0.84–1.03 (4D) and 0.84–1.09 (5D). That is consistent with those limits given the noise (about ±0.15) and the slow approach, but no dimension has reached its final slope, so it is not a sharp test.
  - At n = 8,000 and ε = 0.1 the spreads are 813 (2D), 2,076 (3D), 2,610 (4D) and 3,571 (5D).
  - **At n = 8,000, 2D has the least noise at every range.** 4D's is above 3D's at every range, and below 5D's at every range except the short one (ε = 1). At small n the order varies.

### 46.3 What it means: no class of spacetime-like orders adds up in step [derived; consequences C]

- **Sizes.** The window needs θ ≥ 2π/3, and the smallest spread measured is 80 (4D, n = 250, ε = 0.1; the other dimensions' smallest at n = 250 are 88 to 118). So two orders sprinkled into the same spacetime differ in phase by 170 radians or more: their phases are unrelated at every size that can be run.
- **So the coherence test of 45.5 and 45.6 does not select 4D.**
  - **4D-like orders never come into step.** Their phase loss grows like e^(−c·n^1.5), faster than any entropy.
  - **2D-like orders lose about e^(−120·n) or more.** Their variance per distinction is 53 to 83 at n = 2,000 to 8,000, at the best range, and grows slowly if at all. Their entropy (about n·ln n) could win that back only at astronomically large sizes, if at all.
  - If coherence decided anything, it would favour 2D over 4D. The reading of 45.6 is withdrawn.
- **What survives.** The free-relation cancellation (45.2) does not need coherence. Each free relation changes Y by exactly 1, so those phases are locked. By 46.1 the cancellation now enters the measure directly, so three-layer and other free-relation families are still removed.
- **What fails.**
  - The action does not select 4D by making 4D orders add in step. Among orders that do not cancel in families, the measure goes roughly with their number.
  - 45.4's "Einstein's equations by stationary phase" does not follow as argued, because a geometry's total phase is not its average action.
- **What would be needed [C].** In ordinary field theory the micro-phases are also random, but the sum over them factors into local pieces, so it still gives a smooth effective action. In 4D the pairs just off the light cone link distant regions and block that factoring. That is now the precise obstacle. I believe related non-locality problems are discussed in the causal-set literature, but I have not checked.

### 46.4 Open, in order (replaces 45.7)

1. **The classical limit.** Does the sum over the orders of one 4D geometry factor into local pieces despite the pairs just off the light cone? If not, RCD's gravity part cannot be a sum over pairs, and a different form is needed.
2. **Counting.** Among orders that do not cancel in families, do 4D-like ones dominate by number? This cannot yet be posed sharply, because cancelling is a property of families, not of single orders.
3. Exact compatibility of Q4 and Q5 (45.1).
4. Which window applies (45.3).
5. Matter and generations; levels D1 and D2.


## 47. Update 0.38 (2026-11-23): lifetime bounds, reflection-positivity obstruction on 43.5, and all-activity soft-exchange bounds through fluctuating macro triangulations [proved; checked in `scripts/rcd_v4/exchange/`]

David [D] (2026-11-23): "Everything you're doing should be added to the dmst wm if you agree."

This section enters the verified network-route (ordinary 4D Pachner + clock) results proved after 43–46 (`rcd_lifetime_obstruction.pdf`, `rcd_lifetime_measure.pdf`, `rcd_tensor_excursion_exchange.pdf`, `rcd_stellar_core_exchange.pdf`, `rcd_irregular_depth_exchange.pdf`, `rcd_macro_bistellar_exchange.pdf`). All companion scripts are copied into `scripts/rcd_v4/exchange/` and pass there.

### 47.1 Lifetime spread floor and reflection-positivity failure of 43.5's quadratic term [proved; checked in `verify_rcd_equal_lifetimes.py`, `verify_rcd_lifetime_weights.py`]

1. **Exact spread floor in the unmodified reversible sum.** In the reversible present-only clock sum of 39–41 ($W h = \lambda N_3 h$), a tetrahedron sampled at birth has survival law equal to a positive mixture of exponentials (killed reversible generator $A$, entrance flux $J = \frac{5}{2}\lambda \mathbb{E}_\pi N_3$), giving exact mean $\mathbb{E}\tau = 2/(5\lambda)$ and $\operatorname{sd}(\tau)/\mathbb{E}\tau \ge 1$ (equality only for a single rate). Thus no choice of move-weight ratio $r$ can make a narrow lifetime band typical in the unmodified reversible sum.
2. **Equal-lifetime obstruction vs. narrow-band 4D sweeps.** With distinct event times, *exact* equality $\ell \equiv \ell_0 > 0$ collapses the bulk event dual graph to disjoint 1D paths (spectral and ball dimension 1). However, strictly ordered 4D sweeps on closed 3-torus presents ($30 L^3$ tetrahedra up to $\pm 3$) exist with relative lifetime spread $O(1/L) \to 0$ (checked for $L = 3, 4, 6$). So the obstruction does not rule out narrow-band 4D sweeps.
3. **Obstruction to 43.5's quadratic penalty.** The quadratic lifetime weight $\mu\sum(\ell - \ell_0)^2$ proposed in 43.5 violates Osterwalder–Schrader time-reflection positivity on an explicit 3-sphere bridge (cut-kernel determinant $-0.0412 < 0$ for one subdivision and one inverse, `verify_rcd_lifetime_weights.py`). Even if running 43.5's term in `sum43` produces a 4D-looking phase for target A1, it does not directly define a positive Hilbert space under Wick rotation.

### 47.2 Fixed-core excursions and stellar subdivisions: uniform contraction vs. persistent irregular anisotropy [proved; checked in `verify_rcd_tensor_excursions.py`, `verify_rcd_stellar_cores.py`, `verify_rcd_irregular_depth.py`]

On the periodic 4D Kuhn history with the two conditionally Gaussian vertex probes — incidence ($I$, stiffness $g_I$) and changed-edge ($C$, stiffness $g_C$), calibrated to identical bare long-wavelength tensors $K_s = a_s(I + \mathbf{1}\mathbf{1}^t)$ ($a_I = 60 g_I$, $a_C = 8 g_C$):
- **Tetrahedron excursions ($1 \to 4 \to 1$):** A transverse-traceless shear on a fixed Kuhn core produces unequal single-insertion screened probe vertices; weak-activity convexity excludes a common $1/q^2$ exchange pole against hard wave packets.
- **Uniform stellar refinement contracts the discrepancy:** Replacing each 4-simplex by 5 legal stellar cones around a private vertex and iterating uniformly to depth $d$ contracts the relative discrepancy between calibrated $I$ and $7C$ as $6(5/19)^d \to 0$ (exact Schur elimination checked across 72 local orders and 8 two-round 25-event histories).
- **Unbounded irregular depth preserves anisotropy:** Two legal irregular stellar spines of depth $d$ placed in two simplices of each Kuhn cube produce finite positive-definite rescaled IR kinetic tensors with limiting directional ratios $\lim K_I(e_1)/K_I(e_4) = 35/17$ and $\lim K_C(e_1)/K_C(e_4) = 27/13$ (exact difference $4/221$; checked across 64 direct eliminations and depth $20{,}000$). Depth alone does not enforce probe equivalence.
- **No exchange pole in fluctuating subdivision ensembles:** Summing optional one-round stellar refinements over all $2^{24V}$ Kuhn configurations at *all* positive activities $z_i > 0$ (Bubley–Dyer path coupling, $\alpha < 0.24$), or summing arbitrary-depth irregular stellar trees at every simplex inside layer windows at weak activity ($\rho < 1$, Brascamp–Lieb $\kappa = 1 - \frac{48}{5e} B_1 > 0$), uniformly bounds the four-leg-amputated mixed $IICC$ exchange as $q \to 0$, excluding a common $1/q^2$ pole.

### 47.3 Fluctuating 4D macro triangulations: $2 \leftrightarrow 4$ edge-creating and sign-indefinite $3 \leftrightarrow 3$ bistellar flips at all activities [proved; checked in `verify_rcd_macro_bistellar.py`]

Previous ensembles kept the macro triangulation fixed and only added private subdivisions (monotonically increasing $L_I, L_C$). Genuine fluctuating 4D macro triangulations with **zero private vertices** now admit exact all-activity bounds:

1. **Macro $2 \leftrightarrow 4$ bistellar flips ($2^{6V}$ edge-disjoint and $2^{12V}$ covering all $24V$ Kuhn simplices).**
   - Inside each Kuhn cube, pairing adjacent permutations $(a,b,c,d) \leftrightarrow (a,c,b,d)$ (position-1 swaps in the weak Bruhat poset of $S_4$) partitions all $24V$ simplices into $12V$ simplex-disjoint 2-simplex blocks whose contracted Bruhat DAG is acyclic of exact depth 6 (depth 7 for the symmetric $6V$ globally new-edge-disjoint subfamily creating one unique non-Kuhn macro edge $e_c - e_b$ per transverse plane per cube).
   - All 12 pairs (40 legal four-event Pachner orders) preserve boundary tetrahedra and $\Delta N_3$, so disjoint Bruhat-rank windows factorize the original clock weights into positive activities $z_i > 0$.
   - Every legal four-order gives exact increments $\Delta L_C^{(2\to 4)} = 2g_C(f_p-f_q)^2$ (rank 1) and $\Delta L_I^{(2\to 4)} = 4g_I(f_p-f_q)^2 + 2g_I\sum_{v\in T}[(f_p-f_v)^2 + (f_q-f_v)^2]$ (rank 5). Calibrated ($g_I = 1/60, g_C = 1/8$), single-insertion shear vertices disagree strongly: along $k_\parallel = (0,1,-1,0)$, $V_C^{\text{bare}} = 1$ vs. $V_I^{\text{bare}} = 8/15$ (screened ratio $V_C^{\text{scr}}/V_I^{\text{scr}} \approx 1.8144$ at $L = 12$); along $k_\perp = (1,0,0,-1)$, $V_C^{\text{scr}} = 0$ identically vs. $V_I^{\text{scr}} \approx 0.1311 > 0$.
   - Log-supermodularity (FKG) gives strictly positive mixed dipole covariance ($\operatorname{Cov}(U_I, U_C) > 0$, checked on $3^4$), while 8 explicit edge-disjoint two-step Kuhn paths ($C_{\text{eff},I} = 60 g_I$, $C_{\text{eff},C} = 8 g_C$) plus Foster's theorem prove purely analytic rational path-coupling contraction for all $V$ and **all positive inhomogeneous $z_i > 0$**:
     $$\epsilon_C \le \frac{1}{4}, \quad \epsilon_I \le \frac{2}{15}, \quad H_C \le 2, \quad H_I \le \frac{6}{5} \implies \alpha_{6V} \le \frac{33}{400} = 0.0825 < 1, \quad \alpha_{12V} \le \frac{33}{200} = 0.165 < 1.$$
2. **Sign-indefinite macro $3 \leftrightarrow 3$ flips ($2^V$ pure and $2^{6V}$ joint with $5 \times (2 \leftrightarrow 4)$).**
   - Applying one periodic $2 \to 4$ flip per cube on $(0,1,2,3) \leftrightarrow (0,2,1,3)$ creates a legal $26V$-simplex background with a globally simplex-disjoint manifold $3 \leftrightarrow 3$ orbit (Orbit 1, 1 per cube) coexisting disjointly with 5 edge-disjoint $2 \leftrightarrow 4$ pairs per cube, and admitting an exact periodic infinite-cover firing-window schedule (stride $M = 5$ sub-windows per cube layer across all 57 quotient edges of $\mathbb{R}^4$, verified for all 6 background four-orders).
   - Orbit 1 has: (i) **exact clock symmetry to all orders in $\lambda D$** (both sides have 2 legal Pachner orders, all with move sequence $(2,3,2)$ and volume jumps $(+1,-1,+1)$); (ii) **exact $C$-blindness** ($\Delta L_C \equiv 0$, forcing $\operatorname{Cov}(U_I, U_C) \equiv 0$ at any activity even while $\operatorname{Var}(U_I) > 0$); and (iii) a **sign-indefinite** zero-trace quadrupole $\Delta L_I = 2g_I(Q_B - Q_A)$ breaking monotonicity ($L_{I,\eta} \not\succeq L_{I,\text{bg}}$).
   - Using the strictly positive lower bound $L_{I,\min} = L_{I,\text{bg}} - 2g_I\sum_x Q_{A+x} \succeq \frac{5}{6} L_{I,0}^{\text{Kuhn}}$ and integrating the signed Woodbury log-odds derivative along $t \in [0, 1]$ proves uniform contraction at **every positive inhomogeneous activity**:
     $$\alpha_{3\leftrightarrow 3} \le \frac{1}{16} = 0.0625 < 1, \qquad \alpha_{\text{joint}} \le \frac{61}{200} = 0.305 < 1.$$
   - All three four-leg-amputated Euclidean connected exchanges ($IIII$, $CCCC$, and $IICC$) smeared against hard wave packets stay uniformly bounded as $q \to 0$, excluding a common massless $1/q^2$ pole across the entire $2^{6V}$ fluctuating macro-triangulation ensemble.

### 47.4 What remains open on the network route (targets A1, A4)

With fixed-core subdivisions, unbounded irregular depth (weak activity), macro $2 \leftrightarrow 4$ edge rewiring, sign-indefinite macro $3 \leftrightarrow 3$ triangle rewiring, and arbitrary positive activities all excluded from producing a common $1/q^2$ pole inside periodic layer windows, any massless spin-2 exchange in ordinary Pachner histories must come from either: (1) removing the global layer-window clock conditioning (long-range timing correlations), or (2) unbounded-degree / global triangulation excursions that violate the bounded-degree lower bound $L_{\min} \succ 0$ — together with finding a reflection-positive replacement for 43.5's quadratic lifetime penalty.

## 48. Update 0.39 (2026-11-23): exact algebraic constraints on targets B2, C2, C3, C4, and C5 [proved; symbolically checked in `scripts/rcd_v4/exchange/verify_algebraic_constraints.py`]

These are paper-and-algebra results constraining David's non-spacetime targets without waiting on A1. None closes its target's pass test yet; each sharpens what can and cannot work.

### 48.1 No-signaling constraint on target B2 (Born-rule deviation for integrated systems) [proved; T: Gisin 1989, Polchinski 1991, Kaplan–Rajendran 2022]

Applying a local integration-weighted reweighting $P(b \mid \psi) = w_b |\langle b|\psi\rangle|^2 / \sum_c w_c |\langle c|\psi\rangle|^2$ with $w_b = e^{\beta C_b}$ to one half of a maximally entangled Bell pair $|\Phi^+\rangle$ allows instantaneous superluminal signaling between Alice's $\{Z, X\}$ steering bases with exact gap
$$\Delta P(0) = P_Z(0) - P_X(0) = \frac{w_1 - w_0}{2(w_0 + w_1)} = \frac{1}{2}\tanh\!\left(\frac{\beta(C_1 - C_0)}{2}\right) \neq 0 \quad \forall\, C_1 \neq C_0.$$
By Hughston–Jozsa–Wootters + Busch's theorem, any local no-signaling probability law is strictly linear ($F_b(\rho) = \operatorname{Tr}(E_b\rho)$). Hence target **B2** cannot be a static local diagonal deformation of $|\psi|^2$ (naive $e^{\beta \Delta\text{RCD}}|\psi|^2/Z$). Three causally safe mechanisms survive:
1. **Linear geometric/gravitational trace-out:** Tracing out bulk geometry in a linear matter+geometry Hilbert space suppresses off-diagonal interference visibility by a Kähler/Fubini–Study distance $-\ln|\gamma_{\text{grav}}| = \frac{1}{2}\operatorname{Tr}[(\mathbf{1}+XX^\dagger)^{-1}\delta X(\mathbf{1}+X^\dagger X)^{-1}\delta X^\dagger]$ scaling extensively with coupled boundary modes (does not shift diagonal weights in a non-interfering basis).
2. **Retarded past-lightcone self-coupling (Kaplan–Rajendran 2022):** Coupling local evolution to $\int \mathrm{d}^4 y\, G_{\text{ret}}(x-y)\langle\Psi|\hat O(y)|\Psi\rangle$ inside $J^-(x)$ blocks spacelike signaling and maps directly onto David's realized past history $H_t$ (`notes/2026-11-13_possibility_and_actuality.md`, §29.4); closing Polchinski's intra-lightcone Everett phone requires real actualization (relativistic objective collapse) rather than uncollapsed Many-Worlds.
3. **Internal persistence conditioning (Doob $h$-transform):** Conditioning an integrated Markov-blanket agent on its own survival shifts internal transition weights $K_h(y|x) = \frac{h(y)}{h(x)}K(y|x)$ without altering external marginal Born probabilities.

### 48.2 Exact Connes KO-dimension 6 and order-one exclusion of $\Phi(\phi_X)$ on the 5-clique algebra $\Lambda(\mathbb{C}^5)$ (targets C2, C3, C5) [proved; checked to $10^{-14}$; T: Connes 2006, Chamseddine–Connes 2007]

On a single $d$-simplex's exterior algebra $\Lambda(\mathbb{C}^{d+1})$ (the own-copy rewrite space of 22.1 and 24.1), equip the space with level sign $\gamma_\sigma = (-1)^N$, "is part of" operator $\Phi(\phi) = \sum_j (\phi_j a_j^\dagger + \phi_j^* a_j)$, and natural complement/charge-conjugation operator $J_\sigma = \bigl[\prod_{j=1}^{d+1}(a_j + a_j^\dagger)\bigr] K$:
- **Dimension selection ($d = 4$):** $J_\sigma^2 = (-1)^{(d+1)d/2}$, $J_\sigma \Phi(\phi) = (-1)^d \Phi(\phi) J_\sigma$ (for arbitrary complex $\phi \in \mathbb{C}^{d+1}$), and $J_\sigma \gamma_\sigma = (-1)^{d+1} \gamma_\sigma J_\sigma$. Thus **$d = 4$ (the 5-clique, $\Lambda(\mathbb{C}^5) = \mathbf{16}_+ \oplus \overline{\mathbf{16}}_-$) is the smallest non-trivial simplex ($d > 0$) with exact Connes KO-dimension $6 \bmod 8$** ($(\epsilon, \epsilon', \epsilon'') = (+1, +1, -1)$). Its product with 4D spinors (KO-dim $4$) has KO-dim $10 \equiv 2 \bmod 8$, eliminating fermion quadrupling ($d = 2$ gives KO-dim $2$; $d = 3$ gives $\epsilon'' = +1$).
- **Exact particle/antiparticle and charge formulas under the $3X + 2Y$ split (§23):** $\gamma_X = (-1)^{N_X}$ splits $\Lambda(\mathbb{C}^5)$ into exact particles ($\gamma_X = -1$: $N_X \in \{1, 3\}$) and antiparticles ($\gamma_X = +1$: $N_X \in \{0, 2\}$), with exact linear operators $Y = \frac{1}{2} N_Y - \frac{1}{3} N_X$ and $B - L = 1 - \frac{2}{3} N_X$ (both anticommuting with $J_\sigma$, with $\operatorname{Tr}_{16}(Y) = \operatorname{Tr}_{16}(Y^3) = 0$).
- **Connes order-one condition solves §24.4 #4 algebraically and breaks Pati–Salam to $G_{\text{SM}}$:** Representing $\mathcal{A}_F = \mathbb{C} \oplus \mathbb{H} \oplus M_3(\mathbb{C})$ (unitaries modulo $\det$ giving $(\mathrm{SU}(3)\times\mathrm{SU}(2)\times\mathrm{U}(1))/\mathbb{Z}_6$) on $\Lambda(\mathbb{C}^5)$ satisfies $[\pi(a), J_\sigma \pi(b) J_\sigma^{-1}] = 0$ and $[\pi(a), \gamma_\sigma] = 0$. The first-order relational condition $[[D_F, \pi(a)], J_\sigma \pi(b) J_\sigma^{-1}] = 0$:
  1. **Admits** David's electroweak Higgs doublet $\Phi(\phi_Y)$ (§24.2) and empty-$\leftrightarrow$-full 5-clique Majorana operator $M_R = |\varnothing\rangle\langle 12345| + |12345\rangle\langle\varnothing|$ (§24.2) identically ($< 10^{-14}$);
  2. **Algebraically forbids the color-triplet Higgs $\Phi(\phi_X)$** ($\|[[\Phi(\phi_X), \pi(a)], J_\sigma\pi(b)J_\sigma^{-1}]\| > 0$), closing 24.4 #4's doublet-triplet problem without needing the 55% dynamical vacuum-alignment window of 25.1;
  3. **Uniquely breaks the Pati–Salam $*$-algebra $\mathbb{H}_L \oplus \mathbb{H}_R \oplus M_4(\mathbb{C})$ down to $\mathcal{A}_F = \mathbb{C} \oplus \mathbb{H} \oplus M_3(\mathbb{C})$** via the single operator $M_R$ (every off-diagonal $q_R$, Hermitian leptoquark $m_{i3}$, or unaligned $m_{33} \neq (q_R)_{00}$ violates self-order-one).
- **Limit:** This is single-rewrite algebra; promoting $\mathcal{A}_F$ to an exact continuum gauge symmetry on joined irregular networks (22.3 #1) and deriving the $3X + 2Y$ structure dynamically remain open (target C2).

### 48.3 Induced-gravity / Kabat-contact $N_{\text{gen}} \ge 3$ pinch (target C4: three generations) [exact 1-loop formula; T: Kabat 1995, Larsen–Wilczek 1996]

In 4D one-loop induced gravity ($1/(4 G_N^{\text{ind}}) = A_1 / (8\pi \epsilon^2)$, $S_{\text{BH}} = C_E + S_{\text{contact}}$), minimal real scalars and Weyl fermions each contribute $A_1 = +1/6$ ($C_E = +1/12$, $S_{\text{contact}} = 0$), whereas each massless spin-1 gauge boson (with 2 ghosts) contributes $A_1 = -2/3$ ($C_E = +1/6$, Kabat contact term $S_{\text{contact}} = -1/2$). Summing over the Standard Model (12 gauge bosons, 4 real Higgs scalars, $16 N_{\text{gen}}$ Weyl fermions with $\nu_R$ or $15 N_{\text{gen}}$ without):
- **With $\nu_R$, minimal Higgs ($\xi = 0$):** $A_1^{\text{SM}}(N_{\text{gen}}) = \frac{8 N_{\text{gen}} - 22}{3}$ ($S_{\text{BH}}^{\text{SM}} = \frac{4 N_{\text{gen}} - 11}{3}$ in units of $A_\Sigma / (4\pi\epsilon^2)$), which is negative (repulsive induced gravity) for $N_{\text{gen}} = 1, 2$ and positive iff **$N_{\text{gen}} \ge 3$** ($S_{\text{BH}} = \frac{19}{3} - 6 = +\frac{1}{3}$ at $N_{\text{gen}} = 3$).
- **Without $\nu_R$, minimal Higgs:** $A_1^{\text{SM}}(N_{\text{gen}}) = \frac{15 N_{\text{gen}} - 44}{6}$, again positive iff **$N_{\text{gen}} \ge 3$** ($+\frac{1}{6}$ at $N_{\text{gen}} = 3$).
- **With $\nu_R$, conformal Higgs ($\xi = 1/6$):** $A_1^{\text{SM}}(N_{\text{gen}}) = \frac{8(N_{\text{gen}} - 3)}{3}$, hitting **exact zero at $N_{\text{gen}} = 3$**.
- **Upper bound:** 1-loop $\mathrm{SU}(2)_L$ asymptotic freedom ($b_0 = \frac{43}{6} - \frac{4}{3} N_{\text{gen}} > 0$) requires **$N_{\text{gen}} \le 5$** ($\mathrm{SU}(3)_c$ gives $N_{\text{gen}} \le 8$). Together, induced gravity + $\mathrm{SU}(2)_L$ asymptotic freedom pinches the SM to **$3 \le N_{\text{gen}} \le 5$**, with $N_{\text{gen}} = 3$ the unique minimum giving attractive induced gravity ($G_N^{\text{ind}} > 0$).
- **Caveats:** Assumes induced $1/G_N$ is dominated by SM matter + gauge loops (zero or subdominant bare $1/G_0$, no extra BSM scalars, $\xi < 1/6$), and ignores the perturbative 4D graviton loop ($A_1^{\text{grav+FP}} = -23/3$), which requires a non-perturbative UV completion. Thus target C4 remains open.


## 49. Update 0.40 (2026-11-23): universal continuous-time reflection-positivity obstruction to lifetime narrowing and unwindowed clock bounds on macro bistellar flips [proved; checked in `scripts/rcd_v4/exchange/verify_rcd_rp_and_unwindowed.py`]

This update closes the continuous-time lifetime-weight line of 43.5 / 47.1 and removes the artificial layer-window restriction of 47.3 on facet-disjoint macro bistellar ensembles (`rcd_rp_and_unwindowed_exchange.pdf`).

### 49.1 Universal no-go: continuous-time lifetime narrowing vs. Osterwalder–Schrader reflection positivity [proved; T: Bernstein–Widder]

1. **Reversible Markovian enlargement floor.** For *any* continuous-time reversible Markov chain on closed 3D triangulated presents augmented with arbitrarily many internal simplex age/stage/motif states whose killed marked generator $A \succeq 0$ is self-adjoint in the stationary marked measure, the birth-sampled lifetime survival function is completely monotone ($S(t) = \int_{(0,\infty)} e^{-ut}\,\frac{u\,\eta(\mathrm{d}u)}{J}$), forcing **$\operatorname{sd}(\tau)/\mathbb{E}\tau \ge 1$ universally**.
2. **Bernstein–Widder obstruction for *all* scalar lifetime weights $w(\ell)$.** Weighting every tetrahedron lifetime $\ell = t_{\text{bury}} - t_{\text{create}}$ by any continuous positive $w(\ell)$ gives the Hankel cut kernel $K_w(t_a, t_b) = [w(t_a + t_b)]^4$ on $(0, \infty)^2$ across the reversible $1 \to 4 \to 1$ 3-sphere bridge. By the Bernstein–Widder theorem, $K_w \succeq 0$ iff $w(\ell)^4$ is completely monotone, forcing $w'(\ell) \le 0$ and $(\ln w)''(\ell) \ge 0$ everywhere. Thus **every** peaked weight (43.5's quadratic, Erlang/Gamma $k > 1$, log-normal, hard band) and **every** log-concave decreasing weight (Weibull/stretched $\exp(-(\ell/\ell_0)^p)$, $p > 1$) violates OS reflection positivity (checked explicitly across 6 families + 2 controls), while every reflection-positive scalar weight stays completely monotone and keeps $\operatorname{sd}/\mathbb{E} \ge 1$.
3. **Hidden phase-type clock ghost theorem.** Any local continuous-time finite-state hidden-clock mechanism (Erlang-$k$ or arbitrary acyclic hypoexponential phase-type internal tetrahedron clock) achieving $\operatorname{sd}/\mathbb{E} < 1$ has strictly negative eigenvalues in its OS cut kernel $K(t_a, t_b) = f(t_a + t_b)$ (for Erlang-$k$ with $\Theta(a) = k + 1 - a$, the anti-diagonal cut matrix $J_{a,b} = \delta_{a+b,k+1}$ has $\lfloor k/2 \rfloor$ negative-norm ghost modes for all $k \ge 2$; checked for Erlang $k = 1\dots 8$ and random hypoexponential $k = 2\dots 6$).
4. **The two reflection-positive escapes for target A1.** Breaking the spread floor unitarily requires leaving continuous asynchronous time for **discrete synchronous layer transfer matrices** $T_{\text{layer}}$ rewriting every tetrahedron once via disjoint commuting Pachner moves (verified on $S^3_5 \leftrightarrow S^3_{20}$ via $5\times(1\leftrightarrow 4)$ and $S^3_8 \to S^3_{17}$ via commuting $1\times(4\to 1) + 4\times(1\to 4)$: symmetric $T = T^t$ gives exact 2-step OS positivity $T^2 \succeq 0$, and $T = S^t S \succeq 0$ gives exact 1-step OS positivity with zero layer-lifetime spread); alternatively, in continuous time one must keep memoryless clocks ($\operatorname{sd}/\mathbb{E} \ge 1$) and cure crumpling purely via symmetric present-only spatial weights.

### 49.2 Unwindowed continuous-time macro bistellar ensembles and Adler-zero clock cancellation [proved; checked to 50 digits]

1. **Full-density global facet-disjointness (zero shared tetrahedra between active blocks).** Three fluctuating 4D macro-triangulation families are globally facet-disjoint across $\mathbb{R}^4$: (i) all $V$ Orbit-1 ($3\leftrightarrow 3$) clusters on the 1-flipped background, (ii) $2V$ macro $2\leftrightarrow 4$ blocks on bare Kuhn using $(2,0,1,3)\leftrightarrow(2,1,0,3)$ and $(0,2,3,1)\leftrightarrow(0,3,2,1)$ per cube, and (iii) $2V$ joint macro blocks on the 1-flipped background combining all $V$ Orbit-1 ($3\leftrightarrow 3$) clusters with the $V$ macro $2\leftrightarrow 4$ blocks $(2,0,1,3)\leftrightarrow(2,1,0,3)$.
2. **Exact unwindowed factorization and Term 1 / Term 2 decomposition.** Removing *all* layer windows and keeping only the unmodified global continuous-time clock measure on $[0, T]$, conditional on *any* legal external continuous-time schedule $t_{\text{ext}}$ the conditional flip law factorizes identically: $\mathbb{P}(\sigma \mid t_{\text{ext}}) \propto \prod_i z_i(t_{\text{ext}})^{\sigma_i} \prod_s (\det' L_{s,\sigma})^{-1/2}$ ($z_i \in [0, \infty]$). By the law of total covariance,
   $$\operatorname{Cov}_{\text{unwindowed}}(U_I, U_C) = \mathbb{E}_{t_{\text{ext}}}[\operatorname{Cov}(U_I, U_C \mid t_{\text{ext}})] + \operatorname{Cov}_{t_{\text{ext}}}(\mathbb{E}[U_I \mid t_{\text{ext}}], \mathbb{E}[U_C \mid t_{\text{ext}}]).$$
   Because 47.3's path-coupling bounds hold uniformly over all $z_i \in [0, \infty]$ ($\alpha_{2V} \le 11/400$, $\alpha_{3\leftrightarrow 3} \le 1/16$, $\alpha_{\text{joint}} \le 61/200$), **Term 1 is unconditionally uniformly bounded as $q \to 0$ with zero layer windows**. On unwindowed pure Orbit-1 ($3\leftrightarrow 3$), **both terms vanish identically** ($\operatorname{Cov}_{\text{unwindowed}}(U_I, U_C) \equiv 0$).
3. **Exact unwindowed $2\leftrightarrow 4$ sensitivity and Adler-zero clock-pole cancellation.** For the facet-disjoint block $(2,0,1,3)\leftrightarrow(2,1,0,3)$ on boundary duration $\Delta = t_F - t_P$, exact clock integration gives $z(\Delta) = (w_{23}^2/\lambda^2)\,g(\lambda\Delta)$ with $g(x) = 2(x^2 - 4x + 6 - (2x+6)e^{-x})/(x - 1 + e^{-x})$ ($\sim \frac{1}{3}w_{23}^2\Delta^2$ as $\Delta \to 0$, linear $\sim \frac{2w_{23}^2}{\lambda}\Delta$ as $\Delta \to \infty$), obeying the exact $\lambda$-independent uniform Lipschitz bound $\sup_{\Delta, \lambda > 0} |\partial_\Delta p(\Delta)| = \frac{3}{8} w_{23}$ (checked to 50 digits). Because every $z_i(t_{\text{ext}})$ is invariant under global time shifts ($t_{\text{ext}} \mapsto t_{\text{ext}} + c$), $\nabla_{t_{\text{ext}}}\mathbb{E}[U_s \mid t_{\text{ext}}] = D_{\text{facet}}^t \Phi_s$ is an exact discrete divergence. Under any gradient Brascamp–Lieb lower bound $\nabla^2 S_{\text{eff}}(t_{\text{ext}}) \succeq \kappa_t D_{\text{facet}}^t D_{\text{facet}}$, the orthogonal projector $P_{\text{grad}} = D_{\text{facet}}(D_{\text{facet}}^t D_{\text{facet}})^+ D_{\text{facet}}^t$ satisfies $\|P_{\text{grad}}\|_{\text{op}} = 1$, canceling any $1/q^2$ massless khronon/Goldstone clock pole from Term 2 (Adler zero). Proving or refuting such an entropic stiffness bound on the flat-interior linear-holding order polytope itself remains open.

## 50. Finite-diamond pair integrals on the growth route (2026-11-24)

### 50.1 Exact distribution of an ordered timelike separation

Take a flat four-dimensional Alexandrov interval of proper height $T$ and volume $V=\pi T^4/24$. For two independent uniform points in their **sampled order**, put $s=\tau^2/T^2$ when the second lies to the future of the first. The unconditioned density on $0<s<1$ is
$$
h(s)=1+28s-28s^3-s^4+12s(1+3s+s^2)\log s .
$$
Its integral is $1/20$. Conditioning on that time order multiplies the density by 20. In particular, the factor for an ordered pair in a Poisson sum is already included.

**Proof.** Translate the past tip to the origin and call the future tip $b$. At a future timelike displacement $z$ the allowed first endpoints form the interval from $0$ to $b-z$. Its volume divided by $V$ equals $[(1-u)(1-v)]^2$, with $u=(z^0+|\mathbf z|)/T$ and $v=(z^0-|\mathbf z|)/T$. After integration over directions, the displacement measure divided by $V$ is $12(u-v)^2\,du\,dv$. Substitute $v=s/u$. The result is
$$
h(s)=12\int_{\sqrt{s}}^1 (u-s/u)^2(1-u)^2(1-s/u)^2\,\frac{du}{u}.
$$
Integration of this Laurent polynomial gives the formula above. The integral also shows $0<h(s)<h(0)=1$ in the interior, since each positive factor decreases relative to its value at $s=0$ and the domain shrinks.

### 50.2 Signed mean and squared pair term at finite density

Let $n=\rho V$ be the **mean** Poisson population, $0<\epsilon\leq1$, and $m=\epsilon n$. The expected interval count conditional on the two endpoints is $\mu=ns^2$. For an integrable weight $F(\epsilon\mu)$ define $S_F$ as its expected sum over future pairs. Poisson factorial integration and $x=ms^2$ give the exact identity
$$
S_F=\frac{n^{3/2}}{2\sqrt\epsilon}\int_0^m x^{-1/2}F(x)\,h(\sqrt{x/m})\,dx .
$$

Write $g(x)=e^{-x}(1-9x+8x^2-4x^3/3)$ as in 46.2. For its squared mean pair weight the large-$m$ expansion is
$$
\frac{S_{g^2}}{n^{3/2}/\sqrt\epsilon}=
\frac{315\sqrt{2\pi}}{1024}
+\frac{181/8-(15/4)(\log m+\gamma_E+\log 2)}{\sqrt m}
+O\!\left(\frac{1+\log m}{m}\right).
$$
The leading coefficient is about $0.7711$. At every finite $m$ the ratio is strictly below this limit by positivity and $h(s)<1$. Direct quadrature of the finite integral at $m=8000$ gives $0.579755$, or $75.19\%$ of the asymptotic coefficient. Section 46.2 measured about $75\%$ at that size and unit range.

**Derivation.** Insert $h(s)=1+s(28+12\log s)+O(s^2(1+|\log s|))$. The three required moments of $g^2$ against $x^{-1/2},1,\log x$ are respectively $315\sqrt{2\pi}/512$, $5/4$, and $41/24-(5/4)(\gamma_E+\log 2)$. Each follows by integrating the squared polynomial termwise against $e^{-2x}$ and differentiating the gamma integral for the log moment. Exponential decay bounds the error from extending each moment to infinity. The normalized error depends only on $m$, so the expansion also applies to varying $\epsilon$ when $\epsilon n\to\infty$.

For the **signed** weight the same geometry gives
$$
S_g=\frac{n}{\epsilon}\left[1-\frac{3\sqrt\pi}{\sqrt m}
+O\!\left(\frac{1+\log m}{m}\right)\right].
$$
Indeed $M(a)=\int_0^\infty x^{a-1}g(x)dx=-(4/3)\Gamma(a)(a-1/2)(a-1)(a-3/2)$ for $a>0$. The three roots cancel the constant and ordinary moments through order $s^2$. The surviving log moments are $M'(1)=1/3$ and $M'(3/2)=-\sqrt\pi/3$. In particular the signed mean loses the entire $n^{3/2}/\sqrt\epsilon$ term that survives in the squared weight. The squared quantity here is the $V_2$ pair statistic defined in 46.2. A bound on the variance of the full random action additionally requires control of correlations between different pairs.

### 50.3 What the nonlinear single-pair term establishes

For the smeared count weight, let $c=(1,-9,16,-8,0,\ldots)$ and $f_\epsilon(k)=\mathbb E[c_J]$ with $J\sim\mathrm{Binomial}(k,\epsilon)$. This reproduces the finite-difference weight in the verifier, including $\epsilon=1$. Put $K\sim\mathrm{Poisson}(\mu)$ and $H(\mu)=\mathbb E[e^{-i\theta f_\epsilon(K)}-1]$. Holding $\epsilon$ and $\theta$ fixed, the expected sum of these single-pair phase increments divided by $n^{3/2}$ converges to
$$
\frac12\int_0^\infty \mu^{-1/2} H(\mu)\,d\mu
=\frac12\sum_{k\geq0}\frac{\Gamma(k+1/2)}{k!}(e^{-i\theta f_\epsilon(k)}-1).
$$
Indeed $|e^{-iy}-1|\leq |y|$ and Poisson thinning bound $\mathbb E|e^{-i\theta f_\epsilon(K)}-1|$ by $|\theta|e^{-\epsilon\mu}\sum_{j=0}^3 |c_j|(\epsilon\mu)^j/j!$. This integrable majorant with measure $\mu^{-1/2}d\mu$ justifies both the finite-diamond limit and the sum interchange.

Every summand has nonpositive real part. At $\epsilon=1$ the real coefficient is strictly negative exactly when $\theta\notin 2\pi\mathbb Z$, since $c_0=1$ and all weights are integers. At $0<\epsilon<1$ it is strictly negative for **every** real $\theta\ne0$. Here $f_\epsilon(k)$ is $(1-\epsilon)^k$ times a cubic with nonzero leading coefficient, hence eventually nonzero and tending to zero. Some $k$ therefore has $0<|\theta f_\epsilon(k)|<2\pi$. This proves strict damping in the single-pair coefficient even at resonant angles of the unsmeared model. The full characteristic function couples overlapping intervals. Whether its higher connected terms cancel or preserve this coefficient remains the factorization question in 46.4.

The exact density, normalization and moment identities are checked in `scripts/rcd_v4/exchange/verify_dmst_four_theorems.py`.

### 50.4 A lower bound for the full second connected coefficient at unit range and phase $\pi$

Keep the flat diamond and Poisson population of 50.1. At $\epsilon=1$, precisely the weights $c_0=1$ and $c_1=-9$ are odd. Let $B$ count the future pairs with at most one point strictly between their endpoints. The phase of the pair sum is exactly $(-1)^B$. To distinguish contributions with different numbers of phase increments, introduce
$$
Z_n(z)=\mathbb E\prod_{x\prec y}\big[1+z(e^{-i\pi c_{K_{xy}}}-1)\big]
      =\mathbb E(1-2z)^B,\qquad 0\le z\le1 .
$$
Write $L_2(n)=\tfrac12(\log Z_n)''(0+)$ for its second connected coefficient. Then
$$
L_2(n)=2(\operatorname{Var}B-\mathbb EB),\qquad
\liminf_{n\to\infty}\frac{L_2(n)}{n^2}\ \ge\ \frac{81\pi}{32}.
$$
This bound includes all interval configurations. The first coefficient is $-2\mathbb EB\sim-(3\sqrt\pi/2)n^{3/2}$. Thus even complete cancellation among the various second-order configurations cannot leave a contribution of order $n^{3/2}$ or smaller in this ensemble.

**Proof.** Write $b(n)=\mathbb E B$, $N$ for the actual population and $q(x)=e^{-x}(1+x)$. By 50.1,
$$
b(n)=n^2\int_0^1 h(s)q(ns^2)\,ds .
$$
Differentiate at fixed $s$ and then change variables to $x=ns^2$. Since $0\le h\le1$, dominated convergence gives
$$
\frac{b(n)}{n^{3/2}}\longrightarrow\frac12\int_0^\infty x^{-1/2}q(x)\,dx=\frac{3\sqrt\pi}{4},\qquad
\frac{b'(n)}{\sqrt n}\longrightarrow\frac12\int_0^\infty x^{-1/2}[2q(x)+xq'(x)]\,dx=\frac{9\sqrt\pi}{8}.
$$
Conditional on $N=k$ the point locations are independent uniform samples and their law is independent of $n$. Differentiating the Poisson probabilities therefore gives $\operatorname{Cov}(B,N)=n b'(n)$. The bound $B\le N(N-1)/2$ justifies differentiation and gives all the moments required for the right derivatives of $Z_n$ at zero. Cauchy–Schwarz with $\operatorname{Var}N=n$ yields the finite-density inequality $\operatorname{Var}B\ge n b'(n)^2$. Substitution proves the claim.

The bound uses fluctuations in $N$. At fixed population it gives no variance floor. Also, $z$ weights phase increments at a fixed physical angle. A bound on the curvature at $z=0$ does not determine $Z_n(1)=\mathbb E(-1)^B$ or its logarithm.

### 50.5 How the interval geometry enters the second coefficient

**Four distinct endpoints.** Fix the endpoints of intervals $A,C$. Write $\mu,\nu$ for their mean interior counts and $w=\rho|A\cap C|$. Let $a,b$ count the other interval's endpoints strictly inside $A,C$, respectively. Conditional on inserting the four endpoints, the unmarked counts in $A\setminus C,C\setminus A,A\cap C$ are independent Poisson variables with means $\mu-w,\nu-w,w$. This use of inserted endpoints in factorial integrals follows from the multivariate Mecke equation. [Last and Penrose, Theorem 4.4](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf)

With $E_j(t)=\sum_{k=0}^j t^k/k!$ and $E_j=0$ for $j<0$, the joint probability that both pairs contribute to $B$ is
$$
J=e^{-(\mu+\nu-w)}\sum_{r=0}^1 \frac{w^r}{r!}
 E_{1-a-r}(\mu-w)E_{1-b-r}(\nu-w).
$$
The connected integrand for two phase increments is $4[J-q(\mu)q(\nu)]$, per unordered interval pair. For $a=b=0$, differentiating $J$ at fixed $\mu,\nu$ gives $e^{-(\mu+\nu-w)}[(\mu-w)(\nu-w)+w]$. Hence interior overlap alone contributes positively for $w>0$. For strict nesting the outer pair already contains both inner endpoints, so $J=0$ and the connected integrand is strictly negative. Dropping the inserted endpoints would give the wrong sign in that sector.

**Two intervals in a chain.** For triples $x\prec y\prec z$, the interiors of $(x,y)$ and $(y,z)$ are disjoint. Let $C_{\rm chain}$ denote four times the expected number of these triples for which both pairs contribute to $B$. Each unordered pair of intervals in this sector has exactly one such orientation. In the Poisson expansion the product of expectations integrates over four distinct endpoints, so the three-endpoint chain contributes $+C_{\rm chain}$ to $L_2$.

For an interval of mean population $M$ with one tip fixed, let $K(M)$ be the expected number of admissible partners of that tip, with admissibility meaning at most one interior point. Integrating the displacement measure of 50.1 without the overlap-volume factor gives the tip density
$$
d(s)=12\int_{\sqrt s}^1(u-s/u)^2\,du/u
     =6(1-s^2)+12s\log s,\qquad
K(M)=M\int_0^1d(s)q(Ms^2)\,ds .
$$
As $0\le d(s)\le6$ and $d(0)=6$, one has $K(M)\le(9\sqrt\pi/2)\sqrt M$ for every $M$ and equality asymptotically as $M\to\infty$. At a middle point $y$ with null coordinates $0<v<u<1$, the past and future subdiamonds have volume fractions $p_-=(uv)^2$ and $p_+=[(1-u)(1-v)]^2$. Conditional on this inserted point, the two counts use disjoint Poisson regions. Thus
$$
C_{\rm chain}=4n\int_D K(np_-)K(np_+)\,dy/V,\qquad
\lim_{n\to\infty}\frac{C_{\rm chain}}{n^2}
=81\pi\int_0^1\int_0^u12(u-v)^2uv(1-u)(1-v)\,dv\,du
=\frac{27\pi}{20}.
$$
The uniform bound on $K$ justifies the last limit even near the diamond boundary. The chain is one positive term in the full coefficient bounded in 50.4.

**Fixed-population check.** The same chain limit holds with exactly $N$ uniform points, normalizing by $N^2$. Given the three marked points, put $k=N-3$ and let $A,C$ now denote the two open intervals with respective volume fractions $a_0,b_0$. For their disjoint interiors the joint admissibility probability is
$$
(1-a_0-b_0)^k+k(a_0+b_0)(1-a_0-b_0)^{k-1}
+k(k-1)a_0b_0(1-a_0-b_0)^{k-2}
$$
for $k\ge2$, by the multinomial formula. Integrate over the middle point and the two tip densities with prefactor $4N(N-1)(N-2)p_-p_+$. Change variables in the two tip integrals to $x=Na_0=Np_-s_-^2$, $t=Nb_0=Np_+s_+^2$. The joint probability tends pointwise to $q(x)q(t)$. For $N\ge10$ it is bounded by $(1+x+t+xt)e^{-(x+t)/2}$, using $(1-u)^j\le e^{-ju}$. After the substitutions the two Jacobians supply $1/(4N\sqrt{p_-p_+xt})$. The tip densities are bounded by 6, so dominated convergence gives the same integral and $27\pi/20$. This transfers the chain contribution to the fixed-size experiment. The other configurations are needed for its full connected coefficient.

## 51. What a finite path count can establish about spatial shape (2026-11-27)

**Question.** On the network route, does David's path score itself give a spatial preference for an extended, roughly isotropic present? Use the undirected spatial graph convention of the strict sampler. At cutoff six, RC counts simple paths of lengths two through six between unlinked endpoints, weighted by inverse length squared. The global density divides by vertices plus edges. The alternative step rule weights a legal local rewrite by a function of the magnitude of its RC change. The axioms about counting shared structure already give a separate candidate bottom-level action, proportional to Euler characteristic (11.1–11.2). Treating RC as the action, or using its change in a step weight, are two distinct proposed ways of adding dynamics.

**Result.** For every positive integer $k$, take two rectangular periodic Kuhn triangulations with side periods
$$
(32k,32k,32k)\qquad\text{and}\qquad(32,32,32k^3).
$$
Each has $V=(32k)^3$ vertices, $7V$ edges and $6V$ tetrahedra, and both triangulate the three-torus. Their total RC at cutoff six, their global RCD, and the multiset of legal single-rewrite changes in RC by move type are exactly equal. Nevertheless their mean graph distances grow respectively as $V^{1/3}$ and $V$. The elongated family is locally three-dimensional at every size, but only one of its directions grows. This is a counterexample to inferring three extended spatial directions from the instantaneous score, even with its full one-move activity profile.

**Local count.** Both spaces are quotients of the same periodic triangulation of the integer lattice. Its graph steps are the seven nonzero binary triples and their negatives. A ball of radius nine has coordinates in $[-9,9]^3$ around its root. Reduction modulo the periods identifies no vertices there and introduces no edges or simplices across its boundary, since all periods are at least 32. Each simple path being scored lifts from its initial vertex, and the test for a direct link between its endpoints agrees in both quotients. Summing over all roots and dividing by two counts each unoriented path once. Equal vertex counts then give equal RC, and equal edge counts give equal RCD. The same reasoning covers any fixed local normalization whose entire input fits in the common ball.

**Local moves.** Each unit cube contributes the same six tetrahedron orientations, and all face, edge and vertex types have the same multiplicities per cube in both quotients. Legality of a Pachner move is decided by its incident simplices and the absence of the proposed complementary simplex. A changed path must use an inserted or deleted vertex or edge, or have endpoints whose adjacency changed. In these regular initial presents the support of a move lies within two original graph steps of a vertex of a participating tetrahedron. For a flip, any new edge replaces a two-step walk through the common face. For a subdivision, any segment through the new vertex has old neighbors in one tetrahedron. Thus all old vertices needed to enumerate an affected path of at most six steps lie within the radius-nine patch, including the old adjacencies used for its endpoint test. Translating a move between matching patch types preserves its entire change. This also proves equality of every sum of one-step weights that depends only on move type and that change.

**Large distances.** For vertex distance, projection to the longest periodic axis changes by at most one per edge, so the mean distance to a uniform vertex is at least one quarter of that even period. The three separate axis steps give an upper bound of one quarter the sum of the three periods, averaged over the target. This proves both growth laws. For the sampler's distance between tetrahedra the exponents agree: a dual step changes the containing cube by at most one axial step. Within a cube its six tetrahedra are connected by adjacent swaps of a permutation of three coordinates (diameter three). Crossing one chosen cube face therefore costs at most four dual steps, followed by at most three steps in the target cube. The same lower bound and a constant-factor upper bound follow. The exact finite vertex comparison is reproducible with `scripts/rcd_v4/strict/check_local_shape.py`.

**Implication for A1.** On this family the instantaneous score ratio gives no preference between aspect ratios, for any coupling multiplying the score. Which shapes dominate in the history sum can still depend on how many configurations and multi-step histories realize them, or on how those histories are weighted. The example assumes 3D triangulations from the outset. It tests spatial extension within that route and leaves the dimension-selection target A2 open.

## 52. How rewrites can expose a periodic direction (2026-11-27)

Continue with the Kuhn tori of §51 at $k\ge2$. The following statements concern spatial rewrites with the usual PL identification of the underlying three-torus. Their inputs are the prescribed starting triangulations and Pachner moves.

**Bound for arbitrary legal rewrite sequences.** Let $s$ be the least number of graph edges in a closed walk which cannot be contracted to a point in the triangulated space. Initially $s$ is the shortest side period: a lifted winding walk changes some coordinate by a nonzero multiple of its period, every graph step changes each coordinate by at most one, and a straight axial loop attains equality. After a history containing $f$ forward $2\to3$ moves,
$$s_{\rm after}\ge s_{\rm before}-f.$$
A shortest noncontractible walk is a simple cycle, since splitting at a repeated vertex gives two shorter loops, at least one noncontractible. A $2\to3$ move adds one graph edge. If the new shortest cycle uses it, replace it by the two old edges through a vertex of the common face. The replacement is homotopic relative to its endpoints inside the move ball and adds one edge. A $1\to4$ move introduces a vertex whose four neighbors already form a clique. A simple cycle using that vertex can shortcut it along an old edge in the same ball. The inverse moves delete graph edges or a vertex and introduce no new graph edge. These facts give the inequality by induction, including histories with arbitrary numbers of the other moves.

For the thin family $s_{\rm before}=32$. A scored six-edge path closed by one adjacency test can wind only after at least 25 edge-adding flips. Two paths of length at most six with common endpoints can differ by winding only after at least 20 such flips. These are necessary bounds for these specific witnesses. Counts of histories, separated move supports and comparisons involving a longer path are different observables.

**A legal history that can distinguish the shapes.** Fix one orientation of original tetrahedron in every unit cube along the positive first axis. Starting at cube zero, request one $1\to4$ subdivision of that original tetrahedron at each consecutive cube, with no other changes. Subdivision leaves the boundary of the chosen tetrahedron intact, so every request on a fresh tetrahedron is legal. The first 32 requests succeed on both spaces. Request 33 returns to the already removed original tetrahedron on the thin space, whereas on the cube the 33rd original tetrahedron still exists. Thus a prescribed family of actual rewrite histories has different support; for strictly positive legal-step weights this particular continuation has positive weight only on the cube. The spatial direction and original tetrahedra are marked for this diagnostic. This result does not determine which shape dominates after summing over unmarked histories.

**An exact prediction for an independent probe.** Start the simple random walk at any vertex of the original spatial graph, choosing each of the 14 neighbors uniformly. Write $p_j$ for its return probability after $j$ steps. Before 32 steps the return probabilities on both spaces agree exactly. At step 32,
$$p_{32}^{\rm thin}-p_{32}^{\rm cube}=6/14^{32}.$$
Lift the walk to the integer lattice. The cube has no nonzero reachable period vector at this length. On the thin torus a nonzero reachable period has a first or second component equal to $\pm32$. Every step must saturate that coordinate with the same sign. All other step components then have that sign or are zero. To sum to a period, each other short coordinate must be constantly zero or constantly saturated, and the long coordinate must be constantly zero. This gives precisely six constant-step walks, along the two short axes and their common diagonal in either direction. The small size of the signal makes exact counting preferable to estimating this difference by sampling. It tests a geometric probe on two specified presents; a prediction of the rewrite ensemble's aspect ratio still requires comparing total history weights.

## 53. Exact tie after two unrestricted rewrites (2026-11-27)

Use the equal-volume periodic triangulations of §51. Sum over **all ordered pairs of legal Pachner moves**, counting each move site once, allowing immediate reversals and all final triangulations. This is the counting convention in the bare transfer operator. Histories with isomorphic endpoints can have multiplicity. For each ordered pair record the two move types and the signed changes in RC at a fixed cutoff $L\le6$. The two starting shapes have **identical histograms of these four entries**. In particular, every choice of weights depending on move type and signed or absolute score change gives equal two-step total weight.

**Proof by conditioning on the first move.** First sites are translates of the same finite list of oriented simplex patches, with equal multiplicities per initial cube. Pair the first moves by patch type. It suffices to show that the histogram of second moves in a present with one specified patch changed is independent of the periods at fixed volume.

Lift that first move to the infinite periodic triangulation: it makes one translated copy of the change per period cell. Count second moves by summing contributions rooted at tetrahedra. A move with $j$ incident old tetrahedra receives weight $1/j$ at each of them; this implements the once-per-site count without choosing a preferred tetrahedron. Assign original tetrahedra to their original unit cubes; in the first move assign its replacement tetrahedra to the cube of a fixed root of that patch using the same convention for all translates.

* Each rooted contribution, including the eligibility and signed RC change of a proposed second move, is decided in its local patch. The vertices of its support are within two edges of a vertex of the root tetrahedron. Changed paths have length at most six and touch the move or have endpoints whose direct link changes. A newly proposed flip edge can be replaced by two edges through its common face, and passage through a proposed subdivision vertex uses neighbors in its old tetrahedron. Thus the required old vertices and incidence tests fit within nine graph steps before the proposed move. This reasoning applies after the first move as well.
* In original lattice coordinates that stencil still fits in a box of radius at most 11 about a rooting vertex. Assign a first subdivision's new vertex the coordinates of one of its old tetrahedron's vertices for this bound only. Old edges change each coordinate by at most one; the only longer graph edge that a first move can introduce is a flip edge, of span at most two. A simple path of nine edges cannot meet two distinct copies of the first patch: even using the coarse bound of two coordinate units per step, its span is at most 18, whereas the copies are separated by at least 30 in some coordinate. It therefore traverses at most one longer edge, giving coordinate radius at most ten, with one unit of slack. The induced stencil embeds on both tori.
* The first patch has coordinate width at most two per axis. Consequently stencils that see it give a correction to the unmodified histogram supported on a box of rooting vertices of side span at most $22+2=24$. Translated copies of this correction are disjoint for periods at least 32. New or deleted rooting tetrahedra lie within the same correction. Per period cell the second histogram is therefore the unmodified histogram plus the single isolated patch correction from the common infinite lattice. Both terms agree for paired first moves. Summing with first-site multiplicities proves the claim.

**Transfer weight.** In the source-state convention used by the walker, let $w_m$ be its bare move weight and $c(T)>0$ the transfer denominator. The relevant open-end sum from $T$ is
$$
Z_2(T)=\sum_{m:T\to T_m}\frac{w_m}{c(T)}
       \sum_{j:T_m\to T_{mj}}\frac{w_j}{c(T_m)}.
$$
The denominators in `strict/sum44.cpp` use size, vertex count and sums of local degree statistics. They agree initially and change identically for each paired first patch. A common size window also accepts the same move classes at both stages. Hence $Z_2$ is equal. Normalizing every row to transition probabilities would trivially make both totals one; the result here concerns the bare transfer weights before that normalization. These are torus calculations with the local rules; the sampler's default initialization is in a sphere topology.

**Finite independent check at the implemented cutoff $L=2$.** In `scripts/rcd_v4/strict/check_two_move_shape.py`, the rectangular tori $(8,8,12)$ and $(6,8,16)$ have 768 vertices each. Enumerating legal moves on the full modified presents after translation reduction of the first site gives 191,112,192 ordered histories on each. All 17 joint move-type and signed-cost classes have equal integer multiplicity. The code uses the exact degree/common-neighbor formulas for this cutoff. The injectivity proof supplies the cutoff-six statement on the larger §51 family.

This excludes a preference at the first two unrestricted orders for these initial shapes. Higher-order sums, the long-time distribution over shapes, and dimension selection remain open.

## 54. Reversing an unrestricted bridge and measuring bulk shape (2026-11-27)

For the two equal-volume tori of §51 let $C$ denote the cube and $E$ the elongated present, with $k\ge2$. Count actual sites as in §53 and identify isomorphic endpoint triangulations. A bridge fixes both endpoint shapes and sums over every legal sequence of a given length between them. With the symmetric microscopic weights and source denominator of §53, **the total bridge weight from $C$ to $E$ is six times the reverse bridge weight at every length**. This identity includes lengths at which both sides vanish. It gives a shape-sensitive unrestricted sum without implying a sixfold equilibrium preference.

**Why the site multiplicity matters.** Put $a_T=|\operatorname{Aut}(T)|$. Let $W_{TU}$ sum the weights of all legal sites in a representative of $T$ whose result has shape $U$. Each orbit of forward sites corresponds to one orbit of reverse sites. Indeed, a move with its site marked specifies the unchanged complement and the pair of interchangeable balls. Its stabilizer acts on their common boundary and extends uniquely to the other ball (including the new cone vertex in a subdivision). The stabilizers of paired marked configurations therefore have equal order. Orbit-stabilizer and equality of reverse weights give
$$W_{TU}/a_T=W_{UT}/a_U.$$
For the operator $K_{TU}=W_{TU}/c(T)$ let $m_T=c(T)/a_T$. Then $m_T K_{TU}=m_U K_{UT}$, and multiplication along a path cancels every intermediate factor. Thus $m_T(K^j)_{TU}=m_U(K^j)_{UT}$ for all $j$. A common cap or size window can be used if an allowed transition and its reverse are both retained. This is the detailed-balance identity in site-counting coordinates. [Levin and Peres, Markov Chains and Mixing Times](https://doi.org/10.1090/mbk/107)

**Symmetry orders for this pair.** In the infinite Kuhn lattice use the four vectors $e_1,e_2,e_3,e_4=-e_1-e_2-e_3$. The 14 neighbors of the origin are the sums over nonempty proper subsets of these vectors. Two are joined in the link precisely when their subsets are comparable by inclusion. The singletons and triples have degree six and induce a bipartite graph with just the four complementary pairs missing. Its automorphisms permute four labels and optionally exchange the two bipartition classes. Each two-element subset is fixed by its singleton neighbors once those are fixed. All 48 candidate actions are realized by permuting the four vectors and optionally negating all of them: they preserve the chains of subsets that form the rooted tetrahedra. A simplicial automorphism fixing the root and its link fixes each tetrahedron in its star, then the neighboring tetrahedra successively across faces, so there is no additional root symmetry.

A rooted automorphism of a quotient lifts to its simply connected lattice triangulation fixing the origin and must preserve its period lattice. Conversely each such lattice symmetry descends. For the cube all 48 preserve the periods. For the thin torus, after dividing periods by 32, the period sublattice consists of vectors with third coordinate divisible by $k^3$. Exactly $e_1,e_2$ are in this sublattice among the four vectors. A permitted permutation must preserve that pair. Conversely each pair-preserving permutation takes the third coordinate functional to itself or its negative, and hence preserves the sublattice. This gives $2!2!\cdot2=8$ rooted symmetries. Translations act transitively on each torus's $V$ vertices, so $a_C=48V$ and $a_E=8V$. Their transfer denominators agree by §53. Substitution gives $(K^j)_{CE}=6(K^j)_{EC}$ irrespective of the coupling or $j$.

**The remaining dynamical factor and how to test its sign.** In a finite connected allowed component containing both shapes, let $Kh=\lambda h$ with $h>0$. The jump probabilities $P_{TU}=K_{TU}h_U/(\lambda h_T)$ have invariant mass proportional to $m_T h_T^2$, by the same balance identity. In continuous time with the rates of §39.2 the invariant mass is proportional to $h_T^2/a_T$, since each state's total exit rate is $\lambda c(T)$. For the two regular tori these two sampling conventions therefore give the same odds,
$$\frac{\pi_E}{\pi_C}=6\left(\frac{h_E}{h_C}\right)^2.$$
The cube has greater bulk mass exactly when $h_C/h_E>\sqrt6$. The symmetry factor is independent of volume; its contribution to log odds per vertex tends to zero. The ratio concerns these two specific isomorphism classes. Selecting an extended phase requires the mass of whole shape families.

One diagnostic involving only bare history sums is
$$\frac{\pi_E}{\pi_C}
=\lim_{t\to\infty}\frac{(K^{2t})_{EE}}{(K^{2t})_{CC}}.$$
Indeed the diagonal entries of $P^{2t}$ equal those of $K^{2t}/\lambda^{2t}$. For finite irreducible reversible $P$, similarity to a real symmetric matrix gives the stationary projection in the even-power limit, plus a second projection if the graph is bipartite. In the latter case the sign-alternating eigenvector has the same squared coordinates as the stationary one, so both diagonal limits acquire the same factor two. This criterion does not require deciding if the chain is periodic, and makes no assumption of rapid mixing. No value for the unknown eigenvector ratio on the full torus component has yet been computed.

**Checks.** The verifier enumerates all 48 link automorphisms independently from the 14-neighbor graph, tests period preservation, and checks reverse-site multiplicity on the boundary of a 4-simplex and its one-tetrahedron subdivision. There are five forward sites and two reverse sites, and the respective automorphism groups have orders 120 and 48. With $c$ equal to the tetrahedron count (5 and 8), the one-step transfer ratio is exactly four. See `scripts/rcd_v4/strict/check_shape_reversal.py`.

## 55. How many regular flat presents have a short direction? (2026-11-27)

Section 54 compares two particular shapes. Here the observable is the total mass of a family. Fix $b=32$ and an odd prime $p$. For every index-$p$ sublattice $L$ of $\mathbb Z^3$, quotient the Kuhn triangulation by translations in $bL$. These are three-tori with exactly $V=b^3p$ vertices each. They have the same local simplex counts, six-step RC and transfer denominator. Their period vectors have coordinate sup norm at least $b$, so the isolated-move proof of §53 applies to them as well.

**Counting measure.** Use the reversible reference weight $m_T=c(T)/|\operatorname{Aut}(T)|$ of §54, conditioned on this family. Each $L$ is the kernel modulo $p$ of a nonzero covector $n$, unique up to a nonzero scalar: the quotient group has prime order, and its identifications with the additive group of the field differ by a scalar. There are $P=p^2+p+1$ such projective normals. The group $G$ of 48 rooted lattice symmetries acts on them. Quotients are isomorphic exactly within each orbit, by lifting an isomorphism and translating its root as in §54. Since the automorphism order is $V|G_n|$, each orbit receives reference mass proportional to $1/|G_n|=|G n|/48$. Consequently a uniform projective normal gives **exactly** the reference law on unlabelled shapes. This describes a finite subfamily; other flat quotients at the same volume and nonflat triangulations are outside this count. Weighting starting shapes by $m_T$ times their two-step open-end sums gives the same conditional law, since those sums agree.

**Exact short-loop probabilities.** Write $s$ for the shortest noncontractible graph loop length. In the covering lattice the distance to $x$ is $d(x)=\max(0,x_1,x_2,x_3)-\min(0,x_1,x_2,x_3)$. Indeed at least the maximum positive coordinate many positive steps and the largest negative magnitude many negative steps are necessary, and changing the coordinates together within each sign attains both minima. Thus $s=b\min_{x\in L\setminus0}d(x)$. There are seven possible unoriented unit directions, the nonzero binary triples $v$. Write $J$ for the number satisfying $n\cdot v=0$ modulo $p$; $s=b$ precisely when $J>0$. The counts of normals for $J=0,1,2,3$, respectively, are
$$
(p-3)^2,\qquad 7p-17,\qquad 3,\qquad 6.
$$
Each direction supplies a projective line of $p+1$ normals. Six triple intersections have normals given by the three coordinate axes and the three coordinate differences. Three double intersections have normals given by the permutations of $(1,1,-1)$. These are distinct at every odd prime. They account for all $6\binom32+3=21$ pairs of the seven lines. Subtracting their incidences gives the counts above. In particular
$$
\Pr_m(s=b)=\frac{7p-8}{P},\qquad \Pr_m(J\ge2)=\frac9P .
$$
The latter nine normals yield two independent shortest directions. Their diameters grow proportionally to $V$ for fixed $b$: taking the dot product with the displayed primitive integer normal maps onto $\mathbb Z/(bp)$, changing by at most three per edge, while the connected graph has only $V$ vertices. This counts the specified shortest-direction family; other elongated shapes can have larger systoles.

**Typical scale under the reference law.** The covering ball has $B_R=(R+1)^4-R^4$ vertices. Represent $x$ by the four coordinates $(x_1,x_2,x_3,0)$ up to a common shift and set their minimum to zero. Each nonzero pair $\{x,-x\}$ in that ball lies in exactly $p+1$ kernels for $1\le R<p$, because its reduction modulo $p$ is nonzero. Hence
$$
\Pr_m(s\le bR)\le \frac{B_R-1}{2}\frac{p+1}{P}.
$$
In particular the limiting upper bound at $R=\lfloor\delta p^{1/3}\rfloor$ is $2\delta^3$. This controls *all* short loops, not just the seven unit directions. It also controls diameter $D$. For $r=\lfloor s/4\rfloor$, radius-$r$ balls have the covering ball's vertex count (two distinct lifts would yield a period of length at most $2r<s$). Balls centered at intervals $2r+1$ apart along a shortest path of length $D$ are disjoint, giving $D<(2r+1)V/B_r$. Conversely $B_D\ge V$, since every quotient vertex is reached. Thus for every fixed probability tolerance, constants independent of $p$ bound $D/V^{1/3}$ above and away from zero except on a set below that tolerance for sufficiently large $p$. The same order holds for mean vertex distance there: a sufficiently small radius times $V^{1/3}$ contains at most half the vertices by the covering ball bound. These conclusions use the reference law.

**What the rewrite dynamics would have to overcome.** In a finite connected allowed component containing the family, let $h$ be the positive transfer eigenvector of §54. For $p\ge5$ put $S=\{s=b\}$ and average $h^2$ over the normals in each indicated class. The actual stationary odds conditional on this family are exactly
$$
\frac{\pi(S)}{\pi(S^c)}
=\frac{7p-8}{(p-3)^2}\,
 \frac{\langle h^2\rangle_S}{\langle h^2\rangle_{S^c}} .
$$
Even fifty-percent mass on $S$ requires an RMS amplitude ratio of at least $(p-3)/\sqrt{7p-8}$, asymptotic to $\sqrt{p/7}$. For the narrower $J\ge2$ class the threshold is $\sqrt{(P-9)/9}$. The denominator $c(T)$ is constant across this family, so both thresholds apply to jump-time and continuous-time sampling. These are necessary and sufficient thresholds for the specified conditional comparisons. Whether the actual dynamics reaches them or assigns appreciable mass to regular flat tori at all is open.

The verifier independently enumerates projective incidence and sums inverse stabilizers over unlabelled orbits at five primes; graph search checks the ball formula. See `scripts/rcd_v4/strict/check_flat_family.py`.

## 56. A stationary mass bound when irregular presents compete (2026-11-27)

Use the strict network rule at its implemented cutoff two, with $c(T)=N_3(T)$, fixed positive symmetric move weights, and a finite hard size window. Take a connected component and let $F$ be the members of the §55 flat family in it at the specified vertex count $V=32^3p$. Write $D$ for all triangulations one legal move away from $F$. Assume sizes $6V,6V+1,6V+3$ are admitted. The following result is for the unrestricted transfer operator within this component, at **jump times**.

**One-step neighbors determine their parent.** Each regular parent has $6V$ tetrahedra available for subdivision and $12V$ faces available for forward flips. There are no inverse moves: vertex links have more than four faces and edge valences are four or six (the two types of link degree in §54). The opposite vertices across a face differ by a permutation of $e_1-e_2$ in the four-vector basis of §54. This follows by adjacent swaps in a Kuhn cube, or by crossing a cube face, which gives a difference of type $(2,1,1)$. These pairs are unlinked and have four common neighbors; for the pair $e_1,e_2$ they are $0,e_1+e_2,e_1+e_2+e_3,-e_3$. Original graph degrees are 14. Thus the cutoff-two RC changes from the sampler formulas are 11 for a subdivision and 4 for a flip. Call their bare weights $a$ and $d$, respectively (with sampler settings these are $r_a e^{-11\kappa/s_0}$ and $r_b e^{-4\kappa/s_0}$ for cost scale $s_0$).

A subdivision produces exactly one vertex of graph degree four. Removing it and filling its link recovers the parent. A flip produces exactly two vertices of graph degree fifteen and no degree-four vertex. The edge joining them is the only possible inverse that restores regular degrees. Thus every child has exactly one inverse site into $F$, including after quotienting by isomorphism. In particular $D$ and $F$ are disjoint.

**Unrestricted inequality.** Let $Kh=\lambda h$ as in §54, and put
$$
B_V=\frac{6V a^2}{6V+3}+\frac{12V d^2}{6V+1}.
$$
For each parent $T$, the eigenvector equation and Cauchy–Schwarz over sites give
$$
(\lambda\,6V\,h_T)^2
=\left(\sum_m w_m h_{T_m}\right)^2
\le B_V\sum_m c(T_m)h_{T_m}^2 .
$$
Divide by $|\mathrm{Aut}(T)|$ and sum over $F$. The marked-site identity of §54 and the unique inverse site turn the right-hand sum into $B_V\sum_{U\in D}c(U)h_U^2/|\mathrm{Aut}(U)|$. Hence the stationary law of the full component satisfies
$$
\pi(D)\ \ge\ \frac{6V\lambda^2}{B_V}\,\pi(F),\qquad
\pi(F)\ \le\ \left(1+\frac{6V\lambda^2}{B_V}\right)^{-1}.
$$
No equal-amplitude assumption on the different regular parents or on their irregular children is used.

**A lower bound on $\lambda$ from explicit histories.** In cubes with even origin in all coordinates, designate the tetrahedron of one fixed axis order. The period subgroup is contained in $32\mathbb Z^3$, so this packing descends and contains $M=V/8$ vertex-disjoint tetrahedra. Subdivide any subset once and allow its new vertices to be removed again. All toggles have weight $a$ because a toggle at one site leaves the four degrees determining the next site's cost unchanged. With $j$ active sites there are $M-j$ forward and $j$ reverse choices and $c_j=6V+3j$. Subdivision preserves distances between all old vertices: each path segment through a new vertex can be shortened across the original tetrahedron. The new diameter lies between the old diameter and the old diameter plus two. Thus this collection of $2^M$ marked subsets introduces local irregularity with controlled geometry.

If the whole size range $6V$ through $6V+3M$ is allowed, every prefix in this restricted history sum has total outgoing toggle weight divided by $c_j$ at least $Ma/(6V+3M)=a/51$. Iteration gives $\lambda\ge a/51$ for the **full** operator. This subfamily comparison counts actual sites along a history from a fixed parent with the packing specified once. Forgetting the packing leaves every such site sequence available to the full sum. Since $B_V\le a^2+2d^2$, it follows that
$$
\pi(F)\ \le\ \left(1+\frac{6V a^2}{51^2(a^2+2d^2)}\right)^{-1}.
$$

Even a slowly growing window suffices for vanishing mass. If it admits every size from $6V$ through $6V+3q$, with $1\le q\le M/2$, first reach layer $q-1$ and then alternate layers $q-1,q$. The exact two-step row sum on these restricted paths is $a^2(M-q+1)q/(c_{q-1}c_q)$. Repeating it gives $\lambda^2$ at least this quantity. Consequently $V\lambda^2$ grows at least proportionally to $q$ at fixed $a>0$. Whenever the permitted upward width tends to infinity with $V$, $\pi(F)\to0$, even for sublinear width. This argument gives only a finite bound if the sampler keeps a fixed width.

**Physical scope.** The regular cores from §55 can therefore have vanishing stationary mass even though their conditional counting law favors extension. Their one-move neighbors already provide enough competing weight to prove this. Those neighbors can themselves remain extended: one flip changes any old vertex distance by at most one, and a subdivision preserves old distances. The probability of the whole extended phase, including arbitrarily irregular triangulations, remains open. The argument compares states inside their actual torus component, with no assumption that a sphere-initialized chain visits them.

The exact first-site histograms, reconstruction for each translation type, and fixed costs across a full packing are checked in `scripts/rcd_v4/strict/check_regular_mass.py`.

## 57. Spatial diffusion through a full layer of irregular rewrites (2026-11-27)

Continue with the equal-volume Kuhn cores of §55. Subdivide any $j$ distinct original tetrahedra once by $1\to4$ moves, including adjacent ones. On each final present run the uniform-neighbor walk $P$ on **tetrahedra sharing a face**, the spatial observable used by `sum41/geom.py`. Let $n=6V+3j$ and $R_t=\operatorname{tr}(P^t+P^{t+1})/n$ for even $t\ge2$. With equal weight on the projective normals of §55, uniformly in the choice of subdivisions given each normal,
$$
\mathbb E R_t\asymp (1+t)^{-3/2}+V^{-1}.
$$
Here the two comparison constants are independent of volume, time and the subdivision pattern ($b=32$ fixed). Thus the return exponent before saturation is three-dimensional. The estimate allows fluctuations in slopes between individual step ranges. It describes the ensemble mean and does not assert that every core is macroscopically isotropic.

**Spectral comparison for every pattern.** Write $E(f)=\sum_{xy\,\text{edge}}(f_x-f_y)^2$ with each edge counted once. A selected dual vertex is replaced by $K_4$, with one external edge at each of its four vertices. Let $g$ be the average of $f$ on each replacement block, or its value on a singleton. The sum of squared deviations within the blocks is $E_{\rm int}/4$. Applying $(u+v+w)^2\le3(u^2+v^2+w^2)$ along each original edge, via its two ports, gives $E_{\rm base}(g)\le3E(f)$. Each nontrivial port occurs once. Also $\|f\|^2\le4\|g\|^2+E(f)/4$. With normalized Laplacian $I-P$ on these degree-four graphs, let $\nu_i$ and $\lambda_i$ denote the ordered base and final eigenvalues (indices start at one). Lifting functions constant over each block gives the upper bound below. For the lower bound, a subspace of final Rayleigh quotients at most $r<1$ projects injectively to base quotients at most $12r/(1-r)$. Min–max gives
$$
\nu_i/(12+\nu_i)\le\lambda_i\le\nu_i\quad(i\le6V),\qquad \lambda_i\ge1\quad(i>6V).
$$

The six dual vertices in one original cube form a six-cycle with unnormalized gap one. Each has two external edges and each axis-neighbor cube pair has two edges across its face. For projection to cube means, squared deviations are at most $E_{\rm int}$, $E_{\rm grid}(g)\le3E(f)$ by the same edge inequality (divide by two for the two edges per face), and $\|f\|^2\le6\|g\|^2+E(f)$. Lifting cube-constant functions gives energy $2E_{\rm grid}$ and squared norm $6\|g\|^2$. Thus for the normalized six-neighbor grid eigenvalues $\mu_i$,
$$
\mu_i/(12+4\mu_i)\le\nu_i\le\mu_i/2\quad(i\le V),\qquad \nu_i\ge1/4\quad(i>V).
$$
Together the inequalities put the lowest $V$ final eigenvalues between $\mu_i/242$ and $\mu_i/2$, and the remaining ones above or at $1/49$.

**Averaging the grid modes exactly.** Let $A_l(F)$ denote the average of $F(\mu)$ over the cubic axis grid of period $l$. For the quotient with periods $bL$ corresponding to normal $u$, a grid character has frequency $q/(bp)$ with $q\bmod p$ in the span of $u$. The zero residue occurs for every normal, and each nonzero residue for precisely one. Writing $H=p^2+p+1$, the exact normal-averaged normalized grid trace of any $F$ is
$$
\frac1p(1-1/H)A_b(F)+\frac{p^2}{H}A_{bp}(F).
$$
For frequencies centered in the unit cube, $\mu=\sum_i(1-\cos(2\pi\xi_i))/3$ is bounded above and below by positive multiples of $|\xi|^2$. Counting grid points in centered boxes of width proportional to $t^{-1/2}$ gives $A_l(\mathbf1_{\mu\le1/t})\asymp t^{-3/2}+l^{-3}$ for $t\ge2$ (include the origin). The same estimate for $A_l(e^{-t\mu})$ follows by summing the Gaussian bound over successive boxes, or multiplying the three one-dimensional sums. The mixture above therefore has scale $t^{-3/2}+1/V$ for both tests.

For the discrete walk, $\mu_i\le1/t$ ensures $1-\lambda_i\ge1-1/(2t)$, giving a constant lower contribution to $nR_t$. All other contributions are nonnegative for even $t$. For the upper bound use $|z|^t\le e^{-t(1-z)}+e^{-t(1+z)}$ on $[-1,1]$. The trace of $e^{-t(I+P)}$ is bounded by that of $e^{-t(I-P)}$ by the power series and nonnegative walk counts. The two spectral comparisons now bound $R_t$ above by a constant times the grid heat trace at $t/242$ plus $4e^{-t/49}$; $6V\le n\le24V$. This proves the stated estimate including the negative end of the discrete walk spectrum.

**Which actual history weights preserve the result?** Start each unlabelled core with the §54 reference factor, take $c=N_3$, and sum bare transfer weights over all orders of $j$ forward subdivisions on distinct original tetrahedra. Assume the whole sequence fits the size window. For fixed subset $S$ let $k_v$ count selected tetrahedra at original vertex $v$ and $J(S)=\sum_v\binom{k_v}{2}$. Formula `drc2` gives the cost of the next move as 11 plus one quarter of the number of prior vertex incidences on its four corners. The total RC increase is therefore $11j+J(S)/4$ for every order. Each order is legal. The summed endpoint weight per site subset is exactly
$$
\frac{j!\,r_a^j}{\prod_{i=0}^{j-1}(6V+3i)}\,
\exp[-\kappa(11j+J(S)/4)/s_0].
$$
Consequently the core marginal has the uniform-normal law reweighted by the uniform subset average of $\exp[-\kappa J(S)/(4s_0)]$. At zero coupling the diffusion estimate holds for every $j$. At fixed $\kappa\ge0$, $s_0>0$, it still holds whenever $k=\min(j,6V-j)\le C\sqrt V$ with fixed $C$. Indeed for a uniform size-$k$ subset $U$,
$$
\mathbb E J(U)=276V\frac{k(k-1)}{6V(6V-1)}.
$$
Each old vertex belongs to 24 tetrahedra. For the complement, $J(U^c)=276V-92k+J(U)$, so the exponential differs only by a shape-independent factor. After dropping that factor, Jensen bounds the core reweighting between $\exp[-\kappa\mathbb E J(U)/(4s_0)]$ and one, uniformly positive in this regime. Since the spectral inequalities hold for *all* patterns, the conditional distribution of the subset within a core needs no uniformity. This includes almost fully refined presents with a volume-proportional number of legal moves. At intermediate densities and nonzero coupling this comparison gives no volume-independent core reweighting bound. The stationary four-move law, the four-dimensional history walk, and A1 remain open.

The spectral inequalities and character multiplicities are independently checked in `scripts/rcd_v4/strict/check_subdivision_diffusion.py`.
