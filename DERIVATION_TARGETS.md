# Derivation targets (draft 1, 2026-11-23)

This sheet lists what still has to be derived. Work follows it, one target at a time, in the order given.
- **When a target is reached**, its result goes into `RCD_SPEC.md` and the target is deleted from this sheet.
- **Results already derived are not listed.** They are in `RCD_SPEC.md`, which stays the record.

David [D] (2026-11-23): "start instead from a list of specifications of what needs to be derived and then use the existing ideas to that. Just follow that specification sheet."

## Rules

1. **Start from David's axioms** (`CONTEXT.md`; spec section 1). Any change must be stated with the requirement that forces it, as in 45.1.
2. **"Derived"** means one of three things:
   - proved;
   - computed exactly;
   - simulated in under a few hours on this PC, passing the target's test as written here before the run.
3. **Each target has a pass test.** If a result does not meet the test, the target stays open, whatever else the result shows.
4. **There are two routes, and each target uses whichever helps:**
   - **network:** a 3D network rewritten by Pachner moves, spec 11–43;
   - **growth:** distinctions added one at a time, forming an order, spec 44–46.

## Working sequence from the axioms (2026-11-27)

**Overarching goal (David, 2026-11-27): derive all of physics from the axioms.** Spacetime is the first physical milestone. The program also has to recover quantum mechanics and quantum field theory, the matter content and interactions, their constants and symmetries, and the effective laws of statistical mechanics, thermodynamics and many-body physics in their respective regimes. Gravity and matter must jointly yield a cosmology and quantitative tests against observation. For each link distinguish a consequence of the axioms, an independent dynamical or initial-condition input, and a fit to data. Success on one branch establishes only that branch.

The immediate geometric question is how three extended spatial directions and a four-dimensional history arise. Use the strict network model for the first test. Its 3D building blocks, the definition of legal moves, and any chosen weight are inputs to track. A later dimension-selection test removes the first of these assumptions. The sequence below breaks down the existing targets and retains their pass criteria.

1. **Determine what the proposed score can distinguish.** Construct equal-size, equal-topology presents with different large-scale distances. Prove whether the path score or one-step weights separate them. Completed for the cubic and elongated families in RCD_SPEC §51: exact tie.
2. **Find where a shape preference can first enter.** Keep the step rule fixed. Compare weighted rewrite sequences starting on those same two families. Derive a bound on how many steps can see a periodic identification, or exhibit a first term sensitive to it. Section 52 bounds the number of flips needed for a short path to witness winding, and gives an explicit shape-sensitive sequence of subdivisions. Section 53 proves an exact tie after summing all two-move histories on the §51 family. Section 54 derives an all-length factor of six for the endpoint-reversed bridge and reduces the two individual bulk masses to a diagonal return-sum comparison. Section 55 counts a prime-index flat family exactly under the reversible reference measure and gives a volume-dependent threshold on conditional mean-square amplitudes for short directions to dominate. Section 56 bounds the stationary mass of the exact regular family by comparing it with all one-move irregular neighbors; that regular mass vanishes for growing upward windows at cutoff two with the size denominator. Section 57 establishes three-dimensional spatial diffusion averaged over regular cores and arbitrary one-layer refinements, including restricted, almost fully refined histories at the implemented coupling law. The stationary mass of extended irregular geometries, the dynamical amplitude averages, and the first shape-sensitive open-end order remain open.
3. **Predict one geometric outcome before sampling.** Use that calculation or bounds on the number of competing geometries to predict a direction of change in a distance or aspect-ratio observable as size increases. Identify every free input. Record what outcome would contradict the prediction.
4. **Test extended space and spacetime (A1).** Fix the rule across sizes 400, 800 and 1,600 and apply A1's published distance, diffusion, lifetime and drift tests. Check the clock assumptions against §49.1 first: the reversible continuous-time clock has a lifetime spread floor of one, whereas the registered lifetime criterion is at most one half.
5. **Derive the dimension (A2).** Allow competing dimensions or prove a selection theorem. A four-dimensional history made from prescribed three-dimensional presents supplies evidence for A1 only.
6. **Recover relativistic propagation (A3).** Derive the long-wavelength speeds of two independent disturbances; test equality and the disappearance of a preferred slicing.
7. **Recover gravity (A4–A5).** Derive the response to a source, test universal coupling and the two propagating gravity modes, then address the cosmological term.
8. **Recover quantum probabilities and matter (B–C).** Establish interference and consistent probabilities for recorded outcomes, then derive the gauge and particle content. The probability work can proceed alongside the geometry work. Track any additional assumption for each result.
9. **Make an empirical prediction.** Fix parameters using independent inputs, give a quantitative observable and its domain, and specify a measurement that would count against it. If proposing a Born-rule deviation, first pass the no-signaling constraint in §48.1.

10. **Fix the numbers (D).** Account for each dimensionless coupling, mass ratio and mixing parameter. Derive each or identify the independent input it requires.
11. **Derive macroscopic laws.** Starting from the microscopic dynamics, define equilibrium and coarse graining, derive a thermodynamic relation and a transport law in a specified regime, then extend to further phases and effective theories. Track any boundary or preparation assumptions.
12. **Connect to cosmology.** Derive a homogeneous expanding solution and its perturbations from the recovered gravity and matter laws. Separate predictions of the dynamics from the initial state and compare a dimensionless observable with measurement. Empirical tests apply throughout.

## A. Spacetime and gravity

**A1. A spacetime phase.** *Everything in A and C depends on this one.*
- **Derive:** at large scale, the structures the rule favours form a smooth, extended spacetime. They must not be crumpled, branched, layered into three sheets, or a cloud of unrelated distinctions.
- **Pass:** two independent dimension measures agree with each other. Both stay fixed while the size doubles twice, and both match a flat reference (43.3's flat 4D reference gives 4.0).
  - **Network-route test, fixed on 2026-11-23 before the layering runs.** All four parts must hold at N = 400, 800 and 1,600:
    1. **The term acts.** Lifetime spread (sd/mean) is at most 0.5. Without the term it is 1.06.
    2. **Space is 3D.** The present's mean distance is within 5% of flat 3D: 6.40, 8.04 and about 10.1. Without the term at 1,600 it is 9.27.
    3. **Spacetime is 4D and stays so.** The history's walk dimension is within 3.75–4.15 at 20–40 and 40–80 steps, and never above 4.1 at 80–160 steps. Flat never exceeds 4.01; the plain sum reached 4.18–4.56.
    4. **No drift.** Points per 4-clique and the largest point degree change by at most 5% between 800 and 1,600.
- **Missing:**
  - Network: the plain sum crumples (43.3). By the universal continuous-time no-go theorem (49.1), *no* continuous-time scalar lifetime weight $w(\ell)$ (not just 43.5's quadratic, but any peaked or log-concave weight, by Bernstein–Widder), *no* continuous-time hidden phase-type clock with $\operatorname{sd}/\mathbb{E} < 1$, and *no* reversible Markovian enlargement can simultaneously narrow lifetimes below $\operatorname{sd}/\mathbb{E} = 1$ and preserve Osterwalder–Schrader reflection positivity.
  - Growth: the most numerous non-spacetime orders cancel (45.2 with 46.1), but spacetime-like orders do not add up in step (46.3). No mechanism yet makes them win.
- **Existing ideas:**
  - **Two reflection-positive network escapes (49.1):** (a) discrete synchronous layer transfer matrices $T = T^t$ (2-step OS positive) or $T = S^t S \succeq 0$ (1-step OS positive, zero layer-lifetime spread, commuting layers verified on $S^3_5\leftrightarrow S^3_{20}$ and $S^3_8\to S^3_{17}$); or (b) purely spatial reversible present-only weights keeping memoryless continuous-time clocks.
  - Strictly ordered 4D narrow-band sweeps with $O(1/L)$ spread do exist (47.1), despite the exact-equality 1D collapse.
  - The family weight t·G and the need for a continuous transition (33–34).
  - Cancellation of the competing families (45.2).
  - The open question of whether the sum over one geometry splits into local pieces (46.4 item 1).
- **Next step:** replace 43.5's reflection-positivity-violating quadratic penalty with a reflection-positive **discrete synchronous-layer transfer matrix** (or purely spatial reversible weight in `sum43`) and test A1 at N = 400, 800 and 1,600.

**A2. Four dimensions.**
- **Derive:** the phase of A1 has 3 + 1 dimensions, without 4 being put in.
- **Pass:** A1's test gives 4 when the dimension is not an input. Alternatively, a proof that only 3 + 1 has such a phase.
- **Missing:**
  - Network: 4 is an input (R6).
  - Growth: the gravity term's noise is lowest in 2D, so it leans towards 2D (46.2).
- **Existing ideas:**
  - Only 3D space has a 3 + 2 rewrite (17.2).
  - Two-state modes become spin-1/2 particles only in 3D space (18.2).
  - Lovelock's theorem and the 3D state space of a two-way choice (section 7).
  - The 5-clique ($d = 4$) exterior algebra $\Lambda(\mathbb{C}^5)$ is the smallest non-trivial simplex with exact Connes KO-dimension $6 \bmod 8$ (48.2).
- **Next step:** after A1, repeat its test with presents of the neighbouring dimensions.

**A3. No preferred frame at large scale.**
- **Derive:** large-scale physics has no preferred frame or slicing.
- **Pass:** small disturbances satisfy ω = c·|k|, with one c for every kind. No frame-dependent term survives at large scale.
- **Missing:**
  - Network: the layering term is a proper-time slicing (43.5), so it may put a preferred frame back. Each particle also has its own speed (18.3 item 4).
  - Growth: this holds automatically if A1 holds, since sprinkled orders have no preferred frame.
- **Existing ideas:**
  - The test S(k) ∝ 1/k for the present's shape (41.2 statement 2).
  - The argument that interactions pull speeds together [Chadha–Nielsen] (18.3).
  - Closure of the local pieces (26.2).

**A4. Einstein's equations and gravity waves.**
- **Derive:** at large scale, the favoured histories obey Einstein's equations, with Newton's constant set by the rule's numbers. Small disturbances of flat space are massless waves, two per wave vector.
- **Pass:**
  - the large-scale action computed from the rule is the Einstein–Hilbert term plus a cosmological term, with higher terms suppressed;
  - there are two gravity modes per wave vector, with ω = c·|k|.
- **Missing:** this needs A1 to A3. The growth route's stationary-phase argument does not hold (46.3). On the network route, all-activity bounds exclude a common $1/q^2$ exchange pole across fixed-core excursions, stellar subdivisions, and fluctuating 4D macro triangulations ($2\leftrightarrow 4$ and sign-indefinite $3\leftrightarrow 3$) inside periodic windows (47.2–47.3); even after **removing all global layer windows** on full-density facet-disjoint families ($V$ $3\leftrightarrow 3$, $2V$ $2\leftrightarrow 4$, $2V$ joint), the quenched geometry term (Term 1) stays unconditionally bounded as $q\to 0$, pure unwindowed $3\leftrightarrow 3$ gives $\operatorname{Cov}(U_I,U_C)\equiv 0$, and time-shift invariance induces an exact Adler zero ($\|P_{\text{grad}}\|_{\text{op}}=1$) canceling any $1/q^2$ khronon clock pole from Term 2 under a gradient stiffness bound (49.2). Any graviton pole must therefore come from entropic breakdown of clock stiffness on the unwindowed order polytope or unbounded-degree global triangulation excursions.
- **Existing ideas:**
  - The probe mismatch is the Regge field equation, exactly (43.1).
  - Uniform stellar refinement contracts the probe mismatch as $6(5/19)^d$, though irregular depth can preserve $35/17$ vs $27/13$ anisotropy (47.2).
  - Heat-kernel and Sakharov induced gravity (13.3).
  - Given A1 to A3, Lovelock's theorem leaves only Einstein's equations (27.1).
  - Gravity as the geometry of rewrite space, and closure of the local pieces (16.2, 26.2).
  - The order action averages to the Einstein–Hilbert action (44.2).

**A5. Size and sign of the cosmological constant.**
- **Derive:** Λ from the rule.
- **Pass:** Λ is positive and about 10⁻¹²² in Planck units. Alternatively, Λ ∝ 1/√(volume), with the coefficient computed and of order 1.
- **Missing:**
  - Network: gives Λ = 0 (27.5).
  - Growth: inherits Sorkin's 1/√V by argument only (45.4).
- **Existing ideas:**
  - Count = time, so sums at a fixed count are unimodular gravity (45.4).
  - Level independence fixes the unit (27.5).

**A6. Size of one distinction in Planck units.**
- **Derive:** the ratio of one distinction (or rewrite) to the Planck length.
- **Pass:** one number from the rule, with the reason for the choice of window or fixed point.
- **Missing:**
  - Growth: 1.1 to 1.6 Planck lengths, but only for the short-range form and the first window. Which window applies is open (45.3).
  - Network: needs a continuous transition (33.1).

## B. Quantum theory

**B1. Ordinary quantum mechanics for a part of the world.**
- **Derive:** take a part of the structure that leaves records of what happened to it.
  - Its alternatives stop interfering, and their probabilities add.
  - Those probabilities equal |ψ|² for a state ψ that evolves by a fixed quantum law.
  - Where no record is left, interference comes back.
- **Pass:** all of this shown inside the rule for one model part, for example a which-path record.
- **Missing:**
  - Growth: has the measure for the whole universe, |sum of amplitudes|² (46.1), but no account for a part of it.
  - Network: has a positive Hamiltonian and its lowest state e^A (39, 41), but Born probabilities for a part are not shown.
- **Existing ideas:**
  - The measure of 46.1, with Sorkin's decoherence functional.
  - David's "decoherence counts as a distinction".
  - The network's Hilbert space and Hamiltonian (39).

**B2. The Born-rule deviation for highly integrated systems.** *This is David's testable prediction, and the one target that gives something new to measure.*
- **Derive:** how far, and when, the probabilities of a highly integrated system depart from |ψ|².
- **Pass:** a formula giving the deviation in terms of a measurable integration quantity. It must agree with all existing tests (atoms, molecules, interferometers) and predict a measurable size somewhere.
- **Missing:** everything. It needs B1 and the complexity part of RCD (E1). **No-go constraint (48.1):** static local outcome-score reweighting $P(b|\psi) \propto e^{\beta C_b}|\langle b|\psi\rangle|^2$ is ruled out by Gisin–Polchinski no-signaling (exact Bell signaling gap $\Delta P = \frac{1}{2}\tanh(\beta\Delta C/2)$).
- **Existing ideas:**
  - Three no-signaling-safe channels (48.1): linear gravitational/geometric Kähler visibility suppression ($-\ln|\gamma_{\text{grav}}|$), Kaplan–Rajendran retarded past-lightcone self-coupling inside $J^-(x)$ (matching realized past $H_t$, needing objective actualization to close the Everett phone), and internal persistence-conditioned Doob $h$-transform weights.
  - Where 46.1's pairing is exact.
  - Integration as the whole beating its parts (spec section 1 item 3).
  - The compression term −ln(number of noticing orders) (44.4).

## C. Matter

**C1. Spin-1/2 particles with Fermi statistics, from the rule.**
- **Pass:** in A1's phase, massless spin-1/2 two-state particles appear with antisymmetric statistics. This must happen without a regular lattice.
- **Missing:** 18 works only on regular arrangements, and only with amplitudes and all three operators. Statistics by level parity is a choice (30.2).
- **Existing ideas:** 17.4, 18, and the Kähler–Dirac fields with level parity (30, 31).

**C2. The three forces as forces.**
- **Pass:** force fields with the groups SU(3) × SU(2) × U(1), and the Yang–Mills action at large scale, both coming from the rule.
- **Missing:**
  - The group matches the flip's symmetry only "at coincidence level" (17.5).
  - Going from permutations to unitary groups is assumed (17.1).
  - Kinds of points are needed (23).
  - No route from unlabeled relations to force-field dynamics is known (section 7).
- **Existing ideas:** 17, 22, 23, the force strengths induced by matter (13.4), and Connes' KO-dim 6 / order-one condition on the 5-clique exterior algebra $\Lambda(\mathbb{C}^5)$ where $M_R = |\varnothing\rangle\langle 12345| + \text{h.c.}$ uniquely breaks Pati–Salam to $\mathcal{A}_F = \mathbb{C}\oplus\mathbb{H}\oplus M_3(\mathbb{C}) \to (\mathrm{SU}(3)\times\mathrm{SU}(2)\times\mathrm{U}(1))/\mathbb{Z}_6$ (48.2).

**C3. Handedness.**
- **Pass:** the weak force acts on left-handed particles only. Mirror partners are absent or heavy, and what remains is free of anomalies.
- **Missing:** every lattice-type particle comes with a mirror partner (Nielsen–Ninomiya; 18.3 item 3, 32.2).
- **Existing ideas:**
  - The present as a wall between fired and not-fired rewrites (19, 20), and its 5D warped-bulk localization threshold $m_0 L > 1/2$.
  - Heavy bosons that might give mass to the mirror half only (33.5 item 2).
  - Product KO-dim $4 + 6 = 10 \equiv 2 \bmod 8$ on 4D spinors $\otimes\,\Lambda(\mathbb{C}^5)$ eliminating fermion quadrupling (48.2).

**C4. Three generations.**
- **Pass:** the number 3 comes out.
- **Missing:** b = 3 is put in (31.1). The number of spin-1/2 points per model varies from 2 to 14 (18.3 item 7).
- **Existing ideas:**
  - Induced-gravity / Kabat-contact threshold (48.3): SM matter entanglement overcomes the 12 gauge bosons' $-6$ contact deficit ($G_N^{\text{ind}} > 0$) iff $N_{\text{gen}} \ge 3$ ($N_{\text{gen}}=1,2$ give repulsive induced gravity), pinched from above by $\mathrm{SU}(2)_L$ asymptotic freedom ($N_{\text{gen}} \le 5$), conditional on SM matter+gauge dominating induced $1/G_N$.
  - Multiplicity from motif counts (15.5, 16.3), and the count of spin-1/2 points.

**C5. The Higgs and weak breaking.**
- **Pass:** a Higgs field breaks SU(2) × U(1) down to U(1) and leaves colour unbroken. Its mass comes out in rule units.
- **Missing:**
  - Colour stays unbroken algebraically on a single 5-clique via Connes' order-one exclusion of $\Phi(\phi_X)$ (48.2), or dynamically by vacuum alignment once kinds exist (25.1); extending order-one to joined irregular networks remains open.
  - The Higgs is identified as a point scalar (32.1).
  - A light Higgs is a tuning: the hierarchy problem is located but not solved.
- **Existing ideas:** 24, 25, 32, 48.2.

## D. Numbers

**D1. Dimensionless constants.**
- **Pass:** compute at least one of the following from the rule, matching within stated error:
  - the fine-structure constant (1/137.036);
  - the weak mixing angle sin²θ_W;
  - the strong coupling at the Z mass;
  - the three force strengths meeting at one scale;
  - a mass ratio.
- **Missing:**
  - The only prediction so far misses: top 218 GeV and Higgs 239 GeV, against 173 and 125 (25.3).
  - The hypercharge strength is off by a third (17.3).
- **Existing ideas:** the number of fields (25.3, 27.7), the family's numbers (33.4), and the windows (45.3).

## E. Complexity from the same rule

**E1. The complexity measure, computed from the physics rule.**
- **Derive:** the complexity measure used at D1 and above, computed from the D0 rule rather than defined separately. This is requirement R14, still open.
- **Why computed:** 11.4 argued that one function cannot do both jobs [C]. The proposed route is that a coarse description X gets RCD_eff(X) = ½·ln of the summed weight of the histories it covers.
- **Pass:** RCD_eff, with the D0 rule of the route that passes A1, meets the complexity requirements of spec sections 1 and 3:
  - low for pure order and for pure noise;
  - a rock's whole scores little beyond its parts, and a brain's scores far more.
- **Missing:** RCD_eff has not been computed for any D0 rule or tested on those cases.
- **Existing ideas:**
  - The route above (11.4).
  - The compression (MDL) reading of RCD (`CONTEXT.md`).
  - The −ln L term (44.4).
  - The v1 and v2 complexity scores (`PRIORITIES.md`), as the cases to test against.

## Order of work

A1 first, because most other targets need it. Then A2 and A3, then A4, then A5 and A6.
- B1 can go in parallel with the A targets; B2 needs B1 and E1.
- C needs A1, except for algebra that can be done on paper.
- D comes last.
