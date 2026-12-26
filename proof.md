# Checkable Zero-Trust Proof of Uniqueness (up to $\mathrm{Aut}(F)$ and Column Signs) for the 20-Chamber Seven-Point Nonplanar MHV Geometry (PC-180)

## 1. Problem Statement and Scope

Let $C = (c_1, \dots, c_7) \in G(2,7)(\mathbb{R})$ with ordered Plücker brackets $p_{ij} = \det(c_i, c_j)$. For the unique seven-point irreducible nonplanar MHV on-shell diagram of Lisitsyn, Oktem, Sherman-Bennett, and Trnka (arXiv:2512.25005v1, §5.4.2, Eqs. (99)–(100)), defined by triplets $T = \{123, 145, 167, 246, 357\}$, the rational canonical coefficient relative to the common Grassmannian measure is
$$K(C) = p_{14}p_{17}p_{26}p_{35} - p_{15}p_{16}p_{24}p_{37}, \qquad \mathcal{D} = \{12,13,14,15,16,17,23,24,26,35,37,45,46,57,67\}, \qquad F(C) = \frac{K(C)^2}{\prod_{ij\in\mathcal{D}} p_{ij}}.$$
The complement $\mathcal{B} = \binom{[7]}{2}\setminus\mathcal{D} = \{25, 27, 34, 36, 47, 56\}$ consists of the six non-pole ("bad") minors.

A *real chamber* is a connected component of $G(2,7)(\mathbb{R})\setminus \bigcup_{i<j}\{p_{ij}=0\}$, parameterized uniquely modulo global sign flip by a signed cyclic order $(\varepsilon_1 i_1, \dots, \varepsilon_7 i_7)$ (giving $2^{7-2}\cdot 6! = 23{,}040$ distinct real chambers covering $6!/2 = 360$ unsigned dihedral orders, each with $2^6 = 64$ relative column sign vectors). A *valid facet-connected realization* of $F(C)$ is a nonempty subset $S$ of real chambers with chosen cyclic orientations $x_c \in \{+1, -1\}$ such that:
1. **Bulk identity:** $\sum_{c\in S} x_c\,\mathrm{PT}(\sigma_c) = F(C)$, where $\mathrm{PT}(i_1,\dots,i_7) = (p_{i_1i_2}\cdots p_{i_7i_1})^{-1}$.
2. **Internal cancellation:** Whenever $c, c' \in S$ share a codimension-one facet $p_{ij}=0$ (a collision of cyclic neighbors), their oriented residues cancel identically.
3. **No spurious exposed facets:** Every exposed generic facet lies on a pole in $\mathcal{D}$ (equivalently, every facet $e \in \mathcal{B}$ of every $c \in S$ is paired internally with its neighbor across $e$), and on each $ij\in\mathcal{D}$ the summed exposed residues reproduce the exact collinear residue of $F(C)$.
4. **Facet connectivity:** The dual facet graph on $S$ has a single connected component (objective $= 1$, vs. published record $0$; accepted issues `#222` and `#1073` already attain objective $= 1$).

**Main Theorem (Machine-Verified, Zero External Solver Trust).** Over *all* $23{,}040$ real chambers of $G(2,7)(\mathbb{R})$ — allowing arbitrary dihedral orders outside the 30 all-pole orders, arbitrary cancelling pairs, and unrestricted multiplicities across $\mathbb{F}_2^6$ sign copies — the following hold:
1. **New contribution — Checkable global uniqueness at $k^* = 20$ up to $\mathrm{Aut}(F)$ and column signs (`15,415` exact integer Farkas leaves):** Up to $\mathrm{Aut}(F)\times\mathbb{F}_2^6$ (order $12\times 64 = 768$), `Orbit 0` is the **unique** valid facet-connected $20$-chamber realization across *all* $23{,}040$ real chambers — both for multiplicity $1$ (`785` pure-integer Farkas leaves in `certificates/proof_20_m1_unique.json.gz`, stabilizer $\langle (2\,4)(3\,5)\rangle$ of order $2$, $6$ realizations mod $\mathbb{F}_2^6$, $384$ distinct $20$-chamber sets) and for multiplicity $\ge 2$ (`14,630` pure-integer Farkas leaves across all `53` $\mathrm{Aut}(F)$ orbits in `certificates/proof_20_mult_orbits.json.gz`, with the sole quotient hit `same2 rep=39` proved strictly disconnected in $G(2,7)(\mathbb{R})$ by trivial $\mathbb{F}_2^6$ holonomy across the articulation vertex $k=19$). The materials of Physics Commons issue [#3907](https://github.com/OpenRSI-Foundation/physics-commons/issues/3907) (`open`, `not-accepted`, commit `583d0c77c8be958693e7af36fb1dcd6b29f068c6`) already asserted this uniqueness modulo $G_{768}$ in its `README.md`, referencing local scratch scripts absent from its repository — hence **without a verified or publicly checkable proof**. The `15,415` leaves verified by pure-stdlib `verify_all.py` provide the self-contained, zero-trust proof.
2. **Independent confirmation of the exact global minimum $k^* = 20$ (`5,834` exact integer Farkas leaves):** No valid facet-connected realization has $|S| \le 19$, certified by $169 + 5{,}665 = 5{,}834$ pure-integer Farkas branch-and-bound leaves in `certificates/proof_19_m1.json.gz` and `certificates/proof_19_mult_orbits.json.gz`. Accepted Physics Commons issue **`#1073`** (opened 2026-12-15; cited by number because the issue page returns HTTP 404; intake comments record `renasagiri/pc180-mhv-exact-min-20-chambers@d566a35972c7` as `Checker-accepted` on 2026-12-15) already established the exact facet-connected minimum of $20$ chambers with an exhaustive integer exclusion through $19$. Our minimum and lower bound are therefore an **independent confirmation**, *not* a new result or record improvement. Combined across all four proof files: `15,415 + 5,834 = 21,249` zero-trust pure-integer Farkas leaves.
3. **Relation to prior work and scope:** The exact connectivity objective $= 1$ was already achieved at $24$ chambers in accepted issue [#222](https://github.com/OpenRSI-Foundation/physics-commons/issues/222), and the exact minimum $k^* = 20$ with exhaustive integer exclusion through $19$ was already established in accepted issue `#1073` (opened 2026-12-15). The new result here is the **checkable zero-trust uniqueness proof** (`15,415` leaves), answering the gap left by `#3907`'s unverified uniqueness assertion and its review comment of 2026-12-21. The full problem of assembling a finite-$N$ nonplanar $\mathcal{N}=4$ SYM loop integrand remains open.

---

## 2. Exact Symmetry Group $\mathrm{Aut}(F)$

The graph $\mathcal{D}$ on $\{1,\dots,7\}$ consists of vertex $1$ joined to all of $\{2,\dots,7\}$, together with the triangular prism $K_3 \square K_2$ on $\{2,3,4,5,6,7\}$ (triangles $\{2,4,6\}$ and $\{3,5,7\}$ linked by the matching $\{23, 45, 67\}$). Its automorphism group is $\mathrm{Aut}(\mathcal{D}) \cong S_3 \times \mathbb{Z}_2 \cong D_6$ of order $12$. Every $p \in \mathrm{Aut}(\mathcal{D})$ maps the two monomials of $K(C)$ either to themselves with equal sign or swaps them with opposite signs, so $K(p(C))^2 = K(C)^2$ identically; the denominator transforms by $\mathrm{sgn}_{\mathcal{D}}(p) = (-1)^{|\{ij\in\mathcal{D}: p(i)>p(j)\}|} \in \{+1,-1\}$ ($6$ elements with $+1$, $6$ with $-1$). Thus $\mathrm{Aut}(F)$ acts on oriented super-chambers $(k, s)$ by pairing $\mathrm{sgn}_{\mathcal{D}}(p) = -1$ with orientation reversal $s \mapsto -s$, leaving $F(C)$ strictly invariant. All $12$ automorphisms are verified combinatorially inside `verify_all.py`.

---

## 3. Theorem 1 — Atomic Forbidden-Edge Decomposition ($23{,}040 \to 102 \to 204$)

Fix canonical representatives for all $23{,}040$ real chambers as $(1, \varepsilon_{i_2} i_2, \dots, \varepsilon_{i_7} i_7)$ with $i_2 < i_7$ and $\varepsilon \in \{\pm 1\}^6$ (encoded as a 6-bit mask $m \in \mathbb{F}_2^6$). Crossing a generic facet $e$ between cyclically adjacent labels induces a deterministic relative orientation sign $\tau \in \{\pm 1\}$ (required for residue cancellation $x_{c'} = \tau x_c$) and a deterministic sign-mask shift $\Delta m \in \mathbb{F}_2^6$.

Define the forbidden-edge dihedral graph $H_{\mathcal{B}}$ on the $360$ dihedral orders using only edges $e \in \mathcal{B} = \{25,27,34,36,47,56\}$. Direct exact computation (`verify_all.py`, `build_atomic_model`) proves:

1. **$102$ connected components:** $H_{\mathcal{B}}$ partitions the $360$ dihedral orders into exactly $102$ components $K_0, \dots, K_{101}$ with size distribution
   $$30\times 1 + 30\times 2 + 12\times 3 + 6\times 5 + 12\times 6 + 6\times 9 + 6\times 13 = 360.$$
2. **Trivial orientation and sign-shift holonomy:** Every component $K_k$ is $\tau$-orientable and has trivial $\mathbb{F}_2^6$ $\Delta m$-holonomy. Hence every real chamber belongs to a unique *atomic cluster* $A_{k,m}$ ($k \in \{0,\dots,101\}$, $m \in \mathbb{F}_2^6$) of exact cardinality $w_k = |K_k|$ with a single orientation sign $\epsilon_{k,m} \in \{\pm 1\}$ determined up to overall flip.
3. **Exact closure requirement:** Because no exposed facet may lie in $\mathcal{B}$, any valid union $S$ is an exact disjoint union of atomic clusters $A_{k,m}$.
4. **No internal good edges and unique quotient data:** Zero edges in $\mathcal{D}$ connect any two dihedral orders within the same $K_k$ (`good_self_loops = 0`). Across the $423$ unordered pairs $\{K_a, K_b\}$ joined by good facets in $\mathcal{D}$, every pair admits a **unique** compatible relative orientation $\tau_{ab} \in \{\pm 1\}$ and a **unique** mask shift $\Delta m_{ab} \in \mathbb{F}_2^6$ (zero conflicts).

Form the $204$-vertex $\tau$-compatible graph $G_{204}$ with vertices $V = \{(k, s) : 0 \le k < 102,\, s \in \{+1,-1\}\}$ (indexed $u = 2k$ for $s=+1$, $u = 2k+1$ for $s=-1$) and $846$ undirected edges joining $(a, s_a)$ to $(b, s_a \tau_{ab})$. Letting $y_u \in \mathbb{Z}_{\ge 0}$ be the count of copies $A_{k,m}$ in $S$ with orientation $s$, and $z_u = \mathbf{1}[y_u \ge 1]$, every valid facet-connected union $S$ satisfies:
- $\sum_{u=0}^{203} w_u y_u = |S|$,
- $z_u \le y_u \le \lfloor |S|/w_u \rfloor\, z_u$ and $\sum_{v \in N_{G_{204}}(u)} z_v \ge z_u$ (since `good_self_loops = 0` and no single atomic cluster equals $F(C)$),
- the induced subgraph $G_{204}[\{u : z_u = 1\}]$ is connected (hence satisfies every vertex-separator cut $z_{u_0} + z_{v_0} - \sum_{b \in N(C)} z_b \le 1$ for any vertex subset $C$ separating $u_0 \in C$ from $v_0 \notin C$),
- $\sum_{k=0}^{101} (y_{2k} - y_{2k+1})\,\Phi_k(C) = F(C)$, where $\Phi_k(C) = \sum_{j \in K_k} \sigma_j\,\mathrm{PT}(j)$.

*Note:* This projection is a **strict relaxation** of the real $23{,}040$-chamber problem (it relaxes $\mathbb{F}_2^6$ mask consistency and allows arbitrary multiplicities $y_u \ge 0$ and cancelling pairs $y_{2k}, y_{2k+1} \ge 1$). Therefore, infeasibility of this relaxation strictly implies infeasibility over all $23{,}040$ real chambers.

---

## 4. Exact Kleiss–Kuijf Reduction ($120 \to 26$)

By the Kleiss–Kuijf relations $\mathrm{PT}(1, \alpha, 2, \beta) = (-1)^{|\alpha|} \sum_{\sigma \in \alpha^R \mathbin{\text{\tiny$\sqcup\!\!\sqcup$}} \beta} \mathrm{PT}(1, 2, \sigma)$, every one of the $360$ Parke–Taylor forms expands with coefficients in $\{-1,0,1\}$ in the $5! = 120$-dimensional basis $\mathcal{B}_{\mathrm{KK}} = \{(1, 2) + \pi : \pi \in S_{\{3,4,5,6,7\}}\}$. This gives an exact integer matrix $A_{\mathrm{full}} \in \{-1,0,1\}^{120\times 102}$ whose $k$-th column is $\Phi_k(C)$.

Remarkably, $\mathrm{rank}_{\mathbb{Q}}(A_{\mathrm{full}}) = 26$, equal to the rank of the $30$ good ($w_k = 1$) super-chambers alone. The six isolated good super-chambers (having no good-edge neighbors among the $30$ good orders) satisfy an exact $6$-term identity for $F(C)$ verified directly by exact integer denominator clearing and tensor interpolation in `verify_all.py`, yielding $b_{\mathrm{full}} \in \mathbb{Z}^{120}$. Choosing $26$ linearly independent rows and $26$ good pivot columns produces a **unimodular** $26\times 26$ submatrix ($\max\text{den}(R) = 1$), yielding an exact integer left-inverse $R \in \mathbb{Z}^{26\times 120}$ with $C_{26} = R A_{\mathrm{full}}$ and $d_{26} = R b_{\mathrm{full}}$ (`verify_all.py` checks every entry over exact $\mathbb{Z}$). Thus $A_{\mathrm{full}} m = b_{\mathrm{full}} \implies C_{26} m = d_{26}$ with zero approximation.

---

## 5. Theorem 2 — Zero-Trust Farkas Certification: Uniqueness (`15,415` Leaves) and Independent Minimality Confirmation (`5,834` Leaves)

For any exact integer linear system $A x \le b$ with integer box bounds $lo \le x \le hi$, a *Farkas branch-and-bound proof tree* consists of:
- **Branch nodes** (`"t": "B"`): split an integer variable $x_v$ with $lo_v \le k < hi_v$ into $x_v \le k$ and $x_v \ge k+1$.
- **Farkas leaves** (`"t": "F"`): list sparse positive integer multipliers $\{(r, \lambda_r) : \lambda_r \in \mathbb{Z}_{>0}\}$ such that, setting $g = \sum_r \lambda_r a_r$ and $r_{\mathrm{rhs}} = \sum_r \lambda_r b_r$,
  $$\sum_{g_j > 0} g_j\,lo_j + \sum_{g_j < 0} g_j\,hi_j \;>\; r_{\mathrm{rhs}}$$
  strictly over exact arbitrary-precision Python integers.

Every vertex-cut inequality is verified directly against the adjacency list of $G_{204}$ inside `verify_all.py` (`check_cuts`). Zero trust is placed in HiGHS, SciPy, NumPy, or floating-point arithmetic.

We partition all integer vectors $y \in \mathbb{Z}_{\ge 0}^{204}$ with $\sum_u w_u y_u \le 19$ into four exhaustive cases:
1. **`m1` ($y_u \in \{0,1\},\; y_{2k}+y_{2k+1}\le 1$):** Certified infeasible using $120$ $\mathrm{Aut}(F)$-closed vertex cuts in `168` branches and `169` Farkas leaves (`certificates/proof_19_m1.json.gz`, 32 KB).
2. **`ge3` ($\exists u:\; y_u \ge 3$):** By $\mathrm{Aut}(F)$ symmetry, $u$ maps to one of $20$ orbit representatives with $3 w_u \le 19$. All $20$ orbits are certified infeasible (`certificates/proof_19_mult_orbits.json.gz`).
3. **`opp2` ($\forall u:\; y_u \le 2,\; \exists k:\; y_{2k},y_{2k+1}\ge 1$):** By $\mathrm{Aut}(F)$ symmetry, $k$ maps to one of $11$ orbit representatives with $2 w_k \le 19$. All $11$ orbits are certified infeasible.
4. **`same2` ($\forall u:\; y_u \le 2,\; \forall k:\; y_{2k}+y_{2k+1}\le 1,\; \exists u:\; y_u = 2$):** By $\mathrm{Aut}(F)$ symmetry, $u$ maps to one of $22$ orbit representatives with $2 w_u \le 19$. All $22$ orbits are certified infeasible.

Together, `ge3` + `opp2` + `same2` cover all `53` $\mathrm{Aut}(F)$ orbits (completeness verified directly against `aut_maps` in `verify_all.py`) in `5,665` exact integer Farkas leaves (`certificates/proof_19_mult_orbits.json.gz`, 505 KB). Subtotal: **`5,834` exact integer Farkas leaves** (`169 + 5,665`), which **independently confirm** the exact facet-connected minimum $k^* = 20$ and exclusion of $\le 19$ already established in accepted issue `#1073` (opened 2026-12-15).

**New contribution — Checkable global uniqueness at $k^* = 20$ (`15,415` leaves: `m1` and `mult >= 2`):**
- **`m1`:** Adding the exact $6$ $\mathrm{Aut}(F)$ images of `submission/chambers.json`'s $14$-tile support as exclusion cuts, `certificates/proof_20_m1_unique.json.gz` (107 KB) certifies infeasibility of every other `m1` connected union with $|S| \le 20$ in `784` branches and **`785` exact integer Farkas leaves** (`192` verified vertex cuts).
- **`mult >= 2`:** `certificates/proof_20_mult_orbits.json.gz` (1.6 MB) certifies all $20$ `ge3` + $11$ `opp2` + $22$ `same2` $\mathrm{Aut}(F)$ orbits at $|S| = 20$ in `14,577` branches and **`14,630` exact integer Farkas leaves**, yielding zero `ge3` hits, zero `opp2` hits, and exactly one `same2` quotient hit (`rep = 39`, component `k = 19`, `w = 1`, total `m1` support weight `19` so `y[39] = 2` is the unique multiplicity vector on that support). Removing `k = 19` splits the remaining `12` multiplicity-$1$ tiles into connected components each having trivial $\mathbb{F}_2^6$ holonomy and attaching to `k = 19` at a unique relative mask (`no_hol_k=19`, checked exactly by `verify_cut_vertex_disconnect` in `verify_all.py`), so the two distinct real copies of `k = 19` lie in strictly separate connected components of $G(2,7)(\mathbb{R})$.

Subtotal proving uniqueness up to $\mathrm{Aut}(F)\times\mathbb{F}_2^6$: **`15,415` exact integer Farkas leaves** (`785 + 14,630`). Grand total across all four proof trees: **`21,249` exact integer Farkas leaves** (`15,415` uniqueness + `5,834` independent minimality confirmation). Note that the materials of `#3907` had already asserted uniqueness modulo $G_{768}$ without a verified or publicly checkable proof (the scripts referenced in its `README.md` are local paths absent from its repository).

---

## 6. Geometry, Topology, and Comparison of the Unique Minimal 20-Chamber Union

The canonical representative stored in `submission/chambers.json` (only $12/140$ negative signs, $8$ purely positive chambers, $12$ with a single minus sign) is fixed elementwise by the involution $(2\,4)(3\,5) \in \mathrm{Aut}(F)$ (with trivial sign mask `0`), giving stabilizer order $2$, $|\mathrm{Aut}(F)/\mathrm{Stab}| = 6$ realizations modulo $\mathbb{F}_2^6$, and $6 \times 64 = 384$ distinct $20$-chamber sets in $G(2,7)(\mathbb{R})$.

| Property | Published Eq. (101) (arXiv:2512.25005v1) | Accepted [#222](https://github.com/OpenRSI-Foundation/physics-commons/issues/222) | Accepted `#1073` *(opened 2026-12-15)* | [#3907](https://github.com/OpenRSI-Foundation/physics-commons/issues/3907) *(`not-accepted`)* | **This work (`submission/chambers.json`)** |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Real chambers | 24 | 24 | **20** *(exact min)* | 20 | **20** *(confirms `#1073`)* |
| Atomic super-chambers | 9 ($3\times 5 + 3\times 2 + 3\times 1$) | — | — | — | **14** ($8\times 1 + 6\times 2$) |
| Facet-connected components | 9 (`[5,5,5,2,2,2,1,1,1]`) | 1 | 1 | 1 | **1** (`[20]`) |
| Internal facets (good / bad) | 18 (0 / 18) | 30 | — | — | **28** (22 / 6: `25`:3, `34`:3) |
| Exposed facets (all on $\mathcal{D}$) | 132 | 108 | — | 84 | **84** |
| Chamber degree distribution | — | — | — | — | `(1:4, 2:6, 3:2, 4:6, 5:2)` |
| Parke–Taylor $\mathbb{Q}$-rank | 24 / 24 | 24 / 24 | — | — | **20 / 20** (pivot minor $\det = -1$) |
| Global minimality ($\le 19$ excluded)? | No | No | **Yes** *(prior exhaustive integer exclusion)* | Asserted *(scripts absent)* | **Independent confirmation** (`5,834` exact Farkas leaves) |
| Checkable uniqueness proof? | No | No | Not reported | Asserted *(no verified proof; scripts absent)* | **Yes — new contribution** (`1` orbit; `15,415` exact Farkas leaves) |

*(Note: Accepted issue `#1073` is cited by number because its issue page and linked repository return HTTP 404; its minimum/exclusion properties follow the `#9700` review note and its intake/acceptance comments dated 2026-12-15. Properties left `—` for `#1073` and `#3907` were not directly inspected or verified.)*

**Exact dual CW structure:** The $20$-chamber facet graph has $V = 20$, $E = 28$, zero triangles, $10$ four-cycle squares, and $1$ solid $3$-cube (along the three commuting facet cuts $\{17, 24, 35\}$), with $4$ attached square flaps (carrying the $6$ internal bad facets on $\{25, 34\}$) and $4$ pendant chambers (two symmetric pairs under $(2\,4)(3\,5)$). Its Euler characteristic is $\chi = 20 - 28 + 10 - 1 = 1$. Its induced $14$-tile $\tau$-compatible graph has zero bad (conflicting) pairs and trivial $\mathbb{F}_2^6$ holonomy, so the relative column sign assignment is unique up to global $\mathbb{F}_2^6$ re-signing.

**Pseudo-positivity (codimension-2 null boundaries):** Checking all exposed disjoint-pair codimension-2 strata in $\mathcal{D}$ (normalized modulo global sign flip) reveals $8$ exposed null faces supported on $5$ distinct pole pairs — `(13,46)` ($\times 2$), `(15,26)` ($\times 2$), `(16,35)` ($\times 2$), `(26,37)` ($\times 1$), and `(46,57)` ($\times 1$) — on each of which $K(C)$ vanishes identically after merging the two pairs (directly matching the pseudo-positive geometry phenomenon discussed in arXiv:2512.25005v1, §5.3).

**Exposed facet counts per pole in $\mathcal{D}$:** `12`:2, `13`:3, `14`:2, `15`:3, `16`:8, `17`:2, `23`:8, `24`:4, `26`:10, `35`:2, `37`:5, `45`:8, `46`:10, `57`:5, `67`:12 (sum $= 84$; note exact $(2\,4)(3\,5)$ pairing `12`/`14`, `13`/`15`, `23`/`45`, `26`/`46`, `37`/`57`).

---

## 7. Verification Summary and Open Remainder

Running `bash verify.sh` (pure Python 3 stdlib, zero external solvers or task files):
- Checks `submission/chambers.json` from scratch (bulk $F(C)$ and all $15$ collinear residues, internal cancellations, no spurious exposed facets, single component).
- Rebuilds the $102$ super-chambers, $204$-vertex graph, $120$-dim KK matrix, $12$ $\mathrm{Aut}(F)$ symmetries, and verifies `C26`, `d26`, `b_full`, and every vertex-cut inequality over exact $\mathbb{Z}$.
- Verifies all exact integer Farkas branch-and-bound proof trees and writes deterministic `certificates/pc180_certificate.json`.
- Runs `verify_tamper.py` (`16/16` adversarial tamper cases rejected).

*Open remainder:* Full positive-geometry/recursive higher-codimension boundary stratification (beyond generic facets and the codim-2 audit above), other color channels and $n \ge 8$ irreducible diagrams, and assembly of the global finite-$N$ perturbative integrand in $\mathcal{N}=4$ super-Yang–Mills (arXiv:1512.08591, arXiv:2512.25005) remain open.

## References

1. A. Lisitsyn, U. Oktem, M. Sherman-Bennett, and J. Trnka, *Grassmannian Geometries for Non-Planar On-Shell Diagrams*, arXiv:2512.25005v1 [hep-th] (2025), https://arxiv.org/abs/2512.25005.
2. Z. Bern, E. Herrmann, S. Litsey, J. Stankowicz, and J. Trnka, *Evidence for a Nonplanar Amplituhedron*, JHEP 06 (2016) 098, arXiv:1512.08591 [hep-th], https://arxiv.org/abs/1512.08591.
3. N. Arkani-Hamed, J. L. Bourjaily, F. Cachazo, and J. Trnka, *On-Shell Structures of MHV Amplitudes Beyond the Planar Limit*, JHEP 06 (2015) 179, arXiv:1412.8475 [hep-th], https://arxiv.org/abs/1412.8475.
4. *Non-planar BCFW Grassmannian Geometries*, arXiv:2208.02262 [hep-th] (2022), https://arxiv.org/abs/2208.02262.
5. *Snowmass Theory Frontier Report*, arXiv:2211.05772 [hep-th] (2022), https://arxiv.org/abs/2211.05772.
6. Physics Commons issue #222 (`DTitovAI`, accepted 2026-12-04): https://github.com/OpenRSI-Foundation/physics-commons/issues/222.
7. Physics Commons issue `#1073` (opened 2026-12-15; cited by number because its issue page returns HTTP 404; intake/acceptance comments record `renasagiri/pc180-mhv-exact-min-20-chambers@d566a35972c7` as `Checker-accepted` on 2026-12-15; exact facet-connected minimum of 20 chambers with exhaustive integer exclusion through 19).
8. Physics Commons issue #3907 (`TianyuCodings`, open, `not-accepted`, review 2026-12-21; materials at `583d0c77c8be958693e7af36fb1dcd6b29f068c6` asserted uniqueness modulo $G_{768}$ referencing local scratch scripts absent from the repository): https://github.com/OpenRSI-Foundation/physics-commons/issues/3907.
