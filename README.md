# PC-180: Checkable Zero-Trust Proof of Uniqueness for the 20-Chamber Seven-Point Nonplanar MHV $G(2,7)$ Geometry (Independent Confirmation of $k^* = 20$)

Self-contained proof package and verified witness for Physics Commons problem [PC-180](https://openrsi.foundation/openrsi-physics/#commons/p/PC-180) (*An amplituhedron-like construction for nonplanar $\mathcal{N}=4$ super-Yang–Mills amplitudes*).

## Headline Result

For the fixed seven-point irreducible nonplanar MHV leading-singularity form $F(C)$ of Lisitsyn, Oktem, Sherman-Bennett, and Trnka ([arXiv:2512.25005v1](https://arxiv.org/abs/2512.25005), §5.4.2, Eqs. (99)–(100)):

1. **New contribution — Checkable global uniqueness at $k^* = 20$ up to $\mathrm{Aut}(F)$ and column signs (`15,415` zero-trust pure-integer Farkas leaves):** Over *all* $23{,}040$ real chambers of $G(2,7)(\mathbb{R})$ — including arbitrary non-good dihedral orders, cancelling pairs, and unrestricted multiplicities — there is a **unique** valid facet-connected $20$-chamber realization up to $\mathrm{Aut}(F)\times\mathbb{F}_2^6$ (order $768$):
   - Multiplicity $1$: **`785` pure-integer Farkas leaves** (`784` branches, `192` verified vertex cuts, `certificates/proof_20_m1_unique.json.gz`), stabilizer $\langle (2\,4)(3\,5)\rangle$ of order $2$, $6$ realizations mod $\mathbb{F}_2^6$, $384$ distinct $20$-chamber sets.
   - Multiplicity $\ge 2$: **`14,630` pure-integer Farkas leaves** across all `53` $\mathrm{Aut}(F)$ orbits (`14,577` branches, `certificates/proof_20_mult_orbits.json.gz`); the sole quotient hit `same2 rep=39` ($k = 19$) is certified strictly disconnected in $G(2,7)(\mathbb{R})$ by trivial $\mathbb{F}_2^6$ holonomy (`no_hol_k=19`).
   - *Relation to prior assertion in [#3907](https://github.com/OpenRSI-Foundation/physics-commons/issues/3907):* The materials of `#3907` (`TianyuCodings`, commit `583d0c77c8be958693e7af36fb1dcd6b29f068c6`, `open`, `not-accepted`) already asserted this uniqueness modulo $G_{768}$ in its `README.md`, referencing local scratch scripts (`prove_GLOBAL_min20_ALL_G27.py`, `classify_GLOBAL_min20_ALL_G27.py`, `finish_orb23_global_uniqueness_20.py`) that are absent from its repository — i.e., **without a verified or publicly checkable proof**. This package supplies the self-contained, zero-trust proof verified using only the Python 3 standard library.
2. **Independent confirmation of the exact global minimum $k^* = 20$ and $\le 19$ exclusion (`5,834` zero-trust pure-integer Farkas leaves):** Accepted Physics Commons issue **`#1073`** (opened 2026-12-15; cited by number because the issue page returns HTTP 404; intake comments record `renasagiri/pc180-mhv-exact-min-20-chambers@d566a35972c7` as `Checker-accepted` on 2026-12-15) already established the exact facet-connected minimum of `20` chambers with an exhaustive integer exclusion through `19`. Accordingly, our minimum ($k^* = 20$) and exclusion of $\le 19$ — certified by **`5,834` pure-integer Farkas branch-and-bound leaves** (`169` for multiplicity $1$ in `proof_19_m1.json.gz` + `5,665` across all `53` $\mathrm{Aut}(F)$ orbits of multiplicity $\ge 2$ in `proof_19_mult_orbits.json.gz`) — are presented strictly as an **independent confirmation**, *not* as a new result or record improvement. Combined total across all four proof trees: `15,415 + 5,834 = 21,249` zero-trust pure-integer Farkas leaves.
3. **Verified facet-connected realization (`submission/chambers.json`):** `20` oriented real $G(2,7)(\mathbb{R})$ chambers in `1` facet-connected component (`28` internal facets: `22` physical + `6` cancelling non-pole facets on `{25, 34}`; `84` exposed facets on precisely the `15` poles $\mathcal{D}$; exact bulk form and all `15` collinear residue identities verified). Official checker verdict:
   ```json
   {"valid": true, "level": "A", "milestone": "L3", "score": 1, "objective": 1, "improves_record": true, "message": "Exact form and fifteen collinear factors verified", "facet_connected_components": 1, "chambers": 20}
   ```
   *(The checker's `"improves_record": true` flag compares only the binary connectivity objective `1` against the published record `0`, not against accepted issues `#222` or `#1073`.)*
4. **Geometry & comparison:**

   | Work | Chambers | Components | Internal (good / bad) | Exposed | Min. $\le 19$ excluded? | Checkable uniqueness proof? |
   | :--- | ---: | ---: | ---: | ---: | :--- | :--- |
   | Published Eq. (101) (arXiv:2512.25005v1) | 24 | 9 | 18 (0 / 18) | 132 | No | No |
   | Accepted [#222](https://github.com/OpenRSI-Foundation/physics-commons/issues/222) | 24 | 1 | 30 | 108 | No | No |
   | Accepted `#1073` *(opened 2026-12-15)* | 20 | 1 | — | — | **Yes** *(prior result)* | Not reported |
   | [#3907](https://github.com/OpenRSI-Foundation/physics-commons/issues/3907) *(`not-accepted`)* | 20 | 1 | — | 84 | Asserted *(unverified)* | Asserted *(no verified proof)* |
   | **This work (`submission/chambers.json`)** | 20 | 1 | 28 (22 / 6) | 84 | **Independent confirmation** (`5,834` leaves) | **Yes — new contribution** (`15,415` leaves) |

   The canonical witness's dual CW complex consists of `1` solid $3$-cube, `4` square flaps, and `4` pendant leaves ($\chi = 1$). All `20` chamber Parke–Taylor functions are linearly independent over $\mathbb{Q}$ (exact pivot minor $\det = -1$).

## Repository Layout

- `submission/chambers.json` — Canonical `20`-chamber realization (`12/140` minus signs, fixed by $(2\,4)(3\,5)$).
- `verify_all.py` — Standalone **pure Python 3 stdlib** verifier (zero third-party deps, zero floating point, zero external solvers). Checks `submission/chambers.json`, rebuilds the $102$ super-chamber / $204$-vertex model, checks all exact integer Farkas proof trees, audits topology/rank/codim-2 null faces/Eq. (101), and emits deterministic `certificates/pc180_certificate.json`.
- `verify_tamper.py` — `16`-case adversarial tamper test suite.
- `verify.sh` — Runs `verify_all.py` and `verify_tamper.py` with `PYTHONDONTWRITEBYTECODE=1 python3 -B`.
- `certificates/proof_20_m1_unique.json.gz` — **New uniqueness proof (`m1`):** uniqueness of Orbit 0 among `m1` at $|S| = 20$ (`785` leaves).
- `certificates/proof_20_mult_orbits.json.gz` — **New uniqueness proof (`mult >= 2`):** all `53` `mult >= 2` orbits at $|S| = 20$ (`14,630` leaves; sole quotient hit `same2 rep=39` certified disconnected by `no_hol_k=19`).
- `certificates/proof_19_m1.json.gz` — **Independent minimality confirmation (`m1`):** $|S| \le 19$ infeasible (`169` leaves).
- `certificates/proof_19_mult_orbits.json.gz` — **Independent minimality confirmation (`mult >= 2`):** all `53` `mult >= 2` orbits, $|S| \le 19$ infeasible (`5,665` leaves).
- `certificates/pc180_certificate.json` — Deterministic verification summary certificate.
- `src/generate_proofs.py` — HiGHS/SciPy generator module reproducing the exact Farkas proof trees.
- `proof.md` — Complete mathematical writeup and literature comparison.
- `log.md` — Condensed research and verification log.
- `trace/events.jsonl` — Redacted execution trajectory (`pc-trace/1`-style JSONL).
- `check_output.txt` — Exact checker verdict JSON line.

No task or checker files from the benchmark package are included in this repository.

## Reproducing Verification

```bash
bash verify.sh
```

Requires only Python 3.9+ standard library (`math.lcm`, `math.prod`, `fractions`, `gzip`, `json`, `hashlib`).

## License

Code: Apache-2.0. Text, proofs, tables, and data: CC BY 4.0. Copyright 2026 Xiao Huang.
