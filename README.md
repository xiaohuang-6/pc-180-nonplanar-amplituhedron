# PC-180: Exact Global Minimum ($k^* = 20$), Uniqueness, and Zero-Trust Farkas Certification for the Seven-Point Nonplanar MHV Chamber Geometry

Self-contained solution and exact proof package for Physics Commons problem [PC-180](https://openrsi.foundation/openrsi-physics/#commons/p/PC-180) (*An amplituhedron-like construction for nonplanar $\mathcal{N}=4$ super-Yang–Mills amplitudes*).

## Headline Result

For the fixed seven-point irreducible nonplanar MHV leading-singularity form $F(C)$ of Lisitsyn, Oktem, Sherman-Bennett, and Trnka ([arXiv:2512.25005v1](https://arxiv.org/abs/2512.25005), §5.4.2, Eqs. (99)–(100)):

1. **Verified facet-connected realization (`submission/chambers.json`):** `20` oriented real $G(2,7)(\mathbb{R})$ chambers in `1` facet-connected component (`28` internal facets: `22` physical + `6` cancelling non-pole facets on `{25, 34}`; `84` exposed facets on precisely the `15` poles $\mathcal{D}$; exact bulk form and all `15` collinear residue identities verified). Official checker verdict:
   ```json
   {"valid": true, "level": "A", "milestone": "L3", "score": 1, "objective": 1, "improves_record": true, "message": "Exact form and fifteen collinear factors verified", "facet_connected_components": 1, "chambers": 20}
   ```
2. **Exact global minimality ($k^* = 20$, zero solver trust):** Over *all* $23{,}040$ real chambers — including arbitrary non-good dihedral orders, cancelling pairs, and unrestricted multiplicities — no valid facet-connected realization has $\le 19$ chambers. Certified by **`5,834` pure-integer Farkas branch-and-bound leaves** (`169` for multiplicity $1$ + `5,665` across all `53` $\mathrm{Aut}(F)$ orbits of multiplicity $\ge 2$).
3. **Exact global uniqueness at $k^* = 20$ (zero solver trust):** Up to $\mathrm{Aut}(F)\times\mathbb{F}_2^6$ (order $768$), there is a **unique** valid facet-connected $20$-chamber realization across *all* $23{,}040$ real chambers — both for multiplicity $1$ (`785` pure-integer Farkas leaves, stabilizer $\langle (2\,4)(3\,5)\rangle$ of order $2$, $6$ realizations mod $\mathbb{F}_2^6$, $384$ distinct $20$-chamber sets) and for multiplicity $\ge 2$ (`14,630` pure-integer Farkas leaves across all `53` $\mathrm{Aut}(F)$ orbits; sole quotient hit `same2 rep=39` proved strictly disconnected in $G(2,7)(\mathbb{R})$ by trivial $\mathbb{F}_2^6$ holonomy). Grand total: **`21,249` zero-trust pure-integer Farkas leaves**.
4. **Geometry & comparison:** Reduces chamber count from `24` (published Eq. (101): `9` components, `132` exposed facets; accepted [#222](https://github.com/OpenRSI-Foundation/physics-commons/issues/222): `1` component, `108` exposed facets) to the exact global minimum **`20`** (`1` component, `84` exposed facets). Its dual CW complex consists of `1` solid $3$-cube, `4` square flaps, and `4` pendant leaves ($\chi = 1$). All `20` chamber Parke–Taylor functions are linearly independent over $\mathbb{Q}$ (exact pivot minor $\det = \pm 1$). Directly supplies the exact exclusion/uniqueness proof requested in [#3907](https://github.com/OpenRSI-Foundation/physics-commons/issues/3907).

## Repository Layout

- `submission/chambers.json` — Minimal canonical `20`-chamber realization (`12/140` minus signs, fixed by $(2\,4)(3\,5)$).
- `verify_all.py` — Standalone **pure Python 3 stdlib** verifier (zero third-party deps, zero floating point, zero external solvers). Checks `submission/chambers.json`, rebuilds the $102$ super-chamber / $204$-vertex model, checks all exact integer Farkas proof trees, audits topology/rank/codim-2 null faces/Eq. (101), and emits deterministic `certificates/pc180_certificate.json`.
- `verify_tamper.py` — `16`-case adversarial tamper test suite.
- `verify.sh` — Runs `verify_all.py` and `verify_tamper.py` with `PYTHONDONTWRITEBYTECODE=1 python3 -B`.
- `certificates/proof_19_m1.json.gz` — Exact Farkas proof: `m1`, $|S| \le 19$ infeasible (`169` leaves).
- `certificates/proof_19_mult_orbits.json.gz` — Exact Farkas proof: all `53` `mult >= 2` orbits, $|S| \le 19$ infeasible (`5,665` leaves).
- `certificates/proof_20_m1_unique.json.gz` — Exact Farkas proof: uniqueness of Orbit 0 among `m1` at $|S| = 20$ (`785` leaves).
- `certificates/proof_20_mult_orbits.json.gz` — Exact Farkas proof: all `53` `mult >= 2` orbits at $|S| = 20$ (`14,630` leaves; sole quotient hit `same2 rep=39` certified disconnected by `no_hol_k=19`).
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
