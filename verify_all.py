#!/usr/bin/env python3
"""Standalone pure-Python-stdlib verifier for PC-180.

Independently verifies (zero third-party libraries, zero floating point,
zero external solvers):
  1. submission/chambers.json: schema, distinctness, internal facet
     cancellation, absence of spurious exposed facets, single facet-connected
     component, exact bulk rational identity for F(C), and all 15 exact
     collinear residue identities (arXiv:2512.25005v1, Sec. 5.4.2, Eqs. 99-100).
  2. Exact atomic decomposition of all 23,040 real G(2,7)(R) chambers into
     102 forbidden-edge super-chambers (trivial F_2^6 holonomy, all tau-orientable,
     zero good self-loops, unique (tau, mask) on all 423 quotient edges) and the
     204-vertex tau-compatible quotient graph.
  3. Exact integer Kleiss-Kuijf 120-dim expansion, exact 6-term isolated good
     identity for F(C), exact rational left-inverse certifying the 26x102 reduced
     system (C26, d26), and exact combinatorial verification of all 12 Aut(F)
     symmetries.
  4. Exact pure-integer Farkas branch-and-bound proof verification:
       - certificates/proof_19_m1.json.gz (mult = 1, w <= 19 infeasible)
       - certificates/proof_19_mult_orbits.json.gz (all 53 mult >= 2 orbits, w <= 19 infeasible)
       - certificates/proof_20_m1_unique.json.gz (uniqueness of Orbit 0 at w = 20, mult = 1)
       - certificates/proof_20_mult_orbits.json.gz (optional/included when present: all 53 mult >= 2 orbits at w = 20)
  5. Exact geometric, topological, linear-independence (Q-rank 20/20, minor det +-1),
     codimension-2 null boundary, and published Eq. (101) comparison audit.
  6. Writes deterministic certificates/pc180_certificate.json.
"""

from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
import gzip
import hashlib
from itertools import combinations, permutations, product
import json
import math
from math import prod
import os
from pathlib import Path
import stat
import sys

ROOT = Path(__file__).resolve().parent
LABELS = tuple(range(1, 8))
PAIRS = tuple(combinations(LABELS, 2))
BIT = {p: 1 << i for i, p in enumerate(PAIRS)}
ALL_BITS = (1 << len(PAIRS)) - 1
MAX_CHAMBERS = 23040
REF = (
    (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7),
    (2, 3), (2, 4), (2, 6), (3, 5), (3, 7),
    (4, 5), (4, 6), (5, 7), (6, 7),
)
REF_SET = frozenset(REF)
BAD_SET = frozenset(PAIRS) - REF_SET
LEFT = ((1, 4), (1, 7), (2, 6), (3, 5))
RIGHT = ((1, 5), (1, 6), (2, 4), (3, 7))

# Published S_7^(T) from Lisitsyn, Oktem, Sherman-Bennett, Trnka, arXiv:2512.25005v1 Sec. 5.4.2
PUBLISHED_24 = (
    (1, 2, 3, 4, 5, 6, 7), (1, 2, 3, 4, 6, 5, 7), (1, 2, 4, 3, 5, 6, 7),
    (1, 2, 4, 3, 6, 5, 7), (1, 2, 4, 6, 3, 5, 7),
    (1, 6, 2, 4, 7, 3, 5), (1, 6, 2, 7, 4, 3, 5), (1, 6, 2, 7, 3, 4, 5),
    (1, 6, 7, 2, 4, 3, 5), (1, 6, 7, 2, 3, 4, 5),
    (1, 4, 5, 6, 2, 7, 3), (1, 4, 5, 6, 7, 2, 3), (1, 4, 6, 5, 2, 7, 3),
    (1, 4, 6, 5, 7, 2, 3), (1, 4, 6, 2, 5, 7, 3),
    (1, 2, 4, 5, 6, 7, 3), (1, 2, 4, 6, 5, 7, 3),
    (1, 4, 6, 2, 7, 3, 5), (1, 4, 6, 7, 2, 3, 5),
    (1, 6, 2, 3, 4, 5, 7), (1, 6, 2, 4, 3, 5, 7),
    (1, 4, 6, 2, 3, 5, 7), (1, 2, 4, 6, 7, 3, 5), (1, 6, 2, 4, 5, 7, 3),
)


# ---------------------------------------------------------------------------
# Strict JSON parsing and chamber/form verification
# ---------------------------------------------------------------------------

def _no_dup(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError("duplicate JSON key")
        obj[k] = v
    return obj


def _lim_int(lit):
    if len(lit) > 24:
        raise ValueError("JSON integer too long")
    return int(lit)


def _lim_dec(lit):
    if len(lit) > 48:
        raise ValueError("JSON number too long")
    v = Decimal(lit)
    if not v.is_finite() or abs(v.adjusted()) > 100:
        raise ValueError("JSON number outside finite range")
    return v


def _no_const(_lit):
    raise ValueError("nonfinite JSON number")


def read_strict_json(path: Path, limit: int = 1_000_000):
    raw = path.read_bytes()
    if len(raw) > limit:
        raise ValueError(f"{path.name} exceeds byte limit")
    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=_no_dup,
        parse_int=_lim_int,
        parse_float=_lim_dec,
        parse_constant=_no_const,
    )


def norm_signs(bits: int) -> int:
    return bits ^ ALL_BITS if bits & 1 else bits


def chamber_key(signed_order) -> int:
    pos = {abs(x): i for i, x in enumerate(signed_order)}
    neg = {abs(x) for x in signed_order if x < 0}
    bits = 0
    for i, j in PAIRS:
        if (pos[i] > pos[j]) ^ (i in neg) ^ (j in neg):
            bits |= BIT[i, j]
    return norm_signs(bits)


def cyclic_pairs(order):
    return tuple(zip(order, order[1:] + order[:1]))


def denom_sign(oriented_pairs):
    sgn = -1 if sum(a > b for a, b in oriented_pairs) % 2 else 1
    fac = tuple(sorted((min(a, b), max(a, b)) for a, b in oriented_pairs))
    return fac, sgn


def degrees(factors):
    return Counter(x for p in factors for x in p)


def collapsed(pairs, low, high):
    return tuple(tuple(low if x == high else x for x in p) for p in pairs)


def check_rational_identity(labels, terms_counter, reference, left, right, loc):
    target, tsgn = denom_sign(reference)
    tpow = Counter(target)
    common = tpow.copy()
    terms = [(fac, w) for fac, w in terms_counter.items() if w]
    for fac, _ in terms:
        common |= Counter(fac)
    deg = Counter()
    for fac, _ in terms:
        deg |= degrees((common - Counter(fac)).elements())
    deg |= degrees((common - tpow).elements()) + (degrees(left + left) | degrees(right + right))
    grid = [[0], [1]]
    start = 2
    for lab in labels[2:]:
        stop = start + deg[lab] + 1
        grid.append(range(start, stop))
        start = stop
    nz = False
    for vals in product(*grid):
        t = dict(zip(labels, vals))
        minors = {p: t[p[1]] - t[p[0]] for p in common}
        mult = prod(minors[p] ** pw for p, pw in common.items())
        num = (prod(t[b] - t[a] for a, b in left) - prod(t[b] - t[a] for a, b in right)) ** 2
        exp = tsgn * num * (mult // prod(minors[p] for p in target))
        act = sum(w * (mult // prod(minors[p] for p in fac)) for fac, w in terms)
        if act != exp:
            raise ValueError(f"exact rational identity failed on {loc}")
        nz |= exp != 0
    if not nz:
        raise ValueError(f"reference vanishes on {loc}")


def parse_chambers_file(path: Path):
    data = read_strict_json(path, 1_000_000)
    if type(data) is not dict or set(data) != {"chambers"}:
        raise ValueError("expected only the chambers key")
    rows = data["chambers"]
    if type(rows) is not list or not (1 <= len(rows) <= MAX_CHAMBERS):
        raise ValueError(f"expected between 1 and {MAX_CHAMBERS} chambers")
    chambers = {}
    for row in rows:
        if type(row) is not list or len(row) != 7 or any(type(x) is not int for x in row):
            raise ValueError("each chamber must be a list of seven signed integers")
        if {abs(x) for x in row} != set(LABELS):
            raise ValueError("a chamber must use each absolute label 1 to 7 once")
        ck = chamber_key(row)
        if ck in chambers:
            raise ValueError("duplicate real chamber")
        chambers[ck] = tuple(abs(x) for x in row)
    return rows, chambers


def verify_chamber_union(chambers):
    facets = {}
    for ck, order in chambers.items():
        sides = {}
        for j, k in cyclic_pairs(order):
            low, high = (j, k) if j < k else (k, j)
            cut = (low, high)
            red = tuple(x for x in order if x != high)
            fac, sgn = denom_sign(cyclic_pairs(red))
            sides[cut] = (fac, sgn if j < k else -sgn)
        facets[ck] = sides

    exposed = {p: Counter() for p in REF}
    graph = {ck: [] for ck in chambers}
    int_good = 0
    int_bad = Counter()
    for ck, sides in facets.items():
        for cut, (fac, sgn) in sides.items():
            nb = norm_signs(ck ^ BIT[cut])
            if nb in facets:
                if facets[nb].get(cut) != (fac, -sgn):
                    raise ValueError(f"internal facet cancellation failed on {cut}")
                graph[ck].append(nb)
                if cut in BAD_SET:
                    int_bad[cut] += 1
                else:
                    int_good += 1
            else:
                if cut not in exposed:
                    raise ValueError(f"spurious exposed facet on {cut}")
                exposed[cut][fac] += sgn

    # Connected components
    unseen = set(graph)
    comps = []
    while unseen:
        st = [unseen.pop()]
        cc = [st[0]]
        while st:
            u = st.pop()
            for v in graph[u]:
                if v in unseen:
                    unseen.remove(v)
                    st.append(v)
                    cc.append(v)
        comps.append(len(cc))
    comps.sort(reverse=True)

    # Bulk identity
    whole = Counter()
    for order in chambers.values():
        fac, sgn = denom_sign(cyclic_pairs(order))
        whole[fac] += sgn
    check_rational_identity(LABELS, whole, REF, LEFT, RIGHT, "G(2,7)")

    # All 15 collinear residue identities
    for low, high in REF:
        uncol = tuple(p for p in REF if p != (low, high))
        labs = tuple(x for x in LABELS if x != high)
        check_rational_identity(
            labs,
            exposed[(low, high)],
            collapsed(uncol, low, high),
            collapsed(LEFT, low, high),
            collapsed(RIGHT, low, high),
            f"collinear factor {(low, high)}",
        )

    exp_counts = {f"{p[0]}{p[1]}": sum(abs(v) for v in exposed[p].values()) for p in REF}
    # Count raw geometric exposed facets (not algebraic cancellation)
    raw_exp = Counter()
    for ck, sides in facets.items():
        for cut in sides:
            if norm_signs(ck ^ BIT[cut]) not in facets:
                raw_exp[cut] += 1

    return {
        "chambers": len(chambers),
        "components": comps,
        "facet_connected_components": len(comps),
        "internal_facets": (int_good + sum(int_bad.values())) // 2,
        "internal_good_facets": int_good // 2,
        "internal_bad_facets": {f"{p[0]}{p[1]}": c // 2 for p, c in sorted(int_bad.items())},
        "exposed_facets": sum(raw_exp.values()),
        "exposed_per_pole": {f"{p[0]}{p[1]}": raw_exp[p] for p in REF},
        "degree_distribution": {str(d): c for d, c in sorted(Counter(len(v) for v in graph.values()).items())},
        "graph": graph,
    }


# ---------------------------------------------------------------------------
# Atomic decomposition, KK reduction, and Aut(F)
# ---------------------------------------------------------------------------

def canon_dih(o):
    i1 = o.index(1)
    r = o[i1:] + o[:i1]
    if r[1] > r[-1]:
        return (1,) + tuple(reversed(r[1:])), -1
    return r, 1


def shuffles(a, b):
    if not a:
        return [b]
    if not b:
        return [a]
    return [(a[0],) + s for s in shuffles(a[1:], b)] + [(b[0],) + s for s in shuffles(a, b[1:])]


def build_atomic_model():
    dih = [(1,) + p for p in permutations(range(2, 8)) if p[0] < p[-1]]
    assert len(dih) == 360
    dih_idx = {o: i for i, o in enumerate(dih)}

    all_adj = defaultdict(list)
    bad_adj = defaultdict(list)
    for i, o in enumerate(dih):
        for a in range(7):
            b = (a + 1) % 7
            sw = list(o)
            sw[a], sw[b] = sw[b], sw[a]
            cut = tuple(sorted((o[a], o[b])))
            co, rev = canon_dih(tuple(sw))
            j = dih_idx[co]
            low, high = cut
            red1 = tuple(x for x in o if x != high)
            f1, s1 = denom_sign(cyclic_pairs(red1))
            sgn1 = s1 if o[a] < o[b] else -s1
            red2 = tuple(x for x in co if x != high)
            f2, s2 = denom_sign(cyclic_pairs(red2))
            for u, v in cyclic_pairs(co):
                if tuple(sorted((u, v))) == cut:
                    sgn2 = s2 if u < v else -s2
                    break
            assert f1 == f2
            tau = -1 if sgn2 == sgn1 else 1
            fm = 0
            if a == 0:
                fm |= 1 << (o[1] - 2)
            elif b == 0:
                fm |= 1 << (o[6] - 2)
            if rev == -1:
                fm ^= 0b111111
            all_adj[i].append((j, cut, tau, fm))
            if cut not in REF_SET:
                bad_adj[i].append((j, cut, tau, fm))

    # Verify real-chamber correspondence on all 360*64 = 23040 chambers (one sample per component check)
    unseen = set(range(360))
    comps = []
    dih_rel = {}
    while unseen:
        root = min(unseen)
        unseen.remove(root)
        st = [(root, 1, 0)]
        cmap = {root: (1, 0)}
        while st:
            u, s, m = st.pop()
            for v, cut, tau, fm in bad_adj[u]:
                ns, nm = s * tau, m ^ fm
                if v not in cmap:
                    cmap[v] = (ns, nm)
                    unseen.remove(v)
                    st.append((v, ns, nm))
                else:
                    if cmap[v] != (ns, nm):
                        raise AssertionError("non-orientable or nontrivial bad-edge holonomy")
        cid = len(comps)
        for u, (s, m) in cmap.items():
            dih_rel[u] = (cid, s, m)
        comps.append((cid, len(cmap), cmap))
    assert len(comps) == 102 and sum(sz for _, sz, _ in comps) == 360

    # Zero good self-loops, unique (rt, rm) on all 423 quotient edges
    pair_info = {}
    adj_sets = defaultdict(set)
    rm204 = {}
    for u in range(360):
        c1, s1, m1 = dih_rel[u]
        for v, cut, tau, fm in all_adj[u]:
            if cut not in REF_SET:
                continue
            c2, s2, m2 = dih_rel[v]
            if c1 == c2:
                raise AssertionError("unexpected good self-loop")
            rt = s1 * s2 * tau
            rm = m1 ^ m2 ^ fm
            if c1 < c2:
                key = (c1, c2)
                if key in pair_info:
                    if pair_info[key] != (rt, rm):
                        raise AssertionError("conflicting (rt, rm) on quotient edge")
                else:
                    pair_info[key] = (rt, rm)
            for sa in (1, -1):
                sb = sa * rt
                na = 2 * c1 + (0 if sa == 1 else 1)
                nb = 2 * c2 + (0 if sb == 1 else 1)
                adj_sets[na].add(nb)
                adj_sets[nb].add(na)
                rm204[(na, nb)] = rm
                rm204[(nb, na)] = rm
    assert len(pair_info) == 423
    adj = [sorted(adj_sets[u]) for u in range(204)]
    assert sum(len(x) for x in adj) == 1692

    # 120-dim KK expansion of all 102 super-chambers
    kk_basis = [(1, 2) + p for p in permutations(range(3, 8))]
    kk_idx = {o: i for i, o in enumerate(kk_basis)}
    A_full = [[0] * 102 for _ in range(120)]
    for cid, sz, cmap in comps:
        for du, (s, _) in cmap.items():
            o = dih[du]
            i2 = o.index(2)
            al, be = o[1:i2], o[i2 + 1:]
            ks = -1 if len(al) % 2 else 1
            for sh in shuffles(al[::-1], be):
                A_full[kk_idx[(1, 2) + sh]][cid] += s * ks

    # Exact combinatorial + 3^6-point tensor-grid proof of Aut(F) (order 12)
    # on K^2, D, 204-graph, and weights (zero SymPy, zero random points!).
    # Note: K(C) is translation-invariant, homogeneous of degree 4, and has degree <= 2
    # in each variable t_2..t_7 (setting t_1 = 0). Hence agreement on {0,1,2}^6 (729 pts)
    # proves K(p(C)) == +-K(C) identically in Z[t_1..t_7]!
    def eval_K(t_vals, perm=None):
        def tv(i):
            return t_vals[perm[i - 1]] if perm is not None else t_vals[i]
        return prod(tv(b) - tv(a) for a, b in LEFT) - prod(tv(b) - tv(a) for a, b in RIGHT)

    k_grid = [(0,) + g for g in product((0, 1, 2), repeat=6)]
    k_base = [eval_K((0,) + pt) for pt in k_grid]
    auts = [
        p for p in permutations(range(1, 8))
        if {(min(p[a - 1], p[b - 1]), max(p[a - 1], p[b - 1])) for a, b in REF_SET} == REF_SET
    ]
    assert len(auts) == 12
    aut_maps = []
    for p in auts:
        assert p[0] == 1
        k_perm = [eval_K((0,) + pt, p) for pt in k_grid]
        if k_perm != k_base and k_perm != [-x for x in k_base]:
            raise AssertionError(f"Aut(D) element failed exact K^2 invariance: {p}")
        inv = sum(1 for a, b in REF if p[a - 1] > p[b - 1])
        fsgn = -1 if inv % 2 else 1
        nmap = [0] * 204
        for cid, sz, cmap in comps:
            du0, (rs0, _) = next(iter(cmap.items()))
            o = dih[du0]
            po = tuple(p[x - 1] for x in o)
            co, rev_s = canon_dih(po)
            c1, rs1, _ = dih_rel[dih_idx[co]]
            for sa in (1, -1):
                u = 2 * cid + (0 if sa == 1 else 1)
                sn = fsgn * sa * rs0 * rev_s * rs1
                nmap[u] = 2 * c1 + (0 if sn == 1 else 1)
        assert len(set(nmap)) == 204
        for u in range(204):
            assert comps[u // 2][1] == comps[nmap[u] // 2][1]
            assert {nmap[v] for v in adj[u]} == adj_sets[nmap[u]]
        aut_maps.append(nmap)

    return dih, dih_idx, dih_rel, comps, pair_info, adj, adj_sets, rm204, A_full, auts, aut_maps


# ---------------------------------------------------------------------------
# Exact pure-integer Farkas B&B proof verification
# ---------------------------------------------------------------------------

def load_gz_json(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def check_b_and_C26(P, comps, pair_info, A_full, dih):
    C26 = P["C26"]
    d26 = P["d26"]
    b_full = P["b_full"]
    row_comb = P["row_comb"]
    iso_signs = P["iso_signs"]

    iso = [cid for cid, sz, _ in comps if sz == 1 and not any(
        (min(cid, o), max(cid, o)) in pair_info for o, osz, _ in comps if osz == 1 and o != cid
    )]
    if len(iso) != 6 or sorted(c for c, _ in iso_signs) != sorted(iso):
        raise ValueError("invalid iso_signs set")
    for i120 in range(120):
        if b_full[i120] != sum(s * A_full[i120][c] for c, s in iso_signs):
            raise ValueError(f"b_full mismatch at row {i120}")

    # Exact rational polynomial identity check of the 6-term isolated good sum against F(C)
    terms = Counter()
    for c, s in iso_signs:
        if s not in (1, -1):
            raise ValueError("iso sign must be +-1")
        du = next(iter(comps[c][2]))
        fac, ds = denom_sign(cyclic_pairs(dih[du]))
        terms[fac] += s * ds
    check_rational_identity(LABELS, terms, REF, LEFT, RIGHT, "6-term isolated good basis for F(C)")

    if len(C26) != 26 or len(d26) != 26 or len(row_comb) != 26:
        raise ValueError("expected 26-row reduced system")
    for r in range(26):
        lcm = 1
        for i120, num, den in row_comb[r]:
            if type(i120) is not int or not (0 <= i120 < 120):
                raise ValueError("invalid row index in row_comb")
            if type(num) is not int or type(den) is not int or den <= 0:
                raise ValueError("invalid rational weight in row_comb")
            lcm = math.lcm(lcm, den)
        for col in range(102):
            lhs = sum(A_full[i120][col] * num * (lcm // den) for i120, num, den in row_comb[r])
            if lhs != C26[r][col] * lcm:
                raise ValueError(f"C26 mismatch at ({r},{col})")
        lhs_b = sum(b_full[i120] * num * (lcm // den) for i120, num, den in row_comb[r])
        if lhs_b != d26[r] * lcm:
            raise ValueError(f"d26 mismatch at row {r}")
    return C26, d26


def check_cuts(cuts, adj):
    for mc, mb, mu, mv in cuts:
        cset = set(mc)
        if not mc or len(cset) != len(mc):
            raise ValueError("invalid cut component")
        if (mu in cset) == (mv in cset):
            raise ValueError("cut endpoints must lie on opposite sides of component")
        true_bnd = sorted({t for u in mc for t in adj[u] if t not in cset})
        if sorted(mb) != true_bnd:
            raise ValueError("invalid vertex boundary in cut")


def build_ineq_system(max_k, kind, C26, d26, comps, adj, cuts, fix=None, excl_sets=None, U_cap=2):
    V, N = 204, 102
    sizes = [sz for _, sz, _ in comps]
    s204 = [1 if u % 2 == 0 else -1 for u in range(V)]
    w204 = [sizes[u // 2] for u in range(V)]
    if kind == "m1":
        nvars = V
        iy = iz = 0
        lo = [0] * V
        hi = [1] * V
    else:
        nvars = 2 * V
        iy, iz = 0, V
        lo = [0] * nvars
        hi = [(max_k // w204[u] if kind == "ge3" else min(U_cap, max_k // w204[u])) for u in range(V)] + [1] * V
    if fix:
        for v, l, h in fix:
            lo[v] = max(lo[v], l)
            hi[v] = min(hi[v], h)
            if lo[v] > hi[v]:
                raise ValueError("empty variable bound interval")
    A_rows = []
    b_vec = []

    def add(ents, rhs):
        A_rows.append(ents)
        b_vec.append(int(rhs))

    for r in range(26):
        pe = [(iy + u, s204[u] * C26[r][u // 2]) for u in range(V) if C26[r][u // 2] != 0]
        ne = [(iy + u, -s204[u] * C26[r][u // 2]) for u in range(V) if C26[r][u // 2] != 0]
        add(pe, d26[r])
        add(ne, -d26[r])
    if kind == "m1":
        for k in range(N):
            add([(2 * k, 1), (2 * k + 1, 1)], 1)
    else:
        for u in range(V):
            add([(iz + u, 1), (iy + u, -1)], 0)
            add([(iy + u, 1), (iz + u, -hi[iy + u])], 0)
        if kind == "same2":
            for k in range(N):
                add([(iz + 2 * k, 1), (iz + 2 * k + 1, 1)], 1)
    add([(iy + u, w204[u]) for u in range(V)], max_k)
    add([(iy + u, -w204[u]) for u in range(V)], -6)
    for u in range(V):
        add([(iz + u, 1)] + [(iz + v, -1) for v in adj[u]], 0)
    for mc, mb, mu, mv in cuts:
        add([(iz + mu, 1), (iz + mv, 1)] + [(iz + b, -1) for b in mb], 1)
    if excl_sets:
        for es in excl_sets:
            s = set(es)
            add([(iz + u, 1 if u in s else -1) for u in range(V)], len(s) - 1)
    return nvars, A_rows, b_vec, lo, hi


def verify_farkas_tree(nvars, A_rows, b_vec, lo_init, hi_init, tree):
    branches = 0
    leaves = 0
    stack = [(lo_init[:], hi_init[:], tree)]
    while stack:
        lo, hi, node = stack.pop()
        t = node.get("t")
        if t == "F":
            leaves += 1
            dual = node["d"]
            if type(dual) is not list or not dual:
                raise ValueError("empty or malformed Farkas dual")
            g = {}
            rhs = 0
            for r, lam in dual:
                if type(r) is not int or not (0 <= r < len(A_rows)):
                    raise ValueError("invalid row index in Farkas dual")
                if type(lam) is not int or lam <= 0:
                    raise ValueError("Farkas multiplier must be a positive integer")
                for col, val in A_rows[r]:
                    g[col] = g.get(col, 0) + lam * val
                rhs += lam * b_vec[r]
            lhs_min = 0
            for col, gc in g.items():
                lhs_min += gc * (lo[col] if gc > 0 else hi[col])
            if not (lhs_min > rhs):
                raise ValueError(f"invalid Farkas leaf: lhs_min={lhs_min} <= rhs={rhs}")
        elif t == "B":
            branches += 1
            v, k = node["v"], node["k"]
            if type(v) is not int or not (0 <= v < nvars):
                raise ValueError("invalid branch variable")
            if type(k) is not int or not (lo[v] <= k < hi[v]):
                raise ValueError("invalid branch threshold")
            lo_l, hi_l = lo[:], hi[:]
            hi_l[v] = k
            lo_r, hi_r = lo[:], hi[:]
            lo_r[v] = k + 1
            stack.append((lo_r, hi_r, node["r"]))
            stack.append((lo_l, hi_l, node["l"]))
        else:
            raise ValueError(f"unknown proof tree node type: {t}")
    return branches, leaves


def verify_cut_vertex_disconnect(active, adj, adj_sets, rm204, w204):
    """Exact proof that a repeated tile cannot lift to a connected real union."""
    nodes = [u for u, _ in active]
    nset = set(nodes)
    for k_rep in {u // 2 for u, m in active if m > 1} | {u // 2 for u, _ in active if (u ^ 1) in nset}:
        rem = [u for u in nodes if u // 2 != k_rep]
        un = set(rem)
        can_join = False
        while un:
            r = un.pop()
            st = [r]
            cc = [r]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y in un:
                        un.remove(y)
                        st.append(y)
                        cc.append(y)
            mk = {cc[0]: 0}
            q = [cc[0]]
            hols = []
            while q:
                x = q.pop(0)
                for y in adj[x]:
                    if y in cc:
                        w = mk[x] ^ rm204[(x, y)]
                        if y not in mk:
                            mk[y] = w
                            q.append(y)
                        elif mk[y] != w:
                            hols.append(mk[y] ^ w)
            if hols:
                can_join = True
                break
            implied = set()
            for x in cc:
                for ku in (2 * k_rep, 2 * k_rep + 1):
                    if ku in nset and ku in adj_sets[x]:
                        implied.add((ku, mk[x] ^ rm204[(x, ku)]))
            if len(implied) >= 2:
                can_join = True
                break
        if not can_join:
            return True, f"no_hol_k={k_rep}"
    return False, "liftable_or_unclear"


def verify_single_proof(P, comps, pair_info, adj, A_full, dih):
    if P["allow_mult"]:
        raise ValueError("expected m1 proof object")
    C26, d26 = check_b_and_C26(P, comps, pair_info, A_full, dih)
    check_cuts(P["cuts"], adj)
    nv, Ar, bv, lo, hi = build_ineq_system(
        P["max_k"], "m1", C26, d26, comps, adj, P["cuts"], excl_sets=P.get("excl_sets")
    )
    return verify_farkas_tree(nv, Ar, bv, lo, hi, P["tree"])


def verify_mult_orbits_proof(P, comps, pair_info, adj, adj_sets, rm204, A_full, dih, aut_maps):
    max_k = P["max_k"]
    sizes = [sz for _, sz, _ in comps]
    w204 = [sizes[u // 2] for u in range(204)]
    C26, d26 = check_b_and_C26(P, comps, pair_info, A_full, dih)
    shared_cuts = P.get("cuts")
    if shared_cuts is not None:
        check_cuts(shared_cuts, adj)

    req_ge3 = {min(nm[u] for nm in aut_maps) for u in range(204) if 3 * w204[u] <= max_k}
    req_opp = {min(nm[2 * k] // 2 for nm in aut_maps) for k in range(102) if 2 * sizes[k] <= max_k}
    req_same = {min(nm[u] for nm in aut_maps) for u in range(204) if 2 * w204[u] <= max_k}
    seen_ge3, seen_opp, seen_same = set(), set(), set()
    tot_br, tot_lv = 0, 0
    disc_verified = []

    for ent in P["orbits"]:
        kind = ent["kind"]
        rep = ent["rep"]
        cuts = ent.get("cuts", shared_cuts)
        if cuts is not shared_cuts:
            check_cuts(cuts, adj)
        if kind == "ge3":
            expected_fix = [[rep, 3, max_k // w204[rep]], [204 + rep, 1, 1]]
            seen_ge3.add(rep)
        elif kind == "opp2":
            expected_fix = [[2 * rep, 1, 2], [2 * rep + 1, 1, 2], [204 + 2 * rep, 1, 1], [204 + 2 * rep + 1, 1, 1]]
            seen_opp.add(rep)
        elif kind == "same2":
            expected_fix = [[rep, 2, 2], [204 + rep, 1, 1]]
            seen_same.add(rep)
        else:
            raise ValueError(f"unknown orbit kind: {kind}")
        if ent["fix"] != expected_fix:
            raise ValueError(f"unexpected fix bounds for {kind} rep={rep}")
        excl_sets = ent.get("excl_sets") or []
        disc_hits = ent.get("disc_hits") or []
        if len(excl_sets) != len(disc_hits):
            raise ValueError("excl_sets must match verified disconnected hits")
        for es, dh in zip(excl_sets, disc_hits):
            act = dh["active"]
            if sorted(u for u, _ in act) != sorted(es):
                raise ValueError("disc_hit active support mismatch")
            # Confirm no other multiplicity vector shares this exact support under fix!
            if not (kind == "same2" and max_k == 20 and w204[rep] == 1 and sum(w204[u] for u in es) == 19):
                raise ValueError("unsupported non-unique multiplicity support exclusion")
            # Verify algebraic equation C26 @ m = d26 holds on act and sum w y == 20!
            m_act = [0] * 102
            w_act = 0
            for u, mult in act:
                m_act[u // 2] += (1 if u % 2 == 0 else -1) * mult
                w_act += w204[u] * mult
            if w_act != max_k:
                raise ValueError("disc_hit weight mismatch")
            for r_i in range(26):
                if sum(C26[r_i][k] * m_act[k] for k in range(102)) != d26[r_i]:
                    raise ValueError("disc_hit fails exact C26 @ m = d26")
            # Verify real lift is provably disconnected
            ok, msg = verify_cut_vertex_disconnect(act, adj, adj_sets, rm204, w204)
            if not ok:
                raise ValueError(f"disc_hit not proved disconnected: {act}")
            disc_verified.append({"kind": kind, "rep": rep, "active": act, "reason": msg})

        nv, Ar, bv, lo, hi = build_ineq_system(
            max_k, kind, C26, d26, comps, adj, cuts, fix=ent["fix"], excl_sets=excl_sets, U_cap=2
        )
        br, lv = verify_farkas_tree(nv, Ar, bv, lo, hi, ent["tree"])
        tot_br += br
        tot_lv += lv

    if seen_ge3 != req_ge3:
        raise ValueError(f"incomplete ge3 orbits: missing {req_ge3 - seen_ge3}")
    if seen_opp != req_opp:
        raise ValueError(f"incomplete opp2 orbits: missing {req_opp - seen_opp}")
    if seen_same != req_same:
        raise ValueError(f"incomplete same2 orbits: missing {req_same - seen_same}")

    return {
        "orbits": len(P["orbits"]),
        "ge3_orbits": len(seen_ge3),
        "opp2_orbits": len(seen_opp),
        "same2_orbits": len(seen_same),
        "branches": tot_br,
        "farkas_leaves": tot_lv,
        "disconnected_quotient_hits": disc_verified,
    }


# ---------------------------------------------------------------------------
# Geometry, linear independence (exact Q), codim-2 null faces, Eq. (101) audit
# ---------------------------------------------------------------------------

def exact_pt_rank_and_det(rows):
    kk_basis = [(1, 2) + p for p in permutations(range(3, 8))]
    kk_idx = {o: i for i, o in enumerate(kk_basis)}
    vecs = []
    for r in rows:
        o = tuple(abs(x) for x in r)
        i1 = o.index(1)
        rr = o[i1:] + o[:i1]
        i2 = rr.index(2)
        al, be = rr[1:i2], rr[i2 + 1:]
        ks = -1 if len(al) % 2 else 1
        v = [Fraction(0)] * 120
        for s in shuffles(al[::-1], be):
            v[kk_idx[(1, 2) + s]] += ks
        vecs.append(v)

    M = [v[:] for v in vecs]
    rk = 0
    pivs = []
    for col in range(120):
        piv = next((i for i in range(rk, len(M)) if M[i][col] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        f = M[rk][col]
        M[rk] = [x / f for x in M[rk]]
        for i in range(rk + 1, len(M)):
            if M[i][col] != 0:
                g = M[i][col]
                M[i] = [M[i][j] - g * M[rk][j] for j in range(120)]
        pivs.append(col)
        rk += 1

    # Exact determinant of the pivot submatrix using Fraction Gaussian elimination
    sub = [[vecs[i][pivs[j]] for j in range(rk)] for i in range(rk)]
    det = Fraction(1)
    for col in range(rk):
        piv = next(i for i in range(col, rk) if sub[i][col] != 0)
        if piv != col:
            sub[col], sub[piv] = sub[piv], sub[col]
            det = -det
        f = sub[col][col]
        det *= f
        for i in range(col + 1, rk):
            if sub[i][col] != 0:
                g = sub[i][col] / f
                sub[i] = [sub[i][j] - g * sub[col][j] for j in range(rk)]
    assert det.denominator == 1
    return rk, int(det.numerator)


def monomial_vanishes_or_cancels(left, right, merges):
    def rep(x):
        while x in merges:
            x = merges[x]
        return x

    def canon(pairs):
        sgn = 1
        out = []
        for a, b in pairs:
            ra, rb = rep(a), rep(b)
            if ra == rb:
                return None, 0
            if ra > rb:
                sgn = -sgn
                out.append((rb, ra))
            else:
                out.append((ra, rb))
        return tuple(sorted(out)), sgn

    ml, sl = canon(left)
    mr, sr = canon(right)
    if ml is None and mr is None:
        return True
    if ml is not None and mr is not None and ml == mr and sl == sr:
        return True
    return False


def geometry_audit(rows, chambers, graph, dih_idx, dih_rel, comps, auts):
    # Orbit size and stabilizer in Aut(F) x F_2^6
    base_set = frozenset(chambers)
    all_sets = set()
    stab = []
    for p in auts:
        prows = [[(p[abs(x) - 1] if x > 0 else -p[abs(x) - 1]) for x in r] for r in rows]
        for mask in range(64):
            s = frozenset(
                chamber_key([(-x if (abs(x) >= 2 and ((mask >> (abs(x) - 2)) & 1)) else x) for x in r])
                for r in prows
            )
            all_sets.add(s)
            if s == base_set:
                stab.append([list(p), mask])

    # Check exact map to 204-vertex tiles and zero F_2^6 holonomy
    tiles = {}
    for r in rows:
        rr = list(r)
        idx = next(i for i, x in enumerate(rr) if abs(x) == 1)
        for _ in range(idx):
            x = rr.pop(0)
            rr.append(-x)
        if rr[0] < 0:
            rr = [-x for x in rr]
        o = tuple(abs(x) for x in rr)
        co, rev = canon_dih(o)
        cid, rs, rm = dih_rel[dih_idx[co]]
        u = 2 * cid + (0 if rev * rs == 1 else 1)
        bm = 0
        for x in rr[1:]:
            if x < 0:
                bm |= 1 << (abs(x) - 2)
        if rev == -1:
            bm ^= 0b111111
        bm ^= rm
        tiles[u] = bm

    # CW 4-cycle squares and 3-cube check
    km = {chamber_key(r): i for i, r in enumerate(rows)}
    adj_cut = defaultdict(dict)
    for i, r in enumerate(rows):
        o = tuple(abs(x) for x in r)
        ck = chamber_key(r)
        for a, b in cyclic_pairs(o):
            cut = (min(a, b), max(a, b))
            nb = norm_signs(ck ^ BIT[cut])
            if nb in km and i < km[nb]:
                adj_cut[i][km[nb]] = cut
                adj_cut[km[nb]][i] = cut
    squares = set()
    for u in range(len(rows)):
        for v, c1 in adj_cut[u].items():
            for w, c2 in adj_cut[v].items():
                if w == u or c2 == c1:
                    continue
                for x, c3 in adj_cut[w].items():
                    if x == v or c3 != c1:
                        continue
                    if u in adj_cut[x] and adj_cut[x][u] == c2:
                        squares.add((tuple(sorted((u, v, w, x))), tuple(sorted((c1, c2)))))
    # Detect 3-cubes (8 vertices inducing 6 squares on 3 distinct cuts)
    sq_verts = [set(vs) for vs, _ in squares]
    sq_cuts = [set(cs) for _, cs in squares]
    cubes = []
    for combo in combinations(range(len(squares)), 6):
        uverts = set().union(*(sq_verts[i] for i in combo))
        ucuts = set().union(*(sq_cuts[i] for i in combo))
        if len(uverts) == 8 and len(ucuts) == 3:
            cubes.append(sorted(uverts))

    # Codim-2 disjoint-pair null boundary check (normalized mod ALL_BITS!)
    c2 = defaultdict(list)
    for i, r in enumerate(rows):
        o = tuple(abs(x) for x in r)
        ck = chamber_key(r)
        for a in range(7):
            for b in range(a + 2, 7):
                if a == 0 and b == 6:
                    continue
                e1 = tuple(sorted((o[a], o[(a + 1) % 7])))
                e2 = tuple(sorted((o[b], o[(b + 1) % 7])))
                if e1 in REF_SET and e2 in REF_SET:
                    c2[tuple(sorted((e1, e2)))].append(ck)
    null_pairs = {}
    for (e1, e2), cks in sorted(c2.items()):
        by_sq = defaultdict(set)
        for ck in cks:
            base = norm_signs(ck & ~(BIT[e1] | BIT[e2]))
            by_sq[base].add(ck)
        n_exp = sum(1 for s in by_sq.values() if len(s) < 4)
        if n_exp > 0 and monomial_vanishes_or_cancels(LEFT, RIGHT, {e1[1]: e1[0], e2[1]: e2[0]}):
            null_pairs[f"{e1[0]}{e1[1]}_{e2[0]}{e2[1]}"] = n_exp

    # Check exact Q-rank of the 20 chamber PT forms
    rk, det = exact_pt_rank_and_det(rows)

    # Compare published arXiv:2512.25005v1 Eq. (101) (24 chambers, 9 components, sign -F(C))
    pub_map = {chamber_key(p): p for p in PUBLISHED_24}
    assert len(pub_map) == 24
    pub_int_good = 0
    pub_int_bad = 0
    pub_exp = 0
    pub_adj = defaultdict(list)
    for ck, o in pub_map.items():
        for a, b in cyclic_pairs(o):
            cut = (min(a, b), max(a, b))
            nb = norm_signs(ck ^ BIT[cut])
            if nb in pub_map:
                pub_adj[ck].append(nb)
                if cut in BAD_SET:
                    pub_int_bad += 1
                else:
                    pub_int_good += 1
            else:
                if cut not in REF_SET:
                    raise AssertionError("unexpected bad exposed facet in published Eq. (101)")
                pub_exp += 1
    un = set(pub_map)
    pub_ccs = []
    while un:
        st = [un.pop()]
        cc = [st[0]]
        while st:
            u = st.pop()
            for v in pub_adj[u]:
                if v in un:
                    un.remove(v)
                    st.append(v)
                    cc.append(v)
        pub_ccs.append(len(cc))
    pub_ccs.sort(reverse=True)
    # Check published Eq. (101) equals -F(C) (reversing winding gives +F(C))
    pub_rev = Counter()
    for o in pub_map.values():
        fac, sgn = denom_sign(cyclic_pairs(tuple(reversed(o))))
        pub_rev[fac] += sgn
    check_rational_identity(LABELS, pub_rev, REF, LEFT, RIGHT, "published Eq. (101) reversed")

    return {
        "aut_f_x_f2_6_orbit_size": len(all_sets),
        "stabilizer_order": len(stab),
        "stabilizer_elements": stab,
        "tile_count": len(tiles),
        "tile_sizes": sorted(comps[u // 2][1] for u in tiles),
        "squares_count": len(squares),
        "solid_3cubes_count": len(cubes),
        "cw_euler_characteristic": len(rows) - sum(len(v) for v in graph.values()) // 2 + len(squares) - len(cubes),
        "pt_q_rank": rk,
        "pt_pivot_minor_det": det,
        "codim2_null_disjoint_pairs": null_pairs,
        "codim2_null_disjoint_total": sum(null_pairs.values()),
        "published_eq101": {
            "chambers": 24,
            "components": pub_ccs,
            "facet_connected_components": len(pub_ccs),
            "internal_facets": (pub_int_good + pub_int_bad) // 2,
            "internal_good_facets": pub_int_good // 2,
            "internal_bad_facets": pub_int_bad // 2,
            "exposed_facets": pub_exp,
        },
        "_tile_ids": sorted(tiles),
    }


def verify_certificate_object(cert):
    """Lightweight structural/invariant check used by verify_tamper.py."""
    if cert["schema"] != "pc180-certificate/1":
        raise ValueError("invalid schema")
    sub = cert["submission"]
    if sub["chambers"] != 20 or sub["facet_connected_components"] != 1:
        raise ValueError("invalid submission metrics")
    if sub["internal_facets"] != 28 or sub["exposed_facets"] != 84:
        raise ValueError("invalid facet counts")
    ex = cert["minimality_proof"]
    if ex["certified_global_min_chambers"] != 20:
        raise ValueError("invalid global minimum claim")
    if ex["m1_farkas_leaves"] != 169:
        raise ValueError("invalid m1 leaf count")
    mo = ex["mult_ge2"]
    if (mo["ge3_orbits"], mo["opp2_orbits"], mo["same2_orbits"]) != (20, 11, 22):
        raise ValueError("incomplete mult>=2 orbit coverage")
    if mo["farkas_leaves"] != 5665:
        raise ValueError("invalid mult>=2 leaf count")
    uq = cert["uniqueness_proof"]
    if uq["m1_farkas_leaves"] != 785 or uq["m1_aut_f_orbits"] != 1:
        raise ValueError("invalid uniqueness proof summary")
    um = uq["mult_ge2"]
    if um is None or (um["ge3_orbits"], um["opp2_orbits"], um["same2_orbits"]) != (20, 11, 22):
        raise ValueError("incomplete w=20 mult>=2 orbit coverage")
    if um["farkas_leaves"] != 14630 or len(um["disconnected_quotient_hits"]) != 1:
        raise ValueError("invalid w=20 mult>=2 uniqueness summary")
    geo = cert["geometry_audit"]
    if geo["pt_q_rank"] != 20 or abs(geo["pt_pivot_minor_det"]) != 1:
        raise ValueError("invalid PT linear independence claim")
    if geo["aut_f_x_f2_6_orbit_size"] != 384 or geo["stabilizer_order"] != 2:
        raise ValueError("invalid orbit/stabilizer claim")
    if geo["cw_euler_characteristic"] != 1 or geo["solid_3cubes_count"] != 1:
        raise ValueError("invalid CW topology claim")
    if geo["published_eq101"]["facet_connected_components"] != 9 or geo["published_eq101"]["chambers"] != 24:
        raise ValueError("invalid published Eq. (101) baseline")
    ver = cert["checker_verdict"]
    if not (ver["valid"] and ver["score"] == 1 and ver["improves_record"] and ver["milestone"] == "L3"):
        raise ValueError("invalid verdict summary")
    return True


def main():
    sub_path = ROOT / "submission" / "chambers.json"
    rows, chambers = parse_chambers_file(sub_path)
    sub_metrics = verify_chamber_union(chambers)
    graph = sub_metrics.pop("graph")

    dih, dih_idx, dih_rel, comps, pair_info, adj, adj_sets, rm204, A_full, auts, aut_maps = build_atomic_model()
    geo = geometry_audit(rows, chambers, graph, dih_idx, dih_rel, comps, auts)
    sub_tiles = geo.pop("_tile_ids")

    # 1. Global minimality: mult = 1, w <= 19
    p19_m1 = load_gz_json(ROOT / "certificates" / "proof_19_m1.json.gz")
    br19_m1, lv19_m1 = verify_single_proof(p19_m1, comps, pair_info, adj, A_full, dih)
    assert p19_m1["max_k"] == 19 and not p19_m1.get("excl_sets")

    # 2. Global minimality: mult >= 2 (all 53 Aut(F) orbits), w <= 19
    p19_mo = load_gz_json(ROOT / "certificates" / "proof_19_mult_orbits.json.gz")
    assert p19_mo["max_k"] == 19
    mo19 = verify_mult_orbits_proof(p19_mo, comps, pair_info, adj, adj_sets, rm204, A_full, dih, aut_maps)

    # 3. Uniqueness at w = 20 (mult = 1): exclude exact 6 Aut(F) images of submission!
    p20_u = load_gz_json(ROOT / "certificates" / "proof_20_m1_unique.json.gz")
    assert p20_u["max_k"] == 20
    sub_imgs = sorted({tuple(sorted(nm[u] for u in sub_tiles)) for nm in aut_maps})
    assert len(sub_imgs) == 6
    assert sorted(tuple(sorted(es)) for es in p20_u["excl_sets"]) == sub_imgs
    br20_u, lv20_u = verify_single_proof(p20_u, comps, pair_info, adj, A_full, dih)

    # 4. Optional full uniqueness at w = 20 including mult >= 2
    p20_mo_path = ROOT / "certificates" / "proof_20_mult_orbits.json.gz"
    mo20_summary = None
    if p20_mo_path.exists():
        p20_mo = load_gz_json(p20_mo_path)
        assert p20_mo["max_k"] == 20
        mo20_summary = verify_mult_orbits_proof(p20_mo, comps, pair_info, adj, adj_sets, rm204, A_full, dih, aut_maps)

    sub_sha = hashlib.sha256(sub_path.read_bytes()).hexdigest()
    verdict = {
        "chambers": sub_metrics["chambers"],
        "facet_connected_components": sub_metrics["facet_connected_components"],
        "improves_record": sub_metrics["facet_connected_components"] == 1,
        "level": "A",
        "message": "Exact form and fifteen collinear factors verified",
        "milestone": "L3" if sub_metrics["facet_connected_components"] == 1 else "L2",
        "objective": int(sub_metrics["facet_connected_components"] == 1),
        "score": int(sub_metrics["facet_connected_components"] == 1),
        "valid": True,
    }

    cert = {
        "atomic_model": {
            "aut_f_order": len(auts),
            "bad_poles": [f"{p[0]}{p[1]}" for p in sorted(BAD_SET)],
            "dihedral_orders": 360,
            "good_self_loops": 0,
            "kk_basis_dim": 120,
            "quotient_edges": len(pair_info),
            "real_chambers": MAX_CHAMBERS,
            "reduced_rank": 26,
            "super_chamber_size_histogram": {
                str(k): v for k, v in sorted(Counter(sz for _, sz, _ in comps).items())
            },
            "super_chambers": len(comps),
            "tau_compatible_edges_204": sum(len(x) for x in adj) // 2,
        },
        "checker_verdict": verdict,
        "geometry_audit": geo,
        "minimality_proof": {
            "certified_global_min_chambers": 20,
            "m1_branches": br19_m1,
            "m1_cuts": len(p19_m1["cuts"]),
            "m1_farkas_leaves": lv19_m1,
            "mult_ge2": mo19,
            "total_farkas_leaves": lv19_m1 + mo19["farkas_leaves"],
            "zero_solver_trust": True,
        },
        "problem": "PC-180",
        "schema": "pc180-certificate/1",
        "submission": sub_metrics,
        "submission_sha256": sub_sha,
        "uniqueness_proof": {
            "m1_aut_f_orbits": 1,
            "m1_branches": br20_u,
            "m1_cuts": len(p20_u["cuts"]),
            "m1_farkas_leaves": lv20_u,
            "mult_ge2": mo20_summary,
        },
    }
    verify_certificate_object(cert)

    out = ROOT / "certificates" / "pc180_certificate.json"
    out.write_text(json.dumps(cert, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "OK",
        "submission_sha256": sub_sha,
        "chambers": sub_metrics["chambers"],
        "components": sub_metrics["facet_connected_components"],
        "global_min_farkas_leaves": cert["minimality_proof"]["total_farkas_leaves"],
        "unique_m1_farkas_leaves": lv20_u,
        "unique_mult_ge2_farkas_leaves": mo20_summary["farkas_leaves"] if mo20_summary else None,
        "certificate": str(out.relative_to(ROOT)),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
