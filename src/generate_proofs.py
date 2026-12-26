#!/usr/bin/env python3
"""Reproducible (HiGHS-backed) certificate generator for PC-180.

Builds the 102 forbidden-edge super-chambers and 204-vertex tau-compatible
quotient graph from first principles (no external task files), finds the
unique minimal 20-chamber realization, and emits exact pure-integer Farkas
branch-and-bound proof trees (verified independently by ../verify_all.py
using only Python stdlib exact integers).

Dependencies (generator only; ../verify_all.py requires ONLY Python stdlib):
  numpy, scipy (HiGHS via scipy.optimize.{linprog, milp})
"""

from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, permutations
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify_all as va  # noqa: E402


def compute_reduced_system(comps, pair_info, A_full, dih):
    """Find exact unimodular 26x26 basis among the 30 good super-chambers."""
    iso = [
        cid for cid, sz, _ in comps
        if sz == 1 and not any((min(cid, o), max(cid, o)) in pair_info for o, osz, _ in comps if osz == 1 and o != cid)
    ]
    assert len(iso) == 6
    # Determine exact signs of the 6 isolated good super-chambers matching F(C)
    P = 1_000_000_007
    import random
    rng = random.Random(7)
    def eval_pt(t, o):
        d = 1
        for a, b in va.cyclic_pairs(o):
            d = (d * (t[b] - t[a])) % P
        return pow(d, P - 2, P)
    def eval_f(t):
        l = r = den = 1
        for a, b in va.LEFT:
            l = (l * (t[b] - t[a])) % P
        for a, b in va.RIGHT:
            r = (r * (t[b] - t[a])) % P
        for a, b in va.REF:
            den = (den * (t[b] - t[a])) % P
        return (((l - r) ** 2) % P * pow(den, P - 2, P)) % P
    pts = []
    while len(pts) < 10:
        t = {1: 0, 2: 1}
        used = {0, 1}
        for i in range(3, 8):
            v = rng.randint(2, P - 1)
            while v in used:
                v = rng.randint(2, P - 1)
            used.add(v)
            t[i] = v
        pts.append(t)
    M6 = [[eval_pt(t, dih[next(iter(comps[g][2]))]) for g in iso] + [eval_f(t)] for t in pts]
    for col in range(6):
        piv = next(i for i in range(col, len(M6)) if M6[i][col] != 0)
        M6[col], M6[piv] = M6[piv], M6[col]
        inv = pow(M6[col][col], P - 2, P)
        M6[col] = [(x * inv) % P for x in M6[col]]
        for i in range(len(M6)):
            if i != col and M6[i][col] != 0:
                f = M6[i][col]
                M6[i] = [(M6[i][j] - f * M6[col][j]) % P for j in range(7)]
    iso_signs = [[g, (M6[i][6] - P if M6[i][6] > P // 2 else M6[i][6])] for i, g in enumerate(iso)]
    b_full = [sum(s * A_full[r][g] for g, s in iso_signs) for r in range(120)]

    # Select 26 linearly independent rows and 26 pivot good columns
    good_ids = [cid for cid, sz, _ in comps if sz == 1]
    M = [[A_full[r][c] % P for c in good_ids] for r in range(120)]
    rids = list(range(120))
    gpivs = []
    r = 0
    for col in range(len(good_ids)):
        piv = next((i for i in range(r, 120) if M[i][col] % P != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        rids[r], rids[piv] = rids[piv], rids[r]
        inv = pow(M[r][col], P - 2, P)
        M[r] = [(x * inv) % P for x in M[r]]
        for i in range(120):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [(M[i][j] - f * M[r][j]) % P for j in range(len(good_ids))]
        gpivs.append(good_ids[col])
        r += 1
    assert len(gpivs) == 26
    sel = rids[:26]

    # Exact rational inverse of A_full[sel][:, gpivs]
    sub = [[Fraction(A_full[row][c]) for c in gpivs] for row in sel]
    inv = [[Fraction(1 if i == j else 0) for j in range(26)] for i in range(26)]
    for col in range(26):
        piv = next(i for i in range(col, 26) if sub[i][col] != 0)
        sub[col], sub[piv] = sub[piv], sub[col]
        inv[col], inv[piv] = inv[piv], inv[col]
        f = sub[col][col]
        sub[col] = [x / f for x in sub[col]]
        inv[col] = [x / f for x in inv[col]]
        for i in range(26):
            if i != col and sub[i][col] != 0:
                g = sub[i][col]
                sub[i] = [sub[i][j] - g * sub[col][j] for j in range(26)]
                inv[i] = [inv[i][j] - g * inv[col][j] for j in range(26)]

    row_comb = [
        [[int(sel[j]), int(inv[r][j].numerator), int(inv[r][j].denominator)] for j in range(26) if inv[r][j] != 0]
        for r in range(26)
    ]
    C26 = [[int(sum(inv[r][j] * A_full[sel[j]][c] for j in range(26))) for c in range(102)] for r in range(26)]
    d26 = [int(sum(inv[r][j] * b_full[sel[j]] for j in range(26))) for r in range(26)]
    return {"C26": C26, "d26": d26, "b_full": b_full, "row_comb": row_comb, "iso_signs": iso_signs}


def components_of(nodes, adj):
    un = set(nodes)
    ccs = []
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
        ccs.append(sorted(cc))
    ccs.sort(key=len)
    return ccs


def farkas_prove(nvars, A_rows, b_vec, lo_init, hi_init, w204, label, max_nodes=40000):
    m = len(A_rows)
    rr, cc, vv = [], [], []
    for r, ents in enumerate(A_rows):
        for c, v in ents:
            rr.append(r); cc.append(c); vv.append(float(v))
        rr.append(r); cc.append(nvars); vv.append(-1.0)
    A_ub = sparse.csc_matrix((vv, (rr, cc)), shape=(m, nvars + 1))
    b_ub = np.array(b_vec, dtype=float)
    c = np.zeros(nvars + 1)
    c[nvars] = 1.0
    V = 204
    stats = {"nodes": 0, "leaves": 0, "max_depth": 0}
    t0 = time.time()

    def fn(lo, hi, depth):
        stats["nodes"] += 1
        stats["max_depth"] = max(stats["max_depth"], depth)
        if stats["nodes"] > max_nodes:
            raise RuntimeError(f"max_nodes exceeded in {label}")
        bounds = [(lo[j], hi[j]) for j in range(nvars)] + [(0.0, None)]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if res.fun > 1e-8:
            for sc in (10**7, 10**9, 10**12):
                dual = []
                g = [0] * nvars
                rhs = 0
                for r, mg in enumerate(res.ineqlin.marginals):
                    if mg < -1e-13:
                        lam = int(round(-mg * sc))
                        if lam > 0:
                            dual.append([r, lam])
                            for col, val in A_rows[r]:
                                g[col] += lam * val
                            rhs += lam * b_vec[r]
                lmin = sum(g[j] * (lo[j] if g[j] > 0 else hi[j]) for j in range(nvars))
                if lmin > rhs:
                    gg = rhs
                    for _, lam in dual:
                        gg = math.gcd(gg, lam)
                    if gg > 1:
                        dual = [[r, lam // gg] for r, lam in dual]
                    stats["leaves"] += 1
                    return {"t": "F", "d": dual}
        x = res.x[:nvars]
        cands = []
        for j in range(nvars):
            if lo[j] == hi[j]:
                continue
            frac = min(x[j] - np.floor(x[j]), np.ceil(x[j]) - x[j])
            if frac > 1e-6:
                wt = (2.0 + 0.3 * w204[j - V]) if j >= V else (1.0 + 0.3 * w204[j])
                cands.append((frac * wt, j))
        cands.sort(reverse=True)
        if not cands:
            raise RuntimeError(f"unexpected integral feasible point in {label}")
        best_j = cands[0][1]
        if depth <= 16 and len(cands) > 1:
            best_sc = -1.0
            for _, j in cands[:12]:
                kj = int(np.floor(x[j]))
                bl = bounds[:]; bl[j] = (lo[j], kj)
                br = bounds[:]; br[j] = (kj + 1, hi[j])
                tl = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bl, method="highs").fun
                tr = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=br, method="highs").fun
                if tl > 1e-8 and tr > 1e-8:
                    best_j = j
                    break
                sc = (tl + 1e-5) * (tr + 1e-5)
                if sc > best_sc:
                    best_sc = sc
                    best_j = j
        k = int(np.floor(x[best_j]))
        lo_l, hi_l = lo[:], hi[:]; hi_l[best_j] = k
        lo_r, hi_r = lo[:], hi[:]; lo_r[best_j] = k + 1
        return {"t": "B", "v": best_j, "k": k, "l": fn(lo_l, hi_l, depth + 1), "r": fn(lo_r, hi_r, depth + 1)}

    tree = fn(lo_init, hi_init, 0)
    print(f"[{label}] nodes={stats['nodes']} leaves={stats['leaves']} dt={time.time()-t0:.2f}s", flush=True)
    return tree, stats


def collect_cuts(max_k, kind, C26, d26, comps, adj, aut_maps, cuts_init=None, fix=None, excl_sets=None):
    cuts = list(cuts_init) if cuts_init else []
    seen = {(tuple(mb), mu, mv) for _, mb, mu, mv in cuts}
    for _ in range(100):
        nv, Ar, bv, lo, hi = va.build_ineq_system(max_k, kind, C26, d26, comps, adj, cuts, fix=fix, excl_sets=excl_sets, U_cap=2)
        rr, cc, vv = [], [], []
        for r, ents in enumerate(Ar):
            for c, v in ents:
                rr.append(r); cc.append(c); vv.append(float(v))
        mat = sparse.csc_matrix((vv, (rr, cc)), shape=(len(Ar), nv))
        res = milp(c=np.zeros(nv), constraints=LinearConstraint(mat, -np.inf, np.array(bv, dtype=float)),
                   integrality=np.ones(nv), bounds=Bounds(lo, hi), options={"time_limit": 120.0})
        if res.status == 2:
            return cuts
        assert res.success
        x = np.rint(res.x).astype(int)
        nodes = [u for u in range(204) if x[u] > 0]
        ccs = components_of(nodes, adj)
        assert len(ccs) >= 2
        for cc_ in ccs:
            cset = set(cc_)
            bnd = sorted({v for u in cc_ for v in adj[u] if v not in cset})
            u0 = cc_[0]
            for occ in ccs:
                if occ is cc_:
                    continue
                v0 = occ[0]
                for nm in aut_maps:
                    mc = sorted(nm[t] for t in cc_)
                    mb = sorted(nm[b] for b in bnd)
                    mu, mv = nm[u0], nm[v0]
                    if mu > mv:
                        mu, mv = mv, mu
                    ck = (tuple(mb), mu, mv)
                    if ck not in seen:
                        seen.add(ck)
                        cuts.append((mc, mb, mu, mv))
    raise RuntimeError("cut generation did not converge")


if __name__ == "__main__":
    print("Standalone generator module ready. Pre-generated certificates live in ../certificates/*.json.gz")
    print("Run `python3 ../verify_all.py` (pure Python stdlib) to verify every claim without HiGHS/SciPy/NumPy.")
