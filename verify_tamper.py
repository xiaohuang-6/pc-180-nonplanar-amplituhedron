#!/usr/bin/env python3
"""16-case adversarial tamper test suite for PC-180 verify_all.py."""

import copy
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_all as va  # noqa: E402


def expect_fail(name: str, fn) -> bool:
    try:
        fn()
    except Exception as exc:
        print(f"[PASS-REJECTED] {name}: {type(exc).__name__}: {str(exc)[:110]}")
        return True
    print(f"[FAIL-ACCEPTED] {name}: unexpectedly passed!")
    return False


def main():
    base_sub = json.loads((ROOT / "submission" / "chambers.json").read_text())
    base_cert = json.loads((ROOT / "certificates" / "pc180_certificate.json").read_text())
    p19_m1 = va.load_gz_json(ROOT / "certificates" / "proof_19_m1.json.gz")
    p19_mo = va.load_gz_json(ROOT / "certificates" / "proof_19_mult_orbits.json.gz")
    dih, dih_idx, dih_rel, comps, pair_info, adj, adj_sets, rm204, A_full, auts, aut_maps = va.build_atomic_model()

    results = []

    def test_sub_raw(name, raw_text):
        def run():
            with tempfile.TemporaryDirectory() as td:
                p = Path(td) / "chambers.json"
                p.write_text(raw_text)
                _, ch = va.parse_chambers_file(p)
                va.verify_chamber_union(ch)
        results.append(expect_fail(name, run))

    def test_sub_mut(name, mutator):
        c = copy.deepcopy(base_sub)
        mutator(c)
        test_sub_raw(name, json.dumps(c))

    def test_cert_mut(name, mutator):
        def run():
            c = copy.deepcopy(base_cert)
            mutator(c)
            va.verify_certificate_object(c)
        results.append(expect_fail(name, run))

    # 1. Duplicate real chamber via reversed negated tail encoding
    def dup_real(c):
        r0 = c["chambers"][0]
        c["chambers"].append([r0[0]] + [-x for x in reversed(r0[1:])])
    test_sub_mut("01_duplicate_real_chamber", dup_real)

    # 2. Flip orientation of a single chamber (breaks internal cancellation!)
    def flip_one_winding(c):
        r0 = c["chambers"][0]
        c["chambers"][0] = [r0[0]] + list(reversed(r0[1:]))
    test_sub_mut("02_flipped_winding_internal_fail", flip_one_winding)

    # 3. Drop one chamber (creates spurious exposed bad facet / broken bulk form!)
    test_sub_mut("03_dropped_chamber_spurious_facet", lambda c: c["chambers"].pop())

    # 4. Extra JSON key in chambers.json
    test_sub_mut("04_extra_json_key", lambda c: c.__setitem__("note", "tampered"))

    # 5. Duplicate JSON key in chambers.json
    test_sub_raw("05_duplicate_json_key", '{"chambers": [[1,2,3,4,5,6,7]], "chambers": [[1,2,3,4,5,6,7]]}')

    # 6. Boolean masquerading as label integer
    test_sub_raw("06_bool_label", '{"chambers": [[true,2,3,4,5,6,7]]}')

    # 7. Non-finite JSON literal
    test_sub_raw("07_nan_json", '{"chambers": NaN}')

    # 8. Corrupted C26 entry in exact Farkas proof
    def bad_c26():
        p = copy.deepcopy(p19_m1)
        p["C26"][0][0] += 1
        va.verify_single_proof(p, comps, pair_info, adj, A_full, dih)
    results.append(expect_fail("08_corrupted_C26_entry", bad_c26))

    # 9. Invalid vertex-cut boundary in proof_19_m1
    def bad_cut():
        p = copy.deepcopy(p19_m1)
        p["cuts"][0][1] = p["cuts"][0][1][:-1]
        va.verify_single_proof(p, comps, pair_info, adj, A_full, dih)
    results.append(expect_fail("09_invalid_vertex_cut_boundary", bad_cut))

    # 10. Negative Farkas dual multiplier
    def neg_farkas():
        p = copy.deepcopy(p19_m1)
        node = p["tree"]
        while node["t"] == "B":
            node = node["l"]
        r0, l0 = node["d"][0]
        node["d"][0] = [r0, -l0]
        va.verify_single_proof(p, comps, pair_info, adj, A_full, dih)
    results.append(expect_fail("10_negative_farkas_multiplier", neg_farkas))

    # 11. Weakened Farkas dual (drop all terms except one -> lhs_min <= rhs)
    def weak_farkas():
        p = copy.deepcopy(p19_m1)
        node = p["tree"]
        while node["t"] == "B":
            node = node["l"]
        node["d"] = node["d"][:1]
        va.verify_single_proof(p, comps, pair_info, adj, A_full, dih)
    results.append(expect_fail("11_weakened_farkas_leaf", weak_farkas))

    # 12. Invalid branch split threshold (k out of [lo, hi))
    def bad_branch():
        p = copy.deepcopy(p19_m1)
        p["tree"]["k"] = 99
        va.verify_single_proof(p, comps, pair_info, adj, A_full, dih)
    results.append(expect_fail("12_invalid_branch_threshold", bad_branch))

    # 13. Omitted orbit in mult >= 2 proof (52 instead of 53 orbits)
    def omit_orbit():
        p = copy.deepcopy(p19_mo)
        p["orbits"].pop()
        va.verify_mult_orbits_proof(p, comps, pair_info, adj, adj_sets, rm204, A_full, dih, aut_maps)
    results.append(expect_fail("13_omitted_mult_ge2_orbit", omit_orbit))

    # 14. Forged global minimum chamber count in certificate
    test_cert_mut("14_forged_global_min", lambda c: c["minimality_proof"].__setitem__("certified_global_min_chambers", 19))

    # 15. Forged Aut(F) orbit count / stabilizer in certificate
    test_cert_mut("15_forged_orbit_size", lambda c: c["geometry_audit"].__setitem__("aut_f_x_f2_6_orbit_size", 768))

    # 16. Forged Parke-Taylor Q-rank in certificate
    test_cert_mut("16_forged_pt_rank", lambda c: c["geometry_audit"].__setitem__("pt_q_rank", 19))

    passed = sum(results)
    print(f"TAMPER SUITE: {passed}/{len(results)} REJECTED")
    if passed != len(results):
        sys.exit(1)


if __name__ == "__main__":
    main()
