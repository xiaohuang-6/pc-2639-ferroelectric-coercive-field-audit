#!/usr/bin/env python3
"""Tamper-resistance test suite for submission/verify.py (10 independent failure modes)."""
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def update_manifest(repo_root, rel):
    mp = os.path.join(repo_root, "submission", "manifest.json")
    with open(mp, "r", encoding="utf-8") as f:
        m = json.load(f)
    m["files"][rel] = sha256_file(os.path.join(repo_root, "submission", rel))
    with open(mp, "w", encoding="utf-8") as f:
        json.dump(m, f, indent=2, sort_keys=True)


def run_verify(repo_root):
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        [sys.executable, os.path.join(repo_root, "submission", "verify.py"), repo_root],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
        env=env,
    )


def rewrite_gz_json(path, mutator):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        obj = json.load(f)
    mutator(obj)
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(obj, f)


def make_copy(src_root, dst_root):
    shutil.copytree(src_root, dst_root, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))


def main():
    src_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tests = []

    def t1_corrupt_solver_gz(root):
        p = os.path.join(root, "submission", "solve_fixed.cpp.gz")
        with open(p, "ab") as f:
            f.write(b"x")
        return "SHA-256 mismatch"

    def t2_break_flip_conservation(root):
        rel = "data/cluster_audit.json.gz"
        p = os.path.join(root, "submission", rel)
        rewrite_gz_json(p, lambda o: o["rows"][0].__setitem__("iso_up_surf", o["rows"][0]["iso_up_surf"] + 1))
        update_manifest(root, rel)
        return "flip conservation"

    def t3_break_E_ordering(root):
        rel = "data/finite_size.json.gz"
        p = os.path.join(root, "submission", rel)
        rewrite_gz_json(p, lambda o: o["rows"][0].__setitem__("E_50", o["rows"][0]["E_10"] - 0.1))
        update_manifest(root, rel)
        return "non-monotonic E"

    def t4_break_trace_t0(root):
        rel = "data/cluster_audit.json.gz"
        p = os.path.join(root, "submission", rel)
        def mut(o):
            for r in o["rows"]:
                if "trace" in r:
                    r["trace"][0][2] += 0.05
                    break
        rewrite_gz_json(p, mut)
        update_manifest(root, rel)
        return "trace t=0"

    def t5_break_exact_enum(root):
        rel = "data/benchmarks.json.gz"
        p = os.path.join(root, "submission", rel)
        rewrite_gz_json(p, lambda o: o["rows"][0].__setitem__("e_mean", o["rows"][0]["e_mean"] + 0.05))
        update_manifest(root, rel)
        return "exact enum mismatch"

    def t6_break_onsager(root):
        rel = "data/benchmarks.json.gz"
        p = os.path.join(root, "submission", rel)
        def mut(o):
            for r in o["rows"]:
                if r["L"] == 64:
                    r["e_mean"] += 0.05
                    break
        rewrite_gz_json(p, mut)
        update_manifest(root, rel)
        return "Onsager mismatch"

    def t7_break_seed_comp_dominance(root):
        rel = "data/cluster_audit.json.gz"
        p = os.path.join(root, "submission", rel)
        def mut(o):
            for r in o["rows"]:
                if r["seed_wall"] == 1:
                    r["snap_50"]["seed_comp_pos"] = r["snap_50"]["n_pos"] // 2
                    break
        rewrite_gz_json(p, mut)
        update_manifest(root, rel)
        return "seeded wall dominance"

    def t8_drop_cluster_audit_row(root):
        rel = "data/cluster_audit.json.gz"
        p = os.path.join(root, "submission", rel)
        rewrite_gz_json(p, lambda o: o["rows"].pop())
        update_manifest(root, rel)
        return "unbalanced"

    def t9_corrupt_original_archive(root):
        rel = "data/archive/results_0.json.gz"
        p = os.path.join(root, "submission", rel)
        rewrite_gz_json(p, lambda o: o["replicas"][0].__setitem__("coercive", 9.99))
        update_manifest(root, rel)
        return "raw SHA-256 mismatch"

    def t10_corrupt_archive_summary_count(root):
        rel = "data/archive_summary.json"
        p = os.path.join(root, "submission", rel)
        with open(p, "r", encoding="utf-8") as f:
            obj = json.load(f)
        obj["iso_end_gt_N"] = 25
        with open(p, "w", encoding="utf-8") as f:
            json.dump(obj, f)
        update_manifest(root, rel)
        return "archive flicker counts mismatch"

    tests = [
        ("t1_corrupt_solver_gz", t1_corrupt_solver_gz),
        ("t2_break_flip_conservation", t2_break_flip_conservation),
        ("t3_break_E_ordering", t3_break_E_ordering),
        ("t4_break_trace_t0", t4_break_trace_t0),
        ("t5_break_exact_enum", t5_break_exact_enum),
        ("t6_break_onsager", t6_break_onsager),
        ("t7_break_seed_comp_dominance", t7_break_seed_comp_dominance),
        ("t8_drop_cluster_audit_row", t8_drop_cluster_audit_row),
        ("t9_corrupt_original_archive", t9_corrupt_original_archive),
        ("t10_corrupt_archive_summary_count", t10_corrupt_archive_summary_count),
    ]

    passed = 0
    for name, fn in tests:
        tmp = tempfile.mkdtemp(prefix="pc2639_tamper_")
        try:
            copy_root = os.path.join(tmp, "repo")
            make_copy(src_root, copy_root)
            expected_substr = fn(copy_root)
            res = run_verify(copy_root)
            ok = (res.returncode != 0) and (expected_substr in res.stderr)
            print("%s: %s (rc=%d, matched=%s)" % (name, "CAUGHT" if ok else "MISS", res.returncode, expected_substr))
            if not ok:
                print("  stderr:", res.stderr.strip()[-300:])
            else:
                passed += 1
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    print("TAMPER_RESULT: %d/%d caught" % (passed, len(tests)))
    sys.exit(0 if passed == len(tests) else 1)


if __name__ == "__main__":
    main()
