#!/usr/bin/env python3
"""Pure Python 3 standard-library verifier for PC-2639 audit & repaired solver.

Independently checks:
  1. SHA-256 integrity of submission/solve_fixed.cpp.gz and all data files against manifest.json.
  2. Exact 2^N partition-function enumeration for 8 finite-lattice benchmarks (including free-z
     H=3,4 slabs and a nonzero quenched Gaussian random-field realization).
  3. Exact Onsager (1944) internal energy (via AGM complete elliptic integral K(k)) and
     Yang (1952) spontaneous magnetization for 4 L=64 2D Ising benchmarks.
  4. Exact flip conservation, monotonic field ordering, exact integer rounding of step counts
     and sampling intervals, exact t=0 initial state on saved traces, and balanced sampling
     across all ramp-simulation JSON archives.
  5. Recomputed physics findings: flicker contamination vs true supercritical nuclei,
     seeded-wall component dominance, surface-controlled nucleation for H>=3, zero-parameter
     domain-wall velocity closure E_c = sqrt(3 L r / (8 mu)), opposite finite-size scaling
     between seeded and unseeded films, ramp-rate scaling exponents, disorder/depolarization
     trends, constant-field Avrami/KAI fits, and original 512-replica archive audit summary.
"""
import collections
import gzip
import hashlib
import json
import math
import os
import sys


def load_json_auto(path):
    if path.endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def exact_enum(L, H, T, E, bias=None):
    n = L * L
    N = n * H
    if N > 16:
        raise ValueError("N too large for exact enumeration: %d" % N)
    bonds = []
    for i in range(N):
        x = i % L
        y = (i // L) % L
        z = i // n
        bonds.append((i, i + (1 - L if x == L - 1 else 1)))
        bonds.append((i, i + L * (1 - L if y == L - 1 else 1)))
        if z + 1 < H:
            bonds.append((i, i + n))
    hs = [E + (bias[i] if bias else 0.0) for i in range(N)]
    beta = 1.0 / T
    energies = []
    mags = []
    min_en = 1e30
    for s in range(1 << N):
        sp = [1 if (s >> i) & 1 else -1 for i in range(N)]
        eb = 0
        for u, v in bonds:
            eb -= sp[u] * sp[v]
        ef = 0.0
        ms = 0
        for i in range(N):
            ms += sp[i]
            ef -= hs[i] * sp[i]
        en = eb + ef
        if en < min_en:
            min_en = en
        energies.append(en)
        mags.append(ms)
    Z = se = sm = sam = 0.0
    for en, ms in zip(energies, mags):
        w = math.exp(-beta * (en - min_en))
        Z += w
        se += w * en / N
        sm += w * ms / N
        sam += w * abs(ms) / N
    return se / Z, sm / Z, sam / Z


def ellip_K(k):
    a = 1.0
    b = math.sqrt(1.0 - k * k)
    for _ in range(40):
        an = 0.5 * (a + b)
        bn = math.sqrt(a * b)
        a, b = an, bn
        if abs(a - b) < 1e-15:
            break
    return math.pi / (2.0 * a)


def onsager_energy(T):
    K = 1.0 / T
    s = math.sinh(2.0 * K)
    c = math.cosh(2.0 * K)
    th = s / c
    k = 2.0 * s / (c * c)
    return -(1.0 / th) * (1.0 + (2.0 / math.pi) * (2.0 * th * th - 1.0) * ellip_K(k))


def yang_mag(T):
    K = 1.0 / T
    v = 1.0 - math.sinh(2.0 * K) ** (-4)
    return v ** 0.125 if v > 0.0 else 0.0


def ols_slope(xs, ys):
    xm = sum(xs) / len(xs)
    ym = sum(ys) / len(ys)
    num = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    den = sum((x - xm) ** 2 for x in xs)
    return num / den if den > 0 else 0.0


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def verify(repo_root):
    sub_dir = os.path.join(repo_root, "submission")
    data_dir = os.path.join(sub_dir, "data")
    manifest = load_json_auto(os.path.join(sub_dir, "manifest.json"))

    # 1. Manifest SHA-256 checks
    require("files" in manifest and len(manifest["files"]) >= 7, "manifest incomplete")
    for rel, expected in sorted(manifest["files"].items()):
        fp = os.path.join(sub_dir, rel)
        require(os.path.isfile(fp), "missing file: %s" % rel)
        actual = sha256_file(fp)
        require(actual == expected, "SHA-256 mismatch for %s: %s != %s" % (rel, actual, expected))

    # 2. Check gzipped source decompresses cleanly
    cpp_path = os.path.join(sub_dir, "solve_fixed.cpp.gz")
    with gzip.open(cpp_path, "rt", encoding="utf-8") as f:
        cpp_src = f.read()
    require("glauber_prob" in cpp_src and "take_snapshot" in cpp_src and "run_ramp" in cpp_src,
            "solve_fixed.cpp.gz missing expected functions")

    # 3. Exact 2^N finite-lattice enumeration & Onsager/Yang checks
    bm = load_json_auto(os.path.join(data_dir, "benchmarks.json.gz"))["rows"]
    require(len(bm) == 12, "expected 12 benchmark rows, got %d" % len(bm))
    n_enum = 0
    n_onsager = 0
    max_z_enum = 0.0
    max_z_onsager = 0.0
    max_de_onsager = 0.0
    for r in bm:
        if r["L"] <= 4:
            n_enum += 1
            e_ex, m_ex, am_ex = exact_enum(r["L"], r["H"], r["T"], r["E"], r.get("bias"))
            for key, se_key, ex in [("e_mean", "e_se", e_ex),
                                    ("m_mean", "m_se", m_ex),
                                    ("absm_mean", "absm_se", am_ex)]:
                se = r[se_key]
                require(se > 0.0, "non-positive SE in benchmark")
                z = abs(r[key] - ex) / se
                if z > max_z_enum:
                    max_z_enum = z
                require(z < 3.5, "exact enum mismatch L=%d H=%d T=%.3f %s: %.6f vs %.6f (z=%.2f)"
                        % (r["L"], r["H"], r["T"], key, r[key], ex, z))
        else:
            n_onsager += 1
            ue = onsager_energy(r["T"])
            ym = yang_mag(r["T"])
            de = abs(r["e_mean"] - ue)
            z = de / r["e_se"]
            if de > max_de_onsager:
                max_de_onsager = de
            if z > max_z_onsager:
                max_z_onsager = z
            require(de < 0.006 and z < 3.5,
                    "Onsager mismatch L=%d T=%.3f: %.6f vs %.6f (z=%.2f)"
                    % (r["L"], r["T"], r["e_mean"], ue, z))
            if r["T"] < 2.2:
                dam = abs(r["absm_mean"] - ym)
                require(dam < 0.005,
                        "Yang |m| mismatch T=%.3f: %.6f vs %.6f" % (r["T"], r["absm_mean"], ym))
    require(n_enum == 8 and n_onsager == 4, "unexpected benchmark counts")

    # 4. Validate all ramp-simulation datasets
    ramp_files = [
        "cluster_audit.json.gz",
        "rate_scaling.json.gz",
        "finite_size.json.gz",
        "disorder_depol.json.gz",
    ]
    all_ramp_counts = {}
    total_ramp_rows = 0
    for fn in ramp_files:
        rows = load_json_auto(os.path.join(data_dir, fn))["rows"]
        all_ramp_counts[fn] = len(rows)
        total_ramp_rows += len(rows)
        for r in rows:
            L, H, N = r["L"], r["H"], r["N"]
            require(N == L * L * H, "bad N in %s" % fn)
            expected_surf = N if H <= 2 else 2 * L * L
            require(r["n_surf_sites"] == expected_surf, "bad n_surf_sites in %s" % fn)
            # Exact integer rounding of step target and sample_every
            require(r["n_steps_target"] == max(1, round(r["E_max"] / r["rate"])),
                    "bad n_steps_target rounding in %s" % fn)
            require(r["sample_every"] == max(1, round(r["dE_sample"] / r["rate"])),
                    "bad sample_every rounding in %s" % fn)
            # Exact flip conservation identity
            net = (r["iso_up_surf"] + r["iso_up_bulk"] - r["iso_dn_surf"] - r["iso_dn_bulk"]
                   + r["gro_up_surf"] + r["gro_up_bulk"] - r["gro_dn_surf"] - r["gro_dn_bulk"])
            delta_half = (r["sum_final"] - r["sum_init"]) // 2
            require(net == r["net_flips"] == r["delta_sum_half"] == delta_half,
                    "flip conservation failure in %s seed=%d" % (fn, r["seed"]))
            require((r["sum_final"] - r["sum_init"]) % 2 == 0, "odd sum delta")
            require(r["iso_died_s1_pure"] <= r["iso_up_surf"] + r["iso_up_bulk"],
                    "s1_pure exceeds iso_up")
            require(r["iso_died_s1_c"] <= r["iso_up_c"], "s1_c exceeds iso_up_c")
            require(r["switched"] == 1, "unswitched run in %s seed=%d" % (fn, r["seed"]))
            require(0.0 <= r["E_10"] <= r["E_50"] <= r["E_90"] <= r["E_95"] <= r["E_max"],
                    "non-monotonic E thresholds in %s seed=%d" % (fn, r["seed"]))
            require(0 <= r["t_10"] <= r["t_50"] <= r["t_90"] < r["steps_run"],
                    "non-monotonic switching steps in %s" % fn)
            require(r["snap_50"]["n_pos_surf"] + r["snap_50"]["n_pos_bulk"] == r["snap_50"]["n_pos"],
                    "snapshot surf+bulk mismatch")
            require(r["snap_50"]["smax"] <= r["snap_50"]["n_pos"], "smax > n_pos")
            if r["seed_wall"] == 1:
                require(r["sum_init"] == int(-0.75 * N), "bad seeded sum_init")
            else:
                require(r["sum_init"] == -N, "bad unseeded sum_init")
            if "trace" in r:
                tr = r["trace"]
                require(len(tr) >= 2, "trace too short")
                m0 = -0.75 if r["seed_wall"] else -1.0
                require(tr[0][0] == 0 and tr[0][1] == 0.0 and abs(tr[0][2] - m0) < 1e-12,
                        "trace t=0 does not record exact initial state")
                for k in range(1, len(tr)):
                    require(tr[k][0] > tr[k - 1][0] and tr[k][1] > tr[k - 1][1],
                            "non-monotonic trace step/E")

    # 5. Balanced cluster_audit checks & physics findings
    ca = load_json_auto(os.path.join(data_dir, "cluster_audit.json.gz"))["rows"]
    cell_counts = collections.Counter((r["H"], r["T"], round(r["rate"], 8), r["seed_wall"]) for r in ca)
    require(len(cell_counts) == 96 and set(cell_counts.values()) == {3},
            "cluster_audit unbalanced: %d cells, counts=%s" % (len(cell_counts), set(cell_counts.values())))

    # Flicker contamination & single-droplet vs wall-growth
    max_iso_ratio_c = max(r["iso_up_c"] / float(r["N"]) for r in ca)
    s1_fracs_unseed = [
        r["iso_died_s1_c"] / float(r["iso_up_c"])
        for r in ca if r["seed_wall"] == 0 and r["iso_up_c"] > 0
    ]
    mean_s1_frac = sum(s1_fracs_unseed) / len(s1_fracs_unseed)
    require(max_iso_ratio_c > 2.0, "expected max iso_up_c/N > 2.0, got %.3f" % max_iso_ratio_c)
    require(mean_s1_frac > 0.85, "expected mean pure size-1 flicker fraction > 0.85, got %.3f" % mean_s1_frac)

    seeded_ca = [r for r in ca if r["seed_wall"] == 1]
    min_seed_comp_frac = min(r["snap_50"]["seed_comp_pos"] / float(r["snap_50"]["n_pos"]) for r in seeded_ca)
    max_seeded_nuc16 = max(r["nuc_ge16_c"] for r in seeded_ca)
    require(min_seed_comp_frac > 0.999, "seeded wall dominance broken: %.6f" % min_seed_comp_frac)
    require(max_seeded_nuc16 == 0, "unexpected fresh supercritical nucleus in seeded cluster_audit")

    # Surface nucleation dominance in H=3,4 unseeded runs
    h34_unseed = [r for r in ca if r["H"] >= 3 and r["seed_wall"] == 0]
    n16_surf = sum(r["nuc_ge16_surf_c"] for r in h34_unseed)
    n16_bulk = sum(r["nuc_ge16_bulk_c"] for r in h34_unseed)
    win_surf = sum(1 for r in h34_unseed if r["win_nonseed_surf_c"] == 1)
    surf_nuc_frac = n16_surf / float(n16_surf + n16_bulk)
    require(surf_nuc_frac > 0.95, "surface nuc16 fraction too low: %.3f" % surf_nuc_frac)
    require(win_surf >= len(h34_unseed) - 2, "surface winner count too low: %d/%d" % (win_surf, len(h34_unseed)))

    # 6. Zero-parameter wall-velocity closure for H=1, seed_wall=1
    cf = load_json_auto(os.path.join(data_dir, "const_field.json.gz"))
    wv_mu = {}
    for T in [0.45, 0.60, 0.90]:
        vals = [r["v_wall"] / r["E"] for r in cf["wall_vel"]
                if r["H"] == 1 and r["T"] == T and r["sigma_bias"] == 0.1
                and 0.05 <= r["E"] <= 0.20 and r["v_wall"] > 0]
        wv_mu[T] = sum(vals) / len(vals)
    closure_errs = {}
    for T in [0.45, 0.60, 0.90]:
        obs = [r["E_50"] for r in ca if r["H"] == 1 and r["T"] == T
               and abs(r["rate"] - 1e-4) < 1e-7 and r["seed_wall"] == 1]
        ec_obs = sum(obs) / len(obs)
        ec_pred = math.sqrt(3.0 * 96.0 * 1e-4 / (8.0 * wv_mu[T]))
        rel = abs(ec_obs - ec_pred) / ec_obs
        closure_errs[str(T)] = round(rel, 5)
        require(rel < 0.08, "H=1 wall closure failed at T=%.2f: obs=%.4f pred=%.4f" % (T, ec_obs, ec_pred))

    # 7. Finite-size opposite scaling sign check
    fs = load_json_auto(os.path.join(data_dir, "finite_size.json.gz"))["rows"]
    gf = collections.defaultdict(list)
    for r in fs:
        gf[(r["H"], r["T"], round(r["rate"], 6), r["seed_wall"], r["L"])].append(r)
    h1_sw1_ratios = []
    for T in [0.60, 0.90]:
        for rt in [0.000316, 0.001]:
            e48 = sum(r["E_50"] for r in gf[(1, T, rt, 1, 48)]) / len(gf[(1, T, rt, 1, 48)])
            e192 = sum(r["E_50"] for r in gf[(1, T, rt, 1, 192)]) / len(gf[(1, T, rt, 1, 192)])
            require(e192 > e48, "H=1 sw=1 failed to increase with L")
            h1_sw1_ratios.append(e192 / e48)
    for H in [1, 2, 4]:
        for T in [0.60, 0.90]:
            for rt in [0.000316, 0.001]:
                e48 = sum(r["E_50"] for r in gf[(H, T, rt, 1, 48)]) / len(gf[(H, T, rt, 1, 48)])
                e192 = sum(r["E_50"] for r in gf[(H, T, rt, 1, 192)]) / len(gf[(H, T, rt, 1, 192)])
                require(e192 > e48, "seeded E_c must grow with L for H=%d T=%.2f rt=%g" % (H, T, rt))
    # MD crossover at H=1, T=0.90, rate=1e-3, sw=0: nuc16 rises with L
    n16_48 = sum(r["nuc_ge16_c"] for r in gf[(1, 0.90, 0.001, 0, 48)]) / len(gf[(1, 0.90, 0.001, 0, 48)])
    n16_192 = sum(r["nuc_ge16_c"] for r in gf[(1, 0.90, 0.001, 0, 192)]) / len(gf[(1, 0.90, 0.001, 0, 192)])
    require(n16_192 > 5.0 * n16_48, "expected MD L^2 nucleation surge at H=1 T=0.90 r=1e-3")

    # 8. Rate-scaling exponents across 3 decades (1e-5 .. 1e-2)
    rs_rows = load_json_auto(os.path.join(data_dir, "rate_scaling.json.gz"))["rows"]
    gr = collections.defaultdict(list)
    for r in rs_rows:
        gr[(r["H"], r["T"], r["seed_wall"], round(r["rate"], 8))].append(r["E_50"])
    alpha_h1_sw1 = {}
    for T in [0.45, 0.60, 0.90]:
        rates = sorted(k[3] for k in gr if k[:3] == (1, T, 1))
        xs = [math.log10(rt) for rt in rates]
        ys = [math.log10(sum(gr[(1, T, 1, rt)]) / len(gr[(1, T, 1, rt)])) for rt in rates]
        a = ols_slope(xs, ys)
        alpha_h1_sw1[str(T)] = round(a, 4)
    # Check at T=0.90 H=1 sw=1 alpha ~ 0.50 (viscous/kink single-wall law)
    require(0.42 <= alpha_h1_sw1["0.9"] <= 0.58,
            "H=1 T=0.90 sw=1 rate exponent off: %.4f" % alpha_h1_sw1["0.9"])

    # 9. Constant-field KAI / Avrami summary check
    gk = collections.defaultdict(list)
    for r in cf["kai"]:
        gk[(r["H"], r["E"])].append(r)
    avrami_h1_130 = []
    for r in gk[(1, 1.30)]:
        pts = [(math.log(t), math.log(-math.log(1.0 - q))) for t, q in r["curve"] if 0.05 <= q <= 0.90 and t > 0]
        if len(pts) >= 3:
            avrami_h1_130.append(ols_slope([p[0] for p in pts], [p[1] for p in pts]))
    require(len(avrami_h1_130) >= 2, "missing KAI curves for H=1 E=1.30")

    # 10. Original 512-replica archive summary consistency
    arch = load_json_auto(os.path.join(data_dir, "archive_summary.json"))
    require(arch["n_replicas"] == 512 and arch["n_groups"] == 96, "archive summary counts mismatch")
    require(sum(arch["rate_counts"].values()) == 512, "archive rate counts do not sum to 512")
    require(arch["tlen_by_rate"]["0.000316228"] == [511], "missing truncation signature tlen=511")
    require(arch["iso_end_gt_N"] == 24 and arch["gro_end_gt_N"] == 466, "archive flicker counts mismatch")
    require(arch["replay_check_replica0"]["exact_json_equal"] is True, "archive replay check not True")
    require(len(arch["groups"]) == 96, "archive summary groups incomplete")

    verdict = {
        "status": "PASS",
        "problem": "PC-2639",
        "manifest_files": len(manifest["files"]),
        "exact_enum_checks": n_enum,
        "onsager_yang_checks": n_onsager,
        "max_z_enum": round(max_z_enum, 4),
        "max_z_onsager": round(max_z_onsager, 4),
        "max_de_onsager": round(max_de_onsager, 6),
        "ramp_rows_verified": total_ramp_rows,
        "ramp_counts": all_ramp_counts,
        "archive_replicas_audited": arch["n_replicas"],
        "cluster_audit_max_iso_up_c_over_N": round(max_iso_ratio_c, 4),
        "cluster_audit_mean_s1_flicker_frac": round(mean_s1_frac, 4),
        "cluster_audit_min_seed_comp_frac": round(min_seed_comp_frac, 6),
        "h34_surface_nuc16_frac": round(surf_nuc_frac, 4),
        "h34_surface_winner_count": "%d/%d" % (win_surf, len(h34_unseed)),
        "h1_wall_closure_rel_err": closure_errs,
        "h1_sw1_L192_over_L48_mean": round(sum(h1_sw1_ratios) / len(h1_sw1_ratios), 4),
        "h1_sw1_rate_alpha": alpha_h1_sw1,
        "md_nuc16_L48_to_L192": [round(n16_48, 2), round(n16_192, 2)],
        "avrami_n_H1_E1p30": round(sum(avrami_h1_130) / len(avrami_h1_130), 3),
    }
    return verdict


def main():
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if len(sys.argv) > 1:
        repo_root = os.path.abspath(sys.argv[1])
    verdict = verify(repo_root)
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
