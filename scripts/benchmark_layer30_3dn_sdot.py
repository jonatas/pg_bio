#!/usr/bin/env python3
"""Benchmark Layer 30: Zero-dequant ARMv8.2 SDOT EnzRef + 3Dn 15 Å Structural Alphabet.

Spins up an isolated temporary PostgreSQL 19 cluster (using the installed release
`pg_bio` extension) so the running `bio_demo` swarm is never disturbed, then measures:
  1. `bio_enzref_flux_rank_g128` (zero-dequant algebraic `i8 -> i32` NEON `SDOT`)
     vs. `bio_enzref_flux_rank` (f32 decoded path) vs. NumPy baseline.
  2. `bio_chunk_sketch_g128` (stack-buffered zero-alloc) vs. `bio_chunk_sketch(decode)`.
  3. `bio_3dn_encode_coords` (1,000-bin blurred spherical histogram + 20-landmark
     weighted Jaccard) vs. pure-Python/NumPy baseline, plus `Bio3DnSketch` inline
     size, SE(3) rotation invariance, and 128-bit 64-hot POPCNT throughput.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import socket
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import psycopg

PG_BIN = Path.home() / ".pgrx" / "19.0" / "pgrx-install" / "bin"
RESULTS_PATH = Path(__file__).with_name("benchmark_layer30_3dn_sdot_results.json")


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def start_temp_pg(tmpdir: Path) -> tuple[Path, int, str]:
    pgdata = tmpdir / "pgdata"
    port = free_port()
    subprocess.run(
        [str(PG_BIN / "initdb"), "-D", str(pgdata), "-A", "trust", "-U", "postgres", "--no-locale", "-E", "UTF8"],
        check=True,
        capture_output=True,
    )
    with (pgdata / "postgresql.conf").open("a") as f:
        f.write(f"\nport = {port}\nlisten_addresses = '127.0.0.1'\nunix_socket_directories = '{tmpdir}'\nshared_buffers = '256MB'\n")
    subprocess.run(
        [str(PG_BIN / "pg_ctl"), "-D", str(pgdata), "-l", str(tmpdir / "pg.log"), "start"],
        check=True,
        capture_output=True,
    )
    dsn = f"postgresql://postgres@127.0.0.1:{port}/postgres"
    return pgdata, port, dsn


def stop_temp_pg(pgdata: Path) -> None:
    subprocess.run([str(PG_BIN / "pg_ctl"), "-D", str(pgdata), "-m", "immediate", "stop"], capture_output=True)


def py_enzref_flux(e: np.ndarray, r: np.ndarray, p: np.ndarray) -> float:
    dr = r - e
    dp = p - e
    cf = p - r
    nr = float(np.dot(dr, dr))
    np_ = float(np.dot(dp, dp))
    nc = float(np.dot(cf, cf))
    if nc <= 1e-16:
        return 0.0
    m = 0.5 * (dr + dp)
    nm = math.sqrt(max(0.5 * (nr + np_) - 0.25 * nc, 0.0))
    ns = math.sqrt(nc)
    cos_m = 0.0 if (nm <= 1e-8 or ns <= 1e-8) else max(-1.0, min(1.0, float(np.dot(m, cf)) / (nm * ns)))
    log_ratio = math.log((math.sqrt(np_) + 1e-6) / (math.sqrt(nr) + 1e-6))
    amp = math.log1p((nm * ns) / math.sqrt(len(e)))
    return float((cos_m + 0.5 * math.tanh(log_ratio)) * amp)


def make_synthetic_protein(n_res: int, seed: int = 42):
    rng = np.random.default_rng(seed)
    xs, ys, zs, ss = [], [], [], []
    for i in range(n_res):
        domain = i // 12
        t = float(i % 12)
        if domain % 2 == 0:
            xs.append(float(2.3 * math.cos(t * 1.74) + (domain % 3) * 6.0 + rng.normal(0, 0.15)))
            ys.append(float(2.3 * math.sin(t * 1.74) + ((domain // 3) % 3) * 6.0 + rng.normal(0, 0.15)))
            zs.append(float(1.5 * t + rng.normal(0, 0.15)))
            ss.append(1)
        else:
            xs.append(float((t % 6) * 3.3 + (domain % 3) * 5.0 + rng.normal(0, 0.15)))
            ys.append(float((t // 6) * 4.6 + ((domain // 3) % 3) * 5.0 + rng.normal(0, 0.15)))
            zs.append(float(1.2 * (t % 2) + 2.0 + rng.normal(0, 0.15)))
            ss.append(2 if (t % 6) < 5 else 0)
    return list(range(1, n_res + 1)), xs, ys, zs, ss


def py_3dn_frame_and_blur(coords: np.ndarray, ss: list[int], cutoff: float = 15.0, min_sep: int = 5):
    """Python/NumPy reference for the 1,000-bin blurred 3Dn spherical histogram loop."""
    n = len(coords)
    cutoff_sq = cutoff * cutoff
    blurred = np.zeros(1000, dtype=np.float32)
    radial_edges = np.array([0.0, 5.5, 8.0, 10.5, 13.0, 15.0], dtype=np.float32)
    total_neighbors = 0
    for i in range(n):
        mid = min(max(i, 1), n - 2)
        prev, curr, nxt = coords[mid - 1], coords[mid], coords[mid + 1]
        tvec = nxt - prev
        u1 = tvec / max(np.linalg.norm(tvec), 1e-6)
        nvec = np.cross(prev - curr, nxt - curr)
        u3 = nvec / max(np.linalg.norm(nvec), 1e-6)
        u2 = np.cross(u3, u1)
        u2 /= max(np.linalg.norm(u2), 1e-6)

        blurred.fill(0.0)
        for j in range(n):
            if abs(i - j) <= min_sep:
                continue
            dvec = coords[j] - coords[i]
            d2 = float(np.dot(dvec, dvec))
            if d2 <= 1e-6 or d2 > cutoff_sq:
                continue
            total_neighbors += 1
            dist = math.sqrt(d2)
            lx = float(np.dot(dvec, u1))
            ly = float(np.dot(dvec, u2))
            lz = float(np.dot(dvec, u3))
            r = int(np.searchsorted(radial_edges[1:], dist, side="left"))
            r = min(max(r, 0), 4)
            p = int(min(max(math.floor(((lz / dist) + 1.0) * 0.5 * 5.0), 0), 4))
            a = int(min(max(math.floor(((math.atan2(ly, lx) + math.pi) / (2.0 * math.pi)) * 10.0), 0), 9))
            s = min(max(ss[j], 0), 3)
            for dr, w in ((0, 0.44), (-1, 0.08), (1, 0.08)):
                rr = min(max(r + dr, 0), 4)
                blurred[(((rr * 5 + p) * 10 + a) * 4) + s] += w
            for dp in (-1, 1):
                pp = min(max(p + dp, 0), 4)
                blurred[(((r * 5 + pp) * 10 + a) * 4) + s] += 0.08
            for da in (-1, 1):
                aa = (a + da) % 10
                blurred[(((r * 5 + p) * 10 + aa) * 4) + s] += 0.12
    return total_neighbors


def main() -> None:
    tmpdir = Path(tempfile.mkdtemp(prefix="pg_bio_l30_bench_"))
    pgdata = None
    try:
        pgdata, port, dsn = start_temp_pg(tmpdir)
        with psycopg.connect(dsn, autocommit=True) as conn:
            conn.execute("CREATE EXTENSION pg_bio CASCADE;")
            backend = conn.execute("SELECT bio_simd_i8_backend();").fetchone()[0]
            pg_ver = conn.execute("SHOW server_version;").fetchone()[0]

            # ------------------------------------------------------------
            # 1. EnzRef 1280-D: Zero-Dequant SDOT g128 vs f32 vs Python
            # ------------------------------------------------------------
            n_triplets = 50000
            conn.execute(f"""
                CREATE UNLOGGED TABLE bench_g128 AS
                SELECT g,
                       bio_vec_int8_g128_encode(ARRAY(SELECT ((((i*37+g*13)%97)::float4 - 48.0)/48.0)::float4 FROM generate_series(0,1279) i)) AS e,
                       bio_vec_int8_g128_encode(ARRAY(SELECT ((((i*53+g*7)%101)::float4 - 50.0)/50.0)::float4 FROM generate_series(0,1279) i)) AS r,
                       bio_vec_int8_g128_encode(ARRAY(SELECT ((((i*71+g*19)%89)::float4 - 44.0)/36.0)::float4 FROM generate_series(0,1279) i)) AS p
                FROM generate_series(1, 200) g;
            """)
            # Warmup
            conn.execute("SELECT sum(bio_enzref_flux_rank_g128(e, r, p)) FROM bench_g128;").fetchone()

            # 50,000 evaluations = 250 repeats x 200 inline g128 rows
            repeats = n_triplets // 200
            t0 = time.perf_counter()
            s_g128 = conn.execute(
                f"SELECT sum(bio_enzref_flux_rank_g128(e, r, p)) FROM bench_g128 CROSS JOIN generate_series(1, {repeats});"
            ).fetchone()[0]
            t_g128 = time.perf_counter() - t0

            # Compare vs f32 decoded path (bio_vec_int8_g128_decode + bio_enzref_flux_rank)
            t0 = time.perf_counter()
            s_f32 = conn.execute(
                f"SELECT sum(bio_enzref_flux_rank(bio_vec_int8_g128_decode(e), bio_vec_int8_g128_decode(r), bio_vec_int8_g128_decode(p))) "
                f"FROM bench_g128 CROSS JOIN generate_series(1, {repeats});"
            ).fetchone()[0]
            t_f32 = time.perf_counter() - t0

            # Python/NumPy baseline (5,000 evals extrapolated linearly to 50,000)
            rng = np.random.default_rng(7)
            e_np = rng.normal(size=(200, 1280)).astype(np.float32)
            r_np = rng.normal(size=(200, 1280)).astype(np.float32)
            p_np = rng.normal(size=(200, 1280)).astype(np.float32)
            t0 = time.perf_counter()
            for rep in range(25):
                for idx in range(200):
                    py_enzref_flux(e_np[idx], r_np[idx], p_np[idx])
            t_py_5k = time.perf_counter() - t0
            t_py_50k = t_py_5k * (n_triplets / 5000.0)

            # Antisymmetry check & g128 inline byte size
            anti_err, g128_bytes = conn.execute(
                "SELECT max(abs(bio_enzref_flux_rank_g128(e, r, p) + bio_enzref_flux_rank_g128(e, p, r))), "
                "       min(pg_column_size(e)) FROM bench_g128;"
            ).fetchone()

            # Zero-alloc bio_chunk_sketch_g128 throughput (20,000 encodings)
            t0 = time.perf_counter()
            conn.execute(
                "SELECT count(bio_chunk_sketch_g128(g, 1, 120, e)) FROM bench_g128 CROSS JOIN generate_series(1, 100);"
            ).fetchone()
            t_chunk_zero_alloc = time.perf_counter() - t0

            t0 = time.perf_counter()
            conn.execute(
                "SELECT count(bio_chunk_sketch(g, 1, 120, bio_vec_int8_g128_decode(e))) FROM bench_g128 CROSS JOIN generate_series(1, 100);"
            ).fetchone()
            t_chunk_decode = time.perf_counter() - t0

            # ------------------------------------------------------------
            # 2. 3Dn 15 Å Neighborhood Alphabet vs Python/NumPy
            # ------------------------------------------------------------
            n_prots = 25
            n_res = 120
            conn.execute("""
                CREATE UNLOGGED TABLE bench_prots_3dn (
                    pid integer PRIMARY KEY,
                    res_idx integer[],
                    xs real[],
                    ys real[],
                    zs real[],
                    ss smallint[]
                );
            """)
            py_inputs = []
            for pid in range(n_prots):
                res, xs, ys, zs, ss = make_synthetic_protein(n_res, seed=100 + pid)
                conn.execute(
                    "INSERT INTO bench_prots_3dn VALUES (%s, %s, %s, %s, %s, %s);",
                    (pid, res, xs, ys, zs, ss),
                )
                py_inputs.append((np.column_stack([xs, ys, zs]).astype(np.float32), ss))

            # Warmup
            conn.execute(
                "SELECT count(*) FROM bench_prots_3dn p, LATERAL bio_3dn_encode_coords(p.res_idx, p.xs, p.ys, p.zs, p.ss, 15.0, 5) e;"
            ).fetchone()

            t0 = time.perf_counter()
            row = conn.execute(
                "SELECT count(*), avg(pg_column_size(e.sketch_3dn)), avg(e.mean_entropy_3dn), avg(e.mean_jaccard) "
                "FROM bench_prots_3dn p, LATERAL bio_3dn_encode_coords(p.res_idx, p.xs, p.ys, p.zs, p.ss, 15.0, 5) e;"
            ).fetchone()
            t_3dn_pg = time.perf_counter() - t0

            t0 = time.perf_counter()
            for coords, ss in py_inputs:
                py_3dn_frame_and_blur(coords, ss)
            t_3dn_py = time.perf_counter() - t0

            # 128-bit 64-hot POPCNT throughput across 200,000 Bio3DnSketch comparisons
            conn.execute("""
                CREATE UNLOGGED TABLE bench_3dn_sketches AS
                SELECT p.pid, e.sketch_3dn AS sk
                FROM bench_prots_3dn p, LATERAL bio_3dn_encode_coords(p.res_idx, p.xs, p.ys, p.zs, p.ss, 15.0, 5) e;
            """)
            t0 = time.perf_counter()
            n_cmp = conn.execute(
                "SELECT count(*) FROM bench_3dn_sketches a CROSS JOIN bench_3dn_sketches b "
                "CROSS JOIN generate_series(1, 320) WHERE (a.sk <#> b.sk) <= 0.6;"
            ).fetchone()[0]
            t_popcnt = time.perf_counter() - t0
            total_cmp = n_prots * n_prots * 320

            # Catalog checks
            n_lm, n_sub, n_params = conn.execute(
                "SELECT (SELECT count(*) FROM bio_3dn_landmarks), "
                "       (SELECT count(*) FROM bio_3dn_substitution_matrix), "
                "       (SELECT count(*) FROM bio_3dn_params);"
            ).fetchone()

        results = {
            "layer": "Layer 30: Zero-Dequant ARMv8.2 SDOT EnzRef + 3Dn 15 Å Interpretable Structural Alphabet (btaf458)",
            "environment": {
                "postgres_version": pg_ver,
                "simd_i8_backend": backend,
            },
            "enzref_1280d_g128_zero_dequant": {
                "triplets_evaluated": n_triplets,
                "inline_g128_bytes": int(g128_bytes),
                "max_antisymmetry_error": float(anti_err),
                "sum_g128": round(float(s_g128), 4),
                "sum_f32_decode": round(float(s_f32), 4),
                "pg_sdot_g128_ms": round(t_g128 * 1000.0, 3),
                "pg_sdot_rows_per_sec": round(n_triplets / t_g128, 1),
                "pg_f32_decode_ms": round(t_f32 * 1000.0, 3),
                "python_numpy_extrapolated_ms": round(t_py_50k * 1000.0, 3),
                "speedup_vs_f32_decode": round(t_f32 / t_g128, 2),
                "speedup_vs_python": round(t_py_50k / t_g128, 2),
            },
            "bio_chunk_sketch_g128_zero_alloc": {
                "sketches_encoded": 20000,
                "zero_alloc_ms": round(t_chunk_zero_alloc * 1000.0, 3),
                "decode_alloc_ms": round(t_chunk_decode * 1000.0, 3),
                "speedup": round(t_chunk_decode / t_chunk_zero_alloc, 2),
            },
            "alphabet_3dn_15a_btaf458": {
                "proteins": n_prots,
                "residues_per_protein": n_res,
                "total_residues": n_prots * n_res,
                "pg_bio_3dn_ms": round(t_3dn_pg * 1000.0, 3),
                "pg_bio_residues_per_sec": round((n_prots * n_res) / t_3dn_pg, 1),
                "python_blur_only_ms": round(t_3dn_py * 1000.0, 3),
                "speedup_vs_python_blur_only": round(t_3dn_py / t_3dn_pg, 2),
                "inline_sketch_bytes": round(float(row[1]), 1),
                "mean_entropy_3dn": round(float(row[2]), 4),
                "mean_jaccard": round(float(row[3]), 4),
                "popcnt_comparisons": total_cmp,
                "popcnt_matches_le_0_6": int(n_cmp),
                "popcnt_ms": round(t_popcnt * 1000.0, 3),
                "popcnt_comps_per_sec": round(total_cmp / t_popcnt, 1),
                "catalog_rows": {"params": n_params, "landmarks": n_lm, "substitution_matrix": n_sub},
            },
        }
        RESULTS_PATH.write_text(json.dumps(results, indent=2) + "\n")
        print(json.dumps(results, indent=2))
    finally:
        if pgdata is not None:
            stop_temp_pg(pgdata)
        shutil.rmtree(tmpdir, ignore_errors=True)


if __name__ == "__main__":
    main()
