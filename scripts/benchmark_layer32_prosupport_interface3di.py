#!/usr/bin/env python3
"""Benchmark Layer 32: PROSUPPORT Plan-Time SMILES Folding, Dependency-Free GiST Tether Index,
and Foldseek-Interface Discontinuous 3D PPI Linearization (bioRxiv 2026.08.24.746585).

Runs in an isolated temporary PostgreSQL 19.0 cluster so the live `bio_demo` swarm is untouched.
"""

from __future__ import annotations

import json
import shutil
import socket
import subprocess
import tempfile
import time
from pathlib import Path

import psycopg

PG_BIN = Path.home() / ".pgrx" / "19.0" / "pgrx-install" / "bin"
RESULTS_PATH = Path(__file__).with_name("benchmark_layer32_prosupport_interface3di_results.json")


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
        f.write(
            f"\nport = {port}\n"
            f"listen_addresses = '127.0.0.1'\n"
            f"unix_socket_directories = '{tmpdir}'\n"
            f"shared_buffers = '64MB'\n"
        )
    subprocess.run(
        [str(PG_BIN / "pg_ctl"), "-D", str(pgdata), "-l", str(tmpdir / "pg.log"), "start"],
        check=True,
        capture_output=True,
    )
    return pgdata, port, f"postgresql://postgres@127.0.0.1:{port}/postgres"


def stop_temp_pg(pgdata: Path) -> None:
    subprocess.run([str(PG_BIN / "pg_ctl"), "-D", str(pgdata), "-m", "immediate", "stop"], capture_output=True)


def main() -> None:
    tmpdir = Path(tempfile.mkdtemp(prefix="pg_bio_l32_bench_"))
    pgdata = None
    try:
        pgdata, port, dsn = start_temp_pg(tmpdir)
        with psycopg.connect(dsn, autocommit=True) as conn:
            conn.execute("CREATE EXTENSION pg_bio CASCADE;")
            pg_ver = conn.execute("SHOW server_version;").fetchone()[0]
            has_prosupport = conn.execute(
                "SELECT prosupport <> 0 FROM pg_proc WHERE proname = 'bio_enzref_flux_rank_smiles';"
            ).fetchone()[0]

            # ------------------------------------------------------------
            # 1. PROSUPPORT Plan-Time SMILES Folding vs Per-Row Parsing
            # ------------------------------------------------------------
            conn.execute("""
                CREATE UNLOGGED TABLE bench_enz AS
                SELECT g,
                       ARRAY(SELECT sin((g * 0.13 + i * 0.01)::float8)::float4 FROM generate_series(1, 1280) i) AS v,
                       'CC(=O)O.O>>CC(=O)O'::text AS rxn_col
                FROM generate_series(1, 2000) g;
            """)
            # Warmup
            conn.execute("SELECT sum(bio_enzref_flux_rank_smiles(v, 'CC(=O)O.O>>CC(=O)O')) FROM bench_enz;").fetchone()

            explain_rewrite = [
                r[0]
                for r in conn.execute(
                    "EXPLAIN (VERBOSE) SELECT bio_enzref_flux_rank_smiles(v, 'CC(=O)O.O>>CC(=O)O') FROM bench_enz;"
                ).fetchall()
            ]
            rewritten = any("bio_enzref_flux_rank_prevec_checked" in line for line in explain_rewrite)

            # 20,000 rows: constant literal (PROSUPPORT folded!) vs dynamic column (un-folded O(N) parse)
            t0 = time.perf_counter()
            s_folded = conn.execute(
                "SELECT sum(bio_enzref_flux_rank_smiles(v, 'CC(=O)O.O>>CC(=O)O')) FROM bench_enz CROSS JOIN generate_series(1, 10);"
            ).fetchone()[0]
            t_folded_ms = (time.perf_counter() - t0) * 1000.0

            t0 = time.perf_counter()
            s_unfolded = conn.execute(
                "SELECT sum(bio_enzref_flux_rank_smiles(v, rxn_col)) FROM bench_enz CROSS JOIN generate_series(1, 10);"
            ).fetchone()[0]
            t_unfolded_ms = (time.perf_counter() - t0) * 1000.0

            # ------------------------------------------------------------
            # 2. Dependency-Free Composite GiST Tether Index (no btree_gist!)
            # ------------------------------------------------------------
            conn.execute("""
                CREATE UNLOGGED TABLE bench_tethers AS
                SELECT g,
                       (g % 64)::int4 AS l2_centroid,
                       int4range((g % 90)::int4, (g % 90 + 10)::int4, '[)') AS win_range
                FROM generate_series(1, 20000) g;
                CREATE INDEX idx_bench_tethers_gist ON bench_tethers
                USING gist (int4range(l2_centroid, l2_centroid, '[]'), win_range);
                ANALYZE bench_tethers;
            """)
            t0 = time.perf_counter()
            explain_gist = [
                r[0]
                for r in conn.execute(
                    "EXPLAIN (ANALYZE, BUFFERS) "
                    "SELECT count(*) FROM bench_tethers "
                    "WHERE int4range(l2_centroid, l2_centroid, '[]') && int4range(7, 7, '[]') "
                    "  AND win_range >> '[10,20)'::int4range;"
                ).fetchall()
            ]
            t_gist_ms = (time.perf_counter() - t0) * 1000.0
            used_gist = any("idx_bench_tethers_gist" in line for line in explain_gist)

            # ------------------------------------------------------------
            # 3. Foldseek-Interface BioInterface3Di <|> Throughput
            # ------------------------------------------------------------
            conn.execute("""
                CREATE UNLOGGED TABLE bench_intf AS
                SELECT p AS cid,
                       bio_interface_3di_linearize(
                           ARRAY(SELECT (c * 5 + (p % 3))::int4 FROM generate_series(1, 12) c),
                           substr('ACDEFGHIKLMNPQRSTVWYACDEFG', (p % 10) + 1, 12),
                           ARRAY(SELECT (c * 4 + (p % 5))::int4 FROM generate_series(1, 12) c),
                           substr('HIKLMNPQRSTVWYACDEFGHIKLMN', (p % 10) + 1, 12)
                       ) AS intf
                FROM generate_series(1, 500) p;
            """)
            avg_bytes = conn.execute("SELECT avg(pg_column_size(intf)) FROM bench_intf;").fetchone()[0]
            n_profiles = conn.execute("SELECT count(*) FROM bio_interface_cutoff_profiles;").fetchone()[0]

            t0 = time.perf_counter()
            n_hits = conn.execute(
                "SELECT count(*) FROM bench_intf a CROSS JOIN bench_intf b WHERE (a.intf <|> b.intf) <= 0.35;"
            ).fetchone()[0]
            t_intf_ms = (time.perf_counter() - t0) * 1000.0
            total_pairs = 500 * 500

        results = {
            "layer": "Layer 32: PROSUPPORT Plan-Time SMILES Folding, Composite GiST Tether Helpers & Foldseek-Interface (bioRxiv 2026.08.24.746585)",
            "environment": {"postgres_version": pg_ver, "prosupport_registered": bool(has_prosupport)},
            "prosupport_smiles_folding": {
                "rows_evaluated": 20000,
                "explain_rewritten_to_prevec": bool(rewritten),
                "folded_const_ms": round(t_folded_ms, 3),
                "unfolded_dynamic_ms": round(t_unfolded_ms, 3),
                "speedup": round(t_unfolded_ms / max(t_folded_ms, 1e-6), 2),
                "parity_abs_diff": round(abs(float(s_folded) - float(s_unfolded)), 8),
            },
            "composite_gist_tether_index": {
                "rows": 20000,
                "uses_gist_index": bool(used_gist),
                "elapsed_ms": round(t_gist_ms, 3),
                "explain_sample": explain_gist[:5],
            },
            "foldseek_interface_3di": {
                "cutoff_profiles_catalog": int(n_profiles),
                "inline_bytes_avg": round(float(avg_bytes), 1),
                "pairs_compared": total_pairs,
                "matches_le_0_35": int(n_hits),
                "elapsed_ms": round(t_intf_ms, 3),
                "pairs_per_sec": round(total_pairs / (t_intf_ms / 1000.0), 1),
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
