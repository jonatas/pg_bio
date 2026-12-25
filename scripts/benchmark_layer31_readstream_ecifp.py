#!/usr/bin/env python3
"""Benchmark Layer 31: PG 19 Elastic AIO ReadStream & ECIFP 3D Interaction Fingerprints.

Spins up an isolated temporary PostgreSQL 19.0 cluster (`io_method = worker`,
`io_min_workers = 2`, `io_max_workers = 8`, `io_combine_limit = 16`,
`shared_buffers = '16MB'`) so the live `bio_demo` swarm is never disturbed.
"""

from __future__ import annotations

import json
import random
import shutil
import socket
import subprocess
import tempfile
import time
from pathlib import Path

import psycopg

PG_BIN = Path.home() / ".pgrx" / "19.0" / "pgrx-install" / "bin"
RESULTS_PATH = Path(__file__).with_name("benchmark_layer31_readstream_ecifp_results.json")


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
            f"shared_buffers = '16MB'\n"
            f"io_method = 'worker'\n"
            f"io_min_workers = 2\n"
            f"io_max_workers = 8\n"
            f"io_combine_limit = 16\n"
            f"track_io_timing = on\n"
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
    tmpdir = Path(tempfile.mkdtemp(prefix="pg_bio_l31_bench_"))
    pgdata = None
    try:
        pgdata, port, dsn = start_temp_pg(tmpdir)
        with psycopg.connect(dsn, autocommit=True) as conn:
            conn.execute("CREATE EXTENSION pg_bio CASCADE;")
            pg_ver = conn.execute("SHOW server_version;").fetchone()[0]
            ext_ver = conn.execute("SELECT pg_bio_version();").fetchone()[0]

            # ------------------------------------------------------------
            # 1. PG 19 ReadStream Batch AIO vs Synchronous ReadBuffer (QD=1)
            # ------------------------------------------------------------
            conn.execute("""
                CREATE TABLE bench_rs_heap AS
                SELECT g,
                       (ARRAY(SELECT (sin((g * 0.13 + i * 0.07)::float8))::float4 FROM generate_series(1, 128) i))::halfvec(128) AS emb,
                       repeat('ACDEFGHIKLMNPQRSTVWY', 45) AS pad
                FROM generate_series(1, 30000) g;
            """)
            conn.execute("CHECKPOINT;")
            nblocks = conn.execute("SELECT pg_relation_size('bench_rs_heap') / current_setting('block_size')::int;").fetchone()[0]
            rng = random.Random(42)
            sample_blks = rng.sample(range(nblocks), min(3000, nblocks))
            # Shuffle to simulate random candidate posting hits (ReadStream sorts & combines)
            rng.shuffle(sample_blks)

            # Warmup schema & catalogs
            conn.execute("SELECT * FROM bio_readstream_benchmark_mode('bench_rs_heap'::regclass, ARRAY[0,1]::int4[], true);").fetchone()

            # Sync ReadBuffer (QD=1)
            rs_sync = conn.execute(
                "SELECT mode, unique_blocks, valid_blocks, elapsed_ms "
                "FROM bio_readstream_benchmark_mode('bench_rs_heap'::regclass, %s::int4[], false);",
                (sample_blks,),
            ).fetchone()

            # PG 19 ReadStream Batch AIO (restart to keep buffer cache state fair)
            stop_temp_pg(pgdata)
            subprocess.run(
                [str(PG_BIN / "pg_ctl"), "-D", str(pgdata), "-l", str(tmpdir / "pg.log"), "start"],
                check=True,
                capture_output=True,
            )
            with psycopg.connect(dsn, autocommit=True) as conn2:
                rs_aio = conn2.execute(
                    "SELECT mode, unique_blocks, valid_blocks, elapsed_ms "
                    "FROM bio_readstream_benchmark_mode('bench_rs_heap'::regclass, %s::int4[], true);",
                    (sample_blks,),
                ).fetchone()

                # Warm-cache EXPLAIN (ANALYZE, BUFFERS, IO) verification & exact halfvec recall parity
                tids_rows = conn2.execute("SELECT ctid::text FROM bench_rs_heap ORDER BY g LIMIT 500;").fetchall()
                tids = [r[0] for r in tids_rows]
                q_vec = conn2.execute("SELECT (ARRAY(SELECT (sin((42 * 0.13 + i * 0.07)::float8))::float4 FROM generate_series(1, 128) i));").fetchone()[0]

                t0 = time.perf_counter()
                rerank_rows = conn2.execute(
                    "SELECT rank, ctid::text, cosine_distance, tids_scanned, unique_blocks "
                    "FROM bio_readstream_rerank_halfvec_tids('bench_rs_heap'::regclass, %s::tid[], 2::smallint, %s::real[], 10);",
                    (tids, q_vec),
                ).fetchall()
                t_rerank_ms = (time.perf_counter() - t0) * 1000.0

                exact_rows = conn2.execute(
                    "SELECT ctid::text, (emb <=> %s::halfvec(128))::float8 AS dist "
                    "FROM bench_rs_heap WHERE ctid = ANY(%s::tid[]) ORDER BY dist ASC LIMIT 10;",
                    (q_vec, tids),
                ).fetchall()

                explain_io = conn2.execute(
                    "EXPLAIN (ANALYZE, BUFFERS, IO) "
                    "SELECT count(*) FROM bio_readstream_prefetch_blocks('bench_rs_heap'::regclass, %s::int4[]);",
                    (sample_blks[:500],),
                ).fetchall()

                rs_tids = [r[1] for r in rerank_rows]
                ex_tids = [r[0] for r in exact_rows]
                recall_pct = 100.0 * len(set(rs_tids) & set(ex_tids)) / max(1, len(ex_tids))
                max_dist_err = max(abs(r[2] - e[1]) for r, e in zip(rerank_rows, exact_rows))

                # ------------------------------------------------------------
                # 2. ECIFP 1024-bit Protein-Ligand Interaction Fingerprints
                # ------------------------------------------------------------
                conn2.execute("""
                    CREATE UNLOGGED TABLE bench_ecifp AS
                    SELECT p AS pocket_id,
                           bio_ecifp_encode_contacts(
                               ARRAY(SELECT ((p * 7 + c * 13) % 400)::int4 FROM generate_series(1, 24) c),
                               ARRAY(SELECT ((p * 11 + c * 17) % 200)::int4 FROM generate_series(1, 24) c),
                               ARRAY(SELECT (1 << ((p + c) % 15))::int4 FROM generate_series(1, 24) c),
                               2::smallint
                           ) AS fp
                    FROM generate_series(1, 500) p;
                """)
                avg_bytes = conn2.execute("SELECT avg(pg_column_size(fp)) FROM bench_ecifp;").fetchone()[0]
                n_rules = conn2.execute("SELECT count(*) FROM bio_arpeggio_interaction_rules;").fetchone()[0]

                # 250,000 Tanimoto <%> comparisons (500 x 500)
                t0 = time.perf_counter()
                n_eq = conn2.execute(
                    "SELECT count(*) FROM bench_ecifp a CROSS JOIN bench_ecifp b WHERE (a.fp <%> b.fp) <= 0.55;"
                ).fetchone()[0]
                t_ecifp_ms = (time.perf_counter() - t0) * 1000.0
                total_pairs = 500 * 500

        results = {
            "layer": "Layer 31: PG 19 Elastic AIO ReadStream & ECIFP 3D Protein-Ligand Interaction Fingerprints (bioRxiv 2026.04.17.719144)",
            "environment": {
                "postgres_version": pg_ver,
                "pg_bio_version": ext_ver,
                "io_method": "worker",
                "io_workers_range": "2..8",
                "io_combine_limit": 16,
                "shared_buffers": "16MB",
            },
            "readstream_aio_vs_sync_readbuffer": {
                "heap_blocks_total": int(nblocks),
                "unique_blocks_sampled": int(rs_aio[1]),
                "valid_blocks": int(rs_aio[2]),
                "sync_readbuffer_qd1_ms": round(float(rs_sync[3]), 3),
                "pg19_readstream_batch_aio_ms": round(float(rs_aio[3]), 3),
                "speedup": round(float(rs_sync[3]) / max(float(rs_aio[3]), 1e-6), 2),
                "explain_io_sample": [r[0] for r in explain_io[:6]],
            },
            "readstream_halfvec_rerank": {
                "tids_reranked": 500,
                "unique_blocks": int(rerank_rows[0][4]) if rerank_rows else 0,
                "elapsed_ms": round(t_rerank_ms, 3),
                "top10_recall_pct": round(recall_pct, 2),
                "max_cosine_dist_error": round(float(max_dist_err), 8),
            },
            "ecifp_1024b_popcnt": {
                "arpeggio_rules_catalog": int(n_rules),
                "inline_bytes_avg": round(float(avg_bytes), 1),
                "pairs_compared": total_pairs,
                "equivalent_matches": int(n_eq),
                "elapsed_ms": round(t_ecifp_ms, 3),
                "pairs_per_sec": round(total_pairs / (t_ecifp_ms / 1000.0), 1),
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
