#!/usr/bin/env python3
"""
Layer 25 Benchmark: Orthosterically-Conditioned Allosteric Contact-Graph Widest-Path
Conductance (F_{1->k}), Local Energetic Frustration Pathways ("PGAL") &
Thread-Local 16-Slot Zero-Copy Container Header Memoization Cache.
"""
import json
import math
import time
from pathlib import Path
import psycopg

DB_URI = "postgresql://jonatas@localhost:28818/bio_demo"
OUT_JSON = Path(__file__).with_name("benchmark_allosteric_pgal_cache_results.json")


def build_coupled_and_decoupled_pdbs():
    lines_coupled = []
    lines_decoupled = []
    serial = 1
    pk1_core = [
        ("TRP", 10, (6.2, 10.0, 10.0)),
        ("PHE", 11, (13.8, 10.0, 10.0)),
        ("TYR", 12, (10.0, 6.2, 10.0)),
        ("VAL", 13, (10.0, 13.8, 10.0)),
        ("LEU", 14, (10.0, 10.0, 6.2)),
        ("ILE", 15, (10.0, 10.0, 13.8)),
        ("HIS", 16, (7.3, 7.3, 10.0)),
        ("ASP", 17, (12.7, 12.7, 10.0)),
        ("MET", 18, (7.3, 12.7, 10.0)),
        ("VAL", 19, (12.7, 7.3, 10.0)),
    ]
    for rname, rseq, center in pk1_core:
        for aname, off, elem in [
            ("N", (-1.2, 0.0, 0.0), "N"),
            ("CA", (0.0, 0.0, 0.0), "C"),
            ("C", (1.2, 0.0, 0.0), "C"),
            ("O", (1.5, 1.1, 0.0), "O"),
            ("CB", (0.0, -1.3, 0.4), "C"),
            ("CG", (0.4, -2.2, -0.5), "C"),
        ]:
            row = f"ATOM  {serial:5d} {aname:<4s} {rname:3s} A{rseq:4d}    {center[0]+off[0]:8.3f}{center[1]+off[1]:8.3f}{center[2]+off[2]:8.3f}  1.00 96.50          {elem:>2s}"
            lines_coupled.append(row)
            lines_decoupled.append(row)
            serial += 1

    relay_bridge = [
        ("HIS", 25, (16.5, 10.0, 10.0)),
        ("ASP", 26, (20.0, 10.2, 10.0)),
        ("TYR", 27, (23.5, 9.8, 10.0)),
        ("GLU", 28, (26.8, 10.0, 10.0)),
    ]
    for rname, rseq, center in relay_bridge:
        for aname, off, elem in [
            ("N", (-1.2, 0.0, 0.0), "N"),
            ("CA", (0.0, 0.0, 0.0), "C"),
            ("C", (1.2, 0.0, 0.0), "C"),
            ("O", (1.5, 1.1, 0.0), "O"),
        ]:
            row = f"ATOM  {serial:5d} {aname:<4s} {rname:3s} A{rseq:4d}    {center[0]+off[0]:8.3f}{center[1]+off[1]:8.3f}{center[2]+off[2]:8.3f}  1.00 78.00          {elem:>2s}"
            lines_coupled.append(row)
            serial += 1

    pk2_allo = [
        ("GLY", 40, (28.2, 10.0, 10.0)),
        ("SER", 41, (35.8, 10.0, 10.0)),
        ("PRO", 42, (32.0, 6.2, 10.0)),
        ("ASP", 43, (32.0, 13.8, 10.0)),
        ("ASN", 44, (32.0, 10.0, 6.2)),
        ("GLU", 45, (32.0, 10.0, 13.8)),
        ("HIS", 46, (29.3, 7.3, 10.0)),
        ("TYR", 47, (34.7, 12.7, 10.0)),
    ]
    for rname, rseq, center in pk2_allo:
        for aname, off, elem in [
            ("N", (-1.2, 0.0, 0.0), "N"),
            ("CA", (0.0, 0.0, 0.0), "C"),
            ("C", (1.2, 0.0, 0.0), "C"),
            ("O", (1.5, 1.1, 0.0), "O"),
            ("CB", (0.0, -1.3, 0.4), "C"),
        ]:
            row = f"ATOM  {serial:5d} {aname:<4s} {rname:3s} A{rseq:4d}    {center[0]+off[0]:8.3f}{center[1]+off[1]:8.3f}{center[2]+off[2]:8.3f}  1.00 62.00          {elem:>2s}"
            lines_coupled.append(row)
            lines_decoupled.append(row)
            serial += 1

    return "\n".join(lines_coupled), "\n".join(lines_decoupled)


def python_widest_path_baseline(pdb_text: str, n_runs: int = 500) -> float:
    t0 = time.perf_counter()
    for _ in range(n_runs):
        ca = []
        for line in pdb_text.splitlines():
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                ca.append((x, y, z))
        n = len(ca)
        adj = [[] for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                d = math.sqrt((ca[i][0] - ca[j][0]) ** 2 + (ca[i][1] - ca[j][1]) ** 2 + (ca[i][2] - ca[j][2]) ** 2)
                if d <= 8.5:
                    w = math.exp(-max(0.0, d - 3.8) ** 2 / (2.0 * 3.2 ** 2))
                    adj[i].append((j, w))
                    adj[j].append((i, w))
        cap = [0.0] * n
        cap[0] = 1.0
        vis = [False] * n
        for _step in range(n):
            u = -1
            best = 0.0
            for v in range(n):
                if not vis[v] and cap[v] > best:
                    best = cap[v]
                    u = v
            if u < 0:
                break
            vis[u] = True
            for nb, w in adj[u]:
                if not vis[nb]:
                    c = min(cap[u], w * 0.965)
                    if c > cap[nb]:
                        cap[nb] = c
    return (time.perf_counter() - t0) * 1000.0


def main():
    coupled_pdb, decoupled_pdb = build_coupled_and_decoupled_pdbs()
    n_allo = 1000
    py_ms = python_widest_path_baseline(coupled_pdb, n_allo)
    py_per_sec = n_allo / (py_ms / 1000.0)

    with psycopg.connect(DB_URI) as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT distal_pocket_rank, distal_pocket_id, ortho_to_distal_dist_a,
                       pathway_hop_count, minimax_bottleneck_cap, bottleneck_residue,
                       mean_pathway_frustration, distal_cryptic_score,
                       allosteric_coupling_score, pathway_residues,
                       passes_allosteric_gate, allosteric_verdict,
                       octet_length(packed_pgal) AS pgal_bytes, packed_pgal
                FROM bio_allosteric_orthosteric_coupling(%s, 5, 8.5)
                ORDER BY allosteric_coupling_score DESC LIMIT 1;
                """,
                (coupled_pdb,),
            )
            c_row = cur.fetchone()
            pgal_bytes = bytes(c_row[13])

            cur.execute(
                """
                SELECT distal_pocket_rank, distal_pocket_id, ortho_to_distal_dist_a,
                       pathway_hop_count, minimax_bottleneck_cap,
                       allosteric_coupling_score, passes_allosteric_gate, allosteric_verdict
                FROM bio_allosteric_orthosteric_coupling(%s, 5, 8.5)
                ORDER BY allosteric_coupling_score DESC LIMIT 1;
                """,
                (decoupled_pdb,),
            )
            d_row = cur.fetchone()

            # Benchmark 1,000 allosteric contact-graph widest-path solves in SQL
            t0 = time.perf_counter()
            cur.execute(
                """
                SELECT COUNT(*)
                FROM generate_series(1, %s) g,
                     LATERAL bio_allosteric_orthosteric_coupling(%s, 5, 8.5) a
                WHERE a.passes_allosteric_gate;
                """,
                (n_allo, coupled_pdb),
            )
            _ = cur.fetchone()[0]
            pg_allo_ms = (time.perf_counter() - t0) * 1000.0
            pg_allo_per_sec = n_allo / (pg_allo_ms / 1000.0)

            # Benchmark 100,000 O(1) Thread-Local Cached Header Peeks (`bio_peek_container_fast`)
            n_peeks = 100000
            t1 = time.perf_counter()
            cur.execute(
                """
                SELECT COUNT(*), MAX(total_thread_cache_hits)
                FROM generate_series(1, %s) g,
                     LATERAL bio_peek_container_fast(
                         CASE WHEN g > 0 THEN %s::bytea ELSE ''::bytea END
                     ) p
                WHERE p.passes_quality_gate AND p.is_inline_zero_toast;
                """,
                (n_peeks, pgal_bytes),
            )
            _, total_cache_hits = cur.fetchone()
            pg_peek_ms = (time.perf_counter() - t1) * 1000.0
            pg_peek_per_sec = n_peeks / (pg_peek_ms / 1000.0)

    results = {
        "layer": "Layer 25: Orthosterically-Conditioned Allosteric Contact-Graph Widest-Path (PGAL) & Thread-Local Zero-Copy Header Cache",
        "pgal_container_bytes": int(c_row[12]),
        "allosteric_widest_path_solves_per_sec": round(pg_allo_per_sec, 1),
        "python_widest_path_solves_per_sec": round(py_per_sec, 1),
        "widest_path_speedup_vs_python": round(pg_allo_per_sec / py_per_sec, 2),
        "cached_container_header_peeks_per_sec": round(pg_peek_per_sec, 1),
        "total_thread_cache_hits": int(total_cache_hits),
        "coupled_allosteric_pocket": {
            "distal_rank": int(c_row[0]),
            "pocket_id": c_row[1],
            "ortho_to_distal_dist_a": float(c_row[2]),
            "hop_count": int(c_row[3]),
            "minimax_bottleneck_cap": float(c_row[4]),
            "bottleneck_residue": c_row[5],
            "mean_pathway_frustration": float(c_row[6]),
            "distal_cryptic_score": float(c_row[7]),
            "allosteric_coupling_score": float(c_row[8]),
            "pathway_residues": list(c_row[9]),
            "passes_gate": bool(c_row[10]),
            "verdict": c_row[11],
            "pgal_bytes": int(c_row[12]),
        },
        "decoupled_pocket_control": {
            "distal_rank": int(d_row[0]),
            "pocket_id": d_row[1],
            "ortho_to_distal_dist_a": float(d_row[2]),
            "hop_count": int(d_row[3]),
            "minimax_bottleneck_cap": float(d_row[4]),
            "allosteric_coupling_score": float(d_row[5]),
            "passes_gate": bool(d_row[6]),
            "verdict": d_row[7],
        },
    }
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
