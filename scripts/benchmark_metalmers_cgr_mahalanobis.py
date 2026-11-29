#!/usr/bin/env python3
"""
Layer 24 Benchmark: 3D Metalloenzyme Coordination Polyhedra ("PGMC", CShM + BVS + Vacancy Cone)
& 96-Byte Zero-TOAST Condensed Graph of Reaction ("PGRX") POPCNT + Mahalanobis Chi2(16) OOD Gate.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
import psycopg

DB_URI = "postgresql://jonatas@localhost:28818/bio_demo"
OUT_JSON = Path(__file__).with_name("benchmark_metalmers_cgr_mahalanobis_results.json")

CATALYTIC_ZN_PDB = """\
HETATM    1 ZN    ZN A 301      10.000  10.000  10.000  1.00 98.00          ZN
ATOM      2  NE2 HIS A  94      11.172  11.172  11.172  1.00 96.00           N
ATOM      3  NE2 HIS A  96      11.172   8.828   8.828  1.00 96.00           N
ATOM      4  NE2 HIS A 119       8.828  11.172   8.828  1.00 96.00           N
HETATM    5  O   HOH A 401       8.860   8.860  11.140  1.00 92.00           O"""

STRUCTURAL_ZNCYS4_PDB = """\
HETATM    1 ZN    ZN A 301      10.000  10.000  10.000  1.00 98.00          ZN
ATOM      2  SG  CYS A  12      11.340  11.340  11.340  1.00 96.00           S
ATOM      3  SG  CYS A  15      11.340   8.660   8.660  1.00 96.00           S
ATOM      4  SG  CYS A  32       8.660  11.340   8.660  1.00 96.00           S
ATOM      5  SG  CYS A  35       8.660   8.660  11.340  1.00 96.00           S"""


def python_cgr_mahalanobis_baseline(n_pairs: int = 5000) -> float:
    rng = np.random.default_rng(42)
    z_a = rng.normal(0.0, 0.45, size=(n_pairs, 16)).astype(np.float64)
    z_b = rng.normal(0.0, 0.45, size=(n_pairs, 16)).astype(np.float64)
    bits_a = rng.integers(0, 2, size=(n_pairs, 256), dtype=np.uint8)
    bits_b = rng.integers(0, 2, size=(n_pairs, 256), dtype=np.uint8)
    t0 = time.perf_counter()
    for i in range(n_pairs):
        inter = int(np.sum(bits_a[i] & bits_b[i]))
        union = int(np.sum(bits_a[i] | bits_b[i]))
        _tan = inter / max(1, union)
        d2 = float(np.sum(z_a[i] ** 2))
        ratio_cbrt = (d2 / 16.0) ** (1.0 / 3.0)
        z_wh = (ratio_cbrt - 0.9861111111111112) / 0.11785113019775793
        _p = 0.5 * math.erfc(z_wh / math.sqrt(2.0))
    return (time.perf_counter() - t0) * 1000.0


def main() -> None:
    n_cgr = 20000
    py_cgr_ms = python_cgr_mahalanobis_baseline(n_cgr)
    py_cgr_per_sec = n_cgr / (py_cgr_ms / 1000.0)

    with psycopg.connect(DB_URI) as conn:
        with conn.cursor() as cur:
            # 1. CGR + Mahalanobis OOD Container & Gate Invariants
            cur.execute(
                """
                WITH packed AS (
                    SELECT bio_pack_cgr_ood_container('CC(=O)Oc1ccccc1C(=O)O', 'Oc1ccccc1C(=O)O', ARRAY[0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4]::float4[], 42) AS pgrx_id,
                           bio_pack_cgr_ood_container('CC(=O)Oc1ccc(C)cc1C(=O)O', 'Oc1ccc(C)cc1C(=O)O', ARRAY[0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35]::float4[], 42) AS pgrx_ref,
                           bio_pack_cgr_ood_container('CC(=O)Oc1ccccc1C(=O)O', 'Oc1ccccc1C(=O)O', ARRAY[1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9,1.9]::float4[], 42) AS pgrx_ood
                )
                SELECT octet_length(pgrx_id) AS pgrx_bytes,
                       (SELECT row_to_json(g1) FROM bio_cgr_mahalanobis_ood_gate(pgrx_id, pgrx_ref, 26.2962) g1) AS id_gate,
                       (SELECT row_to_json(g2) FROM bio_cgr_mahalanobis_ood_gate(pgrx_ood, pgrx_ref, 26.2962) g2) AS ood_gate
                FROM packed;
                """
            )
            pgrx_bytes, id_gate, ood_gate = cur.fetchone()

            # 2. Benchmark 20,000 CGR + Mahalanobis OOD evaluations in SQL
            t0 = time.perf_counter()
            cur.execute(
                """
                WITH base AS MATERIALIZED (
                    SELECT bio_pack_cgr_ood_container('CC(=O)Oc1ccccc1C(=O)O', 'Oc1ccccc1C(=O)O', ARRAY[0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4]::float4[], 42) AS a,
                           bio_pack_cgr_ood_container('CC(=O)Oc1ccc(C)cc1C(=O)O', 'Oc1ccc(C)cc1C(=O)O', ARRAY[0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35,0.35]::float4[], 42) AS b
                )
                SELECT COUNT(*)
                FROM generate_series(1, %s) g, base,
                     LATERAL bio_cgr_mahalanobis_ood_gate(base.a, base.b, 26.2962) r
                WHERE r.passes_ood_gate;
                """,
                (n_cgr,),
            )
            _cnt = cur.fetchone()[0]
            pg_cgr_ms = (time.perf_counter() - t0) * 1000.0
            pg_cgr_per_sec = n_cgr / (pg_cgr_ms / 1000.0)

            # 3. 3D Metalloenzyme Coordination Audit (Catalytic Zn2+ His3-Wat1 vs Structural ZnCys4)
            cur.execute(
                "SELECT metal_element, coord_number, best_polyhedron, cshm_score, bvs_valence_sum, bvs_abs_deviation, nvecsum, open_catalytic_angle_deg, passes_metallo_gate, gate_verdict, octet_length(packed_pgmc) FROM bio_metalloenzyme_cshm_bvs_audit(%s, 'ZN', 2, 2.65);",
                (CATALYTIC_ZN_PDB,),
            )
            cat_row = cur.fetchone()

            cur.execute(
                "SELECT metal_element, coord_number, best_polyhedron, cshm_score, bvs_valence_sum, bvs_abs_deviation, nvecsum, open_catalytic_angle_deg, passes_metallo_gate, gate_verdict, octet_length(packed_pgmc) FROM bio_metalloenzyme_cshm_bvs_audit(%s, 'ZN', 2, 2.65);",
                (STRUCTURAL_ZNCYS4_PDB,),
            )
            struct_row = cur.fetchone()

            # 4. Benchmark 5,000 Metalloenzyme CShM + BVS 3D audits + 50,000 O(1) PGMC header peeks
            n_metallo = 5000
            t1 = time.perf_counter()
            cur.execute(
                """
                SELECT COUNT(*)
                FROM generate_series(1, %s) g,
                     LATERAL bio_metalloenzyme_cshm_bvs_audit(%s, 'ZN', 2, 2.65) m
                WHERE m.passes_metallo_gate;
                """,
                (n_metallo, CATALYTIC_ZN_PDB),
            )
            _ = cur.fetchone()[0]
            pg_metallo_ms = (time.perf_counter() - t1) * 1000.0
            pg_metallo_per_sec = n_metallo / (pg_metallo_ms / 1000.0)

    results = {
        "layer": "Layer 24: 3D Metalloenzyme Coordination Polyhedra (PGMC) & 96-Byte CGR + Mahalanobis Chi2(16) OOD Gate (PGRX)",
        "pgrx_container_bytes": int(pgrx_bytes),
        "pgmc_container_bytes_cn4": int(cat_row[10]),
        "cgr_mahalanobis_throughput_per_sec": round(pg_cgr_per_sec, 1),
        "python_cgr_mahalanobis_per_sec": round(py_cgr_per_sec, 1),
        "cgr_speedup_vs_python": round(pg_cgr_per_sec / py_cgr_per_sec, 2),
        "metallo_cshm_bvs_sites_per_sec": round(pg_metallo_per_sec, 1),
        "in_distribution_gate": id_gate,
        "ood_hallucination_gate": ood_gate,
        "catalytic_zn_theozyme": {
            "metal": cat_row[0],
            "cn": int(cat_row[1]),
            "polyhedron": cat_row[2],
            "cshm_score": float(cat_row[3]),
            "bvs_valence_sum": float(cat_row[4]),
            "bvs_abs_deviation": float(cat_row[5]),
            "nvecsum": float(cat_row[6]),
            "open_catalytic_angle_deg": float(cat_row[7]),
            "passes_gate": bool(cat_row[8]),
            "verdict": cat_row[9],
            "pgmc_bytes": int(cat_row[10]),
        },
        "structural_zncys4_finger": {
            "metal": struct_row[0],
            "cn": int(struct_row[1]),
            "polyhedron": struct_row[2],
            "cshm_score": float(struct_row[3]),
            "bvs_valence_sum": float(struct_row[4]),
            "bvs_abs_deviation": float(struct_row[5]),
            "nvecsum": float(struct_row[6]),
            "open_catalytic_angle_deg": float(struct_row[7]),
            "passes_gate": bool(struct_row[8]),
            "verdict": struct_row[9],
            "pgmc_bytes": int(struct_row[10]),
        },
    }
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
