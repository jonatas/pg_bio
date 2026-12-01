# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "mcp[cli]>=1.2.0",
#     "psycopg[binary]>=3.1.0",
#     "pyyaml>=6.0",
# ]
# ///
"""
pg_bio + bio-pipelines Full-Surface Model Context Protocol (MCP) Server.

Exposes zero-setup, SQL-first computational biology, causal single-cell target ranking,
multi-state de novo binder counter-screening, air-gapped MS/MS dereplication,
21-check PoseBusters multi-pocket docking, and 48h RK4 bioprocess digital twins
to MCP-compliant agents (Claude Desktop, Claude Code, Antigravity, Cursor, Zed).
"""

from __future__ import annotations

import glob
import json
import os
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Optional

import psycopg
import yaml

try:
    from mcp.server.mcpserver import MCPServer
except ImportError:
    from mcp.server.fastmcp import FastMCP as MCPServer  # type: ignore[no-redef]

REPO_ROOT = Path(__file__).resolve().parent.parent
PGBIO_PY_DIR = REPO_ROOT / "pgbio-py"
if str(PGBIO_PY_DIR) not in sys.path:
    sys.path.insert(0, str(PGBIO_PY_DIR))

from pgbio import PgBioClient  # noqa: E402

DEFAULT_DB_URL = os.getenv(
    "PG_BIO_URL",
    os.getenv("DATABASE_URL", "postgresql://localhost:28818/bio_demo"),
)
DEFAULT_PIPELINES_ROOT = Path(
    os.getenv("BIO_PIPELINES_ROOT", str(REPO_ROOT.parent / "bio-pipelines"))
)

mcp = MCPServer("pg_bio Multiomics & BioHack Engine")

_esm_model = None
_esm_tokenizer = None


def _client(db_url: Optional[str] = None) -> PgBioClient:
    return PgBioClient(db_url or DEFAULT_DB_URL)


@mcp.tool()
def pgbio_capabilities_and_catalog(db_url: Optional[str] = None) -> Dict[str, Any]:
    """
    Introspects the connected PostgreSQL + pg_bio engine: installed SQL primitives,
    aggregates, custom types, official extension catalogs (indication hygiene, DepMap/decoy
    masks, CellChat ligand-receptor pairs, MS/MS neutral losses, BioStructure columns),
    and available ../bio-pipelines YAML digital twins.
    """
    conn_str = db_url or DEFAULT_DB_URL
    with psycopg.connect(conn_str) as conn:
        with conn.cursor() as cur:
            cur.execute("SELECT version();")
            pg_version = cur.fetchone()[0]

            cur.execute(
                """
                SELECT
                    (SELECT COUNT(*) FROM pg_proc p
                     JOIN pg_namespace n ON n.oid = p.pronamespace
                     WHERE n.nspname = 'public'
                       AND (p.probin LIKE '%%pg_bio%%'
                            OR p.oid IN (
                                SELECT d.objid FROM pg_depend d
                                JOIN pg_extension e ON e.oid = d.refobjid
                                WHERE e.extname = 'pg_bio'
                            ))
                       AND p.prokind = 'f') AS scalar_and_srf_fns,
                    (SELECT COUNT(*) FROM pg_proc p
                     JOIN pg_namespace n ON n.oid = p.pronamespace
                     WHERE n.nspname = 'public'
                       AND p.prokind = 'a'
                       AND (p.proname LIKE 'bio_%%'
                            OR p.oid IN (
                                SELECT d.objid FROM pg_depend d
                                JOIN pg_extension e ON e.oid = d.refobjid
                                WHERE e.extname = 'pg_bio'
                            ))) AS aggregates;
                """
            )
            fn_cnt, agg_cnt = cur.fetchone()

            catalogs: Dict[str, Any] = {}
            for tbl in (
                "bio_efo_indication_targets",
                "bio_gene_hygiene_masks",
                "bio_ligand_receptor_catalog",
                "bio_msms_neutral_losses",
            ):
                cur.execute("SELECT to_regclass(%s);", (f"public.{tbl}",))
                if cur.fetchone()[0] is not None:
                    cur.execute(f"SELECT COUNT(*) FROM {tbl};")
                    catalogs[tbl] = int(cur.fetchone()[0])
                else:
                    catalogs[tbl] = None

            cur.execute("SELECT to_regclass('public.bio_structure_columns');")
            if cur.fetchone()[0] is not None:
                cur.execute(
                    "SELECT table_schema, table_name, column_name, toast_storage_mode FROM bio_structure_columns;"
                )
                structure_cols = [
                    {
                        "schema": r[0],
                        "table": r[1],
                        "column": r[2],
                        "storage": r[3],
                    }
                    for r in cur.fetchall()
                ]
            else:
                structure_cols = []

    yaml_specs = []
    if DEFAULT_PIPELINES_ROOT.exists():
        for yf in sorted(glob.glob(str(DEFAULT_PIPELINES_ROOT / "*" / "*.yaml"))):
            yaml_specs.append(str(Path(yf).relative_to(DEFAULT_PIPELINES_ROOT)))

    return {
        "database_url": conn_str,
        "postgres_version": pg_version,
        "pg_bio_extension_functions": int(fn_cnt or 0),
        "pg_bio_extension_aggregates": int(agg_cnt or 0),
        "official_catalog_row_counts": catalogs,
        "bio_structure_columns": structure_cols,
        "bio_pipelines_root": str(DEFAULT_PIPELINES_ROOT),
        "bio_pipelines_yaml_specs": yaml_specs,
    }


@mcp.tool()
def pgbio_query_indication_hygiene_catalog(
    efo_id: str = "EFO_0003767",
    licensed_only: bool = False,
    max_promiscuity: int = 10,
    include_ligand_receptors: bool = True,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Queries pg_bio's official indication-specific clinical target catalog (`bio_efo_indication_targets`),
    DepMap essentiality & passive-decoy hygiene masks (`bio_gene_hygiene_masks`), and CellChat/Ramilowski
    ligand-receptor crosstalk pairs (`bio_ligand_receptor_catalog`).
    Prevents off-indication drug bugs (e.g., alopecia drugs outranking TNF in IBD).
    """
    client = _client(db_url)
    targets = client.query_efo_indication_targets(
        efo_id=efo_id,
        licensed_only=licensed_only,
        max_promiscuity=max_promiscuity,
    )
    lr_pairs: List[Dict[str, Any]] = []
    if include_ligand_receptors:
        with client._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT pair_id, ligand_gene, receptor_gene, pathway_name,
                           sender_archetype, receiver_archetype, source_db, prior_weight
                    FROM bio_ligand_receptor_catalog
                    ORDER BY prior_weight DESC, pair_id ASC;
                    """
                )
                lr_pairs = [
                    {
                        "pair_id": r[0],
                        "ligand_gene": r[1],
                        "receptor_gene": r[2],
                        "pathway_name": r[3],
                        "sender_archetype": r[4],
                        "receiver_archetype": r[5],
                        "source_db": r[6],
                        "prior_weight": float(r[7]),
                    }
                    for r in cur.fetchall()
                ]
    return {
        "efo_id": efo_id,
        "licensed_only": licensed_only,
        "clinical_targets": targets,
        "ligand_receptor_pairs": lr_pairs,
    }


@mcp.tool()
def pgbio_readonly_sql_explore(
    sql_query: str,
    max_rows: int = 50,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Executes an arbitrary SQL query inside a strict `READ ONLY` PostgreSQL transaction
    so agents can compose custom `pg_bio` relational pipelines (`bio_csr_pseudobulk_agg`,
    `BioResidueMask` `|`/`&`/`-`, GiST `@>`, PRISM `<=>`, `LATERAL` joins) safely.
    """
    conn_str = db_url or DEFAULT_DB_URL
    limit = max(1, min(int(max_rows), 500))
    with psycopg.connect(conn_str) as conn:
        conn.read_only = True
        with conn.cursor() as cur:
            cur.execute(sql_query)
            if cur.description is None:
                return {"columns": [], "row_count": 0, "rows": []}
            cols = [d.name for d in cur.description]
            fetched = cur.fetchmany(limit)
            rows = []
            for r in fetched:
                rows.append(
                    [
                        v.hex() if isinstance(v, (bytes, memoryview)) else v
                        for v in r
                    ]
                )
            return {
                "columns": cols,
                "row_count": len(rows),
                "truncated_at": limit,
                "rows": rows,
            }


@mcp.tool()
def pgbio_perturbation_causal_rank(
    candidates: List[Dict[str, Any]],
    healthy_centroid: List[float],
    diseased_centroid: List[float],
    calibration_threshold: float = 0.20,
    sensitivity_trials: int = 100,
    top_k: int = 25,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    End-to-end Helical-style single-cell target ranking & honesty audit (Layer 26):
    1. Scores each candidate's paired `ko_diseased_emb` + `oe_healthy_emb` via
       `bio_perturbation_reversion_contrast` (rejecting unidirectional passenger decoys).
    2. Calibrates empirical enrichment & decoy pass rate via `bio_decoy_fisher_calibration`.
    3. Joins official `bio_gene_hygiene_masks` to penalize pan-essential / artifact genes.
    4. Runs `bio_rank_sensitivity_audit` across Monte Carlo weight perturbations.

    Each item in `candidates` expects:
      `{"gene": "OSMR", "ko_emb": [...], "oe_emb": [...], "de_score": 0.85, "evidence_score": 0.70,
        "tractability_score": 0.80, "is_known_positive": false, "is_planted_decoy": false}`
    """
    client = _client(db_url)
    scored_genes: List[Dict[str, Any]] = []
    bi_scores: List[float] = []
    pos_flags: List[bool] = []
    decoy_flags: List[bool] = []

    with client._get_conn() as conn:
        with conn.cursor() as cur:
            cur.execute(
                "SELECT gene_symbol, is_pan_essential, is_artifact_family, is_passive_inflammation_decoy FROM bio_gene_hygiene_masks;"
            )
            hygiene_map = {
                r[0]: {
                    "is_pan_essential": bool(r[1]),
                    "is_artifact_family": bool(r[2]),
                    "catalog_decoy": bool(r[3]),
                }
                for r in cur.fetchall()
            }

    for item in candidates:
        gene = str(item["gene"])
        contrast = client.evaluate_perturbation_contrast(
            healthy_centroid=healthy_centroid,
            diseased_centroid=diseased_centroid,
            ko_diseased_emb=list(item["ko_emb"]),
            oe_healthy_emb=list(item["oe_emb"]),
        )
        hyg = hygiene_map.get(
            gene,
            {"is_pan_essential": False, "is_artifact_family": False, "catalog_decoy": False},
        )
        is_pos = bool(item.get("is_known_positive", False))
        is_dec = bool(item.get("is_planted_decoy", False)) or hyg["catalog_decoy"]

        bi_scores.append(contrast.bidirectional_causal_score)
        pos_flags.append(is_pos)
        decoy_flags.append(is_dec)

        scored_genes.append(
            {
                "gene": gene,
                "perturbation": {
                    k: (v.hex() if isinstance(v, bytes) else v)
                    for k, v in asdict(contrast).items()
                },
                "hygiene": hyg,
                "de_score": float(item.get("de_score", 0.0)),
                "evidence_score": float(item.get("evidence_score", 0.0)),
                "tractability_score": float(item.get("tractability_score", 0.0)),
            }
        )

    calibration = client.calibrate_decoy_fisher(
        scores=bi_scores,
        is_positive=pos_flags,
        is_decoy=decoy_flags,
        threshold=calibration_threshold,
    )

    # Filter out pan-essential / artifact genes and run 4-pillar sensitivity audit
    # Pillars: [evidence (0.52), calibrated_model_consistency (0.25 * scale), single_cell_de (0.15), tractability (0.08)]
    eligible = [
        g
        for g in scored_genes
        if not g["hygiene"]["is_pan_essential"] and not g["hygiene"]["is_artifact_family"]
    ]
    gene_syms = [g["gene"] for g in eligible]
    flat_pillars: List[float] = []
    for g in eligible:
        flat_pillars.extend(
            [
                g["evidence_score"],
                g["perturbation"]["bidirectional_causal_score"],
                g["de_score"],
                g["tractability_score"],
            ]
        )

    model_w = 0.25 * calibration.recommended_weight_scale
    weights = [0.52, model_w, 0.15, 0.08]
    sensitivity = (
        client.audit_rank_sensitivity(
            gene_symbols=gene_syms,
            pillar_scores_flat=flat_pillars,
            n_pillars=4,
            base_weights=weights,
            top_k=min(top_k, max(1, len(gene_syms))),
            n_perturbations=sensitivity_trials,
            max_jitter_frac=0.35,
        )
        if gene_syms
        else []
    )

    return {
        "calibration": asdict(calibration),
        "effective_pillar_weights": {
            "causal_evidence": weights[0],
            "bidirectional_perturbation_scaled": weights[1],
            "donor_single_cell_de": weights[2],
            "tractability": weights[3],
        },
        "excluded_hygiene_genes": [
            g["gene"]
            for g in scored_genes
            if g["hygiene"]["is_pan_essential"] or g["hygiene"]["is_artifact_family"]
        ],
        "ranked_targets": [asdict(s) for s in sensitivity],
        "per_gene_perturbation_details": scored_genes,
    }


@mcp.tool()
def pgbio_benein_reversion_scan(
    max_combo_k: int = 3,
    max_steps: int = 32,
    top_limit: int = 10,
    db_url: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Executes Layer 22 64-way bit-sliced `BENEIN` Boolean attractor reversion scan
    on the KAIST intestinal/colorectal gene regulatory network to identify synergistic
    multi-target knockdowns that collapse diseased states into healthy enterocyte attractors.
    """
    client = _client(db_url)
    with client._get_conn() as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT rank, combo_size, knockdown_genes, normal_basin_pct,
                       cancer_escape_pct, reversion_score, synergy_over_subsets,
                       steps_to_converge, reversion_verdict
                FROM bio_benein_reversion_scan(
                    bio_kaist_colorectal_grn(),
                    ARRAY['MYB','HDAC2','FOXA2','EP300','CTNB1','MYC','CDX2','HNF4A','KLF4','VIL1'],
                    %s, 63, %s, %s
                );
                """,
                (max_combo_k, max_steps, top_limit),
            )
            return [
                {
                    "rank": int(r[0]),
                    "combo_size": int(r[1]),
                    "knockdown_genes": r[2],
                    "normal_basin_pct": float(r[3]),
                    "cancer_escape_pct": float(r[4]),
                    "reversion_score": float(r[5]),
                    "synergy_over_subsets": float(r[6]),
                    "steps_to_converge": int(r[7]),
                    "reversion_verdict": r[8],
                }
                for r in cur.fetchall()
            ]


@mcp.tool()
def pgbio_counterscreen_binder_triage(
    on_target_pdb: str,
    off_target_pdbs: Optional[List[str]] = None,
    binder_chain: str = "B",
    hotspot_chain: str = "A",
    hotspot_residues: Optional[List[int]] = None,
    tm_belt_z: Optional[List[float]] = None,
    mask_truncation_scars: bool = True,
    max_cb_contact_a: float = 8.5,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Adaptyv / ProteoBinderTriage-style multi-state de novo binder counter-screen (Layer 27):
    - Parses structures strictly at the boundary into `BioStructure` (`"PGST"`).
    - Enforces `<= 8.5 Å` Cβ–Cβ hotspot landing (eliminating BindCraft's `20 Å` false-hotspot trap).
    - Masks transmembrane lipid belts (`tm_belt_z=[z_min, z_max]`) and truncation scars (`|` mask union).
    - Computes Dunbrack contact-restricted `ipSAE`, `MiniPAE`, interface H-bonds/BUNS, and off-target `ΔipSAE`.
    """
    client = _client(db_url)
    belt_tuple = (float(tm_belt_z[0]), float(tm_belt_z[1])) if tm_belt_z and len(tm_belt_z) == 2 else None
    res = client.counterscreen_binder(
        on_target_pdb=on_target_pdb,
        off_target_pdbs=off_target_pdbs,
        binder_chain=binder_chain,
        hotspot_chain=hotspot_chain,
        hotspot_residues=hotspot_residues,
        tm_belt_z=belt_tuple,
        mask_truncation_scars=mask_truncation_scars,
        max_cb_contact_a=max_cb_contact_a,
    )
    d = asdict(res)
    d["pgbc_sketch_64b"] = res.pgbc_sketch_64b.hex()
    return d


@mcp.tool()
def pgbio_dereplicate_msms_and_dock(
    mgf_text: str,
    candidates: List[Dict[str, str]],
    receptor_pdb: Optional[str] = None,
    adduct: str = "[M+H]+",
    ppm_tolerance: float = 20.0,
    max_pockets: int = 5,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Novogaia-style air-gapped natural-product MS/MS dereplication + Multi-Pocket PoseBusters docking (Layer 19 + 27):
    1. Parses `.mgf` spectrum blocks (`parse_mgf_text`), predicts in-silico MS2 spectra for dark candidate SMILES
       (`parse_smiles` -> `bio_predict_mol_ms2_spectrum`), and ranks spectral matches via GNPS Modified Cosine.
    2. When `receptor_pdb` is provided, docks & audits the winning candidate SMILES across `pk1..pk5`
       Connolly SAS pockets with the 21-check PoseBusters Non-Hiding Dual-Ledger Gate (`bio_multipocket_posebusters_screen`).
    """
    client = _client(db_url)
    spectral_hits = client.dereplicate_mgf_against_smiles(
        mgf_text=mgf_text,
        candidates=candidates,
        adduct=adduct,
        ppm_tolerance=ppm_tolerance,
        top_k_per_spectrum=3,
    )
    pocket_screens: List[Dict[str, Any]] = []
    if receptor_pdb and spectral_hits:
        # Screen top-ranked unique candidate SMILES against receptor_pdb pockets
        seen_smiles = set()
        with client._get_conn() as conn:
            with conn.cursor() as cur:
                for hit in spectral_hits:
                    if hit.smiles in seen_smiles:
                        continue
                    seen_smiles.add(hit.smiles)
                    cur.execute(
                        """
                        SELECT pocket_rank, pocket_id, is_best_pocket, p2rank_score,
                               estimated_vina_kcal_mol, rangefinder_compatibility,
                               posebusters_valid, posebusters_passed_checks, provenance_tag
                        FROM bio_multipocket_posebusters_screen(%s, %s, %s)
                        ORDER BY is_best_pocket DESC, estimated_vina_kcal_mol ASC;
                        """,
                        (receptor_pdb, hit.smiles, max_pockets),
                    )
                    pocket_screens.append(
                        {
                            "candidate_id": hit.candidate_id,
                            "matched_spectrum_id": hit.spectrum_id,
                            "smiles": hit.smiles,
                            "modified_cosine": hit.modified_cosine,
                            "pockets": [
                                {
                                    "pocket_rank": int(r[0]),
                                    "pocket_id": r[1],
                                    "is_best_pocket": bool(r[2]),
                                    "p2rank_score": float(r[3]),
                                    "estimated_vina_kcal_mol": float(r[4]),
                                    "rangefinder_compatibility": float(r[5]),
                                    "posebusters_valid": bool(r[6]),
                                    "posebusters_passed_checks": int(r[7]),
                                    "provenance_tag": r[8],
                                }
                                for r in cur.fetchall()
                            ],
                        }
                    )
    return {
        "spectral_dereplication_hits": [asdict(h) for h in spectral_hits],
        "multipocket_posebusters_screens": pocket_screens,
    }


@mcp.tool()
def pgbio_multipocket_posebusters_screen(
    protein_pdb: str,
    ligand_smiles_or_sdf: str,
    max_pockets: int = 5,
    include_allosteric_coupling: bool = False,
    db_url: Optional[str] = None,
) -> Dict[str, Any]:
    """
    Runs Layer 19 PocketVina Multi-Pocket Connolly SAS detection (`pk1..pk5`) + 9D RangeFinder
    compatibility + 21-Check PoseBusters Non-Hiding Dual-Ledger audit, plus optional Layer 25
    orthosteric-to-allosteric widest-path coupling (`"PGAL"`).
    """
    client = _client(db_url)
    with client._get_conn() as conn:
        with conn.cursor() as cur:
            cur.execute(
                """
                SELECT pocket_rank, pocket_id, is_best_pocket, p2rank_score,
                       pocket_probability, estimated_vina_kcal_mol,
                       rangefinder_compatibility, posebusters_valid,
                       posebusters_passed_checks, provenance_tag
                FROM bio_multipocket_posebusters_screen(%s, %s, %s);
                """,
                (protein_pdb, ligand_smiles_or_sdf, max_pockets),
            )
            pockets = [
                {
                    "pocket_rank": int(r[0]),
                    "pocket_id": r[1],
                    "is_best_pocket": bool(r[2]),
                    "p2rank_score": float(r[3]),
                    "pocket_probability": float(r[4]),
                    "estimated_vina_kcal_mol": float(r[5]),
                    "rangefinder_compatibility": float(r[6]),
                    "posebusters_valid": bool(r[7]),
                    "posebusters_passed_checks": int(r[8]),
                    "provenance_tag": r[9],
                }
                for r in cur.fetchall()
            ]
    allosteric = []
    if include_allosteric_coupling:
        for row in client.evaluate_allosteric_coupling(protein_pdb, max_pockets=max_pockets):
            d = asdict(row)
            d["packed_pgal"] = row.packed_pgal.hex()
            allosteric.append(d)
    return {"pockets": pockets, "allosteric_pathways": allosteric}


@mcp.tool()
def pgbio_list_and_simulate_biopipelines(
    pipeline_filter: Optional[str] = None,
    time_hours: float = 48.0,
    db_url: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """
    Loads declarative 4-Module (`M1 Anchor -> M2 Scissor -> M3 Sink -> M4 Beacon`) YAML specs
    from `../bio-pipelines` and runs live in-database 4th-order Runge-Kutta (`simulate_cascade_kinetics`)
    inside PostgreSQL 18, comparing stalled (no M3 sink) vs sink-driven bioconversion yields.
    """
    if not DEFAULT_PIPELINES_ROOT.exists():
        return []
    client = _client(db_url)
    results: List[Dict[str, Any]] = []
    with client._get_conn() as conn:
        with conn.cursor() as cur:
            for yf in sorted(glob.glob(str(DEFAULT_PIPELINES_ROOT / "*" / "*.yaml"))):
                spec = yaml.safe_load(Path(yf).read_text())
                pid = str(spec.get("pipeline_id", Path(yf).stem))
                if pipeline_filter and pipeline_filter.lower() not in pid.lower():
                    continue
                kinetics = spec.get("kinetics", {})
                kcat1 = float(kinetics.get("kcat1_s", 22.0))
                km1 = float(kinetics.get("km1_um", 380.0))
                kcat2 = float(kinetics.get("kcat2_sink_s", 45.0))
                km2 = float(kinetics.get("km2_sink_um", 25.0))
                ki = float(kinetics.get("ki_inhibition_um", 22.0))
                boost = float(kinetics.get("m1_adsorption_boost", 8.5))
                s0 = float(kinetics.get("initial_substrate_um", 1000.0))

                cur.execute(
                    """
                    WITH with_sink AS (
                        SELECT sink_product_u_m, fractional_conversion * 100.0 AS conv_pct
                        FROM simulate_cascade_kinetics(%s, %s, %s, %s, %s, %s, %s, %s, 96)
                        ORDER BY time_hr DESC LIMIT 1
                    ),
                    no_sink AS (
                        SELECT fractional_conversion * 100.0 AS conv_pct
                        FROM simulate_cascade_kinetics(%s, %s, 0.0, %s, %s, %s, %s, %s, 96)
                        ORDER BY time_hr DESC LIMIT 1
                    )
                    SELECT ws.sink_product_u_m, ws.conv_pct, ns.conv_pct
                    FROM with_sink ws, no_sink ns;
                    """,
                    (
                        kcat1, km1, kcat2, km2, ki, boost, s0, time_hours,
                        kcat1, km1, km2, ki, boost, s0, time_hours,
                    ),
                )
                sink_um, conv_sink, conv_stalled = cur.fetchone()
                results.append(
                    {
                        "pipeline_id": pid,
                        "yaml_path": str(Path(yf).relative_to(DEFAULT_PIPELINES_ROOT)),
                        "reactor": spec.get("reactor", {}),
                        "feedstock_smiles": spec.get("feedstock", {}).get("smiles"),
                        "stalled_without_m3_sink_pct": round(float(conv_stalled), 2),
                        "with_m3_sink_conversion_pct": round(float(conv_sink), 2),
                        "sink_product_um": round(float(sink_um), 2),
                    }
                )
    return results


@mcp.tool()
def fold_sequence(sequence: str, output_pdb_path: str) -> str:
    """
    Predicts the 3D atomic structure of a protein sequence using local ESMFold (lazy-loaded
    when `torch` and `transformers` are installed in the Python environment) and writes a PDB file.
    """
    global _esm_model, _esm_tokenizer
    try:
        import torch
        from transformers import AutoTokenizer, EsmForProteinFolding
    except ImportError as exc:
        raise RuntimeError(
            "Optional local ESMFold dependencies (`torch`, `transformers`) are not installed in this venv. "
            "Use `pgbio_counterscreen_binder_triage` or `pgbio_multipocket_posebusters_screen` on existing structures, "
            "or run with `--with torch --with transformers`."
        ) from exc

    if _esm_model is None:
        device = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available() else "cpu")
        _esm_tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
        _esm_model = EsmForProteinFolding.from_pretrained(
            "facebook/esmfold_v1", low_cpu_mem_usage=True
        ).to(device)

    device = next(_esm_model.parameters()).device
    inputs = _esm_tokenizer([sequence], return_tensors="pt", add_special_tokens=False)
    inputs = {k: v.to(device) for k, v in inputs.items()}
    with torch.no_grad():
        outputs = _esm_model(**inputs)
    pdb_string = _esm_model.output_to_pdb(outputs)[0]
    out_path = Path(output_pdb_path).expanduser().resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(pdb_string)
    return f"Success! Folded {len(sequence)} amino acids on {device}. Saved to {out_path}."


if __name__ == "__main__":
    mcp.run(transport="stdio")
