# IDE, Agent & Hackathon MCP Integration (`scripts/mcp_server.py`)

`pg_bio` ships a zero-setup **Model Context Protocol (MCP)** server in [`scripts/mcp_server.py`](../scripts/mcp_server.py) powered by `FastMCP` and [`pgbio-py`](../pgbio-py).

Unlike heavy ML servers that force an 11 GB PyTorch download before answering a single query, `scripts/mcp_server.py` boots in **`< 0.3 seconds`** via `uv run` (`mcp[cli]`, `psycopg[binary]`, `pyyaml`) while lazy-loading optional local `ESMFold` weights only if `fold_sequence` is called.

---

## 1. Exposed MCP Tools (Layers 1–27 + `bio-pipelines`)

| Tool Name | Layer / Domain | What It Gives Claude / Antigravity / Cursor Agents |
| :--- | :--- | :--- |
| **`pgbio_capabilities_and_catalog`** | Introspection | Live PostgreSQL version, installed `pg_bio` function/aggregate counts, official catalog counts (`bio_efo_indication_targets`, `bio_gene_hygiene_masks`, `bio_ligand_receptor_catalog`, `bio_msms_neutral_losses`), `bio_structure_columns`, and `../bio-pipelines` YAML specs. |
| **`pgbio_query_indication_hygiene_catalog`** | Layer 26 Catalog | Queries EFO-indication-specific clinical targets, DepMap pan-essentiality / passive-decoy flags, and CellChat ligand–receptor pairs (preventing off-indication "Alopecia Bug" ranking errors). |
| **`pgbio_readonly_sql_explore`** | Layers 1–27 SQL | Executes arbitrary custom relational `pg_bio` queries inside a strict `READ ONLY` PostgreSQL transaction (`bio_csr_pseudobulk_agg`, GiST `@>`, PRISM `<=>`, `BioResidueMask` `\|`/`&`/`-`). |
| **`pgbio_perturbation_causal_rank`** | Layer 26 Single-Cell | Scores paired `KO(diseased)` + `OE(healthy)` embeddings (`bio_perturbation_reversion_contrast`), runs exact one-sided Fisher decoy calibration (`bio_decoy_fisher_calibration`), filters pan-essential/artifact genes, and runs 100-trial Monte Carlo weight sensitivity (`bio_rank_sensitivity_audit`). |
| **`pgbio_benein_reversion_scan`** | Layer 22 GRN | Runs 64-way bit-sliced `BENEIN` Boolean attractor reversion (`>184M` trajectories/sec/core) to find synergistic multi-gene knockdowns. |
| **`pgbio_counterscreen_binder_triage`** | Layer 27 Binders | Boundary-ingests `BioStructure` (`"PGST"`), masks transmembrane lipid belts and truncation scars (`BioResidueMask`), checks `8.5 Å` $\text{C}\beta\text{–C}\beta$ hotspot landing, and computes Dunbrack `ipSAE` selectivity $\Delta\text{ipSAE}$ across off-target states. |
| **`pgbio_dereplicate_msms_and_dock`** | Layer 19 + 27 MS/MS | Air-gapped `.mgf` dereplication against dark candidate SMILES (`parse_mgf_text` + `bio_predict_mol_ms2_spectrum` + GNPS `bio_msms_modified_cosine`), piped directly into `pk1..pk5` 21-check PoseBusters docking (`bio_multipocket_posebusters_screen`). |
| **`pgbio_multipocket_posebusters_screen`** | Layer 19 + 25 | Screens ligands across top-$K$ Connolly SAS pockets with Non-Hiding Dual-Ledger PoseBusters provenance + optional `"PGAL"` orthosteric-allosteric widest-path coupling. |
| **`pgbio_list_and_simulate_biopipelines`** | `../bio-pipelines` | Evaluates 4-module (`M1..M4`) declarative YAML bioprocesses via in-database 48h 4th-order Runge-Kutta (`simulate_cascade_kinetics`). |
| **`fold_sequence`** | Local ESMFold | Optional lazy-loaded local 3D folding when `torch` and `transformers` are present. |

---

## 2. Connecting to Claude Desktop / Claude Code / Antigravity / Cursor

```json
{
  "mcpServers": {
    "pg_bio_server": {
      "command": "uv",
      "args": [
        "run",
        "/Users/jonatas/code/pg_bio/scripts/mcp_server.py"
      ],
      "env": {
        "PG_BIO_URL": "postgresql://localhost:28818/bio_demo",
        "BIO_PIPELINES_ROOT": "/Users/jonatas/code/bio-pipelines"
      }
    }
  }
}
```
