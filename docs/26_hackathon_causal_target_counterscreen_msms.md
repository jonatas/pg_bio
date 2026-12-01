# Layer 26 & Layer 27: BioHack Readiness — Causal Single-Cell Perturbation, Multi-State Binder Counter-Screening & Air-Gapped MS/MS Dereplication

## 1. The Scientist's Problem Across Modern Bio-AI Hackathons

Modern computational biology sprints (such as **Imperial BioHack × Anthropic** across the **Helical Bio**, **Adaptyv Bio**, and **Novogaia Bio** tracks) expose three recurring failure modes in naive Python/ML pipelines:

1. **Single-Cell Pseudoreplication, Unidirectional Decoys & Off-Indication Drug Traps (Helical Track):**
   - Treating 300,000 cells from 343 donors as 300,000 independent samples produces wildly inflated false-positive p-values.
   - Single-direction `Geneformer` / `scGPT` knockouts rank passive inflammatory biomarkers (`S100A8`, `S100A9`, `LCN2`) above causal drivers because symptoms drop when inflammation subsides, yet overexpressing them in healthy cells fails to induce the disease program.
   - Naive joins against ChEMBL/OpenTargets "Approved Drug" flags allow off-indication drugs (e.g., *ritlecitinib* approved for alopecia, hitting `BTK`/`ITK`/`TEC`, or promiscuous *pentoxifylline* hitting 25 PDEs) to outrank true disease gold standards like `TNF`.
2. **Artificial-Surface Hallucination & The `20 Å` Hotspot Trap in De Novo Binder Design (Adaptyv Track):**
   - Structure generators (`BindCraft`, `RFdiffusion3`, `ProteinMPNN`, `AlphaFold3`/`Boltz-2`) routinely glue binders onto lipid-facing transmembrane belts (`GLP-1R`), exposed hydrophobic scars at truncated domain boundaries (`TfR1`), or MHC $\alpha_1/\alpha_2$ helices `14–20 Å` away from a mutant peptide (`KRAS G12D` pMHC) while failing wild-type / empty-scaffold selectivity.
3. **Air-Gapped Natural Product MS/MS Dereplication Without Internet Lookups (Novogaia Track):**
   - Identifying bioactive natural-product binders from `.mgf` tandem mass spectra against both reference spectral libraries (including methylated/hydroxylated analogs shifted by $\Delta m/z$) and dark candidate SMILES with **no reference spectra** requires fast, zero-network in-database fragmentation and modified-cosine matching.

---

## 2. The SQL-First Solution in `pg_bio`

Following `pg_bio`'s **SQL-First ("PostGIS for Biology")** architecture:
- **Boundary-Only File Parsing:** Raw `PDB`, `mmCIF`, `MGF`, and `SMILES` strings are parsed strictly at ingestion boundaries (`bio_parse_pdb_structure`, `bio_parse_mmcif_structure`, `parse_mgf_text`, `parse_smiles`) into binary-typed columns (`BioStructure`, `Spectrum`, `Molecule`).
- **Two-Tier Metadata Storage:** `BioStructure` supports `STORAGE EXTERNAL` in 1:1 sidecar tables (introspectable via `bio_structure_columns`), while 64-byte `"PGST"`, `"PGPT"`, `"PGBC"` containers and 32-byte MS2 `POPCNT` sketches stay inline (`< 2,000 B` zero-TOAST) and share the thread-local `bio_peek_container_fast` L1 cache.
- **Official Extension Catalogs (`CREATE EXTENSION pg_bio`):** Ships `bio_efo_indication_targets`, `bio_gene_hygiene_masks`, `bio_ligand_receptor_catalog`, and `bio_msms_neutral_losses` (all registered with `pg_extension_config_dump` for user extensibility).

---

## 3. SQL Examples

### A. Layer 26: Donor-Level CSR Pseudobulk, Bidirectional `KO + OE` Contrast & Sensitivity Audit

```sql
-- 1. Aggregate 300k single-cell CSR rows strictly per DONOR (never per cell!) with SQL FILTER:
WITH donor_pbs AS (
    SELECT donor_id, condition,
           bio_csr_pseudobulk_agg(expressed_gene_ids, expression_counts) FILTER (WHERE qc_pass) AS pb
    FROM ibd_single_cells
    GROUP BY donor_id, condition
)
SELECT gene_id, n_diseased_donors, n_healthy_donors,
       log2_fc, welch_t_stat, two_sided_p_value, passes_donor_replication
FROM bio_donor_pseudobulk_de(
    ARRAY(SELECT pb FROM donor_pbs WHERE condition = 'IBD' ORDER BY donor_id),
    ARRAY(SELECT pb FROM donor_pbs WHERE condition = 'HC'  ORDER BY donor_id),
    5
)
WHERE passes_donor_replication = TRUE
ORDER BY welch_t_stat DESC;

-- 2. Score 1280-D Geneformer/scGPT paired KO(diseased) + OE(healthy) embeddings in zero-TOAST BioVecInt8G128:
SELECT g.gene_symbol,
       pc.ko_restoration_proj,
       pc.oe_pathogenesis_proj,
       pc.bidirectional_causal_score,
       pc.is_causal_driver,
       pc.is_passive_decoy_pattern,
       pc.perturbation_verdict
FROM perturbation_screen g
LEFT JOIN bio_gene_hygiene_masks h ON h.gene_symbol = g.gene_symbol,
LATERAL bio_perturbation_reversion_contrast_g128(
    g.healthy_centroid_g128,
    g.diseased_centroid_g128,
    g.ko_diseased_g128,
    g.oe_healthy_g128
) pc
WHERE COALESCE(h.is_pan_essential, false) = false
  AND COALESCE(h.is_artifact_family, false) = false
ORDER BY pc.bidirectional_causal_score DESC;
```

### B. Layer 27A: 3-State De Novo Binder Counter-Screening (`BioStructure` + `BioResidueMask`)

```sql
-- Compose forbidden-surface masks (`|` union of transmembrane lipid belt and truncation scars)
-- and counter-screen mutant pMHC (`st_on`) against wild-type pMHC and empty HLA (`st_offs`) at 8.5 Å:
SELECT d.design_id,
       (d.st_on).residue_count AS total_residues,
       cs.hotspot_cb_contacts,
       cs.hotspot_contact_share,
       cs.forbidden_surface_contacts,
       cs.on_target_ipsae,
       cs.max_off_target_ipsae,
       cs.selectivity_delta_ipsae,
       cs.interface_hbonds,
       cs.interface_buns,
       cs.passes_counterscreen_gate,
       cs.triage_verdict
FROM binder_candidates d,
LATERAL bio_counterscreen_binder(
    d.st_on,
    d.st_offs,
    'B',
    bio_mask_residues('A', ARRAY[9, 10, 11]),
    bio_mask_transmembrane_belt(d.st_on, 24.0, 30.0, 0.15) | bio_mask_truncation_scar(d.st_on, 6.5),
    8.5
) cs
WHERE cs.passes_counterscreen_gate = TRUE
ORDER BY cs.selectivity_delta_ipsae DESC, cs.on_target_ipsae DESC;
```

### C. Layer 27B: Air-Gapped Small-Molecule MS/MS Dereplication & In-Silico Fragmentation

```sql
-- Match unknown MGF spectra against dark candidate SMILES (with zero reference spectra)
-- using 256-bit POPCNT prefiltering + GNPS Modified Cosine:
WITH obs AS (
    SELECT * FROM parse_mgf_text(:mgf_payload)
),
pred AS (
    SELECT c.candidate_id, c.smiles, p.precursor_mz, p.spectrum, p.fastscan_32b
    FROM dark_candidates c,
    LATERAL bio_predict_mol_ms2_spectrum(c.mol, '[M+H]+') p
)
SELECT obs.spectrum_id, pred.candidate_id,
       bio_msms_sketch_similarity(obs.fastscan_32b, pred.fastscan_32b) AS popcnt_sim,
       mc.modified_cosine, mc.direct_cosine,
       mc.neutral_loss_matched_peaks, mc.dereplication_verdict
FROM obs
JOIN pred ON bio_msms_sketch_similarity(obs.fastscan_32b, pred.fastscan_32b) >= 0.25
CROSS JOIN LATERAL bio_msms_modified_cosine(
    obs.spectrum, pred.spectrum, obs.precursor_mz, pred.precursor_mz, 20.0, 0.5
) mc
ORDER BY obs.spectrum_id, mc.modified_cosine DESC;
```

---

## 4. Benchmark Results (`PostgreSQL 18.3` + `pg_bio` Release vs. `Python 3.12 / NumPy`)

Executed via [`scripts/benchmark_hackathon_layers_26_27.py`](../scripts/benchmark_hackathon_layers_26_27.py) on Apple Silicon (`aarch64-apple-darwin`):

| Workload | Scale | `pg_bio` (SQL + Rust) | Python + NumPy | Speedup |
| :--- | :--- | ---: | ---: | ---: |
| **Layer 26A: Streaming Donor CSR Pseudobulk + Donor DE** | `20,000` cells $\rightarrow$ `80` donors | **`505.26 ms`** | `791.60 ms` | **`1.57×`** |
| **Layer 26B: 1280-D `BioVecInt8G128` Perturbation + 100× Weight Sensitivity** | `1,000` genes $\times$ `100` trials | **`10.60 ms`** | `430.97 ms` | **`40.67×`** |
| **Layer 27A: 3-State De Novo Binder Counter-Screen (`BioStructure` + `ipSAE`)** | `200` designs $\times$ `3` states (`600` complexes) | **`10.89 ms`** | `71.29 ms` *(Cβ-only)* | **`6.54×`** |
| **Layer 27B: Air-Gapped MS/MS `POPCNT` + Modified Cosine** | `100 × 500` (`50,000` spectral pairs) | **`6.81 ms`** | `636.23 ms` | **`93.39×`** |

