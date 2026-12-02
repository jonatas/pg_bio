---
name: pg_bio_coding_standards
description: Enforces strict coding standards, IO usage, and testing methodologies for the pg_bio extension.
trigger: always_on
---

# pg_bio Extension Guidelines

## 1. File I/O Operations
- **CRITICAL:** NEVER use bash redirection (`cat << EOF > file`) to create or modify files. This can cause terminal hangs and is strictly forbidden by the user.
- **ALWAYS** use the native agent IDE tools (`write_to_file` and `replace_file_content`) for all file operations.

## 2. pgrx Extension Development
- All PostgreSQL extension code is written in Rust using the `pgrx` framework.
- For every new Postgres type or `#[pg_extern]` function created in `src/lib.rs`, you MUST write a corresponding unit test inside the `#[cfg(any(test, feature = "pg_test"))]` schema block.
- Tests must be executable via `cargo pgrx test pg18`.

## 3. Architecture Context
- `pg_bio` is designed for high-performance bioinformatics inside the database.
- It leverages:
  - **Z-Order (Morton Coding)** for 3D atomic spatial indexing.
  - **Vector Embeddings** for functional and structural homology (ESM models).
  - **Sparse Attention Maps** for Compressed Sparse Row (CSR) neural network weight storage.

## 4. Git Hygiene & Scratch File Policy
- **NEVER commit dirty, temporary, scratch, or unrelated files** (e.g., `scratch_*.py`, `*.log`, `test_*`, cross-project scripts like `ideia.me` blog scripts, build caches, or temporary data dumps) to the repository.
- **NEVER commit or leave behind temporary helper scripts/tools** used as a one-off tool to apply a change, patch, migration, or verification if they are not a core dependency of the project. Delete them immediately after use or keep them in the conversation's `scratch/` directory.
- **NEVER use broad git staging commands** like `git add *`, `git add .`, or `git add -A`. Always stage specific, verified project files explicitly (`git add <specific-file>`).

## 5. Production SQL-First Design, Official Extension Catalog & Scientist DSL
Whenever designing a new feature or promoting a prototype to production in `pg_bio`, ALWAYS follow a **SQL-First ("PostGIS for Biology")** architecture:
- **Boundary-Only File Parsing:** Raw file formats (`PDB`, `mmCIF`, `FASTA`, `VCF`, `SMILES`) belong strictly at ingestion constructors (`bio_parse_pdb`, `bio_parse_mmcif`, `parse_smiles`). Analytical, geometric, and biophysical functions MUST NEVER accept raw ASCII file blobs (`pdb_text`) or hide relational `WHERE` filters inside Rust `if` statements.
- **Two-Tier Large Metadata Storage:** Keep hot scan tables (`proteins`) strictly inline (`< 2,000 B` zero-TOAST types, vector sketches, and summary headers). Isolate large structured coordinate, trajectory, and experimental metadata payloads (`BioStructure` `"PGST"` with `STORAGE EXTERNAL`, mmCIF metadata, ensembles) in 1:1 sidecar tables joined lazily via `LATERAL` and introspectable via catalog views (`bio_structure_columns`).
- **Official Extension Catalog (`CREATE EXTENSION pg_bio`):** Physical constants, empirical parameter tables (e.g., Brese-O'Keeffe bond-valence $R_0$, ideal polyhedra, atom class masks, M-CSA templates), and curated reference fixtures (`bio_reference_shells`) MUST be shipped as official extension catalog tables/views via `pgrx::extension_sql!` (and registered with `pg_extension_config_dump` where user-extensible)—never buried as uninspectable magic numbers in Rust.
- **Dual-Surface Ergonomics (Composable SQL Aggregates + Prescriptive Scientist DSL):**
  1. *Relational Engine Layer:* Expose composable types (`BioVec3`, `BioAtomMask`, `BioCoordShell`, `BioStructure`), planner-visible operators (`<->`, `-`, `+`, `|`, `&`, `@>`), and streaming `#[pg_aggregate]` aggregates (`bio_bvs`, `bio_cshm`, `bio_vacancy_cone_deg`, `bio_kabsch_rmsd`) that work with standard SQL `WHERE`, `GROUP BY`, `FILTER (WHERE ...)`, and `HAVING`.
  2. *Scientist DSL Layer:* For common scientific workflows, provide schema-scoped composable selectors, static catalog presets, and PostgreSQL composite dot-methods (e.g., `shell.water()`, `shell.protein_sidechains()`, `shell.zn_his3_water()`, `metal.zn(2)`, `(s).without(shell.water()).cone()`) so scientists can write self-documenting, prescriptive SQL without raw text blobs or magic constants.
