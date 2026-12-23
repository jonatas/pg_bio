# Changelog

All notable changes to `pg_bio` are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [0.31.0] - 2026-12-23

### Added
- **Layer 31 — PG 19 Elastic AIO `ReadStream` Prefetcher:** `bio_readstream_prefetch_blocks`, `bio_readstream_benchmark_mode`, and `bio_readstream_rerank_halfvec_tids` (`READ_STREAM_FULL | READ_STREAM_USE_BATCHING`, `100.0%` exact Top-10 `halfvec` recall in `1.55 ms` / 500 TIDs, `2.3e-7` max error).
- **Layer 31 — `ECIFP` 3D Protein–Ligand Interaction Fingerprints (`bioRxiv 2026.04.17.719144`):** 15-subtype Arpeggio catalog (`bio_arpeggio_interaction_rules`, `bio_ecifp_params`), inline `165.8 B` 1024-bit `BioEcifp` (`<%>` Tanimoto distance at `2.14M` pairs/s), `bio_classify_arpeggio_contact`, `bio_ecifp_encode_contacts`, parallel-safe `bio_ecifp_agg`, `bio_ecifp_similarity`, and `ecifp.*` DSL.
- **Upgrade migration:** `sql/pg_bio--0.30.0--0.31.0.sql` generated via `scripts/bump_version.py 0.31.0`.

## [0.30.0] - 2026-12-22

### Added
- **Versionability & Runtime Introspection:** Bumped `pg_bio` and `pgbio-py` from `0.0.0`/`0.1.0` to `0.30.0` (aligned with Layer 30), added `pg_bio_version()` and `pg_bio_pg_major()`, added `version` / `date-released` to `CITATION.cff`, and added `scripts/bump_version.py` + `sql/README.md` for atomic SemVer bumps and upgrade SQL scaffolding.
- **Layer 30 — `3Dn` Interpretable 15 Å Neighborhood Structural Alphabet (`btaf458`):** Pure-geometry SE(3)-invariant 1,000-bin blurred spherical histogram + 20-landmark weighted Jaccard, official catalogs (`bio_3dn_params`, `bio_3dn_landmarks`, `bio_3dn_substitution_matrix`), inline `Bio3DnSketch` (`<#>`), parallel-safe `bio_3dn_sketch_agg`, `bio_3dn_align_score`, `bio_dual_alphabet_score`, and `alpha3dn.*` DSL.
- **Layer 30 — Zero-Dequant Algebraic `i8 → i32` `EnzRef` + ARMv8.2 `SDOT` (`vdotq_s32`):** Single-pass 6-moment Gram triplet kernel (`1.54M` rows/s, `129.74×` faster than SQL decode, `8.60×` vs NumPy), runtime `bio_simd_i8_backend()`, and zero-alloc stack-buffered `bio_chunk_sketch_g128` (`5.20×` faster).

### Changed
- **PostgreSQL 19 Only:** Set `default = ["pg19"]` in `Cargo.toml` and updated `Dockerfile`, `docker-compose.yml`, `flake.nix`, `nix/pg-bio.nix`, `setup_pg_bio.sql` (`CASCADE`), and agent rules/skills to target PostgreSQL 19 exclusively.

### Removed
- Dropped `pg15`, `pg16`, `pg17`, and `pg18` Cargo features.
- Removed unused `purr` and redundant direct `noodles-bgzf` dependencies from `Cargo.toml`.
- Removed dead `mean_radius_a` field from `Bio3DnLandmarkSpec`.
