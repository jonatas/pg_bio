# Layer 31: PG 19 Elastic AIO `ReadStream` Prefetching & `ECIFP` 3D Protein–Ligand Interaction Fingerprints

**Version:** `v0.31.0` (PostgreSQL 19 only)  
**Attempt codes:** `ATT-2026-12-23-PG19-READSTREAM-HALFVEC`, `ATT-2026-12-23-ECIFP-ARPEGGIO` *(upgrades `ATT-2026-11-26-PG18-READSTREAM-G128`)*  
**Branch:** `feat/layer31-readstream-ecifp`

---

## 1. Part A — Native PostgreSQL 19 Elastic AIO `ReadStream` (`READ_STREAM_FULL | READ_STREAM_USE_BATCHING`)

PostgreSQL 19 replaced static `io_workers` with elastic `io_min_workers` / `io_max_workers` and introduced `READ_STREAM_USE_BATCHING` for lock-free batch AIO submission. Layer 31 exposes three PG 19-native primitives:

- `bio_readstream_prefetch_blocks(rel regclass, block_numbers int4[])` — deduplicates, sorts ascending (maximizing `io_combine_limit` coalescing), and streams valid blocks through `read_stream_begin_relation(READ_STREAM_FULL | READ_STREAM_USE_BATCHING, ...)`.
- `bio_readstream_benchmark_mode(rel regclass, block_numbers int4[], use_readstream bool)` — apples-to-apples comparison between PG 19 `ReadStream` batch AIO and synchronous `ReadBuffer` (queue depth 1).
- `bio_readstream_rerank_halfvec_tids(rel regclass, tids tid[], attnum int2, query float4[], top_k int4)` — groups candidate `ItemPointer` TIDs by sorted block number and overlaps `ReadStream` heap fetches with inline `pgvector` `halfvec` (`f16`) decoding and exact cosine Top-K scoring directly against live tables like `proteins` (`7.6 GB > 2 GB shared_buffers`) with **zero schema migration**.

### Honest Operating-Regime Trade-Off
In an isolated temp PG 19 cluster (`shared_buffers = 16MB`, `io_method = worker`, `io_min_workers = 2`, `io_max_workers = 8`, `io_combine_limit = 16`), a 30 MB table sits 100% hot inside the macOS unified page cache, so `worker` AIO IPC dispatch overhead (`11.87 ms` best of 3) trails synchronous `ReadBuffer` (`7.61 ms` best of 3) on pure hot-cache hits. `ReadStream` batch AIO is designed for **cold NVMe / tables larger than RAM** (where overlapping parallel storage reads hides disk latency), while `bio_readstream_rerank_halfvec_tids` already eliminates SQL/Python round-trips with **`100.0%` Top-10 recall** (`2.3e-7` max cosine error) in **`1.55 ms`**.

---

## 2. Part B — `ECIFP` 3D Protein–Ligand Interaction Fingerprints (`bioRxiv 2026.04.17.719144`)

- **Citation:** Kunnakkattu et al. (EMBL-EBI / PDBe), *"Large-scale analysis of ligand binding mode similarities in the PDB using interaction fingerprints"*, **bioRxiv** April 2026. DOI: [10.64898/2026.04.17.719144](https://doi.org/10.64898/2026.04.17.719144) · Code: [PDBeurope/ecifp](https://github.com/PDBeurope/ecifp).

Ligand-only fingerprints (ECFP/Morgan) miss identical 3D binding modes across distinct chemical scaffolds. `ECIFP` pairs **Arpeggio's 15 interatomic interaction subtypes** (`5.0 Å` default cutoff) with **circular atom-pair environment hashing**, folded into an inline zero-TOAST 1024-bit **`BioEcifp`** varlena (`165.8 B` avg inline, `<%>` Tanimoto distance in **16 `POPCNT` instructions**).

- **Official Extension Catalogs (`extension_sql!` + `pg_extension_config_dump`):**
  - `bio_ecifp_params` (`arpeggio_5a_default`, `strict_active_site`)
  - `bio_arpeggio_interaction_rules` (15 canonical Arpeggio subtypes: `covalent`, `clash`, `vdw`, `proximal`, `hbond`, `weak_hbond`, `halogen`, `ionic`, `metal_complex`, `aromatic`, `hydrophobic`, `carbonyl`, `polar`, `weak_polar`, `pi_cation`)
- **Pure SQL-First Contact Typing (no raw PDB text in analytics):** `bio_classify_arpeggio_contact`, `bio_ecifp_encode_contacts`, `bio_ecifp_similarity`.
- **Parallel-Safe Streaming Aggregate:** `bio_ecifp_agg(prot_env int4, lig_env int4, interaction_mask int4)` (`PARALLEL = SAFE`) — composes cleanly with `FILTER (WHERE (interaction_mask & ecifp.polar_mask()) <> 0)`.
- **Scientist DSL (`ecifp.*`):** `ecifp.rules()`, `ecifp.polar_mask()`, `ecifp.hydrophobic_mask()`, `ecifp.compare(a, b)`, `ecifp.distance(a, b)`.

```sql
-- Classify contacts, aggregate polar-only binding-mode fingerprint, and compare across scaffolds
WITH contacts AS (
    SELECT pocket_id, prot_env, lig_env,
           bio_classify_arpeggio_contact(dist_a, elem_p, elem_l, q_p, q_l, arom_p, arom_l, angle_deg) AS mask
    FROM pocket_atom_pairs
    WHERE dist_a <= 5.0
),
fps AS (
    SELECT pocket_id,
           bio_ecifp_agg(prot_env, lig_env, mask) AS fp_all,
           bio_ecifp_agg(prot_env, lig_env, mask) FILTER (WHERE (mask & ecifp.polar_mask()) <> 0) AS fp_polar
    FROM contacts
    GROUP BY pocket_id
)
SELECT a.pocket_id, b.pocket_id, c.tanimoto, c.is_equivalent_mode
FROM fps a JOIN fps b ON a.pocket_id < b.pocket_id,
     LATERAL ecifp.compare(a.fp_all, b.fp_all) c;
```

---

## 3. Benchmarks (PostgreSQL 19.0 Release LTO)

Measured via [`scripts/benchmark_layer31_readstream_ecifp.py`](../scripts/benchmark_layer31_readstream_ecifp.py) ([JSON results](../scripts/benchmark_layer31_readstream_ecifp_results.json)):

| Benchmark | Result | Accuracy / Footprint |
| :--- | ---: | :--- |
| **`bio_readstream_rerank_halfvec_tids`** (500 TIDs, 84 blocks, `halfvec(128)`) | **`1.55 ms`** | **`100.0%` Top-10 recall**, max error **`2.3e-7`** |
| **`bio_readstream_benchmark_mode`** (3,000 blocks, OS-cached 30 MB table) | `7.61 ms` QD=1 vs `11.87 ms` `worker` AIO | Cold NVMe / >RAM tables benefit from AIO coalescing |
| **`BioEcifp <%> BioEcifp`** (250,000 pairs, 16 `POPCNT` ops) | **`116.73 ms`** (**`2.14M` pairs/s**) | **`165.8 B`** inline (0 B TOAST), **15** Arpeggio rules |

---

## 4. Verification
- `cargo pgrx test pg19 test_layer31` → **2 passed; 0 failed** (0 warnings)
- `cargo pgrx install --release --pg-config ~/.pgrx/19.0/pgrx-install/bin/pg_config` → installs `pg_bio--0.31.0.sql` and `pg_bio--0.30.0--0.31.0.sql`
