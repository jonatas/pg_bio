# Layer 29: Chunk-Aware Parent Top-$K$ `Fastscan` Heaps, Dual-Domain Co-Hit Linker Gates & Bounded-Doubling Clade-Diverse PRISM Search

When indexing multi-domain proteins, sliding disordered `pSLiM` motif windows, multi-pocket conformer ensembles (`pk1..pk5`), or multi-strain extremophile proteomes (`bio_demo`, `2.34M` UniProt proteins), a single biological entity (`uniprot_id`, `mol_id`, or `tax_genus`) maps to **$M$ child vectors or interval sketches**.

Inspired by ParadeDB's multi-vector Top-$K$ heap analysis (*"You Can Have Your (pg)vectors and Chunk Them Too"*, Dec 2026) and extended to **two-stage 1-bit RaBitQ (`pg_vectorsearch` PRISM), 16-byte RangeFinder interval sketches, and non-overlapping dual-domain polypeptide linkers**, Layer 29 eliminates three biological & database failure modes:

1. **The Tandem-Repeat & Chimeric Dilution Trap:**
   - ~12–15% of eukaryotic and megasynthase proteins exceed `ESM-2`’s 1,022-residue context window, and whole-sequence mean-pooling dilutes short linear motifs ($w \in [5, 12]$ aa) by $O(w/L)$.
   - Once proteins are split into domain or motif chunks, tandem-repeat families (**Ankyrin, WD40 $\beta$-propellers, Leucine-Rich Repeats, $\text{ZnCys}_2\text{His}_2$ arrays, TPRs** carrying `20–40` nearly identical repeats per `uniprot_id`) **hijack chunk-blind `ORDER BY embedding <=> q LIMIT K`**, dropping parent-level `Recall@10` to **`10.00%`** (a single repeat protein occupies all 10 slots!).
2. **The PRISM Unbounded-Cursor Cliff (`27.7×` Regression When `LIMIT` Is Omitted):**
   - Benchmarking live **PostgreSQL 19 + `pg_vectorsearch` PRISM** revealed that opening an unbounded SQL cursor (`DECLARE cur CURSOR FOR SELECT ... ORDER BY emb <=> q` without `LIMIT`) passes `limit = NULL` to PRISM, forcing Stage-2 full-precision reranking across entire `nprobe` posting lists up front (**`21.62 ms`** vs **`0.78–1.66 ms`**, a **`13×–27.7×` regression**—even when stopping after `11` rows!).
   - Meanwhile, brute SQL overfetching (`LIMIT 600..2500` + `GROUP BY parent_id`) touches **`2,844–8,088` random 8KB buffer pages** across the `8.9 GB` `proteins` heap because only **3 `halfvec(1280)` rows (`2,568 B`) fit on an 8KB page**.
3. **The Dual-Domain Self-Join Collapse (`27.33%` Recall even at `LIMIT 600 × 2`):**
   - Finding chimeric fusion enzymes or bivalent `pSLiM` tethers matching **both** `Domain_A` **and** `Domain_B` separated by a foldable non-overlapping linker (`end_A + min_linker <= start_B`) via two independent ANN scans (`top_A JOIN top_B USING (parent_id)`) collapses to **`27.33%` Recall@10** (`4,800` random heap reads) because repeat-only decoys crowd out either `top_A` or `top_B` before the join.

---

## 🚀 The Scientist's Advantage: Parent-Deduplicating Streaming Heaps & 256-Bit FJLT Walsh-Hadamard `BioChunkSketch`

Layer 29 follows `pg_bio`’s **SQL-First ("PostGIS for Biology")** architecture—combining a `< 96 B` zero-TOAST inline sketch type, `PARALLEL = SAFE` streaming SQL aggregates with cross-worker `COMBINEFUNC`, an official extension catalog (`bio_chunk_dedup_policies`), and a prescriptive `chunk_policy.*` Scientist DSL:

1. **Zero-TOAST 256-Bit FJLT / Walsh-Hadamard `BioChunkSketch` (`< 96 B` inline, `<->` in 4 `POPCNT` instructions):**
   - Applies SplitMix64 Rademacher sign hashing ($\sigma_i \in \{-1, +1\}$) + an in-place orthonormal 256-point **Fast Walsh-Hadamard Transform** ($Q = \frac{1}{16} H_{256}$, `2,048` butterfly additions, zero matrix storage) to spread anisotropic PLM SwiGLU channels evenly across 256 1-bit RaBitQ coordinates (`[u64; 4]`) alongside 1-based residue coordinates `[start_pos, end_pos]` and 2-level SOAR routing centroids.
2. **Parallel-Safe Parent-Aware Top-$K$ Aggregate (`bio_parent_topk_agg` $\to$ `BioParentTopK`):**
   - Enforces `parent_id` uniqueness directly inside a bounded size-$K$ max-heap (`entries[0]` = live $K$-th distinct parent cutoff $\tau_K$).
   - **Single-Branch $O(1)$ Rejection:** Once $K$ distinct parents are admitted, any candidate with `score > cutoff_distance(h)` is rejected in a **single `f64` comparison** (zero string hashing, zero heap allocation)—because neither an unseen parent nor an already-admitted parent (whose score $\le \tau_K$) can improve.
   - Sibling chunks that improve an already-admitted parent update its slot in-place (`sift_down`) without evicting any other parent.
3. **Single-Pass Dual-Domain Co-Hit & Linker Gate Aggregate (`bio_dual_cohit_topk_agg` $\to$ `BioDualCoHitTopK`):**
   - Tracks per-parent top-3 distinct-span hits for `Query_A` and `Query_B`, enforces non-overlapping polypeptide linker geometry (`bio_chunk_linker_gap(a, b) >= min_linker_aa`) *before* Stage-2 heap fetches, and pairs cross-worker `Domain_A` + `Domain_B` hits inside `bio_dual_cohit_topk_combine`.
4. **Bounded `LIMIT`-Doubling Clade-Diverse PRISM Homolog Search (`pg_bio_search_homologs_diverse`):**
   - Driven by the official **`bio_chunk_dedup_policies`** catalog (`chunk_policy.clade_diverse()`), supplies an explicit `LIMIT` pushdown to PRISM on every step (`LIMIT K * 4`, doubling up to `K * 25` *only* when distinct clades/genera `< K`) before running Stage-2 `<~>` Smith-Waterman exclusively on the $K$ distinct clade winners.

---

## 🔬 SQL Quickstart & Scientist DSL

```sql
-- 1. Inspect official multi-chunk & clade deduplication policies and Scientist DSL presets:
SELECT policy_name, domain_kind, initial_limit_mult, max_limit_mult, min_linker_aa, prism_nprobe
FROM bio_chunk_dedup_policies;

SELECT (chunk_policy.bivalent_pslim()).min_linker_aa AS slim_min_linker,
       (chunk_policy.tandem_repeat()).max_limit_mult AS repeat_cap;

-- 2. Zero-TOAST 256-bit Walsh-Hadamard BioChunkSketch (`<->` 4x POPCNT + residue linker gap):
SELECT pg_column_size(sk_a) AS inline_bytes,
       (sk_a).chunk_start AS a_start,
       (sk_a).chunk_span_len AS a_len,
       bio_chunk_linker_gap(sk_a, sk_b) AS linker_gap_aa,
       sk_a <-> sk_b AS rabitq_cos_dist
FROM (
    SELECT bio_chunk_sketch(1, 5, 36, ARRAY(SELECT sin((g * 0.04)::float8)::float4 FROM generate_series(1, 1280) g)) AS sk_a,
           bio_chunk_sketch(2, 48, 79, ARRAY(SELECT sin((g * 0.04 + 0.1)::float8)::float4 FROM generate_series(1, 1280) g)) AS sk_b
) t;

-- 3. Rescue distinct homologs from a 35-repeat Ankyrin protein via `bio_parent_topk_agg`:
WITH agg AS (
    SELECT bio_parent_topk_agg(uniprot_id, domain_idx, domain_sketch <-> query_sketch, 10) AS h
    FROM protein_domain_chunks, query_ctx
)
SELECT (agg.h).distinct_parents,
       (agg.h).cutoff_distance,
       u.rank, u.parent_id, u.winning_chunk_id, u.best_score, u.siblings_admitted
FROM agg, LATERAL bio_unnest_parent_topk(agg.h) u;

-- 4. Single-pass chimeric multi-domain / bivalent pSLiM search with >= 6 aa non-overlapping linker gate:
WITH cohits AS (
    SELECT bio_dual_cohit_topk_agg(
               c.uniprot_id,
               c.domain_sketch,
               q.anchor_sketch,
               q.scissor_sketch,
               (chunk_policy.bivalent_pslim()).min_linker_aa,
               10
           ) AS ch
    FROM protein_domain_chunks c, target_query q
)
SELECT (cohits.ch).matched_chimeras,
       u.rank, u.parent_id, u.chunk_a_id, u.chunk_b_id, u.linker_gap_aa, u.combined_score
FROM cohits, LATERAL bio_unnest_dual_cohit_topk(cohits.ch) u;

-- 5. Clade-diverse PRISM + `<~>` Smith-Waterman homolog search across 2.34M extremophile proteins:
SELECT rank, uniprot_id, clade_key, left(name, 60) AS protein, cosine_distance, hybrid_score, adaptive_limit_used
FROM pg_bio_search_homologs_diverse('P00533', 10, 'clade_diverse_homologs');
```

---

## 📊 Empirical Benchmarks on Live PostgreSQL 19 (`bio_demo`)

Reproduce via [`scripts/benchmark_layer29_chunked_parent_topk.py`](../scripts/benchmark_layer29_chunked_parent_topk.py):

### A. Repeat-Superfamily 2-Stage 1280-Bit RaBitQ + ZCA Whitening (`22,006` Chunks Across `5,793` Real UniProt Proteins)

| Strategy | p50 Latency | Stage-2 Random Heap Reads | Parent Recall@10 | Notes |
| :--- | :---: | :---: | :---: | :--- |
| **Chunk-Blind PRISM (`LIMIT 10, R=40`)** | `427.9 µs` | `40` | `10.00%` | 1 single 30-repeat homolog takes all 10 slots |
| **Chunk-Blind PRISM (`LIMIT 50, R=200`)** | `432.0 µs` | `200` | `23.33%` | Top 2–3 repeat homologs take all 50 slots |
| **Chunk-Blind PRISM (`LIMIT 300, R=1200`)** | `1,172.0 µs` | `1,200` | `96.00%` | `1,200` random 8KB heap reads |
| **Chunk-Blind PRISM (`LIMIT 600, R=2400`)** | `1,900.8 µs` | `2,400` | `96.00%` | `2,400` random 8KB heap reads |
| **Parent-Aware PRISM Heap (`K=10, R=40 parents`)** | **`332.9 µs`** | **`40`** | `73.33%` | **`7.3×` higher recall** at `40` heap reads |
| **Parent-Aware PRISM Heap (`K=10, R=140 parents`)** | **`397.5 µs`** | **`140`** | **`90.67%`** | **`2.95×`–`4.78×` faster, `8.6×`–`17.1×` fewer heap reads** |

### B. Multi-Pocket 16-Byte Register Fastscan (`49,660` 9D RangeFinder Pockets Across `8,271` Real AlphaFold Entries)

| Strategy | p50 Latency | Exact 8-Prop IoU Evaluations | Protein Recall@10 |
| :--- | :---: | :---: | :---: |
| **Chunk-Blind Pocket Heap (`1×, M=10`)** | `674.8 µs` | `4,128.6` | `86.60%` |
| **Chunk-Blind Pocket Heap (`25×, M=250`)** | `1,008.8 µs` | `11,678.6` | `100.00%` |
| **Protein-Aware Pocket Top-K Heap (`K=10`)** | **`695.2 µs`** | **`4,512.0`** | **`100.00%` (`1.45×` faster, `2.59×` fewer exact IoUs)** |

### C. Dual-Domain Chimera & Bivalent `pSLiM` Co-Hit Linker Search (`27,459` 1280-D Chunks, `min_linker = 6 aa`)

| Strategy | p50 Latency | Stage-2 Random Heap Reads | Chimera Recall@10 |
| :--- | :---: | :---: | :---: |
| **SQL Self-Join `2×` Chunk-Blind (`LIMIT 50` each)** | `820.6 µs` | `400` | `7.00%` |
| **SQL Self-Join `2×` Chunk-Blind (`LIMIT 200` each)** | `1,718.2 µs` | `1,600` | `15.67%` |
| **SQL Self-Join `2×` Chunk-Blind (`LIMIT 600` each)** | `3,860.5 µs` | `4,800` | `27.33%` |
| **`pg_bio` Stage-1 Co-Hit Parent Heap (`K=10, R=40`)** | **`572.0 µs`** | **`80`** | **`64.67%` (`6.75×` faster, `60×` fewer heap reads, `2.37×` recall)** |
