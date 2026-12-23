# Layer 30: Zero-Dequant ARMv8.2 `SDOT` `EnzRef` & `3Dn` 15 Å Interpretable Structural Alphabet (`btaf458`)

**Attempt codes:** `ATT-2026-12-22-3DN-ALPHABET`, `ATT-2026-12-22-SDOT-ENZREF-ZERO-DEQUANT`  
**Branch:** `feat/layer30-3dn-sdot-enzref`

---

## 1. Scientific & Systems Motivation

### A. Zero-Dequant Algebraic `i8 → i32` `EnzRef` + ARMv8.2 `SDOT` (`vdotq_s32`)
Previously, `pgbio_simd_enzref_contrast_g128` dequantized each 128-channel `BioVecInt8G128` group into three `[f32; 128]` stack arrays (`3,840` scalar `i8 → f32` conversions per triplet) before calling the `f32` SIMD kernel, and `bio_chunk_sketch_g128` heap-allocated a 5,120-byte `Vec<f32>` per call.

Because `d_react = s_r r - s_e e`, `d_prod = s_p p - s_e e`, and `c_fwd = s_p p - s_r r`, every per-group inner product decomposes **algebraically** from only 6 integer Gram moments computed in a single pass inside `i32` SIMD lanes (`128 × 127 × 127 = 2,064,512 ≪ i32::MAX`, provably overflow-free):

$$\begin{aligned}
\|d_{\text{react}}\|_g^2 &= s_r^2(r\cdot r) - 2 s_e s_r (e\cdot r) + s_e^2(e\cdot e) \\
\|d_{\text{prod}}\|_g^2  &= s_p^2(p\cdot p) - 2 s_e s_p (e\cdot p) + s_e^2(e\cdot e) \\
\|c_{\text{fwd}}\|_g^2   &= s_p^2(p\cdot p) - 2 s_r s_p (r\cdot p) + s_r^2(r\cdot r) \\
\langle d_{\text{react}}, c_{\text{fwd}}\rangle_g &= s_r s_p(r\cdot p) - s_r^2(r\cdot r) - s_e s_p(e\cdot p) + s_e s_r(e\cdot r)
\end{aligned}$$

On Apple Silicon / `aarch64`, runtime `is_aarch64_feature_detected!("dotprod")` dispatches directly to ARMv8.2 `SDOT` (`vdotq_s32`, 16 `i8×i8→i32` MACs per instruction), with NEON `vmull_s8`/`vpadalq_s16`, `x86_64` AVX2 `_mm256_madd_epi16`, and scalar fallbacks. Per-group reduction runs in `f64` to preserve exact antisymmetry (`1.19e-7` max error) and prevent catastrophic cancellation.

### B. `3Dn` Interpretable 15 Å Neighborhood Structural Alphabet (`Bioinformatics` 2025, `btaf458`)
- **Citation:** Saba Zerefa, Jesse Cool, Pramesh Singh, and Samantha Petti. *"An interpretable alphabet for local protein structure search based on amino acid neighborhoods"*. *Bioinformatics* 41(10), `btaf458` (Oct 2025). DOI: [10.1093/bioinformatics/btaf458](https://doi.org/10.1093/bioinformatics/btaf458) · Code: [spetti/structure_comparison](https://github.com/spetti/structure_comparison).

Foldseek's learned `3Di` alphabet encodes *nearest* tertiary contact as a black-box VQ-VAE token. `3Dn` is an orthogonal, **pure-geometry, SE(3)-invariant, zero-GPU** structural alphabet:
1. Build a right-handed local Cα orthonormal frame `(u₁, u₂, u₃)` at residue `i` (using the nearest non-degenerate backbone triple `(i−1, i, i+1)`, shifted to `(0, 1, 2)` / `(n−3, n−2, n−1)` at termini so terminal frames remain strictly SE(3)-equivariant).
2. Collect non-local neighbors `j` with `|j − i| > 5` and `0 < ‖x_j − x_i‖ ≤ 15.0 Å`.
3. Discretize into **1,000 spherical bins**: `5 radial shells × 5 equal-solid-angle polar bands × 10 cyclic azimuth sectors × 4 neighbor SS states`.
4. Apply a row-normalized Markov spatial transition blur (`self = 0.44`, `radial ±1 = 0.08`, `polar ±1 = 0.08`, `azimuth ±1 mod 10 = 0.12`).
5. Assign the discrete symbol `c_i ∈ {A..T}` maximizing exact **weighted (generalized) Jaccard similarity** against 20 interpretable landmark neighborhood prototypes:

$$J_w(\tilde{v}_i, L_k) = \frac{\sum_{b=0}^{999} \min(\tilde{v}_{i,b}, L_{k,b})}{\sum_{b=0}^{999} \max(\tilde{v}_{i,b}, L_{k,b})}$$

---

## 2. SQL-First Architecture, Official Catalogs & Scientist DSL

- **No raw PDB parsing in analytical functions:** `bio_3dn_encode_coords` and `bio_3dn_residue_detail` consume typed residue coordinate arrays `(res_idx, xs, ys, zs, ss_states)` directly.
- **Official Extension Catalogs (`extension_sql!` + `pg_extension_config_dump`):**
  - `bio_3dn_params` (`btaf458_default`, `tight_active_site`)
  - `bio_3dn_landmarks` (20 human-readable packing environments `A`–`T`)
  - `bio_3dn_substitution_matrix` (400 symmetric BLOSUM-style log-odds entries derived from pairwise landmark weighted Jaccard similarity)
- **Inline Zero-TOAST Type:** `Bio3DnSketch` (`135.4 B` avg inline, 128-bit 64-hot POPCNT k-mer sketch + environment fractions) with planner-visible `<#>` cosine distance operator.
- **Parallel-Safe Streaming Aggregate:** `bio_3dn_sketch_agg(res_idx integer, sym_3dn text)` (`SFUNC`, `COMBINEFUNC`, `FINALFUNC`, `PARALLEL = SAFE`).
- **Dual-Alphabet Fusion & Alignment:** `bio_dual_alphabet_score` (fuses Layer 23 `3Di` `"PGFP"` / 16B sketches with orthogonal Layer 30 `3Dn` sketches) and `bio_3dn_align_score` (symmetric Smith-Waterman).
- **Scientist DSL (`alpha3dn.*`):** `alpha3dn.landmarks()`, `alpha3dn.explain(sym)`, `alpha3dn.compare(a, b)`, `alpha3dn.dual_score(s3di_a, s3dn_a, s3di_b, s3dn_b)`.
- **Backend Introspection:** `bio_simd_i8_backend()` reports the active runtime SIMD path (`aarch64_neon_sdot`, `aarch64_neon_vmull_s8`, `x86_64_avx2_madd_epi16`, or `portable_scalar`).

```sql
-- Encode 3D coordinates directly into the interpretable 3Dn alphabet & inspect residue packing
SELECT seq_3dn, mean_entropy_3dn, pg_column_size(sketch_3dn) AS inline_bytes
FROM bio_3dn_encode_coords(res_idx, xs, ys, zs, ss_states, 15.0, 5);

-- Human-readable packing explanation via official catalog DSL
SELECT landmark_id, symbol, packing_label, dominant_ss, mean_radius_a
FROM alpha3dn.explain('G');

-- Fuse Layer 23 3Di with orthogonal Layer 30 3Dn
SELECT * FROM alpha3dn.dual_score(pgfp_a, sk_3dn_a, pgfp_b, sk_3dn_b);
```

---

## 3. Benchmarks (PostgreSQL 19.0, Release LTO, Apple Silicon `aarch64_neon_sdot`)

Measured via [`scripts/benchmark_layer30_3dn_sdot.py`](../scripts/benchmark_layer30_3dn_sdot.py) in an isolated temporary PG 19 cluster ([JSON results](../scripts/benchmark_layer30_3dn_sdot_results.json)):

| Benchmark | `pg_bio` (PG 19 Release) | Baseline | Speedup | Accuracy / Footprint |
| :--- | ---: | ---: | ---: | :--- |
| **`bio_enzref_flux_rank_g128`** (50,000 × 1280-D triplets) | **`32.46 ms`** (`1.54M rows/s`) | `4,211.15 ms` (SQL `f32` decode)<br>`279.23 ms` (Python/NumPy) | **`129.74×`** vs decode<br>**`8.60×`** vs NumPy | Max antisymmetry error **`1.19e-7`**; sum `19403.535` vs `19403.537` |
| **`bio_chunk_sketch_g128`** (20,000 stack-buffered encodings) | **`139.28 ms`** | `724.27 ms` (`Vec<f32>` decode) | **`5.20×`** | **0 heap allocations** |
| **`bio_3dn_encode_coords`** (25 × 120-aa = 3,000 residues) | **`74.89 ms`** (`40,058 res/s`) | `1,826.66 ms` (NumPy blur-only) | **`24.39×`** | **`135.4 B`** inline `Bio3DnSketch` (0 B TOAST); exact SE(3) invariance |
| **`Bio3DnSketch <#> Bio3DnSketch`** (200,000 POPCNT pairs) | **`5.79 ms`** (`34.5M comps/s`) | — | — | 2-instruction 128-bit `POPCNT` cosine distance |

---

## 4. Verification

```bash
cargo pgrx test pg19 --no-default-features --features "pg19 pg_test" test_layer30
# test tests::pg_test_layer30_3dn_se3_invariance_and_catalog ... ok
# test tests::pg_test_layer30_3dn_agg_dual_alphabet_and_alignment ... ok
# test tests::pg_test_layer30_sdot_enzref_parity_and_antisymmetry ... ok
# test result: ok. 3 passed; 0 failed
```
