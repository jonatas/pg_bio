# Layer 32: `PROSUPPORT` Plan-Time SMILES Folding, Dependency-Free GiST Tether Index & `Foldseek-Interface` (`bioRxiv 2026.08.24.746585`)

**Attempt codes:** `ATT-2026-11-26-PROSUPPORT-COMPOSITE-GIST`, `ATT-2026-12-24-FOLDSEEK-INTERFACE-3DI`  
**Branch:** `feat/layer32-prosupport-interface3di`

---

## 1. Part A — First `pg_proc.prosupport` (`SupportRequestSimplify`) in `pg_bio`

`bio_enzref_flux_rank_smiles(enz_bg_vec real[], rxn_smiles text)` registers **`bio_enzref_flux_rank_smiles_support`** via `ALTER FUNCTION ... SUPPORT`. Whenever `rxn_smiles` is a SQL constant literal:
- At **plan time** (pure syscache `LookupFuncName` — zero SPI), the support function splits `rxn_smiles` once, vectorizes `(reactants, products)` once at `1280-D`, and rewrites the `FuncExpr` to `bio_enzref_flux_rank_prevec_checked(enz_bg_vec, rxn_smiles, 1280, r_vec_const, p_vec_const)`.
- For non-1280-D embeddings, `bio_enzref_flux_rank_prevec_checked` falls back cleanly to exact dimension vectorization (`0.0` parity diff).
- **Important PostgreSQL internals lesson caught by our benchmark:** When no simplification applies (e.g., non-`SupportRequestSimplify` requests or dynamic column `rxn_col`), PostgreSQL requires a **C `NULL` pointer (`Datum(0)` with `fcinfo->isnull = false`)**, NOT SQL `NULL` (`Option::None`). Returning `pgrx::Internal::from(Some(Datum::from(0usize)))` eliminates `ERROR: function <oid> returned NULL`.

### Dependency-Free Composite GiST Tether Index (Zero `btree_gist`)
Using `int4range(l2_centroid, l2_centroid, '[]')` alongside `window_range` gives a true composite GiST index with **zero extra extensions** (`bio_int4range_linker_gap`, `bio_tether_pair_ok`):

```sql
CREATE INDEX idx_tethers_gist ON bench_tethers
USING gist (int4range(l2_centroid, l2_centroid, '[]'), win_range);

SELECT count(*) FROM bench_tethers
WHERE int4range(l2_centroid, l2_centroid, '[]') && int4range(7, 7, '[]')
  AND win_range >> '[10,20)'::int4range;
-- Bitmap Heap Scan on bench_tethers (actual time=0.294..0.783 ms, 243 rows / 20,000)
```

---

## 2. Part B — `Foldseek-Interface` Discontinuous 3D PPI Linearization (`bioRxiv 2026.08.24.746585`)

- **Citation:** Strom, Cha, Kim, Sajal, Gilchrist, Steinegger & Luck, *"Foldseek-Interface reveals a protein interface universe far from complete"*, **bioRxiv** Aug 2026. DOI: [10.64898/2026.08.24.746585](https://doi.org/10.64898/2026.08.24.746585).

Protein–protein interfaces are discontinuous along each chain and split across two chains. `BioInterface3Di` sorts each chain's interface `3Di` states **monotonically N→C** (encoding gap/segment jumps so contiguous patches remain distinct from discontinuous jump edges), stores **two separate 128-bit 64-hot `POPCNT` sketches** (`104.0 B` avg inline, zero TOAST), and guarantees exact **chain-swap symmetry `(A, B) == (B, A)`** in 4 `POPCNT` instructions via `<|>`.

- **Official Catalog (`extension_sql!` + `pg_extension_config_dump`):** `bio_interface_cutoff_profiles` (`heavy_atom_4_5a`, `cb_ca_8_0a`, `strict_core_4_0a`).
- **Parallel-Safe Streaming Aggregate:** `bio_interface_3di_agg(chain_tag text, res_idx integer, state_3di text, is_ordered boolean)`.
- **Scientist DSL (`interface3di.*`):** `interface3di.profiles()`, `interface3di.swap(intf)`, `interface3di.compare(a, b)`, `interface3di.distance(a, b)`.

---

## 3. Benchmarks (PostgreSQL 19.0 Release LTO)

Measured via [`scripts/benchmark_layer32_prosupport_interface3di.py`](../scripts/benchmark_layer32_prosupport_interface3di.py) ([JSON results](../scripts/benchmark_layer32_prosupport_interface3di_results.json)):

| Benchmark | Result | Accuracy / Notes |
| :--- | ---: | :--- |
| **`PROSUPPORT` `bio_enzref_flux_rank_smiles`** (20,000 × 1280-D) | `252.61 ms` folded vs `273.53 ms` dynamic (`1.08×`) | `EXPLAIN` rewritten = `true`; parity diff **`0.0`** |
| **Composite GiST tether index** (20,000 rows, zero `btree_gist`) | **`0.795 ms`** (`Bitmap Heap Scan`) | `243` rows returned |
| **`BioInterface3Di <\|> BioInterface3Di`** (250,000 pairs) | **`82.44 ms`** (**`3.03M` pairs/s**) | **`104.0 B`** inline (0 B TOAST), exact `(A,B)==(B,A)` symmetry |

---

## 4. Verification
- `cargo pgrx test pg19 test_layer32` → **2 passed; 0 failed** (0 warnings)
- `cargo pgrx install --release --pg-config ~/.pgrx/19.0/pgrx-install/bin/pg_config` → **0 warnings**
