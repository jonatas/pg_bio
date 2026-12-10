# Layer 28: Reverse-Engineering Raw PRISM 8KB Index Pages into a 3D Proteome Manifold & SOAR Saddle-Point Observatory

## 1. The Core Thesis: Database Indexes as Pre-Computed Unsupervised Manifolds

Traditional vector and spatial indexes (`prism`, `gist`, `btree`) are treated as opaque query accelerators: PostgreSQL traverses internal routing pages to prune candidates and discards the index's structural geometry immediately after returning tuples.

Yet building a `pg_vectorsearch` **PRISM** index over `2,340,766` 1280-dimensional `ESM-2` protein embeddings (`idx_proteins_prism_embedding`, `1,048 MB` across `134,116` 8KB pages) **already paid the $O(N \log N)$ compute cost** to learn:
1. The global mean vector $\mu_{\text{global}} \in \mathbb{R}^{1280}$ of the proteome cone.
2. A 2-level hierarchical Voronoi partition (`96` Level-0 super-realms $\to$ `9,216` Level-1 functional micro-clusters).
3. Spill-Orthogonal **SOAR** (`soar_lambda = 1`) and Voronoi hyperplane (`boundary_epsilon = 0.35`) multi-cluster postings (`5,217,302` index entries for `2,340,766` proteins, $\approx 2.23\times$ multiplicity) that explicitly replicate evolutionary saddle-point, chimeric, and moonlighting proteins across adjacent clusters.
4. Per-protein radial divergence $\|x - c_\ell\|_2 = \sqrt{f_{\text{add}}}$, anisotropy error bounds `f_error`, and 1-bit RaBitQ quantized residual directions $\text{sign}(Q(x - c_\ell)) \in \{-1, +1\}^{1280}$.

Layer 28 reads and decodes these 8KB pages **directly through PostgreSQL's C buffer manager** (`ReadBuffer`, `LockBuffer(BUFFER_LOCK_SHARE)`, `BufferGetPage`, `UnlockReleaseBuffer`) in Rust, turning raw index storage into a sub-second 3D biological manifold and evolutionary bridge detector with zero `1280-D` heap or TOAST scans.

---

## 2. Physical 8KB Page Layout Decoded by `pg_bio` (`0x50524907`)

| Block Range (`bio_demo`) | Page Magic & `pd_special` | On-Disk Structure Decoded by `pg_bio` | Biological Meaning |
| :--- | :--- | :--- | :--- |
| **Block `0`** (Metapage) | `0x50524907` (`"PRI\x07"`), `pd_special = 3032` | 40-byte header (`dim`, `nlevels`, `root_blkno`, `first_posting_blkno`, `nlist`, `centroid_pages`, `fan_out`, `rabitq_seed`) + **`float32[dim]` (`5,120 B`) `global_mean`** | Exact center of the narrow `ESM-2` anisotropic cone ($\|\mu_{\text{global}}\|_2 = 1.0$) |
| **Blocks `1..291`** (Centroid Tree) | `0x4d43` (`"CM"`), `pd_special = 8176` | 32-lane SIMD `fastscan` batches (`5,632 B` stride: `[child_blkno: 128B, f_add: 128B, f_rescale: 128B, f_error: 128B, nibble_lut: 5120B]`) or 8B descriptor array | `96` Level-0 super-realms (`blks 1..3`) $\to$ `9,216` Level-1 leaf guilds (`blks 4..291`) + `Q`-rotated 1-bit centroid codes |
| **Blocks `292..9507`** (Cluster Heads) | `0x4d50` (`"PM"`), `(flags & 3) == 1` | **`float32[dim]` (`5,120 B`) uncompressed reference centroid** at `page[24..5144]` (with multi-page `2036`-float continuation support for `dim > 1984`) | Exact full-precision archetype vector $c_\ell \in \mathbb{R}^{1280}$ of every functional guild |
| **Blocks `292..134,115`** (Posting Chains) | `0x4d50` (`"PM"`), `fastscan` (`bit 2`) & `aos` | **`fastscan`:** `580 B` 32-entry metadata blocks (`[tids: 192B, f_add: 128B, f_rescale: 128B, f_error: 128B, dead_mask: 4B]`) + contiguous nibble-transposed 1-bit RaBitQ stream (`PERM = [0,8,1,9,...,7,15]`). **`aos`:** `180 B` tail entries | Intra-cluster conservation radius $\|x - c_\ell\|_2$, mutational dipoles, and multi-cluster SOAR boundary `TID`s |

### Buffer-Manager Safety Invariant
Every 8KB page read checks `pg_sys::check_for_interrupts!()`, pins via `ReadBuffer`, acquires `BUFFER_LOCK_SHARE`, copies the 8KB page onto a stack `[u8; 8192]` buffer in `< 100 ns`, and immediately calls `UnlockReleaseBuffer` before performing math or yielding rows—guaranteeing zero buffer-pin or LWLock leaks across set-returning `TableIterator` calls.

---

## 3. Mathematical Pipeline for 3D Translation (`BioVec3`)

### A. Global-Mean Cone Centering & Cyclic Jacobi Landmark Spectral MDS (`bio_prism_manifold_3d`)
1. Subtract Block `0`'s `global_mean` $\mu_{\text{global}}$ from each exact leaf centroid $c_\ell$ (or apply full symmetric ZCA whitening when a `PGBW` `whiten_stats` `bytea` is supplied) and normalize to unit isotropic direction:
   $$\tilde{c}_\ell = \frac{c_\ell - \mu_{\text{global}}}{\|c_\ell - \mu_{\text{global}}\|_2}$$
2. Form the `96` Level-0 super-centroids $\tilde{C}^{(0)}_p$, build the $96 \times 96$ centered covariance Gram matrix $G_{pq} = \langle \tilde{C}^{(0)}_p - \bar{C}, \tilde{C}^{(0)}_q - \bar{C} \rangle$, and solve its top-3 eigenpairs $(\lambda_k, v_k)$ via cyclic Jacobi rotations in pure Rust.
3. Lift the eigenvectors into three orthonormal `1280-D` projection axes $(u_x, u_y, u_z)$ via modified Gram-Schmidt and project all `96` Level-0 + `9,216` Level-1 centroids into `BioVec3(x, y, z)` (`[-85, +85]` manifold units).

### B. Index-Calibrated `Q`-Rotated 1-Bit Tangent Masks & Zero-Heap `POPCNT` Member Projection (`bio_prism_project_cluster_members_3d`)
PRISM rotates every residual $(x - c_\ell)$ by an orthogonal matrix $Q$ seeded by `rabitq_seed` before taking 1-bit signs $b_i = \text{sign}(Q(x_i - c_\ell))$. Rather than reconstructing $Q$ or reading `proteins.embedding` from the heap:
1. Because blocks `4..291` *already* store the `Q`-rotated 1-bit codes $B_\ell \in \{-1, +1\}^{1280}$ of the centroids alongside their known 3D coordinates $(X_\ell, Y_\ell, Z_\ell)$, `pg_bio` learns the `Q`-rotated 3D tangent sign masks directly from the index:
   $$M_k = \text{sign}\!\left(\sum_\ell (X_{\ell, k} - \bar{X}_k)\, B_\ell\right) \in \{0, 1\}^{1280}, \quad k \in \{x, y, z\}$$
2. Each posting entry's 3D tangent offset around $X_{c_\ell} \in \mathbb{R}^3$ is evaluated in **60 hardware `XOR + POPCNT` instructions** (`u64::count_ones`):
   $$\Delta_k = \sqrt{f_{\text{add}}} \cdot \frac{D - 2\,\text{popcnt}(b_i \oplus M_k)}{\sqrt{D}} \cdot \gamma$$
3. Any `TID` shared across two target clusters $(c_1, c_2)$ (`is_soar_bridge = true`) is interpolated along the 3D bridge vector between $X_{c_1}$ and $X_{c_2}$, rendering evolutionary transition filaments directly in 3D space.

---

## 4. SQL Quick Reference

```sql
-- 1. Composable BioVec3 3D coordinate arithmetic and Euclidean <-> operator:
SELECT bio_vec3(10.0, -4.0, 3.0) <-> (bio_vec3(13.0, 0.0, 15.0) - bio_vec3(0.0, 0.0, 0.0)) AS dist_3d;

-- 2. Inspect Block 0 Metapage & Global Proteome Mean Norm:
SELECT magic_hex, dim, nlevels, nlist, centroid_pages, total_blocks, fan_out, rabitq_seed, global_mean_norm
FROM bio_prism_metapage_info('idx_proteins_prism_embedding'::regclass);

-- 3. Project all 96 L0 + 9,216 L1 exact centroids into 3D BioVec3 space:
SELECT level, cluster_id, parent_l0, pos, divergence_cos, mean_member_radius, head_blkno
FROM bio_prism_manifold_3d('idx_proteins_prism_embedding'::regclass, NULL, 9216)
LIMIT 10;

-- 4. Discover Cross-L0 SOAR Voronoi Saddle-Point Evolutionary Bridges + O(1) TidScan:
SELECT b.cluster_a, b.cluster_b, b.parent_l0_a, b.parent_l0_b, b.cross_l0, b.shared_proteins,
       p.uniprot_id, left(p.name, 70) AS bridge_protein
FROM bio_prism_soar_bridge_graph('idx_proteins_prism_embedding'::regclass, 576, 3) b
JOIN proteins p ON p.ctid = b.sample_ctid::tid
WHERE b.cross_l0 = TRUE
ORDER BY b.shared_proteins DESC
LIMIT 10;

-- 5. Zero-Heap-Read POPCNT 3D Member Cloud + TidScan Enrichment:
SELECT m.cluster_id, m.is_soar_bridge, m.soar_partner_cluster,
       m.pos_x, m.pos_y, m.pos_z, m.radial_dist, m.mut_dipole_popcnt,
       p.uniprot_id, left(p.name, 65) AS description
FROM bio_prism_project_cluster_members_3d('idx_proteins_prism_embedding'::regclass, ARRAY[2114, 2785], 400) m
JOIN proteins p ON p.ctid = m.ctid_text::tid
ORDER BY m.is_soar_bridge DESC, m.radial_dist DESC
LIMIT 15;

-- 6. Cross-Index Walsh-Hadamard Active-Site Pocket Dipole & SOAR Knife-Edge Decoder:
SELECT * FROM bio_explain_walsh_centroid(34, 42);
```
