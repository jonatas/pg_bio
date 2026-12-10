# 🎬 `pg_bio` Video Library & Interactive 3D Learning Hub

Welcome to the `pg_bio` video and interactive 3D tutoring directory! Every series and episode here pairs:
1. **Narrated 1080p MP4 Videos (`.mp4` + `voiceover.mp3` + `captions.srt`)** styled with the [`ideia.me`](https://ideia.me) dark theme.
2. **Interactive 3Dmol.js + Voiced Hovering Video Explorer Pages (`studio_deck.html` & `index.html`)** that let you scroll through SQL queries, toggle **⚙️ Systems Engineer $\leftrightarrow$ 🧬 Structural Biologist** mental models, and rotate 3D protein pockets while a floating Picture-in-Picture voiced video guides you.
3. **Runnable `psql` Demo Scripts (`live_demo.sql`), Teleprompter Talk Tracks (`talk_track.md`), Marp Slides (`slides.marp.md`), and Manim Scenes (`manim_scene.py`).**

---

## 🗂️ Available Series & Episodes

### 1. [Series 01: Hello World, `pg_bio`! — Intro to Biotech & Multiomics in PostgreSQL](series_01_hello_world_pg_bio/README.md)
* 🚀 **Interactive Explorer Hub:** [`series_01_hello_world_pg_bio/index.html`](series_01_hello_world_pg_bio/index.html)
* 🌐 **Web Library on `ideia.me`:** [https://ideia.me/pg-bio-videos/](https://ideia.me/pg-bio-videos/)
* **Episodes:**
  * **Ep 01:** [The Central Dogma in SQL (`int4range` GiST & Sequence Physics)](series_01_hello_world_pg_bio/ep01_central_dogma_and_genomics/studio_deck.html) — [MP4](series_01_hello_world_pg_bio/ep01_central_dogma_and_genomics/ep01_central_dogma_and_genomics.mp4) | [SQL](series_01_hello_world_pg_bio/ep01_central_dogma_and_genomics/live_demo.sql) | [Doc](../docs/07_genomics_io.md)
  * **Ep 02:** [From 1D Strings to 3D Atoms with Morton Curves (`z_order_encode` & SVD)](series_01_hello_world_pg_bio/ep02_3d_pockets_and_morton_curves/studio_deck.html) — [MP4](series_01_hello_world_pg_bio/ep02_3d_pockets_and_morton_curves/ep02_3d_pockets_and_morton_curves.mp4) | [SQL](series_01_hello_world_pg_bio/ep02_3d_pockets_and_morton_curves/live_demo.sql) | [Doc](../docs/03_spatial_indexing.md)
  * **Ep 03:** [Transcriptomics & CSR Sparse Attention Graphs (`SparseAttentionMap`)](series_01_hello_world_pg_bio/ep03_scrna_csr_and_attention_maps/studio_deck.html) — [MP4](series_01_hello_world_pg_bio/ep03_scrna_csr_and_attention_maps/ep03_scrna_csr_and_attention_maps.mp4) | [SQL](series_01_hello_world_pg_bio/ep03_scrna_csr_and_attention_maps/live_demo.sql) | [Doc](../docs/12_mmpbsa_free_energy_auditing.md)
  * **Ep 04:** [The Multiomics Holy Grail — Vectors & Live UniProt (`halfvec` HNSW)](series_01_hello_world_pg_bio/ep04_joint_vector_multiomics/studio_deck.html) — [MP4](series_01_hello_world_pg_bio/ep04_joint_vector_multiomics/ep04_joint_vector_multiomics.mp4) | [SQL](series_01_hello_world_pg_bio/ep04_joint_vector_multiomics/live_demo.sql) | [Doc](../docs/01_vector_homology.md)

### 2. [Standalone Feature Deep-Dive: From B-Trees & GiST to 3D Catalytic Pockets](ep01_biotech_for_sql_engineers/studio_deck.html)
* [MP4 Video](ep01_biotech_for_sql_engineers/ep01_biotech_for_sql_engineers.mp4) • [Interactive Studio Deck](ep01_biotech_for_sql_engineers/studio_deck.html) • [Talk Track](ep01_biotech_for_sql_engineers/talk_track.md) • [Live SQL](ep01_biotech_for_sql_engineers/live_demo.sql)

### 3. [Standalone Feature Deep-Dive: The Protein as a Modular State Machine (`Dock -> Cut -> Transform`)](ep02_modular_protein_state_machine/studio_deck.html)
* [MP4 Video](ep02_modular_protein_state_machine/ep02_modular_protein_state_machine.mp4) • [Interactive Studio Deck](ep02_modular_protein_state_machine/studio_deck.html) • [Talk Track](ep02_modular_protein_state_machine/talk_track.md) • [Live SQL](ep02_modular_protein_state_machine/live_demo.sql)

### 4. [Episode 07 (Layer 21): Rescuing Disordered Tethers (`ipSAE` & $5\times 5$ `MiniPAE`)](ep05_ipsae_minipae_cofolding_gate/studio_deck.html)
* [MP4 Video](ep05_ipsae_minipae_cofolding_gate/ep05_ipsae_minipae_cofolding_gate.mp4) • [Interactive Studio Deck](ep05_ipsae_minipae_cofolding_gate/studio_deck.html) • [Talk Track](ep05_ipsae_minipae_cofolding_gate/talk_track.md) • [Live SQL](ep05_ipsae_minipae_cofolding_gate/live_demo.sql)

### 5. [Episode 08 (Layer 23): How Proteins Breathe in 3D (`3Di` Conformational Entropy, Cryptic Pockets & 128-Bit `POPCNT`)](ep06_flex3di_cryptic_pockets_and_popcnt/studio_deck.html)
* [MP4 Video](ep06_flex3di_cryptic_pockets_and_popcnt/ep06_flex3di_cryptic_pockets_and_popcnt.mp4) • [Interactive Studio Deck](ep06_flex3di_cryptic_pockets_and_popcnt/studio_deck.html) • [Talk Track](ep06_flex3di_cryptic_pockets_and_popcnt/talk_track.md) • [Live SQL](ep06_flex3di_cryptic_pockets_and_popcnt/live_demo.sql)

### 6. [Episode 09 (Layer 24): Catalytic Metal Cages vs. Zinc Fingers (`CShM`, `BVS` & 96-Byte `CGR` Mahalanobis Gate)](ep07_metalmers_cshm_bvs_and_cgr_mahalanobis/studio_deck.html)
* [MP4 Video](ep07_metalmers_cshm_bvs_and_cgr_mahalanobis/ep07_metalmers_cshm_bvs_and_cgr_mahalanobis.mp4) • [Interactive Studio Deck](ep07_metalmers_cshm_bvs_and_cgr_mahalanobis/studio_deck.html) • [Talk Track](ep07_metalmers_cshm_bvs_and_cgr_mahalanobis/talk_track.md) • [Live SQL](ep07_metalmers_cshm_bvs_and_cgr_mahalanobis/live_demo.sql)

### 7. [Episode 10 (Layer 25): How Distant Pockets Control Enzymes (Allosteric Relay Wires, Widest Paths & 128-Byte `PGAL` Cache)](ep08_allosteric_widest_path_and_pgal_cache/studio_deck.html)
* [MP4 Video](ep08_allosteric_widest_path_and_pgal_cache/ep08_allosteric_widest_path_and_pgal_cache.mp4) • [Interactive Studio Deck](ep08_allosteric_widest_path_and_pgal_cache/studio_deck.html) • [Talk Track](ep08_allosteric_widest_path_and_pgal_cache/talk_track.md) • [Live SQL](ep08_allosteric_widest_path_and_pgal_cache/live_demo.sql)

### 8. [Episode 11 (Swarm & Super-Organisms): 257M Swarm Edges, PRISM `SOAR` Clusters, 10-Organism 3D Stacks & 7-Phase Complex Organisms (`M1..M7`)](ep09_organism_clusters_and_complex_organisms/studio_cluster_navigator.html)
* [MP4 Video](ep09_organism_clusters_and_complex_organisms/ep09_organism_clusters_and_complex_organisms.mp4) • [Interactive Cluster Navigator](ep09_organism_clusters_and_complex_organisms/studio_cluster_navigator.html) • [Animated GIFs](ep09_organism_clusters_and_complex_organisms/) • [Talk Track](ep09_organism_clusters_and_complex_organisms/talk_track.md) • [Live SQL](ep09_organism_clusters_and_complex_organisms/live_demo.sql)
