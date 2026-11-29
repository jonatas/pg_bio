# Layer 24: 3D Metalloenzyme Coordination Polyhedra (`CShM`, `BVS` & Vacancy Cone) + 96-Byte Condensed Graph of Reaction (`CGR`) `POPCNT` & Mahalanobis $\chi^2_{16}$ Out-of-Distribution (`OOD`) Gate

Layer 24 unifies two critical physical and statistical gates for zero-shot enzyme discovery and de novo metalloenzyme design inside PostgreSQL 18 shared buffers:

1. **3D Metalloenzyme Coordination Polyhedron Audit (`"PGMC"`, `bio_metalloenzyme_cshm_bvs_audit`, `bio_peek_metalloenzyme_header`):**
   - Synthesizes **Metal Mers** (Shan et al., *bioRxiv* `10.64898/2026.10.13.758590`), **dEVA** (*bioRxiv* `10.64898/2026.04.23.720277`), Zabrodsky-Avnir **Continuous Shape Measure (`CShM`)**, and Brown-Altermatt **Bond Valence Sum (`BVS`)**.
   - Distinguishes true **catalytic metallo-theozymes** (`CATALYTIC_METALLO_THEOZYME`: $\text{CShM} \le 3.5$, $|\text{BVS} - Z_{\text{ox}}| \le 0.35$, and an open axial catalytic vacancy cone $\theta_{\text{vac}} \ge 80^\circ$) from **structural occluded zinc fingers** (`STRUCTURAL_OCCLUDED_SITE`, such as closed $\text{ZnCys}_4$ sites where no open coordination slot exists for substrate attack) and **distorted decoys** (`DISTORTED_OR_DECOY_SHELL`).
   - Packs the 3D metal center, 64-bit Morton Z-order key, 128-bit 64-hot coordination sketch, and first-shell donor vectors into a **`128-byte` inline `"PGMC"` container** (`64 + 16*CN` bytes, **`0 B` TOAST**) with $O(1)$ 64-byte header peeking.

2. **96-Byte Zero-TOAST Condensed Graph of Reaction (`"PGRX"`) `POPCNT` & 16-D ZCA Diagonal Mahalanobis $\chi^2_{16}$ OOD Gate (`bio_pack_cgr_ood_container`, `bio_peek_cgr_ood_header`, `bio_cgr_mahalanobis_ood_gate`):**
   - Synthesizes **EzHit** (*bioRxiv* `10.64898/2026.10.15.759509`) and **VenusRXN** (*bioRxiv* `10.64898/2026.03.09.710689`).
   - Isolates dynamic bond changes ($\Delta B_{uv} = B_{uv}^{(P)} - B_{uv}^{(R)} \neq 0$) at the transition state into a **256-bit (`4 x u64`) CGR bit-vector** (separating broken bonds from formed bonds while canceling spectator R-group noise) and embeds a **16-D ZCA-whitened (`Q7.8` `i16`) reaction/pocket feature vector** with pre-computed **Diagonal Mahalanobis $D_M^2 = \sum_{k=1}^{16} z_k^2 \sim \chi^2_{16}$** and Wilson-Hilferty survival probability $P(\chi^2_{16} > D_M^2)$.
   - Rejects Out-of-Distribution (`OOD`) $k_{\text{cat}}$ hallucinations ($D_M^2 > 32.00$, $p < 0.01$, `OOD_HALLUCINATION_REJECTED`) while verifying in-distribution isomechanistic reactions ($D_M^2 \le 26.2962$, `VERIFIED_IN_DISTRIBUTION_MECHANISM`) inside a fixed **96-byte zero-TOAST `"PGRX"` container**.

---

## SQL Quick Reference

```sql
-- 1. Pack & Peek a 96-Byte Zero-TOAST "PGRX" CGR + Mahalanobis Chi2(16) OOD Container:
WITH rxn AS (
    SELECT bio_pack_cgr_ood_container(
               'CC(=O)Oc1ccccc1C(=O)O',
               'Oc1ccccc1C(=O)O',
               ARRAY[0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4,0.4]::float4[],
               42
           ) AS pgrx
)
SELECT * FROM rxn, LATERAL bio_peek_cgr_ood_header(pgrx);

-- 2. Audit a 3D Metalloenzyme Catalytic Zn2+ Center (CShM + BVS + Open Vacancy Cone):
SELECT metal_element, coord_number, best_polyhedron,
       cshm_score, bvs_valence_sum, bvs_abs_deviation,
       open_catalytic_angle_deg, donor_residues,
       passes_metallo_gate, gate_verdict, octet_length(packed_pgmc) AS pgmc_bytes
FROM bio_metalloenzyme_cshm_bvs_audit(
    'HETATM    1 ZN    ZN A 301      10.000  10.000  10.000  1.00 98.00          ZN
ATOM      2  NE2 HIS A  94      11.172  11.172  11.172  1.00 96.00           N
ATOM      3  NE2 HIS A  96      11.172   8.828   8.828  1.00 96.00           N
ATOM      4  NE2 HIS A 119       8.828  11.172   8.828  1.00 96.00           N
HETATM    5  O   HOH A 401       8.860   8.860  11.140  1.00 92.00           O',
    'ZN', 2, 2.65
);
```
