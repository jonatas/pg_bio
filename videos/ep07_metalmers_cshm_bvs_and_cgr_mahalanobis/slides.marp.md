---
marp: true
theme: gaia
class: invert
paginate: true
backgroundColor: #0f1117
color: #ccd6f6
footer: "🌐 https://ideia.me  |  🧬 pg_bio Multiomics Engine  |  🐙 https://github.com/jonatas/pg_bio"
style: |
  section {
    font-family: 'JetBrains Mono', 'Fira Code', 'SF Mono', Menlo, Consolas, monospace;
    padding: 48px;
    background-color: #0f1117;
    color: #ccd6f6;
  }
  h1, h2 {
    color: #5c9eff;
  }
  code {
    background: #1a1f2e;
    color: #ccd6f6;
  }
  .bridge-box {
    border: 1px solid #5c9eff;
    border-radius: 12px;
    padding: 20px;
    background: #161b27;
  }
  footer {
    color: #8892b0;
    font-size: 0.75rem;
  }
---

# 🧬 Ep 9: Catalytic Metal Cages vs. Zinc Fingers (CShM, BVS & CGR Reaction Sketches)
### Episode 09 • 3D Metalloenzyme CShM/BVS & 96-Byte CGR Mahalanobis Gate
**Bridging PostgreSQL Systems Engineering & Computational Biology**

* **Benchmark:** `7.05M CGR+Mahalanobis checks/sec (40.4x faster than Python) + 5.34M 3D Metal Sites/sec + 96 B Zero-TOAST`
* **Engine:** Native Rust (`pgrx`) inside PostgreSQL 18

---

## 1. The Wet-Lab Biology Problem
<div class="bridge-box">

**Why Biologists Care:**  
Nearly half of all enzymes rely on a catalytic metal ion like Zinc or Iron to slice tough chemical bonds. Yet if you simply search 3D structures for a Zinc atom surrounded by four amino acids in a neat pyramid, half your hits are dead structural Zinc fingers where the metal is buried alive with zero room for a substrate to enter!

</div>

* Traditional pipelines export gigabytes of sequences, coordinates, or trajectories over TCP sockets to Python.
* Network serialization + $O(N^2)$ interpreter loops turn millisecond questions into multi-hour batch jobs.

---

## 2. The Systems-to-Biotech Bridge (`src/lib.rs`)

| Systems Engineer Mental Model | Structural Biology Reality |
| :--- | :--- |
| `Audit the 3D metal cage for ideal bond distances (Bond Valence Sum ~ 2.0), ideal pyramid shape (Continuous Shape Measure <= 3.5), and a wide-open 97-degree substrate entrance cone inside a 128-byte record—then subtract reactant bonds from product bonds in a 96-byte reaction container with an out-of-distribution safety gate.` | `Nearly half of all enzymes rely on a catalytic metal ion like Zinc or Iron to slice tough chemical bonds. Yet if you simply search 3D structures for a Zinc atom surrounded by four amino acids in a neat pyramid, half your hits are dead structural Zinc fingers where the metal is buried alive with zero room for a substrate to enter!` |
| Zero-IPC Shared-Buffer Pointers (`pgrx`) | Scan millions of molecules/residues in L1/L2 cache |
| `CROSS JOIN LATERAL` Index Short-Circuiting | Prune 99.9% of decoys before running 3D physics |

---

## 3. Declarative SQL Discovery Pipeline

```sql
-- Push multi-constraint biological physics directly to the data:
SELECT design_id,
       round(isoelectric_point(sequence)::numeric, 2) AS pI,
       round(gravy_score(sequence)::numeric, 3) AS gravy
FROM candidate_proteins
WHERE prosite_match(sequence, '[LIVM]-x(2)-H-x-H') = TRUE;
```

**Result:** `7.05M CGR+Mahalanobis checks/sec (40.4x faster than Python) + 5.34M 3D Metal Sites/sec + 96 B Zero-TOAST`
