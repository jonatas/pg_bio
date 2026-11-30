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

# 🧬 Ep 10: How Distant Pockets Control Enzymes (Allosteric Relay Wires & Widest Paths)
### Episode 10 • Allosteric Widest-Path Conductance & Thread-Local Header Cache
**Bridging PostgreSQL Systems Engineering & Computational Biology**

* **Benchmark:** `109,838 widest-path solves/sec (12.5x faster than Python) + 99,999/100,000 L1 cache hits + 128 B PGAL`
* **Engine:** Native Rust (`pgrx`) inside PostgreSQL 18

---

## 1. The Wet-Lab Biology Problem
<div class="bridge-box">

**Why Biologists Care:**  
Suppose a 3D pocket scanner finds three promising surface pockets 20 Angstroms away from an enzyme's active site. If a molecule binds inside one of those distant pockets, will it actually switch the enzyme on or off—or did it just land in a mechanically dead surface dimple?

</div>

* Traditional pipelines export gigabytes of sequences, coordinates, or trajectories over TCP sockets to Python.
* Network serialization + $O(N^2)$ interpreter loops turn millisecond questions into multi-hour batch jobs.

---

## 2. The Systems-to-Biotech Bridge (`src/lib.rs`)

| Systems Engineer Mental Model | Structural Biology Reality |
| :--- | :--- |
| `Anchor onto the rank-1 catalytic pocket (pk1), build a 3D amino-acid contact graph, solve the Modified Dijkstra Widest-Path (minimax bottleneck capacity F_1k) to every distal pocket in the 10-to-38 Angstrom window, and pack the relay wire into a 128-byte zero-TOAST PGAL record with a 16-slot thread-local header cache.` | `Suppose a 3D pocket scanner finds three promising surface pockets 20 Angstroms away from an enzyme's active site. If a molecule binds inside one of those distant pockets, will it actually switch the enzyme on or off—or did it just land in a mechanically dead surface dimple?` |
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

**Result:** `109,838 widest-path solves/sec (12.5x faster than Python) + 99,999/100,000 L1 cache hits + 128 B PGAL`
