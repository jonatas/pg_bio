import psycopg
import json
from typing import Any, Dict, List, Optional
from .models import (
    Protein,
    Atom,
    SpatialBounds,
    PreorganizationProfile,
    EnergyDecompositionAudit,
    ExpressionCassette,
    GlobularFoldingProfile,
    RasaProfile,
    HBondAudit,
    ChaperoneEvaluation,
    ChaperoneCoreExampleAudit,
    LigandProperties,
    RangeFinderPocket,
    RangeFinderEvaluation,
    VectorIndexRecommendation,
    PoseBustersAudit,
    BioEnzRefResult,
    BioIpsaeMinipaeAudit,
    BioBeneinReversionCandidate,
    BioCrypticFlexPocket,
    BioCgrOodGateResult,
    BioMetalloenzymeAudit,
    BioAllostericPathwayResult,
    BioPerturbationContrastResult,
    BioDecoyCalibrationResult,
    BioSensitivityRankResult,
    BioBinderCounterscreenResult,
    BioMsmsDereplicationResult,
    BioParentTopKHit,
    BioDualCoHitResult,
    Bio3DnEncodingResult,
    Bio3DnSimilarityResult,
    BioDualAlphabetScoreResult,
    BioDiverseHomologHit,
)

class PgBioClient:
    def __init__(self, connection_string: str):
        self.conn_string = connection_string

    def _get_conn(self):
        return psycopg.connect(self.conn_string)

    def find_homologues(self, query_sequence: str, limit: int = 5, nprobe: int = 40) -> List[Protein]:
        """
        Find proteins with similar ESM embeddings natively in the database using PRISM (`pg_vectorsearch`)
        or HNSW (`pgvector`) `<=>` cosine distance.
        """
        query = """
            SELECT uniprot_id, name, sequence, 
                   (embedding <=> get_esm_embedding(%s)::halfvec) as distance
            FROM proteins
            WHERE embedding IS NOT NULL
            ORDER BY embedding <=> get_esm_embedding(%s)::halfvec ASC
            LIMIT %s;
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute("SELECT set_config('prism.nprobe', %s, true);", (str(nprobe),))
                cur.execute(query, (query_sequence, query_sequence, limit))
                for row in cur.fetchall():
                    results.append(Protein(
                        uniprot_id=row[0], 
                        name=row[1], 
                        sequence=row[2], 
                        embedding_distance=float(row[3]) if row[3] is not None else None
                    ))
        return results

    def align_sequence(self, target_sequence: str, threshold: int = 50, limit: int = 5) -> List[dict]:
        """
        Uses pg_bio's native rust-bio Smith-Waterman alignment to search proteins by local alignment.
        """
        query = """
            SELECT uniprot_id, name, sequence,
                   smith_waterman_score(sequence, %s, 3, -1, -2) as alignment_score
            FROM proteins
            WHERE smith_waterman_score(sequence, %s, 3, -1, -2) >= %s
            ORDER BY alignment_score DESC
            LIMIT %s;
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (target_sequence, target_sequence, threshold, limit))
                for row in cur.fetchall():
                    results.append({
                        "uniprot_id": row[0],
                        "name": row[1],
                        "sequence": row[2],
                        "alignment_score": row[3]
                    })
        return results

    def find_atoms_in_radius(
        self,
        target_x: float,
        target_y: float,
        target_z: float,
        radius: float,
        max_ranges: int = 32,
    ) -> List[Atom]:
        """
        Uses pg_bio's Layered 3D Morton Octree Centroid Router (`z_order_layered_sphere_ranges`)
        to decompose the 3D query sphere into compact Z-order B-Tree intervals with lower/upper
        sphere-cube error bounds (skipping Pythagorean `sqrt()` rechecks on interior octants and
        guaranteeing 100.0% exact recall with ~10x faster scans).
        """
        query = """
            SELECT a.atom_id, a.uniprot_id, a.coord
            FROM z_order_layered_sphere_ranges(%(tx)s, %(ty)s, %(tz)s, %(radius)s, %(max_ranges)s) rng
            JOIN protein_atoms a ON a.z_index BETWEEN rng.z_min AND rng.z_max
            WHERE rng.fully_contained
               OR distance_angstroms(a.coord, %(tgt_coord)s::ResidueCoord) <= %(radius)s;
        """

        tgt_coord = json.dumps({"x": target_x, "y": target_y, "z": target_z, "name": ""})

        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    {
                        "tx": target_x,
                        "ty": target_y,
                        "tz": target_z,
                        "radius": radius,
                        "max_ranges": max_ranges,
                        "tgt_coord": tgt_coord,
                    },
                )
                for row in cur.fetchall():
                    atom_id, uniprot_id, coord_str = row
                    coord = json.loads(coord_str) if isinstance(coord_str, str) else coord_str
                    results.append(
                        Atom(
                            atom_id=atom_id,
                            uniprot_id=uniprot_id,
                            x=coord.get("x", 0),
                            y=coord.get("y", 0),
                            z=coord.get("z", 0),
                            name=coord.get("name", ""),
                        )
                    )
        return results

    def find_interacting_residues(self, protein_id: str, target_residue_index: int, limit: int = 5) -> List[int]:
        """
        Uses pg_bio's native Sparse Attention Maps to traverse Attention weights instantly.
        """
        query = """
            SELECT get_top_interacting_residues(attention_data, %s, %s)
            FROM protein_attention_maps
            WHERE uniprot_id = %s;
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (target_residue_index, limit, protein_id))
                row = cur.fetchone()
                if row and row[0]:
                    return row[0]
        return []

    def parse_pdb_file(self, filepath: str) -> List[dict]:
        """
        Parse a PDB or mmCIF file natively using the pg_bio Rust parser.
        """
        query = """
        SELECT atom_id, residue, x, y, z 
        FROM parse_pdb_file(%s);
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (filepath,))
                for row in cur.fetchall():
                    results.append({
                        "atom_id": row[0],
                        "residue": row[1],
                        "x": row[2],
                        "y": row[3],
                        "z": row[4]
                    })
        return results

    def parse_vcf(self, filepath: str) -> List[dict]:
        """
        Parse a VCF file directly using the pg_bio native rust noodles parser.
        """
        query = """
        SELECT chrom, pos, id, ref_allele, alt_allele, qual, filter, info 
        FROM parse_vcf(%s);
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (filepath,))
                for row in cur.fetchall():
                    results.append({
                        "chrom": row[0],
                        "pos": row[1],
                        "id": row[2],
                        "ref": row[3],
                        "alt": row[4],
                        "qual": row[5],
                        "filter": row[6],
                        "info": row[7]
                    })
        return results

    def calculate_tanimoto_similarity(self, smiles_a: str, smiles_b: str) -> float:
        """
        Uses pg_bio's native Tanimoto similarity operator `%` to compare two SMILES strings.
        Automatically applies Hückel 4n+2 aromaticity perception, salt stripping, and tautomer normalization.
        """
        query = "SELECT parse_smiles(%s) %% parse_smiles(%s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (smiles_a, smiles_b))
                row = cur.fetchone()
                if row:
                    return float(row[0])
        return 0.0

    def get_molecule_wl_hash(self, smiles: str) -> int:
        """
        Computes the canonical 64-bit Weisfeiler-Lehman (WL) graph hash after Hückel 4n+2
        aromaticity perception, salt stripping, and prototropic tautomer normalization.
        """
        query = "SELECT molecule_wl_hash(%s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (smiles,))
                row = cur.fetchone()
                return int(row[0]) if row and row[0] is not None else 0

    def molecules_are_identical(self, smiles_a: str, smiles_b: str) -> bool:
        """
        Checks whether two SMILES strings (e.g. Kekulé vs. aromatic `C1=CC=CC=C1` vs `c1ccccc1`,
        or salted `CC(=O)[O-].[Na+]` vs `CC(=O)O`) compile to the exact same normalized molecular graph.
        """
        query = "SELECT molecules_are_identical(%s, %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (smiles_a, smiles_b))
                row = cur.fetchone()
                return bool(row[0]) if row else False

    def contains_substructure(self, target_smiles: str, query_smiles: str) -> bool:
        """
        Uses pg_bio's `@>` operator (1024-bit ECFP4 screening + exact VF2 subgraph isomorphism recheck)
        with Hückel 4n+2 aromaticity normalization to test if `target_smiles` contains `query_smiles`.
        """
        query = "SELECT parse_smiles(%s) @> parse_smiles(%s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (target_smiles, query_smiles))
                row = cur.fetchone()
                return bool(row[0]) if row else False

    def find_similar_compounds(self, target_smiles: str, threshold: float = 0.85, limit: int = 10) -> List[dict]:
        """
        Queries a 'library_compounds' table for compounds similar to the target SMILES.
        """
        query = """
            SELECT compound_name, smiles, 
                   (smiles_to_fingerprint(smiles) %% smiles_to_fingerprint(%s)) AS similarity
            FROM library_compounds
            WHERE (smiles_to_fingerprint(smiles) %% smiles_to_fingerprint(%s)) >= %s
            ORDER BY similarity DESC
            LIMIT %s;
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (target_smiles, target_smiles, threshold, limit))
                for row in cur.fetchall():
                    results.append({
                        "compound_name": row[0],
                        "smiles": row[1],
                        "similarity": float(row[2])
                    })
        return results

    def has_coordinated_water_shell(
        self, active_site_coords: List[dict], metal_ion: str = "ZN", max_distance: float = 2.4
    ) -> bool:
        """
        Checks whether an active-site coordinate array has an explicit metal cofactor
        and a coordinated catalytic water shell within `max_distance` Angstroms.
        """
        payload = [json.dumps(c) for c in active_site_coords]
        query = "SELECT has_coordinated_water_shell(%s::ResidueCoord[], %s, %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (payload, metal_ion, max_distance))
                row = cur.fetchone()
                return bool(row[0]) if row else False

    def calculate_theozyme_rmsd(
        self, site_atoms: List[dict], motif_name: str = "4qhp_zn_pentad"
    ) -> float:
        """
        Computes the Kabsch-superimposed active-site RMSD (in Angstroms) against a named
        theozyme template (e.g. '4qhp_zn_pentad') or custom JSON coordinate array.
        """
        payload = [json.dumps(c) for c in site_atoms]
        query = "SELECT theozyme_rmsd(%s::ResidueCoord[], %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (payload, motif_name))
                row = cur.fetchone()
                return float(row[0]) if row else 999.0

    def calculate_attack_angle(self, atom_a: dict, vertex_b: dict, atom_c: dict) -> float:
        """
        Computes the 3-atom bond/nucleophilic attack angle (in degrees) with `vertex_b` as vertex.
        E.g. Burgi-Dunitz angle between nucleophilic water O, carbonyl C, and carbonyl O.
        """
        query = "SELECT bio_angle(%s::ResidueCoord, %s::ResidueCoord, %s::ResidueCoord);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (json.dumps(atom_a), json.dumps(vertex_b), json.dumps(atom_c)),
                )
                row = cur.fetchone()
                return float(row[0]) if row else 0.0

    def score_interface_complementarity(
        self, pocket_embedding: List[float], peptide_embedding: List[float]
    ) -> float:
        """
        Scores two-sided enzyme-substrate interface complementarity in [0.0, 1.0].
        """
        query = "SELECT interface_complementarity(%s::real[], %s::real[]);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pocket_embedding, peptide_embedding))
                row = cur.fetchone()
                return float(row[0]) if row else 0.0

    def check_strand_pairing(
        self, guide_strand_coords: List[dict], backbone_coords: List[dict]
    ) -> bool:
        """
        Checks antiparallel/parallel beta-strand pairing register between protease
        guide-strand coordinates and peptide substrate backbone coordinates.
        """
        guide_payload = [json.dumps(c) for c in guide_strand_coords]
        sub_payload = [json.dumps(c) for c in backbone_coords]
        query = "SELECT strand_pairing_check(%s::ResidueCoord[], %s::ResidueCoord[]);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (guide_payload, sub_payload))
                row = cur.fetchone()
                return bool(row[0]) if row else False

    def screen_metalloprotease_designs(
        self,
        motif_name: str = "4qhp_zn_pentad",
        max_rmsd: float = 0.95,
        min_preorg_fraction: float = 0.80,
    ) -> List[dict]:
        """
        Screens candidate metalloprotease designs in-database using explicit cofactor/water
        coordination, Kabsch theozyme RMSD, Burgi-Dunitz attack angles, and MD ensemble preorganization.
        """
        query = """
            SELECT design_id, series, scaffold_family,
                   theozyme_rmsd(active_site_coords, %s) AS rmsd,
                   bio_angle(water_o, substrate_c, substrate_o) AS attack_angle,
                   bio_distance(glu_oe, water_h) AS proton_transfer_dist,
                   ensemble_fraction_below(proton_transfer_dist_hist, 3.0) AS preorg_frac,
                   digested_fraction_12h
            FROM metalloprotease_designs
            WHERE has_coordinated_water_shell(active_site_coords, 'ZN', 2.4) = TRUE
              AND theozyme_rmsd(active_site_coords, %s) <= %s
              AND bio_angle(water_o, substrate_c, substrate_o) BETWEEN 100.0 AND 115.0
              AND bio_distance(glu_oe, water_h) < 3.0
              AND ensemble_fraction_below(proton_transfer_dist_hist, 3.0) >= %s
            ORDER BY rmsd ASC;
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (motif_name, motif_name, max_rmsd, min_preorg_fraction))
                for row in cur.fetchall():
                    results.append({
                        "design_id": row[0],
                        "series": row[1],
                        "scaffold_family": row[2],
                        "rmsd": float(row[3]),
                        "attack_angle": float(row[4]),
                        "proton_transfer_dist": float(row[5]),
                        "preorg_frac": float(row[6]),
                        "digested_fraction_12h": float(row[7]),
                    })
        return results

    def audit_mmpbsa_decomposition(
        self,
        model: str,
        internal: List[float],
        vdw: List[float],
        electrostatic: List[float],
        polar_solv: List[float],
        nonpolar_solv: List[float],
        reported_mm_plus_polar: List[float],
        global_ggas: float,
        global_polar: float,
        global_nonpolar_net: float,
        tolerance: float = 0.005,
    ) -> EnergyDecompositionAudit:
        """
        Runs a native O(N) Rust thermodynamic double-entry audit comparing per-residue
        MM/GBSA or MM/PBSA decomposition arrays against global endpoint energy terms.
        """
        query = """
            SELECT audit_mmpbsa_decomposition(
                %s, %s::float8[], %s::float8[], %s::float8[],
                %s::float8[], %s::float8[], %s::float8[],
                %s, %s, %s, %s
            )::text;
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        model,
                        internal,
                        vdw,
                        electrostatic,
                        polar_solv,
                        nonpolar_solv,
                        reported_mm_plus_polar,
                        global_ggas,
                        global_polar,
                        global_nonpolar_net,
                        tolerance,
                    ),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return EnergyDecompositionAudit(**data)

    def discover_cryptic_hotspots(
        self,
        sequence_length: int,
        residue_ids: List[int],
        mm_plus_polar: List[float],
        known_pocket_residues: List[int],
        ligand_node_id: int = 999,
        energy_cutoff: float = -0.05,
        min_stabilization: float = 0.50,
        limit: int = 5,
    ) -> List[int]:
        """
        Builds a CSR SparseAttentionMap from per-residue MM+Polar energies and traverses
        it to return stabilizing peripheral/cryptic hotspots outside `known_pocket_residues`.
        """
        query = """
            SELECT discover_cryptic_hotspots(
                build_energy_hotspot_map(%s, %s::int4[], %s::float8[], %s, %s),
                %s, %s::int4[], %s, %s
            );
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        sequence_length,
                        residue_ids,
                        mm_plus_polar,
                        ligand_node_id,
                        energy_cutoff,
                        ligand_node_id,
                        known_pocket_residues,
                        min_stabilization,
                        limit,
                    ),
                )
                row = cur.fetchone()
                return list(row[0]) if row and row[0] else []

    def calculate_allosteric_mechanism_index(
        self,
        sequence_length: int,
        residue_ids: List[int],
        mm_plus_polar: List[float],
        hydrophobic_residues: List[int],
        polar_ionic_residues: List[int],
        ligand_node_id: int = 999,
        energy_cutoff: float = -0.05,
    ) -> float:
        """
        Computes the normalized Polar/Ionic-to-Hydrophobic Allosteric Mechanism Index in [-1.0, +1.0].
        """
        query = """
            SELECT allosteric_mechanism_index(
                build_energy_hotspot_map(%s, %s::int4[], %s::float8[], %s, %s),
                %s, %s::int4[], %s::int4[]
            );
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        sequence_length,
                        residue_ids,
                        mm_plus_polar,
                        ligand_node_id,
                        energy_cutoff,
                        ligand_node_id,
                        hydrophobic_residues,
                        polar_ionic_residues,
                    ),
                )
                row = cur.fetchone()
                return float(row[0]) if row else 0.0

    def reverse_translate(self, protein_seq: str, host_organism: str = "e_coli") -> str:
        """
        Reverse-translates an amino acid sequence into a host-optimized DNA coding sequence (CDS) natively in SQL.
        """
        query = "SELECT bio_reverse_translate(%s, %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (protein_seq, host_organism))
                row = cur.fetchone()
                return str(row[0]) if row else ""

    def calculate_codon_adaptation_index(self, dna_seq: str, host_organism: str = "e_coli") -> float:
        """
        Computes the Codon Adaptation Index (CAI in [0.0, 1.0]) of a DNA sequence for a target expression host.
        """
        query = "SELECT bio_codon_adaptation_index(%s, %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (dna_seq, host_organism))
                row = cur.fetchone()
                return float(row[0]) if row else 0.0

    def design_expression_cassette(
        self, protein_seq: str, host_organism: str = "e_coli", promoter_type: str = "T7"
    ) -> ExpressionCassette:
        """
        Designs a complete wet-lab expression cassette (Promoter + RBS/Kozak + Host-Optimized CDS + Stop + Terminator)
        and audits GC content, CAI score, and BsaI Golden Gate restriction site safety natively in PostgreSQL.
        """
        query = "SELECT bio_design_expression_cassette(%s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (protein_seq, host_organism, promoter_type))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return ExpressionCassette(**data)

    def evaluate_globular_compactness(self, pdb_text: str) -> GlobularFoldingProfile:
        """
        Evaluates the 3D Globular Compactness Gate (mean pLDDT, Radius of Gyration Rg, Flory compactness ratio,
        and gyration tensor principal-axis elongation) directly from PDB text inside PostgreSQL.
        """
        query = "SELECT evaluate_globular_compactness(%s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pdb_text,))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return GlobularFoldingProfile(**data)

    def simulate_defluorination_kinetics(
        self,
        kcat_per_hr: float,
        km_u_m: float,
        substrate_u_m: float,
        hydrophobin_anchor_boost: float,
        calcium_m_m: float,
        time_hours: float,
    ) -> dict:
        """
        Runs the in-database Michaelis-Menten + Hydrophobin surface adsorption + Fluorapatite Ca5(PO4)3F
        biomineralization Digital Twin for a given time point.
        """
        query = """
            SELECT time_hr, fluoride_ppm, fluorapatite_mg_per_l, fractional_conversion
            FROM simulate_defluorination_kinetics(%s, %s, %s, %s, %s, %s);
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        kcat_per_hr,
                        km_u_m,
                        substrate_u_m,
                        hydrophobin_anchor_boost,
                        calcium_m_m,
                        time_hours,
                    ),
                )
                row = cur.fetchone()
                if not row:
                    return {}
                return {
                    "time_hr": float(row[0]),
                    "fluoride_ppm": float(row[1]),
                    "fluorapatite_mg_per_l": float(row[2]),
                    "fractional_conversion": float(row[3]),
                }

    def calculate_rasa(self, pdb_text: str, probe_radius: float = 1.4) -> RasaProfile:
        """
        Computes Shrake-Rupley SASA and Tien (2013) Relative Accessible Surface Area (RASA)
        natively in Rust inside PostgreSQL (Chaperone `rasa` block).
        """
        query = "SELECT bio_rasa(%s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pdb_text, probe_radius))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return RasaProfile(**data)

    def audit_hydrogen_bonds(
        self, pdb_text: str, binder_chain: str = "A", target_chain: str = "B"
    ) -> HBondAudit:
        """
        Audits the 3D Hydrogen-Bond network (backbone, sidechain, cross-interface) and counts
        Buried Unsatisfied Polar Atoms (BUNS) natively in PostgreSQL (Chaperone `hbond` block).
        """
        query = "SELECT audit_hydrogen_bonds(%s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pdb_text, binder_chain, target_chain))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return HBondAudit(**data)

    def evaluate_chaperone_design(
        self,
        candidate_pdb: str,
        reference_backbone_pdb: str,
        binder_chain: str = "A",
        target_chain: str = "B",
    ) -> ChaperoneEvaluation:
        """
        Executes Chaperone's post-oracle evaluation suite (`rmsd` + `rasa` + `hbond` + `globular`)
        in a single fused Rust pass inside PostgreSQL.
        """
        query = "SELECT evaluate_chaperone_design(%s, %s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (candidate_pdb, reference_backbone_pdb, binder_chain, target_chain),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return ChaperoneEvaluation(**data)

    def compute_chaperone_lineage_hash(
        self, stage_name: str, parent_id: str, sequence: str, cycle_num: int = 0
    ) -> str:
        """
        Generates a deterministic content-addressable lineage node ID for Chaperone
        PipelineDataHandler rows across multi-stage workflows and cycles.
        """
        query = "SELECT chaperone_lineage_hash(%s, %s, %s, %s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (stage_name, parent_id, sequence, cycle_num))
                row = cur.fetchone()
                return str(row[0]) if row else ""

    def list_chaperone_core_examples(self) -> List[dict]:
        """
        Returns the 8 official RosettaCommons Chaperone Core Examples
        (`nanoparticle-design`, `peptide-binder`, `cortisol-binder`, `dna-binder`,
        `enzyme-glycosidase`, `enzyme-protease`, `ribozyme-hammerhead`, `multi-mpnn`)
        with their ready-to-evaluate 3D reference and candidate PDB structures.
        """
        query = """
            SELECT example_name, category, pipeline_blocks, target_modality,
                   binder_chain, target_chain, ligand_smiles, sequence,
                   reference_pdb, candidate_pdb
            FROM chaperone_core_examples();
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query)
                for row in cur.fetchall():
                    results.append(
                        {
                            "example_name": row[0],
                            "category": row[1],
                            "pipeline_blocks": row[2],
                            "target_modality": row[3],
                            "binder_chain": row[4],
                            "target_chain": row[5],
                            "ligand_smiles": row[6],
                            "sequence": row[7],
                            "reference_pdb": row[8],
                            "candidate_pdb": row[9],
                        }
                    )
        return results

    def evaluate_chaperone_core_example(
        self,
        example_name: str,
        candidate_pdb: str,
        reference_pdb: str,
        ligand_smiles: str = "",
    ) -> ChaperoneCoreExampleAudit:
        """
        Evaluates any of the 8 official RosettaCommons Chaperone Core Examples natively in PostgreSQL.
        """
        query = "SELECT evaluate_chaperone_core_example(%s, %s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (example_name, candidate_pdb, reference_pdb, ligand_smiles),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return ChaperoneCoreExampleAudit(**data)

    def compute_ligand_properties(self, smiles: str) -> LigandProperties:
        """
        Computes the 9 RangeFinder physicochemical properties (MW, logP, HBD, HBA, TPSA,
        rotatable bonds, formal charge, aromatic rings, Fsp3) directly from a SMILES string in Rust.
        """
        query = "SELECT compute_ligand_properties(%s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (smiles,))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return LigandProperties(**data)

    def predict_pocket_ranges(
        self,
        pocket_id: str,
        pdb_text: str,
        center_x: float,
        center_y: float,
        center_z: float,
        radius_angstroms: float = 10.0,
    ) -> RangeFinderPocket:
        """
        Predicts the 9 RangeFinder ligand property intervals [mu - 2|sigma|, mu + 2|sigma|]
        and aromatic presence probability directly from a 10 Å protein pocket in PDB format.
        """
        query = "SELECT predict_pocket_ranges(%s, %s, %s, %s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (pocket_id, pdb_text, center_x, center_y, center_z, radius_angstroms),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return RangeFinderPocket(**data)

    def empirical_pocket_ranges(
        self, pocket_id: str, smiles_list: List[str]
    ) -> RangeFinderPocket:
        """
        Computes empirical RangeFinder target intervals [mu - 2*sigma, mu + 2*sigma]
        over a list of known binding ligands for a pocket.
        """
        query = "SELECT empirical_pocket_ranges(%s, %s::text[])::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pocket_id, smiles_list))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return RangeFinderPocket(**data)

    def evaluate_rangefinder_screening(
        self,
        pocket_id: str,
        true_binder_smiles: List[str],
        background_library_smiles: List[str],
        include_formal_charge: bool = False,
    ) -> RangeFinderEvaluation:
        """
        Evaluates a RangeFinder pocket's Range-IoU, GIoU loss, Library Reduction (1/r_p),
        Recall, and Reduction-Recall F-Score (RRF) inside PostgreSQL.
        """
        query = """
            SELECT evaluate_rangefinder_screening(
                empirical_pocket_ranges(%s, %s::text[]),
                %s::text[],
                %s::text[],
                %s
            )::text;
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        pocket_id,
                        true_binder_smiles,
                        true_binder_smiles,
                        background_library_smiles,
                        include_formal_charge,
                    ),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return RangeFinderEvaluation(**data)

    def evaluate_vector_index_tier(
        self,
        row_count: int,
        dim: int = 1280,
        use_halfvec: bool = True,
        ram_budget_mb: int = 8192,
    ) -> VectorIndexRecommendation:
        """
        Evaluates whether a biological vector table should use pgvector HNSW or pg_vectorsearch PRISM,
        and calculates TOAST STORAGE PLAIN requirements and index footprint estimates.
        """
        query = "SELECT evaluate_vector_index_tier(%s, %s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (row_count, dim, use_halfvec, ram_budget_mb))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return VectorIndexRecommendation(**data)

    def detect_top_pockets(
        self,
        pdb_text: str,
        max_pockets: int = 5,
    ) -> List[dict]:
        """
        Detects and ranks the Top-K binding pockets on a protein structure using pg_bio's
        P2Rank-inspired Solvent Accessible Surface (SAS) concavity detector (bio_detect_top_pockets).
        """
        query = """
            SELECT pocket_rank, pocket_id, p2rank_score, probability,
                   center_x, center_y, center_z, z_order_center,
                   sas_points_count, residue_count, mean_plddt,
                   residue_ids, sas_coords_flat, pocket_ranges::text
            FROM bio_detect_top_pockets(%s, %s);
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pdb_text, max_pockets))
                for r in cur.fetchall():
                    rf_data = json.loads(r[13]) if isinstance(r[13], str) else r[13]
                    results.append({
                        "pocket_rank": r[0],
                        "pocket_id": r[1],
                        "p2rank_score": float(r[2]),
                        "probability": float(r[3]),
                        "center_x": float(r[4]),
                        "center_y": float(r[5]),
                        "center_z": float(r[6]),
                        "z_order_center": int(r[7]),
                        "sas_points_count": int(r[8]),
                        "residue_count": int(r[9]),
                        "mean_plddt": float(r[10]),
                        "residue_ids": r[11],
                        "sas_coords_flat": r[12],
                        "pocket_ranges": RangeFinderPocket(**rf_data),
                    })
        return results

    def posebusters_audit(
        self,
        protein_pdb: str,
        ligand_sdf_or_smiles: str,
        pocket_center_x: float = 0.0,
        pocket_center_y: float = 0.0,
        pocket_center_z: float = 0.0,
    ) -> PoseBustersAudit:
        """
        Runs the 21-check PoseBusters physical, chemical, geometric, and steric validity gate
        natively inside PostgreSQL (bio_posebusters_audit).
        """
        query = "SELECT bio_posebusters_audit(%s, %s, %s, %s, %s)::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        protein_pdb,
                        ligand_sdf_or_smiles,
                        pocket_center_x,
                        pocket_center_y,
                        pocket_center_z,
                    ),
                )
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return PoseBustersAudit(**data)

    def multipocket_posebusters_screen(
        self,
        protein_pdb: str,
        ligand_smiles_or_sdf: str,
        max_pockets: int = 5,
    ) -> List[dict]:
        """
        Executes multi-pocket conditioning across the top predicted pockets of a protein
        paired with 21-check PoseBusters validation and RangeFinder compatibility scoring.
        """
        query = """
            SELECT pocket_rank, pocket_id, is_best_pocket, p2rank_score,
                   pocket_probability, estimated_vina_kcal_mol, rangefinder_compatibility,
                   posebusters_valid, posebusters_passed_checks, failed_checks,
                   min_vdw_ratio, contact_residues
            FROM bio_multipocket_posebusters_screen(%s, %s, %s);
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (protein_pdb, ligand_smiles_or_sdf, max_pockets))
                for r in cur.fetchall():
                    results.append({
                        "pocket_rank": int(r[0]),
                        "pocket_id": r[1],
                        "is_best_pocket": bool(r[2]),
                        "p2rank_score": float(r[3]),
                        "pocket_probability": float(r[4]),
                        "estimated_vina_kcal_mol": float(r[5]),
                        "rangefinder_compatibility": float(r[6]),
                        "posebusters_valid": bool(r[7]),
                        "posebusters_passed_checks": int(r[8]),
                        "failed_checks": r[9],
                        "min_vdw_ratio": float(r[10]),
                        "contact_residues": r[11],
                    })
        return results

    def split_reaction_roles(self, rxn_smiles: str) -> dict:
        """
        Splits a reaction SMILES (`A.B>>C.D` or `A>agent>B`) into `(reactants_smiles, products_smiles)`,
        automatically stripping intermediate reaction agents/solvents (`>agent>`).
        """
        query = "SELECT reactants_smiles, products_smiles FROM bio_split_reaction_roles(%s);"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (rxn_smiles,))
                row = cur.fetchone()
                if not row:
                    return {"reactants_smiles": "", "products_smiles": ""}
                return {"reactants_smiles": row[0], "products_smiles": row[1]}

    def enzref_kinetics(
        self,
        enz_bg_vec: List[float],
        reactant_vec: List[float],
        product_vec: List[float],
    ) -> BioEnzRefResult:
        """
        Evaluates Reference-Centered EnzRef Kinetic Role-Contrast (forward_flux_score, backpressure_risk,
        role_contrast_norm, mean_catalytic_response, cosine_alignment, norm_ratio_react_over_prod) in SIMD.
        """
        query = "SELECT bio_enzref_kinetics(%s::real[], %s::real[], %s::real[])::text;"
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (enz_bg_vec, reactant_vec, product_vec))
                row = cur.fetchone()
                data = json.loads(row[0]) if isinstance(row[0], str) else row[0]
                return BioEnzRefResult(**data)

    def enzref_kinetics_smiles(
        self,
        enz_bg_vec: List[float],
        rxn_smiles: str,
    ) -> dict:
        """
        Decomposes `rxn_smiles` (`A.B>>C.D` or `A>agent>B`), vectorizes reactant and product roles,
        and evaluates EnzRef kinetic role-contrast in a single Rust call.
        """
        query = """
            SELECT reactants_smiles, products_smiles, forward_flux_score,
                   backpressure_risk, role_contrast_norm, mean_catalytic_response,
                   cosine_alignment, norm_ratio_react_over_prod
            FROM bio_enzref_kinetics_smiles(%s::real[], %s);
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (enz_bg_vec, rxn_smiles))
                r = cur.fetchone()
                if not r:
                    return {}
                return {
                    "reactants_smiles": r[0],
                    "products_smiles": r[1],
                    "forward_flux_score": float(r[2]),
                    "backpressure_risk": float(r[3]),
                    "role_contrast_norm": float(r[4]),
                    "mean_catalytic_response": float(r[5]),
                    "cosine_alignment": float(r[6]),
                    "norm_ratio_react_over_prod": float(r[7]),
                }

    def pslim_window_pool(
        self,
        seq: str,
        window_len: int = 8,
        stride: int = 2,
        per_residue_vecs: Optional[bytes] = None,
        disorder_or_loop_mask: Optional[str] = None,
    ) -> List[dict]:
        """
        Extracts strided Short Linear Motif (SLiM) windows across a microprotein/sORF (`seq`),
        applies in-memory corpus ZCA whitening + exact L2 unit normalization, and returns 16-D `vec16` motif vectors.
        """
        query = """
            SELECT start_pos, end_pos, subseq, motif_vec, local_entropy
            FROM bio_pslim_window_pool(%s, %s, %s, %s, %s);
        """
        results = []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (per_residue_vecs, seq, window_len, stride, disorder_or_loop_mask))
                for r in cur.fetchall():
                    results.append({
                        "start_pos": int(r[0]),
                        "end_pos": int(r[1]),
                        "subseq": r[2],
                        "motif_vec": [float(x) for x in r[3]],
                        "local_entropy": float(r[4]),
                    })
        return results

    def match_dual_slim_tether(
        self,
        seq: str,
        partner_a_vec: List[float],
        partner_b_vec: List[float],
        window_len: int = 8,
        stride: int = 2,
        min_linker: int = 4,
        per_residue_vecs: Optional[bytes] = None,
        disorder_or_loop_mask: Optional[str] = None,
    ) -> Optional[dict]:
        """
        Evaluates whether a disordered microprotein (`length(seq) <= 110`) can serve as a non-overlapping
        Double-Sided Tether / Metabolon Coupler between two partner surfaces with linker junction sanity verification.
        """
        query = """
            SELECT start_a, end_a, subseq_a, sim_a, l2_centroid_a,
                   start_b, end_b, subseq_b, sim_b, l2_centroid_b,
                   linker_len, linker_subseq, linker_gravy,
                   junction_sanity_pass, recommended_operon_mode, dual_tether_score
            FROM bio_match_dual_slim_tether(%s, %s::real[], %s::real[], %s, %s, %s, %s, %s);
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    query,
                    (
                        seq,
                        partner_a_vec,
                        partner_b_vec,
                        window_len,
                        stride,
                        min_linker,
                        per_residue_vecs,
                        disorder_or_loop_mask,
                    ),
                )
                r = cur.fetchone()
                if not r:
                    return None
                return {
                    "start_a": int(r[0]),
                    "end_a": int(r[1]),
                    "subseq_a": r[2],
                    "sim_a": float(r[3]),
                    "l2_centroid_a": int(r[4]),
                    "start_b": int(r[5]),
                    "end_b": int(r[6]),
                    "subseq_b": r[7],
                    "sim_b": float(r[8]),
                    "l2_centroid_b": int(r[9]),
                    "linker_len": int(r[10]),
                    "linker_subseq": r[11],
                    "linker_gravy": float(r[12]),
                    "junction_sanity_pass": bool(r[13]),
                    "recommended_operon_mode": r[14],
                    "dual_tether_score": float(r[15]),
                }

    def ipsae_minipae_audit(
        self,
        pdb_text: str,
        pae_csr_bytea: Optional[bytes] = None,
        pae_cutoff_a: float = 10.0,
        minipae_gate_a: float = 3.5,
    ) -> BioIpsaeMinipaeAudit:
        """
        Executes Layer 21 Directional ipSAE (Dunbrack 2025/2026) and 5x5 Sliding-Window MiniPAE
        (Veinstein et al. 2025) over a 2-chain PDB complex or packed PGPA CSR bytea, rescuing
        disordered SLiM metabolon tethers from global ipTM IDR dilution.
        """
        query = """
            SELECT chain_a_id, chain_b_id, chain_a_len, chain_b_len,
                   active_contacts_ab, active_contacts_ba, d0_a_to_b, d0_b_to_a,
                   ipsae_a_to_b, ipsae_b_to_a, ipsae_min, ipsae_max,
                   iptm_global_diluted, idr_dilution_rescue_delta,
                   minipae_5x5_a, best_window_a_start, best_window_b_start,
                   passes_cofold_gate, gate_verdict, packed_csr_bytes
            FROM bio_ipsae_minipae_audit(%s, %s, %s, %s);
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(query, (pdb_text, pae_csr_bytea, pae_cutoff_a, minipae_gate_a))
                r = cur.fetchone()
                return BioIpsaeMinipaeAudit(
                    chain_a_id=r[0],
                    chain_b_id=r[1],
                    chain_a_len=int(r[2]),
                    chain_b_len=int(r[3]),
                    active_contacts_ab=int(r[4]),
                    active_contacts_ba=int(r[5]),
                    d0_a_to_b=float(r[6]),
                    d0_b_to_a=float(r[7]),
                    ipsae_a_to_b=float(r[8]),
                    ipsae_b_to_a=float(r[9]),
                    ipsae_min=float(r[10]),
                    ipsae_max=float(r[11]),
                    iptm_global_diluted=float(r[12]),
                    idr_dilution_rescue_delta=float(r[13]),
                    minipae_5x5_a=float(r[14]),
                    best_window_a_start=int(r[15]),
                    best_window_b_start=int(r[16]),
                    passes_cofold_gate=bool(r[17]),
                    gate_verdict=r[18],
                    packed_csr_bytes=int(r[19]),
                )

    def benein_reversion_scan(
        self,
        grn_csr_bytea: Optional[bytes] = None,
        gene_names: Optional[List[str]] = None,
        max_combo_k: int = 3,
        candidate_mask: int = 0,
        max_steps: int = 32,
        top_limit: int = 25,
    ) -> List[BioBeneinReversionCandidate]:
        """
        Executes Layer 22 Bit-Sliced 64-Way BENEIN Boolean Attractor & Synergistic Cancer Reversion Scan
        (`bio_benein_reversion_scan`, Gong & Cho KAIST Adv. Sci. 2024/2025). If `grn_csr_bytea` is None,
        uses `bio_kaist_colorectal_grn()`.
        """
        default_names = [
            "MYB",
            "HDAC2",
            "FOXA2",
            "EP300",
            "CTNB1",
            "MYC",
            "CDX2",
            "HNF4A",
            "KLF4",
            "VIL1",
        ]
        names = gene_names if gene_names is not None else default_names
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                if grn_csr_bytea is None:
                    cur.execute(
                        """
                        SELECT rank, combo_size, knockdown_mask, knockdown_genes,
                               normal_basin_pct, cancer_escape_pct, mean_hamming_to_normal,
                               reversion_score, synergy_over_subsets, steps_to_converge,
                               final_attractor_mask, reversion_verdict
                        FROM bio_benein_reversion_scan(bio_kaist_colorectal_grn(), %s::text[], %s, %s, %s, %s);
                        """,
                        (names, max_combo_k, candidate_mask, max_steps, top_limit),
                    )
                else:
                    cur.execute(
                        """
                        SELECT rank, combo_size, knockdown_mask, knockdown_genes,
                               normal_basin_pct, cancer_escape_pct, mean_hamming_to_normal,
                               reversion_score, synergy_over_subsets, steps_to_converge,
                               final_attractor_mask, reversion_verdict
                        FROM bio_benein_reversion_scan(%s, %s::text[], %s, %s, %s, %s);
                        """,
                        (grn_csr_bytea, names, max_combo_k, candidate_mask, max_steps, top_limit),
                    )
                return [
                    BioBeneinReversionCandidate(
                        rank=int(r[0]),
                        combo_size=int(r[1]),
                        knockdown_mask=int(r[2]),
                        knockdown_genes=r[3],
                        normal_basin_pct=float(r[4]),
                        cancer_escape_pct=float(r[5]),
                        mean_hamming_to_normal=float(r[6]),
                        reversion_score=float(r[7]),
                        synergy_over_subsets=float(r[8]),
                        steps_to_converge=int(r[9]),
                        final_attractor_mask=int(r[10]),
                        reversion_verdict=r[11],
                    )
                    for r in cur.fetchall()
                ]

    def encode_3di_flex_profile(
        self,
        pdb_or_seq: str,
        md_b_factor_scale: float = 1.0,
    ) -> bytes:
        """
        Encodes a 3D PDB or 1D amino-acid sequence into an inline zero-TOAST `"PGFP"`
        (`pg_bio` FlexProfile) `bytea` container with a 32-byte header (including the
        128-bit 64-hot 3Di POPCNT sketch) + 4-byte/residue quantized 3Di entropy profile.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    "SELECT bio_encode_3di_flex_profile(%s, %s);",
                    (pdb_or_seq, md_b_factor_scale),
                )
                return bytes(cur.fetchone()[0])

    def peek_flex3di_header(self, pgfp_bytea: bytes) -> Dict[str, Any]:
        """
        Peeks the 32-byte `"PGFP"` FlexProfile header in O(1) time without unpacking
        the per-residue array (`bio_peek_flex3di_header`).
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT n_residues, mean_h3di, cryptic_fraction, rigid_fraction,
                           idr_fraction, source_mode, byte_size, sketch_128b
                    FROM bio_peek_flex3di_header(%s);
                    """,
                    (pgfp_bytea,),
                )
                r = cur.fetchone()
                return {
                    "n_residues": int(r[0]),
                    "mean_h3di": float(r[1]),
                    "cryptic_fraction": float(r[2]),
                    "rigid_fraction": float(r[3]),
                    "idr_fraction": float(r[4]),
                    "source_mode": r[5],
                    "byte_size": int(r[6]),
                    "sketch_128b": bytes(r[7]),
                }

    def detect_cryptic_flex_pockets(
        self,
        pdb_text: str,
        flex_profile_bytea: Optional[bytes] = None,
        max_pockets: int = 5,
    ) -> List[BioCrypticFlexPocket]:
        """
        Couples Layer 19 multi-pocket SAS detection with Layer 23 per-residue 3Di
        conformational entropy (`H_3Di`) to classify pockets into `RIGID_ORTHOSTERIC_CLEFT`,
        `CRYPTIC_BREATHING_POCKET`, or `DISORDERED_NON_POCKET_LOOP`.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT pocket_rank, pocket_id, p2rank_score, mean_lining_h3di,
                           max_hinge_h3di, cryptic_breathing_score, delta_g_open_kcal,
                           pocket_thermodynamic_regime, z_order_center, fastscan_16b
                    FROM bio_detect_cryptic_flex_pockets(%s, %s, %s);
                    """,
                    (pdb_text, flex_profile_bytea, max_pockets),
                )
                return [
                    BioCrypticFlexPocket(
                        pocket_rank=int(r[0]),
                        pocket_id=r[1],
                        p2rank_score=float(r[2]),
                        mean_lining_h3di=float(r[3]),
                        max_hinge_h3di=float(r[4]),
                        cryptic_breathing_score=float(r[5]),
                        delta_g_open_kcal=float(r[6]),
                        pocket_thermodynamic_regime=r[7],
                        z_order_center=int(r[8]),
                        fastscan_16b=bytes(r[9]),
                    )
                    for r in cur.fetchall()
                ]

    def pack_cgr_ood_container(
        self,
        reactant_smiles: str,
        product_smiles: str,
        zca16_features: Optional[List[float]] = None,
        pocket_z_order: int = 0,
    ) -> bytes:
        """
        Packs a reaction (`reactant_smiles`, `product_smiles`) and 16-D ZCA-whitened features
        into an exact 96-byte zero-TOAST `"PGRX"` container (`bio_pack_cgr_ood_container`).
        """
        feats = zca16_features or []
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    "SELECT bio_pack_cgr_ood_container(%s, %s, %s::float4[], %s);",
                    (reactant_smiles, product_smiles, feats, pocket_z_order),
                )
                return bytes(cur.fetchone()[0])

    def peek_cgr_ood_header(self, pgrx_bytea: bytes) -> Dict[str, Any]:
        """
        O(1) 24-byte header peek on a 96-byte `"PGRX"` container (`bio_peek_cgr_ood_header`).
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT n_reactant_heavy, n_product_heavy, n_bonds_broken, n_bonds_formed,
                           cgr_active_bits, mahalanobis_d2, chi2_p_survival,
                           passes_chi2_95_gate, ood_verdict, byte_size
                    FROM bio_peek_cgr_ood_header(%s);
                    """,
                    (pgrx_bytea,),
                )
                r = cur.fetchone()
                return {
                    "n_reactant_heavy": int(r[0]),
                    "n_product_heavy": int(r[1]),
                    "n_bonds_broken": int(r[2]),
                    "n_bonds_formed": int(r[3]),
                    "cgr_active_bits": int(r[4]),
                    "mahalanobis_d2": float(r[5]),
                    "chi2_p_survival": float(r[6]),
                    "passes_chi2_95_gate": bool(r[7]),
                    "ood_verdict": r[8],
                    "byte_size": int(r[9]),
                }

    def evaluate_cgr_mahalanobis_ood_gate(
        self,
        pgrx_query: bytes,
        pgrx_reference: bytes,
        chi2_d2_cutoff: float = 26.2962,
    ) -> BioCgrOodGateResult:
        """
        Evaluates 256-bit hardware POPCNT Condensed Graph of Reaction (CGR) similarity and
        16-D ZCA-whitened Diagonal Mahalanobis chi2(16) Out-of-Distribution (OOD) gating.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT cgr_tanimoto_256, broken_bond_tanimoto, formed_bond_tanimoto,
                           cgr_hamming_dist, query_mahalanobis_d2, query_chi2_p_survival,
                           latent_zca16_l2_dist, passes_ood_gate, gate_verdict
                    FROM bio_cgr_mahalanobis_ood_gate(%s, %s, %s);
                    """,
                    (pgrx_query, pgrx_reference, chi2_d2_cutoff),
                )
                r = cur.fetchone()
                return BioCgrOodGateResult(
                    cgr_tanimoto_256=float(r[0]),
                    broken_bond_tanimoto=float(r[1]),
                    formed_bond_tanimoto=float(r[2]),
                    cgr_hamming_dist=int(r[3]),
                    query_mahalanobis_d2=float(r[4]),
                    query_chi2_p_survival=float(r[5]),
                    latent_zca16_l2_dist=float(r[6]),
                    passes_ood_gate=bool(r[7]),
                    gate_verdict=r[8],
                )

    def audit_metalloenzyme_cshm_bvs(
        self,
        pdb_text: str,
        metal_symbol: str = "ZN",
        target_oxidation_state: int = 2,
        cutoff_radius_a: float = 2.65,
    ) -> BioMetalloenzymeAudit:
        """
        Audits 3D Metalloenzyme First-Shell Coordination Polyhedron Continuous Shape Measure (`CShM`),
        Brown-Altermatt Bond Valence Sum (`BVS`), and Open Catalytic Vacancy Cone Angle (`bio_metalloenzyme_cshm_bvs_audit`).
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT metal_element, coord_number, best_polyhedron, cshm_score,
                           bvs_valence_sum, bvs_abs_deviation, nvecsum,
                           open_catalytic_angle_deg, donor_residues,
                           passes_metallo_gate, gate_verdict, packed_pgmc
                    FROM bio_metalloenzyme_cshm_bvs_audit(%s, %s, %s, %s);
                    """,
                    (pdb_text, metal_symbol, target_oxidation_state, cutoff_radius_a),
                )
                r = cur.fetchone()
                return BioMetalloenzymeAudit(
                    metal_element=r[0],
                    coord_number=int(r[1]),
                    best_polyhedron=r[2],
                    cshm_score=float(r[3]),
                    bvs_valence_sum=float(r[4]),
                    bvs_abs_deviation=float(r[5]),
                    nvecsum=float(r[6]),
                    open_catalytic_angle_deg=float(r[7]),
                    donor_residues=list(r[8]),
                    passes_metallo_gate=bool(r[9]),
                    gate_verdict=r[10],
                    packed_pgmc=bytes(r[11]),
                )

    def evaluate_allosteric_orthosteric_coupling(
        self,
        pdb_text: str,
        max_pockets: int = 5,
        contact_cutoff_a: float = 8.5,
    ) -> List[BioAllostericPathwayResult]:
        """
        Solves orthosterically-conditioned allosteric contact-graph widest-path conductance
        (`F_{1->k}`) and local energetic frustration pathways from rank-1 orthosteric pocket
        (`pk1`) to distal pockets (`pk2..pk5`), emitting relational audit metrics and the
        inline `<= 192 B` zero-TOAST `"PGAL"` container (`bio_allosteric_orthosteric_coupling`).
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT distal_pocket_rank, distal_pocket_id, ortho_to_distal_dist_a,
                           pathway_hop_count, minimax_bottleneck_cap, bottleneck_residue,
                           mean_pathway_frustration, distal_cryptic_score,
                           allosteric_coupling_score, pathway_residues,
                           passes_allosteric_gate, allosteric_verdict, packed_pgal
                    FROM bio_allosteric_orthosteric_coupling(%s, %s, %s);
                    """,
                    (pdb_text, max_pockets, contact_cutoff_a),
                )
                return [
                    BioAllostericPathwayResult(
                        distal_pocket_rank=int(r[0]),
                        distal_pocket_id=r[1],
                        ortho_to_distal_dist_a=float(r[2]),
                        pathway_hop_count=int(r[3]),
                        minimax_bottleneck_cap=float(r[4]),
                        bottleneck_residue=r[5],
                        mean_pathway_frustration=float(r[6]),
                        distal_cryptic_score=float(r[7]),
                        allosteric_coupling_score=float(r[8]),
                        pathway_residues=list(r[9]),
                        passes_allosteric_gate=bool(r[10]),
                        allosteric_verdict=r[11],
                        packed_pgal=bytes(r[12]),
                    )
                    for r in cur.fetchall()
                ]

    def peek_container_fast(self, container_bytea: bytes) -> Dict[str, Any]:
        """
        Universal O(1) Zero-Copy Header Dispatcher & Thread-Local Memoization Gate across all
        `pg_bio` inline binary containers (`"PGPA"`, `"PGFP"`, `"PGMC"`, `"PGRX"`, `"PGAL"`).
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT container_magic, byte_size, is_inline_zero_toast,
                           primary_metric, secondary_metric, passes_quality_gate,
                           gate_verdict, thread_cache_hit, total_thread_cache_hits
                    FROM bio_peek_container_fast(%s);
                    """,
                    (container_bytea,),
                )
                r = cur.fetchone()
                return {
                    "container_magic": r[0],
                    "byte_size": int(r[1]),
                    "is_inline_zero_toast": bool(r[2]),
                    "primary_metric": float(r[3]),
                    "secondary_metric": float(r[4]),
                    "passes_quality_gate": bool(r[5]),
                    "gate_verdict": r[6],
                    "thread_cache_hit": bool(r[7]),
                    "total_thread_cache_hits": int(r[8]),
                }

    # ------------------------------------------------------------------
    # Layer 26: Single-Cell Causal Perturbation, Decoy & Sensitivity SDK
    # ------------------------------------------------------------------
    def evaluate_perturbation_contrast(
        self,
        healthy_centroid: List[float],
        diseased_centroid: List[float],
        ko_diseased_emb: List[float],
        oe_healthy_emb: List[float],
    ) -> BioPerturbationContrastResult:
        """
        Evaluates paired KO(diseased) + OE(healthy) single-cell perturbation embeddings
        along the healthy-to-diseased axis (`bio_perturbation_reversion_contrast`),
        rejecting unidirectional passive inflammatory decoys.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT ko_restoration_proj, oe_pathogenesis_proj, off_axis_drift,
                           directional_concordance, bidirectional_causal_score,
                           is_causal_driver, is_passive_decoy_pattern,
                           perturbation_verdict, pgpt_sketch_64b
                    FROM bio_perturbation_reversion_contrast(%s::real[], %s::real[], %s::real[], %s::real[]);
                    """,
                    (healthy_centroid, diseased_centroid, ko_diseased_emb, oe_healthy_emb),
                )
                r = cur.fetchone()
                return BioPerturbationContrastResult(
                    ko_restoration_proj=float(r[0]),
                    oe_pathogenesis_proj=float(r[1]),
                    off_axis_drift=float(r[2]),
                    directional_concordance=float(r[3]),
                    bidirectional_causal_score=float(r[4]),
                    is_causal_driver=bool(r[5]),
                    is_passive_decoy_pattern=bool(r[6]),
                    perturbation_verdict=r[7],
                    pgpt_sketch_64b=bytes(r[8]),
                )

    def calibrate_decoy_fisher(
        self,
        scores: List[float],
        is_positive: List[bool],
        is_decoy: List[bool],
        threshold: float = 0.25,
    ) -> BioDecoyCalibrationResult:
        """
        Runs exact one-sided Fisher enrichment & planted-decoy pass-rate calibration
        (`bio_decoy_fisher_calibration`), recommending an honest pillar weight multiplier.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT n_evaluated, n_passing, positive_base_rate,
                           positive_pass_precision, decoy_pass_rate,
                           enrichment_over_base, fisher_one_sided_p,
                           recommended_weight_scale, calibration_verdict
                    FROM bio_decoy_fisher_calibration(%s::float8[], %s::boolean[], %s::boolean[], %s::float8);
                    """,
                    (scores, is_positive, is_decoy, threshold),
                )
                r = cur.fetchone()
                return BioDecoyCalibrationResult(
                    n_evaluated=int(r[0]),
                    n_passing=int(r[1]),
                    positive_base_rate=float(r[2]),
                    positive_pass_precision=float(r[3]),
                    decoy_pass_rate=float(r[4]),
                    enrichment_over_base=float(r[5]),
                    fisher_one_sided_p=float(r[6]),
                    recommended_weight_scale=float(r[7]),
                    calibration_verdict=r[8],
                )

    def audit_rank_sensitivity(
        self,
        gene_symbols: List[str],
        pillar_scores_flat: List[float],
        n_pillars: int,
        base_weights: List[float],
        top_k: int = 100,
        n_perturbations: int = 100,
        max_jitter_frac: float = 0.35,
    ) -> List[BioSensitivityRankResult]:
        """
        Runs Monte Carlo weight-perturbation sensitivity analysis (`bio_rank_sensitivity_audit`)
        across `n_perturbations` trials inside PostgreSQL.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT gene_symbol, base_score, base_rank, median_perturbed_rank,
                           max_rank_displacement, top_k_survival_fraction, is_robust_top_k
                    FROM bio_rank_sensitivity_audit(%s::text[], %s::float8[], %s, %s::float8[], %s, %s, %s);
                    """,
                    (
                        gene_symbols,
                        pillar_scores_flat,
                        n_pillars,
                        base_weights,
                        top_k,
                        n_perturbations,
                        max_jitter_frac,
                    ),
                )
                return [
                    BioSensitivityRankResult(
                        gene_symbol=r[0],
                        base_score=float(r[1]),
                        base_rank=int(r[2]),
                        median_perturbed_rank=int(r[3]),
                        max_rank_displacement=int(r[4]),
                        top_k_survival_fraction=float(r[5]),
                        is_robust_top_k=bool(r[6]),
                    )
                    for r in cur.fetchall()
                ]

    def query_efo_indication_targets(
        self,
        efo_id: str = "EFO_0003767",
        licensed_only: bool = False,
        max_promiscuity: int = 10,
    ) -> List[Dict[str, Any]]:
        """
        Queries the official `bio_efo_indication_targets` catalog joined with `bio_gene_hygiene_masks`
        to enforce indication-specific drug licensing and prevent off-indication / pan-essential traps.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT t.gene_symbol, t.drug_name, t.max_clinical_phase,
                           t.license_mentions_indication, t.mechanism_of_action,
                           t.target_promiscuity_count, t.trial_outcome,
                           COALESCE(h.is_pan_essential, false) AS is_pan_essential,
                           COALESCE(h.is_passive_inflammation_decoy, false) AS is_decoy
                    FROM bio_efo_indication_targets t
                    LEFT JOIN bio_gene_hygiene_masks h ON h.gene_symbol = t.gene_symbol
                    WHERE t.efo_id = %s
                      AND (NOT %s OR t.license_mentions_indication = true)
                      AND t.target_promiscuity_count <= %s
                    ORDER BY t.license_mentions_indication DESC, t.max_clinical_phase DESC, t.gene_symbol ASC;
                    """,
                    (efo_id, licensed_only, max_promiscuity),
                )
                return [
                    {
                        "gene_symbol": r[0],
                        "drug_name": r[1],
                        "max_clinical_phase": int(r[2]),
                        "license_mentions_indication": bool(r[3]),
                        "mechanism_of_action": r[4],
                        "target_promiscuity_count": int(r[5]),
                        "trial_outcome": r[6],
                        "is_pan_essential": bool(r[7]),
                        "is_decoy": bool(r[8]),
                    }
                    for r in cur.fetchall()
                ]

    # ------------------------------------------------------------------
    # Layer 27: Multi-State Binder Counter-Screening & Air-Gapped MS/MS
    # ------------------------------------------------------------------
    def counterscreen_binder(
        self,
        on_target_pdb: str,
        off_target_pdbs: Optional[List[str]] = None,
        binder_chain: str = "B",
        hotspot_chain: str = "A",
        hotspot_residues: Optional[List[int]] = None,
        tm_belt_z: Optional[tuple] = None,
        mask_truncation_scars: bool = True,
        max_cb_contact_a: float = 8.5,
    ) -> BioBinderCounterscreenResult:
        """
        Boundary-ingests PDB structures into `BioStructure` (`bio_parse_pdb_structure`),
        composes `BioResidueMask` (`|` union over transmembrane belts & truncation scars),
        and executes `bio_counterscreen_binder` in a single SQL query.
        """
        off_pdbs = off_target_pdbs or []
        hot_res = hotspot_residues or []
        has_tm = tm_belt_z is not None
        z_lo = float(tm_belt_z[0]) if has_tm else 0.0
        z_hi = float(tm_belt_z[1]) if has_tm else 0.0

        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    WITH parsed AS (
                        SELECT
                            bio_parse_pdb_structure(%s) AS st_on,
                            ARRAY(
                                SELECT bio_parse_pdb_structure(p)
                                FROM unnest(%s::text[]) AS p
                            ) AS st_offs
                    ),
                    masks AS (
                        SELECT
                            p.st_on,
                            p.st_offs,
                            bio_mask_residues(%s, %s::integer[]) AS hot_mask,
                            (
                                CASE WHEN %s
                                     THEN bio_mask_transmembrane_belt(p.st_on, %s, %s, 0.15)
                                     ELSE bio_mask_residues('A', ARRAY[]::integer[])
                                END
                                |
                                CASE WHEN %s
                                     THEN bio_mask_truncation_scar(p.st_on, 6.5)
                                     ELSE bio_mask_residues('A', ARRAY[]::integer[])
                                END
                            ) AS forb_mask
                        FROM parsed p
                    )
                    SELECT cs.hotspot_cb_contacts, cs.total_interface_contacts,
                           cs.hotspot_contact_share, cs.closest_hotspot_cb_dist_a,
                           cs.forbidden_surface_contacts, cs.forbidden_contact_share,
                           cs.on_target_ipsae, cs.on_target_minipae_a,
                           cs.max_off_target_ipsae, cs.selectivity_delta_ipsae,
                           cs.interface_hbonds, cs.interface_buns,
                           cs.passes_counterscreen_gate, cs.triage_verdict,
                           cs.pgbc_sketch_64b
                    FROM masks m,
                    LATERAL bio_counterscreen_binder(
                        m.st_on, m.st_offs, %s, m.hot_mask, m.forb_mask, %s
                    ) cs;
                    """,
                    (
                        on_target_pdb,
                        off_pdbs,
                        hotspot_chain,
                        hot_res,
                        has_tm,
                        z_lo,
                        z_hi,
                        mask_truncation_scars,
                        binder_chain,
                        max_cb_contact_a,
                    ),
                )
                r = cur.fetchone()
                return BioBinderCounterscreenResult(
                    hotspot_cb_contacts=int(r[0]),
                    total_interface_contacts=int(r[1]),
                    hotspot_contact_share=float(r[2]),
                    closest_hotspot_cb_dist_a=float(r[3]),
                    forbidden_surface_contacts=int(r[4]),
                    forbidden_contact_share=float(r[5]),
                    on_target_ipsae=float(r[6]),
                    on_target_minipae_a=float(r[7]),
                    max_off_target_ipsae=float(r[8]),
                    selectivity_delta_ipsae=float(r[9]),
                    interface_hbonds=int(r[10]),
                    interface_buns=int(r[11]),
                    passes_counterscreen_gate=bool(r[12]),
                    triage_verdict=r[13],
                    pgbc_sketch_64b=bytes(r[14]),
                )

    def dereplicate_mgf_against_smiles(
        self,
        mgf_text: str,
        candidates: List[Dict[str, str]],
        adduct: str = "[M+H]+",
        ppm_tolerance: float = 20.0,
        top_k_per_spectrum: int = 3,
    ) -> List[BioMsmsDereplicationResult]:
        """
        Air-gapped small-molecule MS/MS dereplication: ingests MGF spectra (`parse_mgf_text`),
        predicts in-silico MS2 spectra for candidate SMILES (`parse_smiles` -> `bio_predict_mol_ms2_spectrum`),
        prefilters via 256-bit `POPCNT` sketches, and ranks hits via GNPS Modified Cosine (`bio_msms_modified_cosine`).
        """
        cand_ids = [c["id"] for c in candidates]
        cand_smiles = [c["smiles"] for c in candidates]
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    WITH obs AS (
                        SELECT * FROM parse_mgf_text(%s)
                    ),
                    cands AS (
                        SELECT u.cand_id, u.smi, pred.precursor_mz, pred.spectrum, pred.fastscan_32b
                        FROM unnest(%s::text[], %s::text[]) AS u(cand_id, smi),
                        LATERAL bio_predict_mol_ms2_spectrum(parse_smiles(u.smi), %s) pred
                    ),
                    scored AS (
                        SELECT
                            o.spectrum_id,
                            c.cand_id,
                            c.smi,
                            o.precursor_mz AS obs_mz,
                            c.precursor_mz AS pred_mz,
                            bio_msms_sketch_similarity(o.fastscan_32b, c.fastscan_32b) AS sketch_sim,
                            mc.modified_cosine,
                            mc.direct_cosine,
                            mc.matched_peaks,
                            mc.direct_matched_peaks,
                            mc.neutral_loss_matched_peaks,
                            mc.precursor_mass_shift_da,
                            mc.dereplication_verdict,
                            ROW_NUMBER() OVER (
                                PARTITION BY o.spectrum_id
                                ORDER BY mc.modified_cosine DESC,
                                         bio_msms_sketch_similarity(o.fastscan_32b, c.fastscan_32b) DESC
                            ) AS rk
                        FROM obs o
                        CROSS JOIN cands c
                        CROSS JOIN LATERAL bio_msms_modified_cosine(
                            o.spectrum, c.spectrum, o.precursor_mz, c.precursor_mz, %s, 0.5
                        ) mc
                    )
                    SELECT spectrum_id, cand_id, smi, obs_mz, pred_mz, sketch_sim,
                           modified_cosine, direct_cosine, matched_peaks,
                           direct_matched_peaks, neutral_loss_matched_peaks,
                           precursor_mass_shift_da, dereplication_verdict
                    FROM scored
                    WHERE rk <= %s
                    ORDER BY spectrum_id ASC, rk ASC;
                    """,
                    (mgf_text, cand_ids, cand_smiles, adduct, ppm_tolerance, top_k_per_spectrum),
                )
                return [
                    BioMsmsDereplicationResult(
                        spectrum_id=r[0],
                        candidate_id=r[1],
                        smiles=r[2],
                        obs_precursor_mz=float(r[3]),
                        pred_precursor_mz=float(r[4]),
                        sketch_similarity=float(r[5]),
                        modified_cosine=float(r[6]),
                        direct_cosine=float(r[7]),
                        matched_peaks=int(r[8]),
                        direct_matched_peaks=int(r[9]),
                        neutral_loss_matched_peaks=int(r[10]),
                        precursor_mass_shift_da=float(r[11]),
                        dereplication_verdict=r[12],
                    )
                    for r in cur.fetchall()
                ]

    def search_parent_topk_chunks(
        self,
        parent_ids: List[str],
        chunk_ids: List[int],
        scores: List[float],
        top_k: int = 10,
    ) -> List[BioParentTopKHit]:
        """
        ParadeDB-inspired single-pass Parent-Aware Top-K streaming aggregation (`bio_parent_topk_agg`):
        enforces `parent_id` uniqueness directly inside the evaluation heap so repeat-rich proteins
        (WD40, Ankyrin, LRR, Zn-finger) or multi-pocket conformers never crowd out distinct parent hits.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    WITH agg AS (
                        SELECT bio_parent_topk_agg(u.pid, u.cid, u.sc, %s) AS h
                        FROM unnest(%s::text[], %s::integer[], %s::float8[]) AS u(pid, cid, sc)
                    )
                    SELECT rank, parent_id, winning_chunk_id, best_score, siblings_admitted
                    FROM agg, LATERAL bio_unnest_parent_topk(agg.h)
                    ORDER BY rank ASC;
                    """,
                    (top_k, parent_ids, chunk_ids, scores),
                )
                return [
                    BioParentTopKHit(
                        rank=int(r[0]),
                        parent_id=r[1],
                        winning_chunk_id=int(r[2]),
                        best_score=float(r[3]),
                        siblings_admitted=int(r[4]),
                    )
                    for r in cur.fetchall()
                ]

    def search_dual_domain_cohits(
        self,
        chunks: List[Dict[str, Any]],
        query_vec_a: List[float],
        query_vec_b: List[float],
        min_linker_aa: int = 6,
        top_k: int = 10,
    ) -> List[BioDualCoHitResult]:
        """
        Single-pass chimeric multi-domain & bivalent `pSLiM` tether search (`bio_dual_cohit_topk_agg`):
        encodes chunks into zero-TOAST 256-bit Walsh-Hadamard RaBitQ sketches (`BioChunkSketch`),
        intersects `query_vec_a` and `query_vec_b` per `parent_id` with non-overlapping linker enforcement
        (`linker_gap >= min_linker_aa`), and returns the top-K distinct chimeric parents.
        """
        pids = [str(c["parent_id"]) for c in chunks]
        cids = [int(c["chunk_id"]) for c in chunks]
        starts = [int(c["start_pos"]) for c in chunks]
        ends = [int(c["end_pos"]) for c in chunks]
        vecs_json = json.dumps([list(c["vec"]) for c in chunks])
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    WITH parsed_vecs AS (
                        SELECT ord::integer AS idx,
                               ARRAY(SELECT jsonb_array_elements_text(elem)::float4) AS v
                        FROM jsonb_array_elements(%s::jsonb) WITH ORDINALITY AS t(elem, ord)
                    ),
                    meta AS (
                        SELECT ord::integer AS idx, pid, cid, st, en
                        FROM unnest(%s::text[], %s::integer[], %s::integer[], %s::integer[])
                             WITH ORDINALITY AS u(pid, cid, st, en, ord)
                    ),
                    qa_qb AS (
                        SELECT bio_chunk_sketch(-1, 1, 32, %s::float4[]) AS qa,
                               bio_chunk_sketch(-2, 1, 32, %s::float4[]) AS qb
                    ),
                    agg AS (
                        SELECT bio_dual_cohit_topk_agg(
                                   m.pid,
                                   bio_chunk_sketch(m.cid, m.st, m.en, pv.v),
                                   q.qa,
                                   q.qb,
                                   %s,
                                   %s
                               ) AS ch
                        FROM meta m
                        JOIN parsed_vecs pv ON pv.idx = m.idx
                        CROSS JOIN qa_qb q
                    )
                    SELECT rank, parent_id, chunk_a_id, chunk_b_id, linker_gap_aa, dist_a, dist_b, combined_score
                    FROM agg, LATERAL bio_unnest_dual_cohit_topk(agg.ch)
                    ORDER BY rank ASC;
                    """,
                    (vecs_json, pids, cids, starts, ends, query_vec_a, query_vec_b, min_linker_aa, top_k),
                )
                return [
                    BioDualCoHitResult(
                        rank=int(r[0]),
                        parent_id=r[1],
                        chunk_a_id=int(r[2]),
                        chunk_b_id=int(r[3]),
                        linker_gap_aa=int(r[4]),
                        dist_a=float(r[5]),
                        dist_b=float(r[6]),
                        combined_score=float(r[7]),
                    )
                    for r in cur.fetchall()
                ]

    def search_homologs_diverse(
        self,
        target_uniprot_id: str,
        limit: int = 10,
        policy_name: str = "clade_diverse_homologs",
        max_distance: float = 0.45,
        len_tolerance: float = 0.35,
        min_entropy: float = 1.8,
    ) -> List[BioDiverseHomologHit]:
        """
        Bounded adaptive LIMIT-doubling clade/genus-diverse homolog search (`pg_bio_search_homologs_diverse`):
        preserves explicit `LIMIT` pushdown into `pg_vectorsearch` PRISM while guaranteeing `limit`
        distinct evolutionary clades enter Stage-2 `<~>` Smith-Waterman alignment.
        """
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT rank, uniprot_id, clade_key, name, cosine_distance, hybrid_score, adaptive_limit_used
                    FROM pg_bio_search_homologs_diverse(%s, %s, %s, %s, %s, %s)
                    ORDER BY rank ASC;
                    """,
                    (target_uniprot_id, limit, policy_name, max_distance, len_tolerance, min_entropy),
                )
                return [
                    BioDiverseHomologHit(
                        rank=int(r[0]),
                        uniprot_id=r[1],
                        clade_key=r[2],
                        name=r[3] or "",
                        cosine_distance=float(r[4]),
                        hybrid_score=float(r[5]),
                        adaptive_limit_used=int(r[6]),
                    )
                    for r in cur.fetchall()
                ]

    def simd_i8_backend(self) -> str:
        """Reports the active runtime SIMD integer dot-product backend for `BioVecInt8G128`."""
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute("SELECT bio_simd_i8_backend();")
                return str(cur.fetchone()[0])

    def encode_3dn_coords(
        self,
        res_idx: List[int],
        xs: List[float],
        ys: List[float],
        zs: List[float],
        ss_states: List[int],
        cutoff_a: float = 15.0,
        min_seq_sep: int = 5,
    ) -> Bio3DnEncodingResult:
        """Encodes Cα coordinates and SS states (`0=Coil, 1=Helix, 2=Sheet, 3=Turn`) into the `3Dn` alphabet."""
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT n_residues, seq_3dn, mean_entropy_3dn, mean_jaccard, sketch_3dn::text
                    FROM bio_3dn_encode_coords(%s::int4[], %s::real[], %s::real[], %s::real[], %s::int2[], %s::real, %s::int4);
                    """,
                    (res_idx, xs, ys, zs, ss_states, cutoff_a, min_seq_sep),
                )
                r = cur.fetchone()
                return Bio3DnEncodingResult(
                    n_residues=int(r[0]),
                    seq_3dn=str(r[1]),
                    mean_entropy_3dn=float(r[2]),
                    mean_jaccard=float(r[3]),
                    sketch_3dn=str(r[4]),
                )

    def compare_3dn_sketches(self, sketch_a: str, sketch_b: str) -> Bio3DnSimilarityResult:
        """Computes 128-bit 64-hot POPCNT similarity between two `Bio3DnSketch` values."""
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT shared_bits, cosine_64hot, tanimoto_64hot, hamming_dist, is_fold_match
                    FROM alpha3dn.compare(%s::Bio3DnSketch, %s::Bio3DnSketch);
                    """,
                    (sketch_a, sketch_b),
                )
                r = cur.fetchone()
                return Bio3DnSimilarityResult(
                    shared_bits=int(r[0]),
                    cosine_64hot=float(r[1]),
                    tanimoto_64hot=float(r[2]),
                    hamming_dist=int(r[3]),
                    is_fold_match=bool(r[4]),
                )

    def dual_alphabet_score(
        self,
        s3di_a: bytes,
        s3dn_a: str,
        s3di_b: bytes,
        s3dn_b: str,
        w_3di: float = 0.55,
        w_3dn: float = 0.45,
    ) -> BioDualAlphabetScoreResult:
        """Fuses Layer 23 `3Di` (`PGFP` or 16B sketch) with orthogonal Layer 30 `3Dn` (`Bio3DnSketch`)."""
        with self._get_conn() as conn:
            with conn.cursor() as cur:
                cur.execute(
                    """
                    SELECT sim_3di, sim_3dn, fused_score, alpha_agreement, is_twilight_homolog
                    FROM bio_dual_alphabet_score(%s, %s::Bio3DnSketch, %s, %s::Bio3DnSketch, %s::real, %s::real);
                    """,
                    (s3di_a, s3dn_a, s3di_b, s3dn_b, w_3di, w_3dn),
                )
                r = cur.fetchone()
                return BioDualAlphabetScoreResult(
                    sim_3di=float(r[0]),
                    sim_3dn=float(r[1]),
                    fused_score=float(r[2]),
                    alpha_agreement=float(r[3]),
                    is_twilight_homolog=bool(r[4]),
                )


