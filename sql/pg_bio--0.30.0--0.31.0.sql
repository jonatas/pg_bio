-- Upgrade migration for pg_bio 0.30.0 -> 0.31.0 (PostgreSQL 19)

-- Adds Layer 31: PG 19 Elastic AIO ReadStream helpers & ECIFP 3D interaction fingerprints.

-- pg_bio::bio_readstream_prefetch_blocks
CREATE  FUNCTION "bio_readstream_prefetch_blocks"(
	"rel" oid, /* pg_sys :: Oid */
	"block_numbers" INT[] /* Vec < i32 > */
) RETURNS TABLE (
	"blocks_requested" bigint,  /* i64 */
	"unique_blocks" bigint,  /* i64 */
	"valid_blocks" bigint,  /* i64 */
	"elapsed_ms" double precision,  /* f64 */
	"prefetch_mode" TEXT  /* String */
)
STRICT VOLATILE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_readstream_prefetch_blocks_wrapper';

-- pg_bio::bio_readstream_benchmark_mode
CREATE  FUNCTION "bio_readstream_benchmark_mode"(
	"rel" oid, /* pg_sys :: Oid */
	"block_numbers" INT[], /* Vec < i32 > */
	"use_readstream" bool DEFAULT true /* bool */
) RETURNS TABLE (
	"mode" TEXT,  /* String */
	"unique_blocks" bigint,  /* i64 */
	"valid_blocks" bigint,  /* i64 */
	"elapsed_ms" double precision  /* f64 */
)
STRICT VOLATILE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_readstream_benchmark_mode_wrapper';

-- pg_bio::bio_readstream_rerank_halfvec_tids
CREATE  FUNCTION "bio_readstream_rerank_halfvec_tids"(
	"rel" oid, /* pg_sys :: Oid */
	"tids" tid[], /* Vec < pg_sys :: ItemPointerData > */
	"attnum" smallint, /* i16 */
	"query" real[], /* Vec < f32 > */
	"top_k" INT DEFAULT 10 /* i32 */
) RETURNS TABLE (
	"rank" INT,  /* i32 */
	"ctid" tid,  /* pg_sys :: ItemPointerData */
	"cosine_distance" double precision,  /* f64 */
	"tids_scanned" bigint,  /* i64 */
	"unique_blocks" bigint  /* i64 */
)
STRICT VOLATILE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_readstream_rerank_halfvec_tids_wrapper';

-- pg_bio::bio_classify_arpeggio_contact
CREATE  FUNCTION "bio_classify_arpeggio_contact"(
	"dist_a" real, /* f32 */
	"elem_prot" TEXT, /* & str */
	"elem_lig" TEXT, /* & str */
	"charge_prot" real DEFAULT 0.0, /* f32 */
	"charge_lig" real DEFAULT 0.0, /* f32 */
	"is_arom_prot" bool DEFAULT false, /* bool */
	"is_arom_lig" bool DEFAULT false, /* bool */
	"angle_deg" real DEFAULT 180.0 /* f32 */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_classify_arpeggio_contact_wrapper';

-- BioEcifp
CREATE TYPE BioEcifp;

-- src/lib.rs:25146
-- pg_bio::bioecifp_in
CREATE  FUNCTION "bioecifp_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS BioEcifp /* Option < BioEcifp > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bioecifp_in_wrapper';

-- src/lib.rs:25146
-- pg_bio::bioecifp_out
CREATE  FUNCTION "bioecifp_out"(
	"input" BioEcifp /* BioEcifp */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bioecifp_out_wrapper';

-- src/lib.rs:25146
-- BioEcifp
CREATE TYPE BioEcifp (
	INTERNALLENGTH = variable,
	INPUT = bioecifp_in, /* pg_bio::bioecifp_in */
	OUTPUT = bioecifp_out, /* pg_bio::bioecifp_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:25412
-- pg_bio::bio_ecifp_agg_ffunc
CREATE  FUNCTION "bio_ecifp_agg_ffunc"(
	"state" BioEcifpAggState /* Option < BioEcifpAggState > */
) RETURNS BioEcifp /* BioEcifp */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_ecifp_agg_ffunc_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:25337
-- pg_bio::bio_ecifp_tanimoto_distance
CREATE  FUNCTION "bio_ecifp_tanimoto_distance"(
	"a" BioEcifp, /* BioEcifp */
	"b" BioEcifp /* BioEcifp */
) RETURNS real /* f32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_ecifp_tanimoto_distance_wrapper';

-- src/lib.rs:25337
-- pg_bio::bio_ecifp_tanimoto_distance
CREATE OPERATOR <%> (
	PROCEDURE="bio_ecifp_tanimoto_distance",
	LEFTARG=BioEcifp, /* BioEcifp */
	RIGHTARG=BioEcifp /* BioEcifp */
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:25274
-- pg_bio::bio_ecifp_encode_contacts
CREATE  FUNCTION "bio_ecifp_encode_contacts"(
	"prot_atom_env" INT[], /* Vec < i32 > */
	"lig_atom_env" INT[], /* Vec < i32 > */
	"interaction_masks" INT[], /* Vec < i32 > */
	"bond_radius" smallint DEFAULT 2 /* i16 */
) RETURNS BioEcifp /* BioEcifp */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_ecifp_encode_contacts_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:25307
-- pg_bio::bio_ecifp_similarity
CREATE  FUNCTION "bio_ecifp_similarity"(
	"a" BioEcifp, /* BioEcifp */
	"b" BioEcifp /* BioEcifp */
) RETURNS TABLE (
	"shared_bits" INT,  /* i32 */
	"union_bits" INT,  /* i32 */
	"tanimoto" real,  /* f32 */
	"dice" real,  /* f32 */
	"cosine_bin" real,  /* f32 */
	"is_equivalent_mode" bool  /* bool */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_ecifp_similarity_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23258
-- BioDualCoHitTopK
CREATE TYPE BioDualCoHitTopK;

-- src/lib.rs:23258
-- pg_bio::biodualcohittopk_in
CREATE  FUNCTION "biodualcohittopk_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS BioDualCoHitTopK /* Option < BioDualCoHitTopK > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biodualcohittopk_in_wrapper';

-- src/lib.rs:23258
-- pg_bio::biodualcohittopk_out
CREATE  FUNCTION "biodualcohittopk_out"(
	"input" BioDualCoHitTopK /* BioDualCoHitTopK */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biodualcohittopk_out_wrapper';

-- src/lib.rs:23258
-- BioDualCoHitTopK
CREATE TYPE BioDualCoHitTopK (
	INTERNALLENGTH = variable,
	INPUT = biodualcohittopk_in, /* pg_bio::biodualcohittopk_in */
	OUTPUT = biodualcohittopk_out, /* pg_bio::biodualcohittopk_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23564
-- pg_bio::bio_unnest_dual_cohit_topk
CREATE  FUNCTION "bio_unnest_dual_cohit_topk"(
	"ch" BioDualCoHitTopK /* BioDualCoHitTopK */
) RETURNS TABLE (
	"rank" INT,  /* i32 */
	"parent_id" TEXT,  /* String */
	"chunk_a_id" INT,  /* i32 */
	"chunk_b_id" INT,  /* i32 */
	"linker_gap_aa" INT,  /* i32 */
	"dist_a" double precision,  /* f64 */
	"dist_b" double precision,  /* f64 */
	"combined_score" double precision  /* f64 */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_unnest_dual_cohit_topk_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23507
-- pg_bio::bio_dual_cohit_topk_combine
CREATE  FUNCTION "bio_dual_cohit_topk_combine"(
	"a" BioDualCoHitTopK, /* Option < BioDualCoHitTopK > */
	"b" BioDualCoHitTopK /* Option < BioDualCoHitTopK > */
) RETURNS BioDualCoHitTopK /* Option < BioDualCoHitTopK > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_dual_cohit_topk_combine_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23549
-- pg_bio::matched_chimeras
CREATE  FUNCTION "matched_chimeras"(
	"ch" BioDualCoHitTopK /* BioDualCoHitTopK */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'matched_chimeras_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23554
-- pg_bio::cutoff_pair_distance
CREATE  FUNCTION "cutoff_pair_distance"(
	"ch" BioDualCoHitTopK /* BioDualCoHitTopK */
) RETURNS double precision /* f64 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'cutoff_pair_distance_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:18573
-- BioCsrPseudobulk
CREATE TYPE BioCsrPseudobulk;

-- src/lib.rs:18573
-- pg_bio::biocsrpseudobulk_in
CREATE  FUNCTION "biocsrpseudobulk_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS BioCsrPseudobulk /* Option < BioCsrPseudobulk > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biocsrpseudobulk_in_wrapper';

-- src/lib.rs:18573
-- pg_bio::biocsrpseudobulk_out
CREATE  FUNCTION "biocsrpseudobulk_out"(
	"input" BioCsrPseudobulk /* BioCsrPseudobulk */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biocsrpseudobulk_out_wrapper';

-- src/lib.rs:18573
-- BioCsrPseudobulk
CREATE TYPE BioCsrPseudobulk (
	INTERNALLENGTH = variable,
	INPUT = biocsrpseudobulk_in, /* pg_bio::biocsrpseudobulk_in */
	OUTPUT = biocsrpseudobulk_out, /* pg_bio::biocsrpseudobulk_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19230
-- pg_bio::cell_count
CREATE  FUNCTION "cell_count"(
	"pb" BioCsrPseudobulk /* BioCsrPseudobulk */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'cell_count_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19208
-- pg_bio::bio_csr_pseudobulk_combine
CREATE  FUNCTION "bio_csr_pseudobulk_combine"(
	"a" BioCsrPseudobulk, /* Option < BioCsrPseudobulk > */
	"b" BioCsrPseudobulk /* Option < BioCsrPseudobulk > */
) RETURNS BioCsrPseudobulk /* Option < BioCsrPseudobulk > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_csr_pseudobulk_combine_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19139
-- pg_bio::bio_csr_pseudobulk_sfunc
CREATE  FUNCTION "bio_csr_pseudobulk_sfunc"(
	"state" BioCsrPseudobulk, /* Option < BioCsrPseudobulk > */
	"expressed_gene_ids" INT[], /* :: std :: option :: Option < Vec < i32 > > */
	"expression_counts" real[] /* :: std :: option :: Option < Vec < f32 > > */
) RETURNS BioCsrPseudobulk /* Option < BioCsrPseudobulk > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_csr_pseudobulk_sfunc_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19236
-- pg_bio::total_umi
CREATE  FUNCTION "total_umi"(
	"pb" BioCsrPseudobulk /* BioCsrPseudobulk */
) RETURNS double precision /* f64 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'total_umi_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19242
-- pg_bio::bio_pseudobulk_cpm
CREATE  FUNCTION "bio_pseudobulk_cpm"(
	"pb" BioCsrPseudobulk, /* BioCsrPseudobulk */
	"gene_id" INT /* i32 */
) RETURNS double precision /* f64 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_pseudobulk_cpm_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:19255
-- pg_bio::bio_donor_pseudobulk_de
CREATE  FUNCTION "bio_donor_pseudobulk_de"(
	"diseased_donors" BioCsrPseudobulk[], /* Vec < BioCsrPseudobulk > */
	"healthy_donors" BioCsrPseudobulk[], /* Vec < BioCsrPseudobulk > */
	"min_donors_per_arm" INT DEFAULT 2 /* i32 */
) RETURNS TABLE (
	"gene_id" INT,  /* i32 */
	"n_diseased_donors" INT,  /* i32 */
	"n_healthy_donors" INT,  /* i32 */
	"mean_cpm_diseased" double precision,  /* f64 */
	"mean_cpm_healthy" double precision,  /* f64 */
	"log2_fc" double precision,  /* f64 */
	"welch_t_stat" double precision,  /* f64 */
	"two_sided_p_value" double precision,  /* f64 */
	"cohort_split_concordant" bool,  /* bool */
	"passes_donor_replication" bool  /* bool */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_donor_pseudobulk_de_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22715
-- BioChunkSketch
CREATE TYPE BioChunkSketch;

-- src/lib.rs:22715
-- pg_bio::biochunksketch_in
CREATE  FUNCTION "biochunksketch_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS BioChunkSketch /* Option < BioChunkSketch > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biochunksketch_in_wrapper';

-- src/lib.rs:22715
-- pg_bio::biochunksketch_out
CREATE  FUNCTION "biochunksketch_out"(
	"input" BioChunkSketch /* BioChunkSketch */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'biochunksketch_out_wrapper';

-- src/lib.rs:22715
-- BioChunkSketch
CREATE TYPE BioChunkSketch (
	INTERNALLENGTH = variable,
	INPUT = biochunksketch_in, /* pg_bio::biochunksketch_in */
	OUTPUT = biochunksketch_out, /* pg_bio::biochunksketch_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22933
-- pg_bio::chunk_soar_centroid
CREATE  FUNCTION "chunk_soar_centroid"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS smallint /* i16 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_soar_centroid_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23401
-- pg_bio::bio_dual_cohit_topk_sfunc
CREATE  FUNCTION "bio_dual_cohit_topk_sfunc"(
	"state" BioDualCoHitTopK, /* Option < BioDualCoHitTopK > */
	"parent_id" TEXT, /* Option < & str > */
	"chunk_sketch" BioChunkSketch, /* Option < BioChunkSketch > */
	"query_a" BioChunkSketch, /* Option < BioChunkSketch > */
	"query_b" BioChunkSketch, /* Option < BioChunkSketch > */
	"min_linker_aa" INT, /* Option < i32 > */
	"k" INT /* Option < i32 > */
) RETURNS BioDualCoHitTopK /* Option < BioDualCoHitTopK > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_dual_cohit_topk_sfunc_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22953
-- pg_bio::bio_chunk_sketch_distance
CREATE  FUNCTION "bio_chunk_sketch_distance"(
	"a" BioChunkSketch, /* BioChunkSketch */
	"b" BioChunkSketch /* BioChunkSketch */
) RETURNS double precision /* f64 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_chunk_sketch_distance_wrapper';

-- src/lib.rs:22953
-- pg_bio::bio_chunk_sketch_distance
CREATE OPERATOR <-> (
	PROCEDURE="bio_chunk_sketch_distance",
	LEFTARG=BioChunkSketch, /* BioChunkSketch */
	RIGHTARG=BioChunkSketch /* BioChunkSketch */
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22889
-- pg_bio::bio_chunk_sketch_g128
CREATE  FUNCTION "bio_chunk_sketch_g128"(
	"chunk_id" INT, /* i32 */
	"start_pos" INT, /* i32 */
	"end_pos" INT, /* i32 */
	"qvec" BioVecInt8G128 /* PgVarlena < BioVecInt8G128 > */
) RETURNS BioChunkSketch /* BioChunkSketch */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_chunk_sketch_g128_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22972
-- pg_bio::bio_chunk_sketch_dist_lb
CREATE  FUNCTION "bio_chunk_sketch_dist_lb"(
	"a" BioChunkSketch, /* BioChunkSketch */
	"b" BioChunkSketch /* BioChunkSketch */
) RETURNS double precision /* f64 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_chunk_sketch_dist_lb_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22923
-- pg_bio::chunk_span_len
CREATE  FUNCTION "chunk_span_len"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_span_len_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22908
-- pg_bio::chunk_id_of
CREATE  FUNCTION "chunk_id_of"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_id_of_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22913
-- pg_bio::chunk_start
CREATE  FUNCTION "chunk_start"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_start_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22877
-- pg_bio::bio_chunk_sketch
CREATE  FUNCTION "bio_chunk_sketch"(
	"chunk_id" INT, /* i32 */
	"start_pos" INT, /* i32 */
	"end_pos" INT, /* i32 */
	"vec" real[] /* Vec < f32 > */
) RETURNS BioChunkSketch /* BioChunkSketch */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_chunk_sketch_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22918
-- pg_bio::chunk_end
CREATE  FUNCTION "chunk_end"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_end_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22940
-- pg_bio::bio_chunk_linker_gap
CREATE  FUNCTION "bio_chunk_linker_gap"(
	"a" BioChunkSketch, /* BioChunkSketch */
	"b" BioChunkSketch /* BioChunkSketch */
) RETURNS INT /* i32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_chunk_linker_gap_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:22928
-- pg_bio::chunk_l2_centroid
CREATE  FUNCTION "chunk_l2_centroid"(
	"sk" BioChunkSketch /* BioChunkSketch */
) RETURNS smallint /* i16 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'chunk_l2_centroid_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24108
-- Bio3DnSketch
CREATE TYPE Bio3DnSketch;

-- src/lib.rs:24108
-- pg_bio::bio3dnsketch_in
CREATE  FUNCTION "bio3dnsketch_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS Bio3DnSketch /* Option < Bio3DnSketch > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio3dnsketch_in_wrapper';

-- src/lib.rs:24108
-- pg_bio::bio3dnsketch_out
CREATE  FUNCTION "bio3dnsketch_out"(
	"input" Bio3DnSketch /* Bio3DnSketch */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio3dnsketch_out_wrapper';

-- src/lib.rs:24108
-- Bio3DnSketch
CREATE TYPE Bio3DnSketch (
	INTERNALLENGTH = variable,
	INPUT = bio3dnsketch_in, /* pg_bio::bio3dnsketch_in */
	OUTPUT = bio3dnsketch_out, /* pg_bio::bio3dnsketch_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24413
-- pg_bio::bio_3dn_sketch_from_seq
CREATE  FUNCTION "bio_3dn_sketch_from_seq"(
	"seq_3dn" TEXT /* & str */
) RETURNS Bio3DnSketch /* Bio3DnSketch */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_sketch_from_seq_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24342
-- pg_bio::bio_3dn_encode_coords
CREATE  FUNCTION "bio_3dn_encode_coords"(
	"res_idx" INT[], /* Vec < i32 > */
	"xs" real[], /* Vec < f32 > */
	"ys" real[], /* Vec < f32 > */
	"zs" real[], /* Vec < f32 > */
	"ss_states" smallint[], /* Vec < i16 > */
	"cutoff_a" real DEFAULT 15.0, /* f32 */
	"min_seq_sep" INT DEFAULT 5 /* i32 */
) RETURNS TABLE (
	"n_residues" INT,  /* i32 */
	"seq_3dn" TEXT,  /* String */
	"mean_entropy_3dn" real,  /* f32 */
	"mean_jaccard" real,  /* f32 */
	"sketch_3dn" Bio3DnSketch  /* Bio3DnSketch */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_encode_coords_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24420
-- pg_bio::bio_3dn_sketch_similarity
CREATE  FUNCTION "bio_3dn_sketch_similarity"(
	"a" Bio3DnSketch, /* Bio3DnSketch */
	"b" Bio3DnSketch /* Bio3DnSketch */
) RETURNS TABLE (
	"shared_bits" INT,  /* i32 */
	"cosine_64hot" real,  /* f32 */
	"tanimoto_64hot" real,  /* f32 */
	"hamming_dist" INT,  /* i32 */
	"is_fold_match" bool  /* bool */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_sketch_similarity_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24447
-- pg_bio::bio_3dn_sketch_distance
CREATE  FUNCTION "bio_3dn_sketch_distance"(
	"a" Bio3DnSketch, /* Bio3DnSketch */
	"b" Bio3DnSketch /* Bio3DnSketch */
) RETURNS real /* f32 */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_sketch_distance_wrapper';

-- src/lib.rs:24447
-- pg_bio::bio_3dn_sketch_distance
CREATE OPERATOR <#> (
	PROCEDURE="bio_3dn_sketch_distance",
	LEFTARG=Bio3DnSketch, /* Bio3DnSketch */
	RIGHTARG=Bio3DnSketch /* Bio3DnSketch */
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24496
-- pg_bio::bio_dual_alphabet_score
CREATE  FUNCTION "bio_dual_alphabet_score"(
	"s3di_a" bytea, /* Vec < u8 > */
	"s3dn_a" Bio3DnSketch, /* Bio3DnSketch */
	"s3di_b" bytea, /* Vec < u8 > */
	"s3dn_b" Bio3DnSketch, /* Bio3DnSketch */
	"w_3di" real DEFAULT 0.55, /* f32 */
	"w_3dn" real DEFAULT 0.45 /* f32 */
) RETURNS TABLE (
	"sim_3di" real,  /* f32 */
	"sim_3dn" real,  /* f32 */
	"fused_score" real,  /* f32 */
	"alpha_agreement" real,  /* f32 */
	"is_twilight_homolog" bool  /* bool */
)
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_dual_alphabet_score_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24536
-- Bio3DnAggState
CREATE TYPE Bio3DnAggState;

-- src/lib.rs:24536
-- pg_bio::bio3dnaggstate_in
CREATE  FUNCTION "bio3dnaggstate_in"(
	"input" cstring /* Option < & '_ :: core :: ffi :: CStr > */
) RETURNS Bio3DnAggState /* Option < Bio3DnAggState > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio3dnaggstate_in_wrapper';

-- src/lib.rs:24536
-- pg_bio::bio3dnaggstate_out
CREATE  FUNCTION "bio3dnaggstate_out"(
	"input" Bio3DnAggState /* Bio3DnAggState */
) RETURNS cstring /* :: pgrx :: ffi :: CString */
IMMUTABLE STRICT PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio3dnaggstate_out_wrapper';

-- src/lib.rs:24536
-- Bio3DnAggState
CREATE TYPE Bio3DnAggState (
	INTERNALLENGTH = variable,
	INPUT = bio3dnaggstate_in, /* pg_bio::bio3dnaggstate_in */
	OUTPUT = bio3dnaggstate_out, /* pg_bio::bio3dnaggstate_out */
	STORAGE = extended
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24561
-- pg_bio::bio_3dn_agg_combine
CREATE  FUNCTION "bio_3dn_agg_combine"(
	"a" Bio3DnAggState, /* Option < Bio3DnAggState > */
	"b" Bio3DnAggState /* Option < Bio3DnAggState > */
) RETURNS Bio3DnAggState /* Option < Bio3DnAggState > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_agg_combine_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24541
-- pg_bio::bio_3dn_agg_sfunc
CREATE  FUNCTION "bio_3dn_agg_sfunc"(
	"state" Bio3DnAggState, /* Option < Bio3DnAggState > */
	"res_idx" INT, /* Option < i32 > */
	"sym_3dn" TEXT /* Option < & str > */
) RETURNS Bio3DnAggState /* Option < Bio3DnAggState > */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_agg_sfunc_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:24576
-- pg_bio::bio_3dn_agg_ffunc
CREATE  FUNCTION "bio_3dn_agg_ffunc"(
	"state" Bio3DnAggState /* Option < Bio3DnAggState > */
) RETURNS Bio3DnSketch /* Bio3DnSketch */
IMMUTABLE PARALLEL SAFE
LANGUAGE c /* Rust */
AS 'MODULE_PATHNAME', 'bio_3dn_agg_ffunc_wrapper';
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:1941
-- requires:
--   tanimoto_similarity
--   molecule_tanimoto
--   molecule_contains_molecule


-- 5. Create Tanimoto similarity and VF2 substructure operators
CREATE OPERATOR % (
    LEFTARG = real[],
    RIGHTARG = real[],
    PROCEDURE = tanimoto_similarity,
    COMMUTATOR = %
);

CREATE OPERATOR % (
    LEFTARG = Molecule,
    RIGHTARG = Molecule,
    PROCEDURE = molecule_tanimoto,
    COMMUTATOR = %
);

CREATE OPERATOR @> (
    LEFTARG = Molecule,
    RIGHTARG = Molecule,
    PROCEDURE = molecule_contains_molecule
);
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:20622
-- requires:
--   BioStructure
--   BioResidueMask
--   BioCsrPseudobulk
--   Spectrum
--   bio_residue_mask_union
--   bio_residue_mask_intersect
--   bio_residue_mask_diff
--   bio_residue_mask_contains
--   bio_spectrum_direct_cosine
--   bio_csr_pseudobulk_sfunc
--   bio_csr_pseudobulk_combine


-- =====================================================================
-- LAYER 26 & 27 OFFICIAL EXTENSION CATALOG, AGGREGATES & SCIENTIST DSL
-- =====================================================================

-- 1. Composable BioResidueMask Set Operators (`|`, `&`, `-`, `@>`)
CREATE OPERATOR | (
    LEFTARG = BioResidueMask,
    RIGHTARG = BioResidueMask,
    PROCEDURE = bio_residue_mask_union,
    COMMUTATOR = |
);

CREATE OPERATOR & (
    LEFTARG = BioResidueMask,
    RIGHTARG = BioResidueMask,
    PROCEDURE = bio_residue_mask_intersect,
    COMMUTATOR = &
);

CREATE OPERATOR - (
    LEFTARG = BioResidueMask,
    RIGHTARG = BioResidueMask,
    PROCEDURE = bio_residue_mask_diff
);

CREATE OPERATOR @> (
    LEFTARG = BioResidueMask,
    RIGHTARG = BioResidueMask,
    PROCEDURE = bio_residue_mask_contains
);

-- 2. Direct MS/MS Spectral Cosine Operator (`<@>`)
CREATE OPERATOR <@> (
    LEFTARG = Spectrum,
    RIGHTARG = Spectrum,
    PROCEDURE = bio_spectrum_direct_cosine,
    COMMUTATOR = <@>
);

-- 3. Parallel-Safe Streaming Donor CSR Pseudobulk Aggregate (`bio_csr_pseudobulk_agg`)
CREATE AGGREGATE bio_csr_pseudobulk_agg(integer[], real[]) (
    SFUNC = bio_csr_pseudobulk_sfunc,
    STYPE = BioCsrPseudobulk,
    COMBINEFUNC = bio_csr_pseudobulk_combine,
    PARALLEL = SAFE
);

-- 4. Catalog Introspection View (`bio_structure_columns` — PostGIS `geometry_columns` twin)
CREATE OR REPLACE VIEW bio_structure_columns AS
SELECT
    n.nspname::text AS table_schema,
    c.relname::text AS table_name,
    a.attname::text AS column_name,
    CASE a.attstorage
        WHEN 'p' THEN 'PLAIN'
        WHEN 'e' THEN 'EXTERNAL'
        WHEN 'm' THEN 'MAIN'
        WHEN 'x' THEN 'EXTENDED'
        ELSE a.attstorage::text
    END AS toast_storage_mode,
    a.attnotnull AS not_null
FROM pg_catalog.pg_attribute a
JOIN pg_catalog.pg_class c ON c.oid = a.attrelid
JOIN pg_catalog.pg_namespace n ON n.oid = c.relnamespace
JOIN pg_catalog.pg_type t ON t.oid = a.atttypid
WHERE a.attnum > 0
  AND NOT a.attisdropped
  AND c.relkind IN ('r', 'p', 'm', 'v')
  AND lower(t.typname) = 'biostructure';

-- 5. Official EFO-Indication Clinical Target Ledger (`bio_efo_indication_targets`)
--    Prevents the "Alopecia Bug" (off-indication approved drugs or promiscuous PDEs outranking disease gold standards)
CREATE TABLE IF NOT EXISTS bio_efo_indication_targets (
    efo_id text NOT NULL,
    disease_name text NOT NULL,
    gene_symbol text NOT NULL,
    drug_name text NOT NULL,
    max_clinical_phase integer NOT NULL,
    license_mentions_indication boolean NOT NULL,
    mechanism_of_action text NOT NULL,
    target_promiscuity_count integer NOT NULL DEFAULT 1,
    trial_outcome text NOT NULL DEFAULT 'ACTIVE_OR_APPROVED',
    is_builtin boolean NOT NULL DEFAULT false,
    PRIMARY KEY (efo_id, gene_symbol, drug_name)
);

INSERT INTO bio_efo_indication_targets
    (efo_id, disease_name, gene_symbol, drug_name, max_clinical_phase, license_mentions_indication, mechanism_of_action, target_promiscuity_count, trial_outcome, is_builtin)
VALUES
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'TNF',    'Infliximab',     4, true,  'Anti-TNF-alpha neutralizing mAb', 1, 'APPROVED_FOR_INDICATION', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'TNF',    'Adalimumab',     4, true,  'Anti-TNF-alpha neutralizing mAb', 1, 'APPROVED_FOR_INDICATION', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'IL23A',  'Risankizumab',   4, true,  'Selective IL-23p19 inhibitor',    1, 'APPROVED_FOR_INDICATION', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'IL12B',  'Ustekinumab',    4, true,  'IL-12/IL-23p40 antagonist',       1, 'APPROVED_FOR_INDICATION', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'JAK1',   'Upadacitinib',   4, true,  'Selective JAK1 inhibitor',        2, 'APPROVED_FOR_INDICATION', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'TNFSF15','Tulisokibart',   3, false, 'Anti-TL1A anti-fibrotic mAb',     1, 'POSITIVE_PHASE2_IN_PHASE3', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'OSMR',   'Vixarelimab',    2, false, 'Anti-OSMR myeloid-stromal blocker', 1, 'ACTIVE_PHASE2', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'IL6ST',  'Olamkicept',     2, false, 'Selective IL-6 trans-signaling trap', 2, 'MET_PHASE2_PRIMARY_ENDPOINT', true),
    -- Explicit Trap / Counter-Example Controls from Imperial BioHack:
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'BTK',    'Ritlecitinib',   4, false, 'TEC/JAK3 alopecia kinase inhibitor', 5, 'OFF_INDICATION_ALOPECIA_LICENSE', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'PDE4B',  'Pentoxifylline', 4, false, 'Non-selective pan-PDE xanthine',  25, 'PROMISCUOUS_POLYPHARMACOLOGY', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'MAPK14', 'Doramapimod',    2, false, 'p38 MAPK inhibitor',              3, 'FAILED_EFFICACY_IN_CROHNS', true),
    ('EFO_0003767', 'Inflammatory Bowel Disease', 'SIK2',   'GLPG3970',       2, false, 'SIK2/SIK3 inhibitor',             2, 'MISSED_PRIMARY_ENDPOINT_UC', true)
ON CONFLICT (efo_id, gene_symbol, drug_name) DO NOTHING;

-- 6. Official DepMap Essentiality, Artifact Biotype & Passive Decoy Mask Catalog (`bio_gene_hygiene_masks`)
CREATE TABLE IF NOT EXISTS bio_gene_hygiene_masks (
    gene_symbol text PRIMARY KEY,
    gene_biotype text NOT NULL,
    depmap_essential_fraction float8 NOT NULL DEFAULT 0.0,
    is_pan_essential boolean NOT NULL DEFAULT false,
    is_artifact_family boolean NOT NULL DEFAULT false,
    is_passive_inflammation_decoy boolean NOT NULL DEFAULT false,
    notes text NOT NULL DEFAULT '',
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_gene_hygiene_masks
    (gene_symbol, gene_biotype, depmap_essential_fraction, is_pan_essential, is_artifact_family, is_passive_inflammation_decoy, notes, is_builtin)
VALUES
    ('RPL13',   'ribosomal',      0.992, true,  true,  false, 'Cytosolic 60S ribosomal housekeeping subunit', true),
    ('POLR2A',  'protein_coding', 0.998, true,  false, false, 'Core RNA Pol II pan-essential across 1,254 DepMap lines', true),
    ('MT-CO1',  'mitochondrial',  0.850, false, true,  false, 'Mitochondrial ambient dissociation artifact', true),
    ('IGHG1',   'immunoglobulin', 0.001, false, true,  false, 'B-cell clonal immunoglobulin heavy constant gamma 1', true),
    ('S100A8',  'protein_coding', 0.004, false, false, true,  'Calprotectin acute-phase biomarker decoy (symptom, not driver)', true),
    ('S100A9',  'protein_coding', 0.003, false, false, true,  'Calprotectin acute-phase biomarker decoy (symptom, not driver)', true),
    ('LCN2',    'protein_coding', 0.008, false, false, true,  'Epithelial lipocalin-2 passive stress responder decoy', true),
    ('REG1A',   'protein_coding', 0.002, false, false, true,  'Regenerating mucosal passive wound-response decoy', true),
    ('TNF',     'protein_coding', 0.005, false, false, false, 'Validated causal inflammatory cytokine driver', true),
    ('IL23A',   'protein_coding', 0.002, false, false, false, 'Validated Th17 pathogenic maintenance cytokine', true),
    ('OSMR',    'protein_coding', 0.011, false, false, false, 'Stromal fibroblast receptor driving anti-TNF resistance', true),
    ('NOD2',    'protein_coding', 0.004, false, false, false, 'High-confidence Crohn genetic risk sensor', true)
ON CONFLICT (gene_symbol) DO NOTHING;

-- 7. Official Intercellular Ligand-Receptor Crosstalk Catalog (`bio_ligand_receptor_catalog`)
CREATE TABLE IF NOT EXISTS bio_ligand_receptor_catalog (
    pair_id text PRIMARY KEY,
    ligand_gene text NOT NULL,
    receptor_gene text NOT NULL,
    pathway_name text NOT NULL,
    sender_archetype text NOT NULL,
    receiver_archetype text NOT NULL,
    source_db text NOT NULL,
    prior_weight float8 NOT NULL DEFAULT 1.0,
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_ligand_receptor_catalog
    (pair_id, ligand_gene, receptor_gene, pathway_name, sender_archetype, receiver_archetype, source_db, prior_weight, is_builtin)
VALUES
    ('OSM_OSMR',       'OSM',     'OSMR',     'OSM_Myeloid_Stromal', 'Inflammatory_Macrophage', 'Inflammatory_Fibroblast', 'CellChat+Ramilowski', 0.98, true),
    ('OSM_LIFR',       'OSM',     'LIFR',     'OSM_Myeloid_Stromal', 'Inflammatory_Macrophage', 'Endothelial_Stromal',     'CellChat+Ramilowski', 0.84, true),
    ('TNF_TNFRSF1A',   'TNF',     'TNFRSF1A', 'TNF_NFkB',            'Myeloid_Th1',             'Pan_Mucosal',             'CellChat+Ramilowski', 1.00, true),
    ('IL23A_IL23R',    'IL23A',   'IL23R',    'IL23_Th17',           'Inflammatory_Macrophage', 'Pathogenic_Th17_ILC3',    'CellChat+Ramilowski', 0.99, true),
    ('TNFSF15_DR3',    'TNFSF15', 'TNFRSF25', 'TL1A_Fibrosis',       'Myeloid_Endothelial',     'Tcell_Fibroblast',        'CellChat+Ramilowski', 0.96, true),
    ('IL6_IL6ST',      'IL6',     'IL6ST',    'IL6_Trans_Signaling', 'Inflammatory_Fibroblast', 'Mucosal_Immune',          'CellChat+Ramilowski', 0.91, true),
    ('TGFB1_TGFBR1',   'TGFB1',   'TGFBR1',   'TGFb_Stricture',      'Macrophage',              'Myofibroblast',           'CellChat+Ramilowski', 0.93, true),
    ('CCL2_CCR2',      'CCL2',    'CCR2',     'Monocyte_Recruitment','Inflammatory_Fibroblast', 'Inflammatory_Monocyte',   'CellChat+Ramilowski', 0.90, true)
ON CONFLICT (pair_id) DO NOTHING;

-- 8. Official GNPS / Metabolomics Small-Molecule MS/MS Neutral Loss Catalog (`bio_msms_neutral_losses`)
CREATE TABLE IF NOT EXISTS bio_msms_neutral_losses (
    loss_code text PRIMARY KEY,
    formula text NOT NULL,
    exact_mass_da float8 NOT NULL,
    chemical_class text NOT NULL,
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_msms_neutral_losses (loss_code, formula, exact_mass_da, chemical_class, is_builtin)
VALUES
    ('H2O',     'H2O',    18.010565, 'Hydroxyl / Carboxylic dehydration', true),
    ('NH3',     'NH3',    17.026549, 'Primary amine / Amide deamination', true),
    ('CO',      'CO',     27.994915, 'Phenol / Quinone / Carbonyl decarbonylation', true),
    ('KETENE',  'C2H2O',  42.010565, 'Acetyl ester / acetamide ketene elimination', true),
    ('CO2',     'CO2',    43.989829, 'Carboxylic acid / Lactone decarboxylation', true),
    ('CH2O2',   'CH2O2',  46.005479, 'Formic acid loss from aliphatic acids', true),
    ('HOAC',    'C2H4O2', 60.021129, 'Acetate ester McLafferty acetic acid loss', true),
    ('HEXOSE',  'C6H10O5',162.052824,'O-Glycoside natural product deglycosylation', true),
    ('HPO3',    'HPO3',   79.966331, 'Phosphate ester loss', true),
    ('SO3',     'SO3',    79.956815, 'Sulfate conjugate loss', true)
ON CONFLICT (loss_code) DO NOTHING;

DO $$
BEGIN
    PERFORM pg_catalog.pg_extension_config_dump('bio_efo_indication_targets', 'WHERE NOT is_builtin');
    PERFORM pg_catalog.pg_extension_config_dump('bio_gene_hygiene_masks', 'WHERE NOT is_builtin');
    PERFORM pg_catalog.pg_extension_config_dump('bio_ligand_receptor_catalog', 'WHERE NOT is_builtin');
    PERFORM pg_catalog.pg_extension_config_dump('bio_msms_neutral_losses', 'WHERE NOT is_builtin');
EXCEPTION WHEN OTHERS THEN
    NULL;
END $$;
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:6996
-- requires:
--   pocket_matches_ligand
--   pocket_interval_bounds


-- 15. RangeFinder Pocket-Interval Containment Operator (@>) & GiST numrange Helper
CREATE OPERATOR @> (
    LEFTARG = RangeFinderPocket,
    RIGHTARG = LigandProperties,
    PROCEDURE = pocket_matches_ligand
);

CREATE OR REPLACE FUNCTION pocket_numranges(p RangeFinderPocket)
RETURNS TABLE(
    pocket_id text,
    mw_range numrange,
    logp_range numrange,
    hbd_range numrange,
    hba_range numrange,
    tpsa_range numrange,
    rot_range numrange,
    charge_range numrange,
    arom_range numrange,
    fsp3_range numrange,
    aromatic_probability float8
)
LANGUAGE sql IMMUTABLE PARALLEL SAFE
AS $$
    SELECT
        b.pocket_id,
        numrange(b.mw_min::numeric, b.mw_max::numeric, '[]'),
        numrange(b.logp_min::numeric, b.logp_max::numeric, '[]'),
        numrange(b.hbd_min::numeric, b.hbd_max::numeric, '[]'),
        numrange(b.hba_min::numeric, b.hba_max::numeric, '[]'),
        numrange(b.tpsa_min::numeric, b.tpsa_max::numeric, '[]'),
        numrange(b.rot_min::numeric, b.rot_max::numeric, '[]'),
        numrange(b.charge_min::numeric, b.charge_max::numeric, '[]'),
        numrange(b.arom_min::numeric, b.arom_max::numeric, '[]'),
        numrange(b.fsp3_min::numeric, b.fsp3_max::numeric, '[]'),
        b.aromatic_probability
    FROM pocket_interval_bounds(p) b;
$$;
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:2076
-- requires:
--   sequence_entropy
--   sequence_alignment_score


-- 1. Create a composite type to hold both structural and sequence data
CREATE TYPE bio_feature AS (
    emb vector,
    seq text
);

-- 2. Define the Hybrid Distance Function
-- Fuses Structural Distance (cosine) and Sequence Identity (Smith-Waterman)
-- 0.7 weight to Structure, 0.3 weight to Sequence.
CREATE OR REPLACE FUNCTION hybrid_bio_distance(a bio_feature, b bio_feature) RETURNS float8
LANGUAGE sql IMMUTABLE PARALLEL SAFE
AS $$
    SELECT (0.7 * (a.emb <=> b.emb)) + (0.3 * (100.0 / (100.0 + sequence_alignment_score(a.seq, b.seq)::float8)));
$$;

-- 3. Create the Custom Operator
CREATE OPERATOR <~> (
    LEFTARG = bio_feature,
    RIGHTARG = bio_feature,
    PROCEDURE = hybrid_bio_distance,
    COMMUTATOR = <~>
);

-- 4. Upgrade the High-Performance Search Helper to use PRISM (pg_vectorsearch) + Hybrid Operator (<~>) for re-ranking!
CREATE OR REPLACE FUNCTION pg_bio_search_homologs(
    p_target_id text,
    p_max_distance float8 DEFAULT 0.35,
    p_len_tolerance float8 DEFAULT 0.3,
    p_min_entropy float8 DEFAULT 2.0,
    p_limit integer DEFAULT 1,
    p_oversample_factor integer DEFAULT 50,
    p_prism_nprobe integer DEFAULT 40
)
RETURNS TABLE(uniprot_id text, name text, distance float8, hybrid_score float8)
LANGUAGE plpgsql
AS $$
DECLARE
    v_target_emb halfvec;
    v_target_vec vector;
    v_target_seq text;
    v_target_len float8;
    v_oversample integer := GREATEST(p_limit * p_oversample_factor, 10);
BEGIN
    BEGIN
        PERFORM set_config('prism.nprobe', p_prism_nprobe::text, true);
    EXCEPTION WHEN OTHERS THEN
        NULL;
    END;

    SELECT embedding::halfvec, embedding::vector, sequence, LENGTH(sequence)::float8 
    INTO v_target_emb, v_target_vec, v_target_seq, v_target_len
    FROM proteins WHERE proteins.uniprot_id = p_target_id;

    IF v_target_emb IS NULL THEN
        RETURN;
    END IF;

    -- Oversample using fast PRISM / HNSW structural search (preserving halfvec type so index scan is never bypassed),
    -- then Re-rank using Hybrid Operator (<~>)
    RETURN QUERY
    WITH closest AS (
        SELECT p.uniprot_id, p.name, p.embedding, p.sequence, (p.embedding <=> v_target_emb) as dist
        FROM proteins p
        ORDER BY p.embedding <=> v_target_emb ASC
        LIMIT v_oversample + 1
    )
    SELECT c.uniprot_id::text, c.name, c.dist,
           (ROW(c.embedding::vector, c.sequence)::bio_feature <~> ROW(v_target_vec, v_target_seq)::bio_feature) as h_score
    FROM closest c
    WHERE c.uniprot_id != p_target_id
      AND c.dist <= p_max_distance
      AND (c.name ILIKE '%uncharacterized%' OR c.name ILIKE '%hypothetical%')
      AND LENGTH(c.sequence) BETWEEN v_target_len * (1.0 - p_len_tolerance) AND v_target_len * (1.0 + p_len_tolerance)
      AND sequence_entropy(c.sequence) >= p_min_entropy
    ORDER BY h_score ASC
    LIMIT p_limit;
END;
$$;

-- 5. Combined PRISM (pg_vectorsearch) + pgvector (halfvec/vector) + pg_bio (<~> Hybrid Operator) Search Helper
CREATE OR REPLACE FUNCTION pg_bio_search_homologs_prism(
    p_target_id text,
    p_max_distance float8 DEFAULT 0.35,
    p_len_tolerance float8 DEFAULT 0.3,
    p_min_entropy float8 DEFAULT 2.0,
    p_limit integer DEFAULT 5,
    p_oversample_factor integer DEFAULT 10,
    p_prism_nprobe integer DEFAULT 20
)
RETURNS TABLE(uniprot_id text, name text, distance float8, hybrid_score float8)
LANGUAGE plpgsql
AS $$
DECLARE
    v_target_emb halfvec;
    v_target_vec vector;
    v_target_seq text;
    v_target_len float8;
    v_oversample integer := GREATEST(p_limit * p_oversample_factor, 10);
BEGIN
    -- Tune PRISM nprobe locally if pg_vectorsearch GUC is available
    BEGIN
        PERFORM set_config('prism.nprobe', p_prism_nprobe::text, true);
    EXCEPTION WHEN OTHERS THEN
        NULL;
    END;

    SELECT embedding::halfvec, embedding::vector, sequence, LENGTH(sequence)::float8
    INTO v_target_emb, v_target_vec, v_target_seq, v_target_len
    FROM proteins_prism WHERE proteins_prism.uniprot_id = p_target_id;

    IF v_target_emb IS NULL THEN
        RETURN;
    END IF;

    -- Stage 1: Fast ANN candidate retrieval via PRISM (vec16_cosine_ops) on parallel table `proteins_prism`
    -- Keeping v_target_emb as halfvec avoids left-hand casts so the planner uses the index directly.
    -- Stage 2: Biological physics filtering (entropy + length) and <~> Smith-Waterman hybrid re-ranking.
    RETURN QUERY
    WITH closest AS (
        SELECT p.uniprot_id, p.name, p.embedding, p.sequence, (p.embedding <=> v_target_emb) as dist
        FROM proteins_prism p
        ORDER BY p.embedding <=> v_target_emb ASC
        LIMIT v_oversample + 1
    )
    SELECT c.uniprot_id::text, c.name, c.dist,
           (ROW(c.embedding::vector, c.sequence)::bio_feature <~> ROW(v_target_vec, v_target_seq)::bio_feature) as h_score
    FROM closest c
    WHERE c.uniprot_id != p_target_id
      AND c.dist <= p_max_distance
      AND LENGTH(c.sequence) BETWEEN v_target_len * (1.0 - p_len_tolerance) AND v_target_len * (1.0 + p_len_tolerance)
      AND sequence_entropy(c.sequence) >= p_min_entropy
    ORDER BY h_score ASC
    LIMIT p_limit;
END;
$$;
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:23610
-- requires:
--   BioChunkSketch
--   BioParentTopK
--   BioDualCoHitTopK
--   bio_chunk_sketch_distance
--   bio_parent_topk_sfunc
--   bio_parent_topk_combine
--   distinct_parents
--   bio_unnest_parent_topk
--   bio_dual_cohit_topk_sfunc
--   bio_dual_cohit_topk_combine
--   bio_unnest_dual_cohit_topk
--   pg_bio_search_homologs
--   sequence_entropy


-- 1. Parallel-Safe Parent-Aware Top-K Streaming Aggregate
CREATE AGGREGATE bio_parent_topk_agg(
    parent_id text,
    chunk_id integer,
    score float8,
    k integer
) (
    SFUNC = bio_parent_topk_sfunc,
    STYPE = BioParentTopK,
    COMBINEFUNC = bio_parent_topk_combine,
    PARALLEL = SAFE
);

-- 2. Parallel-Safe Dual-Domain / Bivalent SLiM Co-Hit Top-K Streaming Aggregate
CREATE AGGREGATE bio_dual_cohit_topk_agg(
    parent_id text,
    chunk_sketch BioChunkSketch,
    query_a BioChunkSketch,
    query_b BioChunkSketch,
    min_linker_aa integer,
    k integer
) (
    SFUNC = bio_dual_cohit_topk_sfunc,
    STYPE = BioDualCoHitTopK,
    COMBINEFUNC = bio_dual_cohit_topk_combine,
    PARALLEL = SAFE
);

-- 3. Official Extension Catalog for Multi-Chunk & Clade Deduplication Policies
CREATE TABLE IF NOT EXISTS bio_chunk_dedup_policies (
    policy_name text PRIMARY KEY,
    domain_kind text NOT NULL,
    initial_limit_mult integer NOT NULL CHECK (initial_limit_mult >= 1),
    max_limit_mult integer NOT NULL CHECK (max_limit_mult >= initial_limit_mult),
    min_linker_aa integer NOT NULL DEFAULT 0,
    rerank_parents_mult integer NOT NULL DEFAULT 4,
    prism_nprobe integer NOT NULL DEFAULT 32,
    notes text NOT NULL DEFAULT '',
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_chunk_dedup_policies
    (policy_name, domain_kind, initial_limit_mult, max_limit_mult, min_linker_aa, rerank_parents_mult, prism_nprobe, notes, is_builtin)
VALUES
    ('tandem_repeat_domain',  'protein_domains',     6, 40,  0, 4, 32, 'WD40, Ankyrin, LRR, Zn-finger & TPR repeat arrays (prevents 30-repeat parent hijack)', true),
    ('bivalent_pslim_tether', 'disordered_windows',  8, 48,  6, 4, 28, 'Disordered microprotein dual-SLiM metabolon couplers requiring >= 6 aa non-overlapping linker', true),
    ('chimeric_multidomain',  'chimeric_fusions',    6, 32, 12, 4, 32, 'PKS/NRPS megasynthases & multi-domain fusion enzymes requiring >= 12 aa inter-domain linker', true),
    ('multipocket_conformers','protein_pockets',     4, 16,  0, 2, 16, 'PocketVina top-5 SAS pockets + Flex3Di cryptic breathing conformers per UniProt target', true),
    ('clade_diverse_homologs','proteome_clades',     4, 25,  0, 3, 32, 'Bounded LIMIT-doubling taxonomic genus / UniRef clade diversity (preserves PRISM LIMIT pushdown)', true)
ON CONFLICT (policy_name) DO NOTHING;

DO $$
BEGIN
    PERFORM pg_catalog.pg_extension_config_dump('bio_chunk_dedup_policies', 'WHERE NOT is_builtin');
EXCEPTION WHEN OTHERS THEN
    NULL;
END $$;

-- 4. Prescriptive Scientist DSL (`chunk_policy.*`)
CREATE SCHEMA IF NOT EXISTS chunk_policy;

CREATE OR REPLACE FUNCTION chunk_policy.get(p_name text)
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = p_name LIMIT 1;
$$;

CREATE OR REPLACE FUNCTION chunk_policy.tandem_repeat()
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = 'tandem_repeat_domain' LIMIT 1;
$$;

CREATE OR REPLACE FUNCTION chunk_policy.bivalent_pslim()
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = 'bivalent_pslim_tether' LIMIT 1;
$$;

CREATE OR REPLACE FUNCTION chunk_policy.chimeric_domains()
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = 'chimeric_multidomain' LIMIT 1;
$$;

CREATE OR REPLACE FUNCTION chunk_policy.multipocket()
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = 'multipocket_conformers' LIMIT 1;
$$;

CREATE OR REPLACE FUNCTION chunk_policy.clade_diverse()
RETURNS bio_chunk_dedup_policies
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_chunk_dedup_policies WHERE policy_name = 'clade_diverse_homologs' LIMIT 1;
$$;

-- 5. Bounded Adaptive LIMIT-Doubling Clade-Diverse PRISM + `<~>` Hybrid Homolog Search
--    Preserves explicit planner `LIMIT` pushdown into `pg_vectorsearch` PRISM (avoiding the 22 ms
--    unbounded cursor full-nprobe rerank penalty) while guaranteeing K distinct evolutionary clades/genera
--    enter Stage-2 `<~>` Smith-Waterman alignment.
CREATE OR REPLACE FUNCTION pg_bio_search_homologs_diverse(
    p_target_id text,
    p_limit integer DEFAULT 10,
    p_policy_name text DEFAULT 'clade_diverse_homologs',
    p_max_distance float8 DEFAULT 0.45,
    p_len_tolerance float8 DEFAULT 0.35,
    p_min_entropy float8 DEFAULT 1.8
)
RETURNS TABLE(
    rank integer,
    uniprot_id text,
    clade_key text,
    name text,
    cosine_distance float8,
    hybrid_score float8,
    adaptive_limit_used integer
)
LANGUAGE plpgsql AS $$
DECLARE
    v_pol bio_chunk_dedup_policies;
    v_target_emb halfvec;
    v_target_vec vector;
    v_target_seq text;
    v_target_len float8;
    v_curr_limit integer;
    v_max_limit integer;
    v_heap BioParentTopK;
BEGIN
    SELECT * INTO v_pol FROM bio_chunk_dedup_policies WHERE policy_name = p_policy_name;
    IF v_pol.policy_name IS NULL THEN
        SELECT * INTO v_pol FROM chunk_policy.clade_diverse();
    END IF;

    BEGIN
        PERFORM set_config('prism.nprobe', v_pol.prism_nprobe::text, true);
    EXCEPTION WHEN OTHERS THEN
        NULL;
    END;

    SELECT p.embedding::halfvec, p.embedding::vector, p.sequence, LENGTH(p.sequence)::float8
    INTO v_target_emb, v_target_vec, v_target_seq, v_target_len
    FROM proteins p
    WHERE p.uniprot_id = p_target_id;

    IF v_target_emb IS NULL THEN
        RETURN;
    END IF;

    v_curr_limit := GREATEST(p_limit * v_pol.initial_limit_mult, p_limit + 4);
    v_max_limit  := GREATEST(p_limit * v_pol.max_limit_mult, v_curr_limit);

    -- Bounded adaptive LIMIT-doubling loop: every iteration supplies a concrete LIMIT to PRISM!
    LOOP
        SELECT bio_parent_topk_agg(
            COALESCE(NULLIF(split_part(split_part(sub.name, 'OS=', 2), ' ', 1), ''), sub.uniprot_id::text),
            sub.ord_idx,
            sub.dist,
            p_limit
        )
        INTO v_heap
        FROM (
            SELECT p.uniprot_id,
                   p.name,
                   (p.embedding <=> v_target_emb)::float8 AS dist,
                   (row_number() OVER ())::integer AS ord_idx
            FROM proteins p
            ORDER BY p.embedding <=> v_target_emb ASC
            LIMIT v_curr_limit
        ) sub
        WHERE sub.uniprot_id != p_target_id
          AND sub.dist <= p_max_distance;

        EXIT WHEN v_heap IS NOT NULL AND distinct_parents(v_heap) >= p_limit;
        EXIT WHEN v_curr_limit >= v_max_limit;
        v_curr_limit := LEAST(v_curr_limit * 2, v_max_limit);
    END LOOP;

    IF v_heap IS NULL THEN
        RETURN;
    END IF;

    -- Stage 2: Re-fetch only the K winning clade representatives and evaluate exact `<~>` Smith-Waterman!
    RETURN QUERY
    WITH raw_candidates AS (
        SELECT p.uniprot_id::text AS uid,
               p.name AS pname,
               p.sequence AS pseq,
               p.embedding AS pemb,
               (p.embedding <=> v_target_emb)::float8 AS dist,
               (row_number() OVER ())::integer AS ord_idx
        FROM proteins p
        ORDER BY p.embedding <=> v_target_emb ASC
        LIMIT v_curr_limit
    ),
    clade_winners AS (
        SELECT u.parent_id AS clade,
               rc.uid,
               rc.pname,
               rc.pseq,
               rc.pemb,
               u.best_score AS c_dist
        FROM bio_unnest_parent_topk(v_heap) u
        JOIN raw_candidates rc ON rc.ord_idx = u.winning_chunk_id
        WHERE rc.pseq IS NULL
           OR (
               LENGTH(rc.pseq) BETWEEN v_target_len * (1.0 - p_len_tolerance) AND v_target_len * (1.0 + p_len_tolerance)
               AND sequence_entropy(rc.pseq) >= p_min_entropy
           )
    )
    SELECT (row_number() OVER (ORDER BY h.h_score ASC))::integer AS rank,
           h.uid,
           h.clade,
           h.pname,
           h.c_dist,
           h.h_score,
           v_curr_limit
    FROM (
        SELECT cw.uid,
               cw.clade,
               cw.pname,
               cw.c_dist,
               CASE
                   WHEN cw.pseq IS NOT NULL AND v_target_seq IS NOT NULL THEN
                       (ROW(cw.pemb::vector, cw.pseq)::bio_feature <~> ROW(v_target_vec, v_target_seq)::bio_feature)::float8
                   ELSE cw.c_dist
               END AS h_score
        FROM clade_winners cw
    ) h
    ORDER BY h.h_score ASC
    LIMIT p_limit;
END;
$$;
/* </end connected objects> */

/* <begin connected objects> */
-- src/lib.rs:25421
-- requires:
--   BioEcifp
--   BioEcifpAggState
--   bio_ecifp_agg_sfunc
--   bio_ecifp_agg_combine
--   bio_ecifp_agg_ffunc
--   bio_ecifp_similarity
--   bio_ecifp_tanimoto_distance


CREATE TABLE IF NOT EXISTS bio_ecifp_params (
    profile_name text PRIMARY KEY,
    cutoff_a real NOT NULL DEFAULT 5.0,
    bond_radius smallint NOT NULL DEFAULT 2,
    n_bits integer NOT NULL DEFAULT 1024,
    equiv_tanimoto_min real NOT NULL DEFAULT 0.45,
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_ecifp_params (profile_name, cutoff_a, bond_radius, n_bits, equiv_tanimoto_min, is_builtin)
VALUES
    ('arpeggio_5a_default', 5.0, 2, 1024, 0.45, true),
    ('strict_active_site',  4.0, 2, 1024, 0.55, true)
ON CONFLICT (profile_name) DO NOTHING;

CREATE TABLE IF NOT EXISTS bio_arpeggio_interaction_rules (
    subtype_id smallint PRIMARY KEY,
    name text UNIQUE NOT NULL,
    bit_mask integer NOT NULL,
    dist_min_a real NOT NULL,
    dist_max_a real NOT NULL,
    angle_min_deg real NOT NULL DEFAULT 0.0,
    is_polar boolean NOT NULL DEFAULT false,
    is_hydrophobic boolean NOT NULL DEFAULT false,
    notes text NOT NULL DEFAULT '',
    is_builtin boolean NOT NULL DEFAULT false
);

INSERT INTO bio_arpeggio_interaction_rules
    (subtype_id, name, bit_mask, dist_min_a, dist_max_a, angle_min_deg, is_polar, is_hydrophobic, notes, is_builtin)
VALUES
    (0,  'covalent',      1,     0.00, 1.85,   0.0, false, false, 'Covalent bond linkage', true),
    (1,  'clash',         2,     0.00, 2.25,   0.0, false, false, 'Steric VdW overlap clash', true),
    (2,  'vdw',           4,     2.25, 3.85,   0.0, false, true,  'Van der Waals contact', true),
    (3,  'proximal',      8,     3.85, 5.00,   0.0, false, false, 'Proximal shell neighbor within 5 Å', true),
    (4,  'hbond',         16,    2.20, 3.50, 120.0, true,  false, 'Canonical donor-acceptor H-bond', true),
    (5,  'weak_hbond',    32,    2.20, 3.80, 110.0, true,  false, 'Weak C-H...O/N/S hydrogen bond', true),
    (6,  'halogen',       64,    2.40, 3.70, 140.0, false, false, 'Sigma-hole halogen bond (Cl/Br/I/F)', true),
    (7,  'ionic',         128,   2.20, 4.00,   0.0, true,  false, 'Electrostatic salt bridge', true),
    (8,  'metal_complex', 256,   1.70, 2.80,   0.0, true,  false, 'Metal-ligand coordination bond', true),
    (9,  'aromatic',      512,   3.00, 4.80,   0.0, false, true,  'Pi-pi / edge-to-face aromatic ring stack', true),
    (10, 'hydrophobic',   1024,  2.80, 4.50,   0.0, false, true,  'Apolar C/S/halogen hydrophobic packing', true),
    (11, 'carbonyl',      2048,  2.40, 3.60,  90.0, true,  false, 'Dipole-dipole carbonyl interaction', true),
    (12, 'polar',         4096,  2.20, 3.90,   0.0, true,  false, 'Polar heteroatom proximity', true),
    (13, 'weak_polar',    8192,  2.20, 3.80, 110.0, false, false, 'Weak polar dipole interaction', true),
    (14, 'pi_cation',     16384, 3.00, 4.80,   0.0, true,  false, 'Aromatic ring to cation interaction', true)
ON CONFLICT (subtype_id) DO NOTHING;

DO $$
BEGIN
    PERFORM pg_catalog.pg_extension_config_dump('bio_ecifp_params', 'WHERE NOT is_builtin');
    PERFORM pg_catalog.pg_extension_config_dump('bio_arpeggio_interaction_rules', 'WHERE NOT is_builtin');
EXCEPTION WHEN OTHERS THEN
    NULL;
END $$;

CREATE AGGREGATE bio_ecifp_agg(prot_env integer, lig_env integer, interaction_mask integer) (
    SFUNC = bio_ecifp_agg_sfunc,
    STYPE = BioEcifpAggState,
    COMBINEFUNC = bio_ecifp_agg_combine,
    FINALFUNC = bio_ecifp_agg_ffunc,
    PARALLEL = SAFE
);

CREATE SCHEMA IF NOT EXISTS ecifp;

CREATE OR REPLACE FUNCTION ecifp.rules()
RETURNS SETOF bio_arpeggio_interaction_rules
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_arpeggio_interaction_rules ORDER BY subtype_id;
$$;

CREATE OR REPLACE FUNCTION ecifp.polar_mask()
RETURNS integer
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT COALESCE(bit_or(bit_mask), 0) FROM bio_arpeggio_interaction_rules WHERE is_polar;
$$;

CREATE OR REPLACE FUNCTION ecifp.hydrophobic_mask()
RETURNS integer
LANGUAGE sql STABLE PARALLEL SAFE AS $$
    SELECT COALESCE(bit_or(bit_mask), 0) FROM bio_arpeggio_interaction_rules WHERE is_hydrophobic;
$$;

CREATE OR REPLACE FUNCTION ecifp.compare(a BioEcifp, b BioEcifp)
RETURNS TABLE(shared_bits integer, union_bits integer, tanimoto real, dice real, cosine_bin real, is_equivalent_mode boolean)
LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
    SELECT * FROM bio_ecifp_similarity(a, b);
$$;

CREATE OR REPLACE FUNCTION ecifp.distance(a BioEcifp, b BioEcifp)
RETURNS real
LANGUAGE sql IMMUTABLE PARALLEL SAFE AS $$
    SELECT a <%> b;
$$;
