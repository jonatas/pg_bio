# `pg_bio` Extension Upgrade Scripts

`pg_bio.control` sets `default_version = '@CARGO_VERSION@'`, so `pgrx` automatically generates the base install script `pg_bio--<version>.sql` from `Cargo.toml`.

When releasing a new version with `ALTER EXTENSION pg_bio UPDATE` support:

1. Run the version bumper to update `Cargo.toml`, `pgbio-py/pyproject.toml`, `CITATION.cff`, and scaffold the upgrade migration:
   ```bash
   uv run python scripts/bump_version.py 0.31.0
   ```
2. Populate `sql/pg_bio--<old>--<new>.sql` with additive/idempotent DDL (`CREATE OR REPLACE FUNCTION`, `ALTER TABLE ... ADD COLUMN IF NOT EXISTS`, etc.).
3. Add a section to `CHANGELOG.md`, run `cargo pgrx test pg19`, and tag the release (`git tag v0.31.0`).
