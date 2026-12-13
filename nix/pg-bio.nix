{
  lib,
  buildPgrxExtension,
  callPackage,
  llvmPackages_21,
  postgresql,
}:

(buildPgrxExtension {
  pname = "pg_bio";
  inherit ((lib.importTOML ../Cargo.toml).package) version;

  # Only what the build reads: no videos/, data/, notebooks or docs.
  src = lib.fileset.toSource {
    root = ./..;
    fileset = lib.fileset.unions [
      ../Cargo.toml
      ../Cargo.lock
      ../pg_bio.control
      ../.cargo
      ../src
    ];
  };

  cargoLock.lockFile = ../Cargo.lock;

  inherit postgresql;
  # Must equal the pgrx version Cargo.toml pins (=0.20.1): bump both
  # together, or the build stops on a cargo-pgrx version mismatch.
  cargo-pgrx = callPackage ./cargo-pgrx.nix { };

  # Build for the postgresql given, only.
  buildNoDefaultFeatures = true;
  buildFeatures = [ "pg${lib.versions.major postgresql.version}" ];

  # pgrx 0.20 checks that the clang driver and libclang see the same
  # compilation: the same version (21, bindgen's), the same headers and
  # the same predefined macros. nixpkgs' wrapped clang adds its hardening
  # flags and bindgen's hook passes -frandom-seed, so the driver is the
  # unwrapped one and the seed is left out of bindgen's arguments.
  preBuild = ''
    export CLANG_PATH=${llvmPackages_21.clang-unwrapped}/bin/clang
    BINDGEN_EXTRA_CLANG_ARGS="$(printf '%s' "$BINDGEN_EXTRA_CLANG_ARGS" | tr ' ' '\n' | grep -v '^-frandom-seed' | tr '\n' ' ')"
    export BINDGEN_EXTRA_CLANG_ARGS
  '';

  # `cargo pgrx test pg18` needs a running server inside the build; the
  # flake's pg-bio-load check loads the extension instead.
  doCheck = false;

  meta = {
    description = "Bioinformatics primitives for PostgreSQL";
    homepage = "https://github.com/jonatas/pg_bio";
    license = lib.licenses.postgresql;
    platforms = postgresql.meta.platforms;
  };
}).overrideAttrs
  (old: {
    # buildPgrxExtension marks every pgrx extension broken on macOS, because
    # PostgreSQL started inside the macOS sandbox can leak SysV shared memory
    # (NixOS/nix#12548). The build itself starts no server here (doCheck is
    # off); the flake's pg-bio-load check does, and stops it on every exit.
    meta = old.meta // {
      broken = false;
    };
  })
