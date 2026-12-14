# cargo-pgrx 0.20.1, the version Cargo.toml pins. nixos-26.11 carries
# cargo-pgrx up to 0.19.4, so this is that package with the version moved:
# the same build, the same checks. Delete it once nixpkgs has
# cargo-pgrx_0_20_1 and use that.
{
  cargo-pgrx_0_19_4,
  fetchCrate,
  fetchurl,
  git,
  rustPlatform,
}:

cargo-pgrx_0_19_4.overrideAttrs (
  old:
  let
    version = "0.20.1";
    src = fetchCrate {
      pname = "cargo-pgrx";
      inherit version;
      hash = "sha256-VH1tfvWr54Bp4VGsyjuEdfE1TW0tgvhCCQiDTH2dQ2A=";
    };
  in
  {
    inherit version src;
    # 0.20's `cargo pgrx migrate` tests make git repositories.
    nativeCheckInputs = (old.nativeCheckInputs or [ ]) ++ [ git ];
    # The package_bundle tests run ../tools/pgrx-collect-partial-bundle.sh,
    # which lives in pgrx's repository and not in the crate. It is put
    # where they look, from the same tag, so they run rather than skip.
    preCheck = (old.preCheck or "") + ''
      install -Dm755 ${
        fetchurl {
          url = "https://raw.githubusercontent.com/pgcentralfoundation/pgrx/v${version}/tools/pgrx-collect-partial-bundle.sh";
          hash = "sha256-3ab239tuYAF07z9u5utmArLT3ZI+25f2cE0gKkAO5ow=";
        }
      } ../tools/pgrx-collect-partial-bundle.sh
      patchShebangs ../tools
    '';
    cargoDeps = rustPlatform.fetchCargoVendor {
      inherit src;
      name = "cargo-pgrx-${version}-vendor";
      hash = "sha256-SVOezOIQwhr9otRQ6vFZaMw0Dywjc8XccmUrIjXj6/I=";
    };
  }
)
