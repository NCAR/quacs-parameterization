# fengsha_ls99: pinned Fortran sources

Upstream repository: https://github.com/USEPA/CMAQ
Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
Tag used/verified: CMAQv5.5.0.4_08Oct2026
Retrieved: 2026-12-17 (each Git blob SHA matches the GitHub tree API)
Pin basis: newest 5.5 patch
Status: MATCHED

## Pin selection

The pin is CMAQ 5.5.0.4, the newest 5.5 patch on 2026-12-17. GitHub marks it as a pre-release. The first pin was commit `9bd3734176479c2e49139fea98e1d5e8a16170e3`, the head of the branch `5.5`. That branch and the release `CMAQv5.5_2Oct2024` have an error in the land-use tables. CMAQ corrected it in 5.5.0.1 (release note: "Corrected NLCD to BELD3 mapping for shrub/scrub and dwarf scrub").

Two of the seven files changed between the two pins:

- `lus_data_module.F`: "Dwarf Scrub" and "Shrub-Scrub" are shrubland (1), not barren land (3), in `dmap_nlcd_modis` and `dmap_nlcd40`. Their `dmsk` values also changed, but no CMAQ code applies `dmsk`.
- `AERO_DATA.F`: two organic species (L404-405) have a new gas name. The dust scheme does not read them.

## Cited line checks

| Upstream file | Lines checked | Expected source content | Result |
| --- | --- | --- | --- |
| CCTM/src/emis/emis/DUST_EMIS.F | 824-843 | soil remapping (informational) | MATCH |

## Files

### CCTM__src__emis__emis__DUST_EMIS.F

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/emis/emis/DUST_EMIS.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Tag: CMAQv5.5.0.4_08Oct2026
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/emis/emis/DUST_EMIS.F
- Byte size: 56253
- sha256sum: 45f830890c25d505e1880f49d4e06f26020c7a12d66e7d92c35b5f041d174110
- Upstream Git blob SHA: ab220f3c71527f3bdfe338780774424f3ddb33e7
- Pin basis: newest 5.5 patch

### CCTM__src__emis__emis__lus_data_module.F

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/emis/emis/lus_data_module.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Tag: CMAQv5.5.0.4_08Oct2026
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/emis/emis/lus_data_module.F
- Byte size: 22898
- sha256sum: 135de3cf4b18dbc68db1b6c28a1ef89a8acddd5408977af032101436ce0a457e
- Upstream Git blob SHA: c715e76c209de1184c18e05de63b087efffd6f4c
- Pin basis: newest 5.5 patch

## Paths and retrieval

No requested files are missing.

The files come from the SHA-pinned raw URLs. All bytes, including original line endings, match upstream Git blob hashes and sizes. The retrieval changed no file and ran no code.

### CCTM__src__ICL__fixed__const__CONST.EXT

`dust_hflux` gets `grav` from this file through `include SUBST_CONST`.

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/ICL/fixed/const/CONST.EXT
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/ICL/fixed/const/CONST.EXT
- Byte size: 5645
- sha256sum: 8a4de000b45b198a3eebd6791fc37e18ce2ddbfe532111f1dae9e846df3b1b98
- Git blob SHA (from `git hash-object`): 7b23f51e621c82fd91767f5eda65e973eaee8255
- Retrieved with `curl` from the SHA-pinned raw URL.

### CCTM__src__vdiff__acm2_m3dry__ASX_DATA_MOD.F

`get_dust_emis` uses `karman` at DUST_EMIS.F L972 through `use asx_data_mod`. This file defines `karman = 0.40` at L219. CMAQ has a second variant, `CCTM/src/vdiff/acm2_stage/ASX_DATA_MOD.F`, with the same value at L217. The default build script (`CCTM/scripts/bldit_cctm.csh` L113, `DepMod = m3dry`) selects the `acm2_m3dry` variant.

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/vdiff/acm2_m3dry/ASX_DATA_MOD.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/vdiff/acm2_m3dry/ASX_DATA_MOD.F
- Byte size: 73051
- sha256sum: 358e6e19061eba65821f5d71a73866fa26c868732edc8653e54d157cfd019905
- Git blob SHA: 916b15f57f0f49a4fdd2d43145dcfc2934d84d1a (matches the GitHub tree API: 916b15f57f0f49a4fdd2d43145dcfc2934d84d1a)
- Retrieved with `curl` from the SHA-pinned raw URL.

### CCTM__src__emis__emis__LUS_DEFN.F

This file shows how CMAQ makes `ladut` from the land-use fractions. It scales `ladut` by 100 at L98 and merges land-use groups after that.

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/emis/emis/LUS_DEFN.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/emis/emis/LUS_DEFN.F
- Byte size: 13904
- sha256sum: 3e994a9b3a80e69bbaa517d33b251c97142d40c51f3029bacc8548274e9fb4b8
- Git blob SHA: 996486531963c6020b67a3bdc12487fab8b44984 (matches the GitHub tree API)
- Retrieved with `curl` from the SHA-pinned raw URL.

### CCTM__src__cio__centralized_io_module.F

This file fills `ladut` from `LUFRAC` (L3363, L3423) or reads it by name (L3372-3378). It copies `dmsk` (L3256-3329), but no CMAQ code applies `dmsk`.

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/cio/centralized_io_module.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/cio/centralized_io_module.F
- Byte size: 300675
- sha256sum: a91a47909a7ba20868d1e9345736431a174dfc57a6633fd6979530f4ee2eb4c9
- Git blob SHA: 53a57373dc5b725dbc5f8f351604cd6e3da00d95 (matches the GitHub tree API: 53a57373dc5b725dbc5f8f351604cd6e3da00d95)
- Retrieved with `curl` from the SHA-pinned raw URL.

### CCTM__src__aero__aero6__AERO_DATA.F

`get_dust_emis` takes `gpkg` (L737) and the dust densities from this module. `pi` is not from this file: `asx_data_mod` includes `SUBST_CONST` at module scope (ASX_DATA_MOD.F:95), so `pi = 3.14159265` (CONST.EXT:48), and `f6dpi = 6.0/pi` (DUST_EMIS.F:605). At this commit, `CCTM/src/aero/aero7/AERO_DATA.F` does not exist (HTTP 404), so aero6 is the only variant.

- Upstream repo: USEPA/CMAQ
- Upstream path: CCTM/src/aero/aero6/AERO_DATA.F
- Commit SHA: 1b70e0a395fc42cc34a4355807d39df1d3dbae84
- Raw URL: https://raw.githubusercontent.com/USEPA/CMAQ/1b70e0a395fc42cc34a4355807d39df1d3dbae84/CCTM/src/aero/aero6/AERO_DATA.F
- Byte size: 117354
- sha256sum: 11f8311f902b5d4b424f0dd78a08d6824f12e35896db129ea8a51ad66668fa95
- Git blob SHA: 88d26a898cc8502099ac34dfb9e491d9ad55ce4a (matches the GitHub tree API)
- Retrieved with `curl` from the SHA-pinned raw URL.
