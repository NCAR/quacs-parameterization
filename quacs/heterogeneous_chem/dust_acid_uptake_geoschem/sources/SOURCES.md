# GEOS-Chem acid uptake on dust: source provenance

GEOS-Chem: https://github.com/geoschem/geos-chem, tag 14.8.0, commit a4551f9442183bb572b23e9c2d362e2d34420d3a.
HEMCO: https://github.com/geoschem/HEMCO, commit 870e8802284d9e180b1a2b017ae6f5616cbbaedd, the HEMCO commit of GCClassic 14.8.0.
Retrieved: 2026-10-14. A file name replaces each / of the upstream path with __.

## GeosCore__dust_mod.F90

- Upstream path: GeosCore/dust_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/dust_mod.F90
- Byte size: 73880
- sha256sum: 8cffd789137afeaf54a8abfce8e39704f3970481978fe354b9a9bb019ef909aa
- Used for: GET_DUST_ALK (1576-1937): gammas, humidity steps, uptake rates KTS, KTN, KTH.

## GeosCore__sulfate_mod.F90

- Upstream path: GeosCore/sulfate_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/sulfate_mod.F90
- Byte size: 363679
- sha256sum: 609152897227ecdb59aac20caf6af40671d324367c85ee5d02b655ee5d105589
- Used for: ChemSulfate, CHEM_SO2 gate (2947-3012), H2SO4 from Prod (2855-2876), DUST_CHEM (4997-5404), coated SO4D and NITD additions.

## GeosCore__chemistry_mod.F90

- Upstream path: GeosCore/chemistry_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/chemistry_mod.F90
- Byte size: 55237
- sha256sum: 400acfd183fc45246870c799a89608310b4cd7279bfe9a2b5ccf19e69aec9e35
- Used for: Order in the step: KPP, then ChemSulfate with FullRun (426-432, 545-554).

## GeosCore__input_mod.F90

- Upstream path: GeosCore/input_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/input_mod.F90
- Byte size: 193606
- sha256sum: 99e8aa767fd73de204b05d986533201a4ca301e0995b169599af9e5eabc5d551
- Used for: LDSTUP option (1741-1752).

## GeosCore__aerosol_mod.F90

- Upstream path: GeosCore/aerosol_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/aerosol_mod.F90
- Byte size: 129231
- sha256sum: 103cc7794587b2c41651e0298ba73985aa3d2ae371a72d9b8875d6914de97d64
- Used for: Host step: SoilDust from DSTbin (627-634).

## GeosUtil__unitconv_mod.F90

- Upstream path: GeosUtil/unitconv_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosUtil/unitconv_mod.F90
- Byte size: 91446
- sha256sum: 53c3268fbdc2531898fd8529360f5d752b3284fb61886f78697910f0510ccf87
- Used for: Host unit changes, mol/mol dry air and kg per box.

## Headers__physconstants.F90

- Upstream path: Headers/physconstants.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/physconstants.F90
- Byte size: 3309
- sha256sum: 5b459a5b1b37ddefe35607050e41833efd7a00a23d7ad74331ff80ad31f57019
- Used for: AIRMW and other constants.

## Headers__precision_mod.F90

- Upstream path: Headers/precision_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/precision_mod.F90
- Byte size: 3326
- sha256sum: 65e63dc4284daa510d44641af638c18650cb2598efd97de52987e8b2033b7877
- Used for: Kind fp for the box.

## Headers__CMN_SIZE_mod.F90

- Upstream path: Headers/CMN_SIZE_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/CMN_SIZE_mod.F90
- Byte size: 2063
- sha256sum: 629ea805cc159fda011be43db9e131dec924f0c3730e65d4dcf8ec769cc7cbf4
- Used for: NDUST, NDSTBIN.

## run__shared__species_database.yml

- Upstream path: run/shared/species_database.yml
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/shared/species_database.yml
- Byte size: 104158
- sha256sum: f835d1cd43e313139a7ea1604070eebef9d6eb022b92420ff8e7286e0d8e84e8
- Used for: Molar masses and radii of DSTbin, DSTALbin, SO4Dbin, NITDbin.

## run__GCClassic__createRunDir.sh

- Upstream path: run/GCClassic/createRunDir.sh
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/createRunDir.sh
- Byte size: 55494
- sha256sum: 0a4e7c0eeef72798b14832175c7afd0ff108b388ef91dd00fef73b55b6c84139
- Used for: Default off; aciduptake option (296-301); offline dust for this option (1166-1175).

## run__GCClassic__geoschem_config.yml.templates__geoschem_config.yml.fullchem

- Upstream path: run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem
- Byte size: 9686
- sha256sum: 362e8ba331cf6c7284242c058c5140578965e0e4e74724b965b5ba75fbafa4ae
- Used for: acid_uptake_on_dust (429).

## run__GCClassic__HEMCO_Config.rc.templates__HEMCO_Config.rc.fullchem

- Upstream path: run/GCClassic/HEMCO_Config.rc.templates/HEMCO_Config.rc.fullchem
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/HEMCO_Config.rc.templates/HEMCO_Config.rc.fullchem
- Byte size: 572272
- sha256sum: d81cd18bf940b7e4fca1041270a7786179acfe55448a3e6affcaec5e16675b5c
- Used for: DustL23M and DustAlk extensions; offline dust block. README warnings only.

## KPP__aciduptake__README.md

- Upstream path: KPP/aciduptake/README.md
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/aciduptake/README.md
- Byte size: 182
- sha256sum: 9721fd10be199b7eebffeaa11260627d478981313d31a247289efd2403ff9b7c
- Used for: Shows that KPP/aciduptake is not in use.

## KPP__CMakeLists.txt

- Upstream path: KPP/CMakeLists.txt
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/CMakeLists.txt
- Byte size: 1586
- sha256sum: c7cad778e6fce298635c59c6e959c3d45e2bf2a284732ad99bb6586a3106a1e7
- Used for: The aciduptake mechanism build is commented out (40-43).

## src__Extensions__hcox_dustl23m_mod.F90

- Upstream path: src/Extensions/hcox_dustl23m_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/HEMCO/870e8802284d9e180b1a2b017ae6f5616cbbaedd/src/Extensions/hcox_dustl23m_mod.F90
- Byte size: 64349
- sha256sum: 3b24366c15acd0e36834ba6cf3f20c5b7f5fcecc5680dcfe74d2a164930067ba
- Used for: HEMCO: alkalinity emission is 0.04 times dust emission (340-345). README text and warning 1 only.

## GeosCore__calc_met_mod.F90

- Upstream path: GeosCore/calc_met_mod.F90
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/calc_met_mod.F90
- Byte size: 63685
- sha256sum: 6e6cbac5724ccc4cbd13b57c6bfc5c69746ed952ca3babe7bd29c440bc62890b
- Used for: AIRDEN = AD / AIRVOL (549), used by the H2SO4 unit change (SM 2869).

## LICENSE__geos-chem.txt

- Upstream path: LICENSE.txt
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/LICENSE.txt
- Byte size: 67860
- sha256sum: a20f485ea215d4662fbfa9f5eb8dab34e44007cfe1f8b34d310164cb26fa30f6
- Used for: The licence of the copied GEOS-Chem files.

## LICENSE__HEMCO.txt

- Upstream path: LICENSE.txt
- Raw URL: https://raw.githubusercontent.com/geoschem/HEMCO/870e8802284d9e180b1a2b017ae6f5616cbbaedd/LICENSE.txt
- Byte size: 68172
- sha256sum: 3bc1d88506d4d29295e57d6d0a65d8fc6bf4b93a19613bbc514e5dde93846375
- Used for: The licence of the copied HEMCO file.
