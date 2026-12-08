# GEOS-Chem dust uptake source provenance

Repository: https://github.com/geoschem/geos-chem
Tag: 14.8.0
Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
Retrieved: 2026-10-13

## KPP__fullchem__fullchem_RateLawFuncs.F90

- Upstream path: KPP/fullchem/fullchem_RateLawFuncs.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem_RateLawFuncs.F90
- Byte size: 139375
- sha256sum: 651ffa9fe931c04cb2317f76b9b8640d22c4d2ca16218fa54fa39a70a9913829
- Upstream Git blob SHA: 58f4b2979c711a7c158a5cbd3451ba9ec2db2e10
- Used for: Dust bin index parameters DU1..DU7 (lines 29-35). HO2uptk1stOrd (1606-1629; dust sum 1617-1623, gamma = H%gamma_HO2, srMw = SR_MW(ind_HO2)). N2O5uptkByH2O (2728-2786; dust sum 2742-2748 with H%ClearFr, gamma = 0.02 at 2741; later total passed through kIIR1Ltd at 2785). NO2uptk1stOrdAndCloud (3073-3125; dust gamma = 1.0e-8 at 3085, sum 3086-3092). NO3uptk1stOrdAndCloud (3162-3203; dust gamma = 0.01 at 3174, sum 3175-3181). Only these four functions use DU1..DU7.

## KPP__fullchem__rateLawUtilFuncs.F90

- Upstream path: KPP/fullchem/rateLawUtilFuncs.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/rateLawUtilFuncs.F90
- Byte size: 18864
- sha256sum: e11a27893d308ccf1574a05901571f4f7c063535284de526c1060ce4167228f1
- Upstream Git blob SHA: 87e085f1548d3e02612db7cb23a65e43a7bd7a23
- Used for: Ars_L1k (77-96): first-order uptake rate from area, radius, gamma, srMw; uses NUMDEN and SR_TEMP. kIIR1Ltd (98-140): limiting-reactant step applied to N2O5 total in N2O5uptkByH2O.

## KPP__fullchem__fullchem_HetStateFuncs.F90

- Upstream path: KPP/fullchem/fullchem_HetStateFuncs.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem_HetStateFuncs.F90
- Byte size: 50811
- sha256sum: 412a2d648daba2df87cb455b3d0a5d8ec55a44871007124ec5269a25a78df7c1
- Upstream Git blob SHA: af3993bc1796761f0d7e8fa83a0fba733a1f7cd2
- Used for: fullChem_SetStateHet (49-827): H%CldFr and H%ClearFr (175-176), H%xArea and H%xRadi copied from State_Chm%AeroArea and AeroRadi (188-189), H%xVol (190), H%gamma_HO2 = Input_Opt%gamma_HO2 (240). Dust area is the dry value (AeroArea), not WetAeroArea.

## KPP__fullchem__commonIncludeVars.H

- Upstream path: KPP/fullchem/commonIncludeVars.H
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/commonIncludeVars.H
- Byte size: 11126
- sha256sum: e5a3b94df719b76ac62c54818a47945dd01d8edd6e44fc3f29424d32ea093e14
- Upstream Git blob SHA: 2561022263ae0167f7d21eae03c22db079a90d05
- Used for: Declarations of SR_MW (17), SR_TEMP (32), NUMDEN (44), HetState fields clearFr (144), gamma_HO2 (158), xArea(14) (215), xRadi(14) (217). Units: xArea cm2/cm3, xRadi cm.

## KPP__fullchem__fullchem.eqn

- Upstream path: KPP/fullchem/fullchem.eqn
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/fullchem.eqn
- Byte size: 183643
- sha256sum: 82bc7d0d2e773ea7baba26130ec9d25efbe09f7293e6bf2ef440d22602d6ea18
- Upstream Git blob SHA: 2c323f3f8468e1fcb59e54b198ab858bc57a50f2
- Used for: Reactions that call the four functions, lines 1708-1713: HO2 = H2O (1708); NO2 = 0.500HNO3 + 0.500HNO2 (1709); NO3 = HNO3 (1710); N2O5 + H2O = 2.000HNO3 (1713).

## GeosCore__fullchem_mod.F90

- Upstream path: GeosCore/fullchem_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/fullchem_mod.F90
- Byte size: 177268
- sha256sum: 4f33bc2a597d1fc9a28b4db8321d95610f03829d9e258b336e4115cb47b36769
- Upstream Git blob SHA: dfc69e81822f123e76a90159d9b1e660a94b5067
- Used for: SR_MW(KppId) = SQRT(MW_g) from species database (3729-3730, in Init_FullChem 3511-4145). NUMDEN = AIRNUMDEN (2936) and SR_TEMP = SQRT(TEMP) (2945) in Set_Kpp_GridBox_Values (2877-2955). Call order of Set_Kpp_GridBox_Values (920), fullchem_SetStateHet and Update_RCONST (1046, 1254).

## GeosCore__chemistry_mod.F90

- Upstream path: GeosCore/chemistry_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/chemistry_mod.F90
- Byte size: 55237
- sha256sum: 400acfd183fc45246870c799a89608310b4cd7279bfe9a2b5ccf19e69aec9e35
- Upstream Git blob SHA: 27a5632990bb12b1efc126e20b3173266b359a6f
- Used for: Do_Chemistry (52-1102): order AEROSOL_CONC then RdAer then, if LDUST, RDust_Online with odSwitch = 0 (289-330). This is the call that fills AeroArea and AeroRadi for DU1-DU7 before the chemistry solver.

## GeosCore__aerosol_mod.F90

- Upstream path: GeosCore/aerosol_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/aerosol_mod.F90
- Byte size: 129231
- sha256sum: 103cc7794587b2c41651e0298ba73985aa3d2ae371a72d9b8875d6914de97d64
- Upstream Git blob SHA: c4ff6a35bcc52fdb134216dde5464dc5e2d19943
- Used for: AEROSOL_CONC (120-1069): State_Chm%SoilDust [kg/m3] per bin = Spc(id_DSTbin1..7)%Conc / AIRVOL for non-TOMAS builds (628-634); TOMAS binning branch (569-620). RDAER (1087-2391) writes only indices above NDUST (e.g. 1940-1948), so it does not change dust area or radius.

## GeosCore__dust_mod.F90

- Upstream path: GeosCore/dust_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/dust_mod.F90
- Byte size: 73880
- sha256sum: 8cffd789137afeaf54a8abfce8e39704f3970481978fe354b9a9bb019ef909aa
- Upstream Git blob SHA: d6c08e2d07e671f1ee79dfcc75c8bb6966b4a9ed
- Used for: RDUST_ONLINE (1161-1557): dust density from species database (1276), dust column row IDST = 8 (1272), per-bin effective radius ERADIUS = REAA(N,IDST,DRg) * 1e-4 cm (1405) and area TAREA = 3 / ERADIUS * DUST / MSDENS (1407-1408), CRITRH = 35 (1280) used only for the wet arrays (not used by the uptake terms).

## GeosCore__input_mod.F90

- Upstream path: GeosCore/input_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/input_mod.F90
- Byte size: 193606
- sha256sum: 99e8aa767fd73de204b05d986533201a4ca301e0995b169599af9e5eabc5d551
- Upstream Git blob SHA: 3f158da0de12e137c30af58fa1b6a5725501ae14
- Used for: Reads operations%chemistry%gamma_HO2 as a string and rounds to 2 places into Input_Opt%GAMMA_HO2 (2299-2310).

## Headers__CMN_SIZE_mod.F90

- Upstream path: Headers/CMN_SIZE_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/CMN_SIZE_mod.F90
- Byte size: 2063
- sha256sum: 629ea805cc159fda011be43db9e131dec924f0c3730e65d4dcf8ec769cc7cbf4
- Upstream Git blob SHA: ec588c0d4092510e0173b6a53d0dc46e8c76bc5d
- Used for: NDUST = 7 (line 43).

## Headers__phot_container_mod.F90

- Upstream path: Headers/phot_container_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/phot_container_mod.F90
- Byte size: 28355
- sha256sum: c0d125c1d4332fff0acab51d8f2d345b6fe39621a5e8761c9db1871a33c49eae
- Upstream Git blob SHA: e180dedef82f5f32d2a9447c843f27e4579185da
- Used for: Phot%DRg = 6, the default dry-size index used in REAA(N,IDST,DRg) (line 220); Phot%NDRg = 40 (219). The REAA values come from dust.dat.

## run__shared__species_database.yml

- Upstream path: run/shared/species_database.yml
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/shared/species_database.yml
- Byte size: 104158
- sha256sum: f835d1cd43e313139a7ea1604070eebef9d6eb022b92420ff8e7286e0d8e84e8
- Upstream Git blob SHA: b339b8fce0de43f6c0db0c0d1be3188dd559a2b4
- Used for: Dust bin Density [kg/m3] and Radius [m] (DSTbin1-7, 1292-1346; anchor DSTbinproperties 1280); MW_g = 29.0 for all bins. Gas molecular weights: HO2 33.01 (2023), N2O5 108.02 (3456), NO2 46.01 (3625), NO3 62.01 (3632).

## run__GCClassic__geoschem_config.yml.templates__geoschem_config.yml.fullchem

- Upstream path: run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/run/GCClassic/geoschem_config.yml.templates/geoschem_config.yml.fullchem
- Byte size: 9686
- sha256sum: 362e8ba331cf6c7284242c058c5140578965e0e4e74724b965b5ba75fbafa4ae
- Upstream Git blob SHA: 5782edc4a772aa4dd2881a215cbbe353220a5025
- Used for: Default gamma_HO2: 0.2 (line 62). GCHP and CESM templates also use 0.2 (not pinned).


## CHEM_INPUTS__Aerosol_Optics__v2025-03__dust.dat

- Upstream path: ExtData/CHEM_INPUTS/Aerosol_Optics/v2025-03/dust.dat (GEOS-Chem input data, not a git file)
- Release: v2025-03, set by aerosols%optics%input_dir in the 14.8.0 fullchem template (run__GCClassic__geoschem_config.yml.templates__geoschem_config.yml.fullchem line 413: ${RUNDIR_DATA_ROOT}/CHEM_INPUTS/Aerosol_Optics/v2025-03/)
- Raw URL: http://geoschemdata.wustl.edu/ExtData/CHEM_INPUTS/Aerosol_Optics/v2025-03/dust.dat
- Server Last-Modified: Tue, 22 Apr 2025 15:00:25 GMT; ETag "b3e7-6335f3e9cf909"
- Retrieved: 2026-10-13
- Byte size: 46055
- sha256sum: 2e2a72f64b0a0b59ea37987890797f5e9d1cb7a379445d156adc4c21eececa9c
- Upstream Git blob SHA: none (not in a git repo)
- Used for: Source of REAA for dust. 290 lines: 3 header lines, then 7 size blocks x 41 wavelengths (lines 4-290). Column 10 (r-eff) is the effective radius in um and is constant within each block. Block start line, Rgdry, r-eff: bin 1 line 4, 0.150, 0.151; bin 2 line 45, 0.250, 0.251; bin 3 line 86, 0.400, 0.424; bin 4 line 127, 0.800, 0.805; bin 5 line 168, 1.500, 1.497; bin 6 line 209, 2.500, 2.490; bin 7 line 250, 4.000, 3.721. RH column is 0 in every row.
- Read path in the pinned Fortran: RD_AOD in GeosCore__aerosol_mod.F90 (2621-2869; data dir from Input_Opt%AER_OPTICS_DIR at 2712; SPECFIL list 2741-2742 puts "dust.dat" 8th, so k = 8 = IDST; path built at 2749, file opened at 2787). For k not 1 or 3 (the dust branch, 2826-2843), g = Phot%DRg (2828) and the loop `DO i = 1, NRAA` / `DO j = 1, NWVAA` reads each row into REAA(i,k,g) (2829-2834), so REAA(i,8,6) holds the block-i r-eff for every wavelength row (last wavelength wins; values are equal). Sizes: Phot%NWVAA = 41, NSPAA = 8, NRAA = 7 (Headers__phot_container_mod.F90 211-213); REAA allocated (NRAA, NSPAA, NDRg) at 540. In RDUST_ONLINE the first REAA index N is the dust bin 1..7 (IDST = 8 at dust_mod 1272, DRg = 6 at phot_container 220). Unit: dust.dat r-eff is um; ERADIUS = REAA * 1e-4 converts um to cm (dust_mod 1405).


## KPP__fullchem__gckpp_Global.F90

- Copy: not in this folder. Read the file at the raw URL.
- Upstream path: KPP/fullchem/gckpp_Global.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/gckpp_Global.F90
- Byte size: 4287
- sha256sum: 8ba034e3ffa9c1ec2d5cd7d4ddc76440680244a2a2adfaafb06756e76101e1bb
- Upstream Git blob SHA: 915af456425f77b8ecc90eaa8d95a999cd149a61
- Used for: Module gckpp_Global (USE gckpp_Parameters at 29). C(NSPEC) concentration array (48, REAL(kind=dp)); TEMP (66). The include of commonIncludeVars.H at 130 supplies SR_MW, SR_TEMP, NUMDEN and State_Het (see KPP__fullchem__commonIncludeVars.H).


## KPP__fullchem__gckpp_Parameters.F90

- Copy: not in this folder. Read the file at the raw URL.
- Upstream path: KPP/fullchem/gckpp_Parameters.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/gckpp_Parameters.F90
- Byte size: 17271
- sha256sum: 8835027afe09a7e15fbec76b083bad0a2ea568d5ab0353a0314b356952072b50
- Upstream Git blob SHA: c82925f63965df7a4e8649d9d66ef81ab24ee8c0
- Used for: NSPEC = 362 (35). ind_ indices for the four gases and water: ind_N2O5 = 220 (285), ind_HO2 = 342 (407), ind_NO3 = 346 (411), ind_NO2 = 349 (414), ind_H2O = 358 (423). Indices are for this 14.8.0 fullchem build only. Line 29: USE gckpp_Precision (source of dp).


## KPP__fullchem__gckpp_Precision.F90

- Upstream path: KPP/fullchem/gckpp_Precision.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/gckpp_Precision.F90
- Byte size: 421
- sha256sum: 2e78dcac2d976e4b9415cbe09f7c6697240528986f5b571810f17b955b6dc617
- Upstream Git blob SHA: a2e058425f37e877b5b4ce86d25b1889b7717828
- Used for: dp = SELECTED_REAL_KIND(14,300) (11), the double kind used for C, TEMP and the rate-law functions. sp (9) and qp (13) are not used by the dust part.


## KPP__fullchem__gckpp_Rates.F90

- Copy: not in this folder. Read the file at the raw URL.
- Upstream path: KPP/fullchem/gckpp_Rates.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/KPP/fullchem/gckpp_Rates.F90
- Byte size: 69647
- sha256sum: b2ce34fafaa21877eaa610c12f6dc0cc980aeeca863f3c20f61121d3c1692480
- Upstream Git blob SHA: 04b33fe92ff8a4253d78acf8cc209f72fcc7e0cd
- Used for: Update_RCONST (417-1523). Calls of the four dust functions, with State_Het as argument: RCONST(783) = HO2uptk1stOrd (1237); RCONST(784) = NO2uptk1stOrdAndCloud (1238); RCONST(785) = NO3uptk1stOrdAndCloud (1239); RCONST(788) = N2O5uptkByH2O (1242). RCONST index order follows fullchem.eqn reactions 783-785 and 788. Module uses gckpp_Parameters (29) and gckpp_Global (30).


## Headers__state_met_mod.F90

- Upstream path: Headers/state_met_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/state_met_mod.F90
- Byte size: 305695
- sha256sum: 1451b9e46fa11f0f52652b3d35e533df7328c9daf7e1979824546c63058893ba
- Upstream Git blob SHA: afa2c9f0ff44adc0a633e872b2251c6fe077bc41
- Used for: Declarations: CLDF 3-D cloud fraction [1] (167); T temperature [K] (205); AIRNUMDEN dry air density [molec/cm3] (234); AIRVOL grid box volume [m3], dry air (241); InChemGrid LOGICAL, in the chemistry grid (272). All REAL(fp) pointers. InChemGrid is allocated via Init_and_Register with noRegister (3151-3162). The values are not set here; AIRVOL, AIRNUMDEN and InChemGrid are set in GeosCore/calc_met_mod.F90. State_Met%MaxChemLev is initialized to 0 (535); its real value is set outside the pinned files.


## Headers__state_chm_mod.F90

- Upstream path: Headers/state_chm_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/state_chm_mod.F90
- Byte size: 313928
- sha256sum: 296fae29df9ecacfc1ed0930d0676832b9db82d7c65022670f9107d2a85e52d2
- Upstream Git blob SHA: cc5eed54cec0481d9555783b09f6532269bacc92
- Used for: nAeroType (74), set to nAerosol = NDUST + NAER (753) when the simulation is fullchem or aerosol-only (1058). AeroArea [cm2/cm3] (149) and AeroRadi [cm] (150) are 4-D (I,J,L,type) pointers, allocated and registered one type at a time in Init_State_Chm (AeroArea 1090, AeroRadi 1120); field names AeroAreaMDUST1.. (list from 1075) and AeroRadiMDUST1.. (list from 1105) for the dust types. Initial value is set inside Init_and_Register (not pinned here), so the value when LDUST is false is not shown by this file.


## GeosUtil__unitconv_mod.F90

- Upstream path: GeosUtil/unitconv_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosUtil/unitconv_mod.F90
- Byte size: 91446
- sha256sum: 53c3268fbdc2531898fd8529360f5d752b3284fb61886f78697910f0510ccf87
- Upstream Git blob SHA: 34cdfc70936b2437732448068840e678822b44f9
- Used for: Convert_Spc_Units (153-504) dispatches on old and new unit. KG_SPECIES = 1 (40). Path used by AEROSOL_CONC: ConvertSpc_KgKgDry_to_Kg (1770-1862): Conc = Conc * State_Met%AD (dry air mass per box, kg; statement 1845-1847). ConvertSpc_VVDry_to_Kg (1531-1635): const = AIRMW / MW_g (1616), Conc = Conc * AD / const (1620). The unit state is read from State_Chm%Species(N)%Units, so the starting unit decides which one runs; the starting unit in Do_Chemistry is not pinned.


## Headers__precision_mod.F90

- Upstream path: Headers/precision_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/precision_mod.F90
- Byte size: 3326
- sha256sum: 65e63dc4284daa510d44641af638c18650cb2598efd97de52987e8b2033b7877
- Upstream Git blob SHA: e3ba9d648c45d4229db70774dc1b8640ba0c43d4
- Used for: Kinds: f4 (43), f8 (46), fp (57 = f8 under USE_REAL8, 62 = f4 otherwise; #ifdef at 54). ZERO (79), ONE (86), MISSING (71).


## Headers__roundoff_mod.F90

- Upstream path: Headers/roundoff_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/roundoff_mod.F90
- Byte size: 7205
- sha256sum: 1e339e5d613c4f77ea80cc9d45130f6c1a5e52df23c9c6dd9d4b8d728a917bfe
- Upstream Git blob SHA: d1d7172fa7fc78aae6eb09abd648d7a7d481c191
- Used for: Cast_and_RoundOff interface (25-28). RoundOff_Dble (102-134): Y = INT( NINT( X*10**(N+1) + SIGN(5,X) ) / 10 ) / 10**N (line 131), i.e. round half away from zero. Cast_and_RoundOff_Str2Flex (191-218): string to number, then RoundOff when places > 0 (RoundOff call at 215). Cast_and_RoundOff_Real2Dble (149-175): same for a real (RoundOff call at 172). Used for gamma_HO2 (places=2) in input_mod and for Density and MW_g (places=2) in species_database_mod.


## Headers__input_opt_mod.F90

- Upstream path: Headers/input_opt_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/input_opt_mod.F90
- Byte size: 43836
- sha256sum: 8196a6472b827f6e6d0ffcc24e1a731fd3ec6a0141e0378e880cc61d81befd90
- Upstream Git blob SHA: b01836a5ac54bda55a5322ebdb7ee015574f4676
- Used for: LSULF (102), LDUST (109), GAMMA_HO2 REAL(fp) (169). Defaults before the config file is read: LSULF = .FALSE. (612), LDUST = .FALSE. (619), GAMMA_HO2 = 0.0 (674). The config template value 0.2 and the 2-place rounding are applied in input_mod (2299-2310).


## Headers__species_database_mod.F90

- Upstream path: Headers/species_database_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/species_database_mod.F90
- Byte size: 66876
- sha256sum: 110f1807a1799ee4f268173e78dad1dd15515e26fe33dbc74db03be1c41c3543
- Upstream Git blob SHA: 7c7df2e71d722bc3fe697c44ac4e10f1e8520772
- Used for: Init_Species_Database (85-1353): Density [kg/m3] read at 557-564 and stored as Cast_and_RoundOff(v_real, 2); MW_g [g/mol] read at 815-822 and stored as Cast_and_RoundOff(v_real, 2). So both are rounded to 2 decimals after reading species_database.yml. Check that MW_g is defined (1199-1201). Key lists at 211 (Density) and 235 (MW_g).


## Headers__species_mod.F90

- Upstream path: Headers/species_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/species_mod.F90
- Byte size: 30865
- sha256sum: 59a05818f488c825d47bd99ffb1fead57696545185dc6869c94c566656fe2df5
- Upstream Git blob SHA: 9c13b5e0792b5198d35394a47eaac8508aa46f99
- Used for: Species type fields: MW_g [g/mol] (128), Density [kg/m3] (137); defaults MISSING (448-449). State_Chm%SpcData(N)%Info points to one of these (State_Chm_Mod 296).


## GeosCore__calc_met_mod.F90

- Upstream path: GeosCore/calc_met_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/calc_met_mod.F90
- Byte size: 63685
- sha256sum: 6e6cbac5724ccc4cbd13b57c6bfc5c69746ed952ca3babe7bd29c440bc62890b
- Upstream Git blob SHA: 0df801e92dd99a4819298195c576f991e53ba200
- Used for: Sets the met fields the dust part reads. AIRVOL = BXHEIGHT * AREA_M2 (474-475); AIRNUMDEN = AIRDEN * 1e-3 * AVO / AIRMW (552-553); InChemGrid = ( L <= State_Met%MaxChemLev ) (585). Inputs BXHEIGHT, AIRDEN, AREA_M2, MaxChemLev come from met data and the grid, not from this file.

## GeosCore__ucx_mod.F90

- Upstream path: GeosCore/ucx_mod.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/GeosCore/ucx_mod.F90
- Byte size: 168399
- sha256sum: 9ca25847b6c96946adc1cf644897e090db340f423c2f2afcda6a8875e2b0589d
- Upstream Git blob SHA: 66cf6bf503a764a4187a3f4416b23d7f9487f829
- Used for: SET_H2O_TRAC (3546-3748) sets the H2O species Conc [kg/kg dry] from met specific humidity. Where READ_SPHU is true (3685-3687: below tropopause, or SETSTRAT, or not LACTIVEH2O, or north of cold point), Conc = SPHU_kgkg / (1 - SPHU_kgkg) with SPHU_kgkg = SPHU * 1e-3 (3694-3698). Otherwise the transported H2O is kept and SPHU and RH are rebuilt from it (3704-3722). Calls AIRQNT at 3741 when LACTIVEH2O and not SetStrat. No caller of SET_H2O_TRAC exists in the GeosCore, Headers, KPP or run folders of the 14.8.0 clone.

## Headers__physconstants.F90

- Upstream path: Headers/physconstants.F90
- Tag: 14.8.0
- Commit SHA: a4551f9442183bb572b23e9c2d362e2d34420d3a
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/Headers/physconstants.F90
- Byte size: 3309
- sha256sum: 5b459a5b1b37ddefe35607050e41833efd7a00a23d7ad74331ff80ad31f57019
- Upstream Git blob SHA: 375002a83584038b8541bbd8a4175cde00fb9bd8
- Used for: `AIRMW = 28.9644` (line 26), the dry air molar mass in the mol/mol dry to kg conversion (`GeosUtil__unitconv_mod.F90:747`).

## LICENSE__geos-chem.txt

- Upstream path: LICENSE.txt
- Raw URL: https://raw.githubusercontent.com/geoschem/geos-chem/a4551f9442183bb572b23e9c2d362e2d34420d3a/LICENSE.txt
- Byte size: 67860
- sha256sum: a20f485ea215d4662fbfa9f5eb8dab34e44007cfe1f8b34d310164cb26fa30f6
- Used for: The licence of the copied GEOS-Chem files.
