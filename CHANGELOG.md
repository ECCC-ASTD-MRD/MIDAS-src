
# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

 * Integration of the `surface-oa` programs in MIDAS (#1185 and !1168)
   * The program `midas-sfcoa` has been added and reproduces bit-for-bit the result of the original library
 * Altimetry observation operators are added (#1199 and !1130)
 * Improved comparison function for reals, added a function check for missing values (#1086)
   * Minor impact on test results for `obsSelection/BgckAmsub`, `calcStats/lam`, `oMinusF/o-p_scatt` and `letkf/{lam,gem-h/24mem-gemh,lamI0I1}`
 * Add more possible SST obs filenames for backward compatibility with operational G6 (#1230 and !1162)
 * Add ability to specify topographic rejection criteria in namelist for MW radiances (#1010 and !1157)
 * Include the variable maxNumLocalGridptsSearch in the analysisErrorOI module namelist (#1226 and !1156)

### Changed

 * Centralize the flow-dependent observation errors in `oer_setObsErrorsFlowDependent`, now called once in `inn_computeInnovation` (#1160 and !1180)
 * Speed up vertical-scale decomposition without any impact on the results.
   * In addition, two bugs were corrected: only one of them had an impact on the results when using `calcStats` (#1229 and !1175)
 * Replace strings of `=` with as many `-` to prevent collision with the
   git conflict separator, except the separator lines of reST simple
   tables in docstrings, which must stay `=` for Sphinx (#1234 and !1167)
 * Simplify the explicit precision conversions (#1091 and !1166)
   * This impacts nearly all but lightly the results.
   * A script `maestro/suites/midas_system_tests/update_results.sh`
     has been added to help update the results in batch
 * Rename ensPostProcess `rms` output files and tests to `stddev` (#988 and !1159)
   * Rename variables of namelist `namEnsPostProcModule` from `rms` to `stddev`
   * All ouputted files computed in `ensPostProcess_mod` labelled `rms` are now labelled `stddev`.
 * Radiance channel offset removed after reading obs (#1046 and !1163)
 * Replace RTTOV13 by RTTOV14 (see !1158 and the details in the section [RTTOV14](#rttov14))

### Fixed

 * Fixes most gfortran 'array temporary' warnings in debug builds and a latent Trl-only crash (#1210 and !1141)
 * Enable using GEM-H inputs for FSOI (#1233 and !1165)
 * Fix bug in gross check for AMSUA/B (#1217 and !1164)

### Removed

 * (Nothing yet)

## RTTOV14

### Added

 * Add the support of the platform `rhel-9-graniterapids-64` (#1100 and !1062 for RTTOV14)

### Changed

 * Last set of changes in Midas RTTOV-14 implementation. Further
   changes should not impact results. (#1122 and !1068)
 * Major reorganization and simplification of Midas RTTOV-14
   implementation with some optimization (#1098 and !1049)
 * RTTOV14: Simplification of clear-sky radiances for QC of all-sky
   MW; preliminary support of Jacobians with hydrometeors (#1094 and
   !1007)
    * Note: Modified existing NAMTOV namelist variables
 * First step of the upgrade from RTTOV-13 to RTTOV-14. Major impact
   on the results when radiances are involved (#973 and !992)

### Fixed

 * Fixed bugs related to the new hyperspectral IR surface emissivity specification
   (#1224 and !1155)
 * Fixed bug in `tvs_rttov_ad`: should use of
   `tvs_useO3FromtTrials_tl` instead of `tvs_useO3FromtTrials` (#1221
   and !1149)
 * Fixed bug in temperature interpolation in `multiIRbgck_mod.f90`
   with minor impact on results (#1193 and !1114)
 * Use a new version of RTTOV14 library (`1.1.2`) which supports the
   debug mode (#1195 and !1115)
 * Fix memory allocation bug in rttov adjoint affecting allsky mode
   when both temperature and humidity sounding channels are
   assimilated (#1170 and !1095)

## [4.2.3]

### Added

 * Integrating changes from `v_4.1.8` (!1148) and `v_4.1.9` (!1151)
 * Add ability to write model surface elevation in obs diag files and generalize selection of columns (#1212 and !1152)
 * Add a section describing the cascade process to propagate changes between release branches (#1218 and !1146).

### Changed

 * Remove calls to GPS observation operators from modules other than `obsOperators_mod` (#1161 and !1140)

## [4.2.2]

### Added

 * Add default QI for GOES19 AMV (#1208 and !1133)
 * Enable AMSU-A observations in SQLite file format in `midas-obsSelection` through a new `BgckAmsua_sqlite` unit test (#1205 and !1134)
 * Allow additional obs file names and families to be defined through namelist (#1197 and !1125)

### Changed

 * Update RMNLib to `20.1.0-b9` (#1215 and !1143)
 * Move compressibility calculation to `physicsFunctions_mod` and new module `multiDual_mod` (#993 and !1136)
 * Remove duplicated Gaspari-Cohn function implementations (#1189 and !1135)
 * Modify method for managing configurations of `globalSpectralTransform_mod` (#1190 and !1132)

### Removed

 * Removed `BgckAirs_sqlite` unit test (#1205 and !1134)

## [4.2.1]

### Added

 * Implementation of the distance-dependent thinning for all radiances (#1085 and !1126)
 * Added the program `midas-isbaPseudo` (#1184 and !1106)

### Changed

 * Try to use UU/TT first for defining MM/TH levels (#1151 and !1129)
 * Unify the distant-dependent thinning subroutines for radiances (#1203 and !1128)
 * Adapted `ovt_adjusthumgz` to use `MPC_MAXIMUM_ES_R8` instead of a local variable (#1191 and !1116)

### Fixed

 * The tests running in the CI now have no problem finding the
   programs of the previous build step (#1202 and !1120)
 * Avoid a division by zero in routine `ssbg_bgCheckSSMIS` (#1201 and !1118)
 * Fixed the script 'midas.version-find_most_recent_reachable_tag'
   which was not finding the correct version identificator once in a
   while (#1198 and !1117)

## [4.2.0]

### Added

 * Implementation of a height reassignment method for geostationary satwinds over the ocean (#1047 and !1090)
 * Added documentation for `message_mod` and default verbosity for system tests (#1187 and !1105))
 * Added `excludeBchmFromOuterLoop` namelist variable in `NAMVAR` to exclude O3 from outer-loop treatment (#1181 and !1103)
 * Added `numHorizWavebandOuterLoop` namelist variable in `NAMVAR` to use different horizontal wavebands in each outer loop iteration (#1179 and !1100)
 * Two logical variables `writeFSTDensAnalysis` and `writeFSTDInc` are added to `namEnsPostProcModule` to disable LETKF output in RPN stdf format (#1177 and !1099)
 * Added gnu-15.2.0 compiler which is used in debug mode (#1152 and !1098)
 * Scripts for unit tests file tree maintenance (#1148 and !1087)
 * Update `var/Var3D/gbc` with `var/EnVar/gbc` and GDPS configs of `main/assimcycle/genbiascoeff/var` (#1172 and !1097)
 * Added `writeOuterLoopIncrements` namelist variable in `NAMVAR` to write increments from outer-loop iterations (#1171 and !1096)
 * Added Introduction of sea ice thickness analysis (#1156 and !1093)
 * Added new standalone program (`createLamTemplateGrids`) to generate LAM analysis grids (#1158 and !1086)
 * Added the computation of pseudo sea-ice concentration observations (#1142 and !1074)
 * Added namelist variable `writeAsciiRmsStats` in `namEnsPostProcModule` (#1153 and !1082)
 * Added a checkbox in the MR for documentation update (#785 and !1081)
 * Added support for gzipped listing in `midas.timingTool` (#1137 and !1069)
 * Remove the usage of the RAM disk for test `ensPostProcess/afterLETKF` (#1143 and !1063)
 * Add the support of the platform `rhel-9-graniterapids-64` (#1100 and !1059)
 * Added output RMSD of OMP per swath in ascii files for sea ice observations (#1128 and !1046)
 * Added `cloudAboveDesertFix` to `NAMBGCKIR` to activate fix in IASI quality control (#1104 and !1040)
 * Adapt ocean-related components to deal with different types of ocean temperature and salinity observations (#1119 and !1036)
   * Minor impact on results when running `letkf/ocean` assimilating foundation SST;
   * SST analysis programs handle new names for observation files using the 'OS' code.
 * Sea ice data thinning (#1083 and !1009)
 * Added ability to use SLSTR observations for SST (#1080 and !1010)
 * Added initial support for forecasts on pressure levels (#668 and !1005)
 * Added ability to compute superobs for SST satellite observations (#1089 and !1003)
   * Results affected by bug fix for SST satellite data thinning
 * Added ability to compute superobs for microwave radiances (#975 and !1000)
 * Reject and/or exclude obs from bcorr when obs and trial clouds mismatch (#1084 and !994)
   * Activated using several variables in `nambgck` namelist for AMSUA[B]/ATMS.
 * Additional thinning for LEO-GEO satwinds (#1051 and !987)
 * Improvement to the vertical RO interp, to vertical height registration, and refractivity eqn (#1016 and !963)
   * Activated with `NAMGPSRO` variables: `gpsroNCurv`, `gpsroCurvAnisot`, `gpsroNFlavour`
 * Introduction of an option for nearest neighbour interpolation for specific case (DFS) (#1050 and !968)
 * Introduce flexibility to select either QI1 or QI2 for thinning of AMVs (#1006 and !958)

### Changed

 * Transfer all the tests running on the PPP but using more than half of a node to the supercomputer (#1194 et !1112)
   * Rename the tests to remove `ppp` or `xc40` from their names
 * The limit of 1000 output files for `midas.splitobs.Abs` has been removed (#1167 and !1094)
 * Made `--fresh` the default in `midas_build` + some fixes in `config.dot.sh` (#1165 and !1091)
 * Adapt the code to use fortran interfaces for RMNLib routine (#1150 and !1088)
 * Replaced explicit missing values with a named constant (#1093 and !1083)
 * Refactor the way the file `maestro/suites/midas_system_tests/resources/resources.def` is built by using CMake (#1131 and !1079)
 * Parallelize writing of `rebm` files and make some `mpi_barrier` calls optional (#1144 and !1066)
 * Avoid unnecessary vertical interpolation of `columnData_mod` data (#1101 and !1032)
  * Very small impact on increment and/or analysis files for `var` program
 * Removed support of SLEVE with GEM-P (Vcode = 5100) (#1106 and !1016)
 * Cosmetic adjustments to the GPS Module `gps_mod.f90` (#1066 and !983)
 * Delete rows from sqlite `header` and `avhrr` tables when no corresponding data rows exist (#1081 and !993)
 * Add improved method of using `obs_flg`, `obs_vco` and `obs_xtr` columns (#223 and !991)
 * Changes for genCoeff: more robust output of bcr files, new smaller system test (#1054 and !977)
 * Adopt Fortran 2008 interface for MPI routines (#1078 and !986)
 * Replace direct calls to `rpn_comm` routines with local wrappers (#1065 and !976)
 * Generalizations for averaging kernel and observation operator applications for constituents (#791 and !962)
 * Replace `obs_omp` column with `destObsColumn` in CH obs operator (#1053 and !952)

### Fixed

 * Writing netCDF file performance issue fixed (#1183 and !1109)
 * Fixed a bug in the thinning selection criteria so that the rejection rate is computed consistently for AMSU-A/B,ATMS,MWHS2 and SSMIS (#994 and !1101)
   * Corrected the data quality flag definitions for ATMS, MWHS-2, and SSMIS, resulting in minor changes to the data quality flags in both the `evalalt` and `bgckalt` files.
   * Minor impact on the results.
 * The program `midas.splitobs.Abs` can now be run concurrently using the same input SQLite database (#1180 and !1104)
 * Adapt the CMake build configuration to allow compilation on external systems (#1182 and !1102)
 * Fixed rejection of sfc wind obs over land, activated with namelist variable DISCARDLANDSFCWIND_ALL (#1126 and !1092)
 * Fixed bug for bias correction predictors L1, L2 and L3 and add L4 and L5. Add `scanBiasCorrectionMode` to `NAMBIASSAT` namelist (#1164 and !1089)
 * Fix gcc compiler warnings in splitobs (#1092 and !1078)
 * No more Kelvin-Celcius conversion for TM missing values (#1136 and !1061)
 * Bugfix in netCDF writes (#1134 and !1055)
 * Fix use of Bit 19 to reject land-/sea-ice-affected microwave radiances (#1021 and !931)
 * Fix bugs reported when running the programs with `gfortran` (#1073 and !1013)
 * Avoid assumed-rank arrays for `char(len=*)` to be able to use both Intel and gfortran compilers (#1088 and !1001)
 * Fix warnings when compiling with `gfortran -Wall -Wextra` (#1072, !996 and !998)
 * Correct the temporal thinning AMV observations (#1075 and !982)
   * Results affected by rejecting more AMV obs with obsSelection
 * The code now conforms to Fortran 2018 standard (#1068 and !975)
 * Fix numerous compiler errors and warnings when compiling with `gfortran` (#1058 and !967)
   * There are still warnings issued.  They will be fixed in the near future.
 * Fix ozone related double deallocation bug (#1037 and !966)
   * `useO3FromTrials` namelist variable replaces `useO3Climatology` in `NAMTOV` (opposite meaning).
   * `useO3FromTrials_tl` namelist variable is added to `NAMTOV` to control contribution of radiances to increments (defaut to .false.)
 * Fix a bug in selection of the QI (quality index) of AMVs (#1005 and !957)
   * Small impact on results of many programs when AMV observations used
 * Fix filtering all-sky obs before bias correction computation (#1044 and !946)
   * `channelsUsingClw` namelist variable is added to `NAMTOV`. Minor impact on results when using `bcs_filterObs` in `genCoeff`.
 * Fixed preparation of the constituent obs operators with averaging kernels (#1039 and !950)

## [4.1.9]

### Added

 * Added level-dependent vertical localization capability in `bMatrixEnsemble_mod` (#1223 and !1153)
 * Integrating changes from `v_3.10.7` (!1151)

## [4.1.8]

### Added

 * Integrating changes from `v_3.10.6` (!1145)

## [4.1.7]

### Added

 * Add AMSR3 and Sentinel SST observations support (#1196 and !1113)

## [4.1.6]

### Added

 * Added several changes to improve the background check of dropsondes and the assimilation of dropsondes in VAR (#1132 and !1084)

### Fixed

 * Fixed two bugs when combining vSDL and hSDL (#1186 and !1107)

## [4.1.5]

### Fixed

 * Fixed missing namelists in web documentation (#1135 and !1071)

## [4.1.4]

### Added

 * Added `outputDFS` to `&NAMLETKF` (#1105 and !1050)
 * Add the support of the platform `rhel-9-graniterapids-64` (#1100, !1045, !1054 and !1056)
 * Note that the fix associated to RttovScatt (#1049) that was
   removed in `v_3.10.0` is still present in this version.
 * The results are not guaranteed to be reproducible on HPCR-U3.
   Some differences have been observed between runs only for the
   programs `midas-var`, `midas-letkf` and `midas-obsImpact`.  This
   needs to be investigated further.  The tests should validate most
   of the time.  No differences have been detected between runs for
   other programs.  This problem has not been observed on HPCR-U2.

### Changed

 * Updating `rpn/libs` and `rpn/utils` to `20251009-beta` (#1111 and !1044)

### Fixed

 * The CI is publishing again automatically the SSM domains (#1115 and !1028)

## [4.1.3]

### Added

 * Modified `LOCALSELECTIONOUTPUT` verbosity level (#1063 and !1014)

### Changed

 * The MIDAS build system is now based on `cmake` (#695 and !1015)

### Fixed

 * Fix a small bug in `src/midas_build` when some targets are specified at the command line (#1113 and !1026)
 * Fix the computation of pressure and heights in GEM-H to make the results similar to GEM-P (#1097 and !1011)
 * Fix for `stateToColumn_mod` to correctly handle `real(4)` argument (#1095 and !1004).
 * Correct handling of yin-yang overlap region in `gsv_smoothHorizontal` (#1014 and !920)

## [4.1.2]

### Added

 * Added thinning for chemical constituent observations with new namelist thin_CH (#945 and !990)
 * Added `allReduceForward` to `&NAMCFN` (#1079 and !985)
 * Added more efficient method for interpolating to observation locations/times (#568 and !979)
   * Small impact on results when interpolating to obs locations/times with new method activated
 * Added piecewise linear interpolation of the letkf horizontal localization radius (#1024 and !978)
 * Complete vertical-scale-dependent vertical localization in bMatrixEnsemble_mod, i.e., including surface pressure, is now possible with GEM-H ensembles (#1033 and !969)

### Changed

 * Updating `rpn/libs` and `rpn/utils` to `20250604-beta` (#1071 and !995)
   * Major impact on the results when using RSF files as input.  Any near-operational configuration is not affected though.

### Fixed

 * Several fixes for GEM-H, including changing treatment of MELS (#1074 and !984)
 * Fix bug related to surface variables in bMatrixEnsemble_mod with GEM-H (#1060 and !965)
 * Fix missing SSM for interactive debugging (#1059 and !964)

## [4.1.1]

### Added

 * Add ability to `oMinusF` to include control member in addition to ensemble members (#1052 and !953)

### Fixed

 * Adding `${SEQ_LOOP_ARGS}` to all calls to `nodelogger` (#1048 and !951)

## [4.1.0]

### Added

 * Improve timingTool and option to process from stdin (#1038 and !944)
 * Introduce distance-based thinning for ATMS (#867 and !936)
 * Do not select observations exactly at the edge of the LETKF localization volume (#1032 and !934)
   * very minor impact on results
 * GEM-H and SLEVE support for monthly static B-matrices (#1028 and !935)
 * Implement SLEVE for GEM-H, also fixes `qlim_rttovLimit` for GEM-H (#1017 and !932)
 * Added `LOCALSELECTIONOUTPUT`, `MAXNUMLOCALOBSPERTYPE`, and `LOCALOBSSORTING` to `&NAMLETKF` (#998 and !921)
   * very minor impact on results
 * The script `midas.copy_workdir` is added to the repository (#1025 and !928)
   * The script `midas.launch_program` has been renamed `midas.submit_program`.
   * The script `launch_program.sh` has been renamed to
     `midas.launch_program` is now used throughout the project to run
     MIDAS programs.
 * The script `midas.mpiTopoFinder` is added to the repository (#1018 and !926)
 * The script `midas.timingTool` is added to the repository (#633 and !913)
 * Introduction of support for RTTOV built-in IR land emissivity
   atlases with several changes to `NAMTOV` namelist (#1001 and !916)
 * Profiling the code with `vtune` has been introduced and documented (#1011 and !917)
 * Added Gaussian-like smoothing function for ensemble control member increment (#1004 and !918)
   * Small impacts on results when using `gsv_smoothHorizontal`
 * Ability to compute EnVar analysis increments on GEM-H levels (#905 and !915)
   * WARNING: minor impact on results when vertically interpolating columns
 * Added namelist variable `NNInterpForCloudVars` to `NAMS2C` to use
   nearest-neighbour interpolation instead of bilinear for cloud
   variables (#996 and !909)
 * Added ability to horizontally smooth control member analysis increment (#999 and !905)

### Changed

 * Update `cmda/libs` to version `20250129-alpha` (#1043 and !943)
 * Use BLAS routines to multiply matrices in `enkf_calcYbTinvRYb` (#1040 and !942)
   * minor impact on results for program `midas-letkf`
 * Modified handling of constituent observations beyond the model and analysis vertical range. (#1035 and !940)
   * Impacts some CH-family flag values in output obs files.
 * Update LibRMN to `20.1.0-a9` (#1013 and !941)
 * Several improvements and interface change to `humidityLimits_mod` (#1026 and !929)
 * Update LibRMN to `20.1.0-a8` and RTTOV to `13v2.0` (#1008 and !911)
   * minor impact on results

### Fixed

 * Load `rpn/utils/burp-tools` before launching the program in `midas.mpirun` (#1045 and !947)
 * New bending angle operator for RO, extensively rewritten. (#708 and !919)
   * Small impact on results when assimilating bending operator (not used operationally)
 * Fix links to module dependency diagrams in online documentation (#1042 and !945)
 * Fix incorrect date written to files for GEM-H with SLEVE (#1036 and !938)
 * Remediation of accidentally removed functionality as of about `v_4.0.0` for recognizing GEM-MACH constituent variable names (#1034 and !937)
 * Avoid overwriting `OBS_OMP` with NL operator outputs for outerLoopIndex greater than 1 (#1023 and !939)
 * Bug fixes in `qlim_rttovLimit` for GEM-H (#1017 and !932)
   * Minor impact on results for humidity
 * SST climatology computation bug fixed (#1027 and !930)
 * SST mask precision encoding (`typvar=@@`) is now `I 1` which is the
   precision expected for a mask (#1012 and !922)
 * Correct handling of yin-yang overlap region in `gsv_smoothHorizontal` (#1014 and !920)

## [4.0.4]

### Added

 * Added new way to compute hyperspectral IR ocean emissivity
   activated by `oldFashionIRSeaEmiss=.false.` in `NAMTOV` (#997 and !904)

### Changed

 * Make shorter the tests `/Tests/letkf/glb_3D` and `/Tests/var1D/idealized` (#991 and !910)
 * The test `/Tests/var/EnVar/rdps` is replaced by `/Tests/var/EnVar/hrdps` (#995 and !908)

### Fixed

 * Corrected `midas.launch` bug when a single trial file is supplied (#1009 and !907).

### Removed

 * The test `/Tests/var/EnVar/geps` has been removed (#991 and !910)

## [4.0.3]

### Added

 * The program `midas.splitobs.Abs` now requires `-numheaders-files`
   argument to output the `*.num_headers` and `*.max_num_headers` files (#983 and !899)
 * The program `midas-energyNorm` has been added (#986 and !894)
 * Adding `cloudScaleFactor_tl` to `NAMTOV` namelist to scale clouds in rttov TL/AD (#984 and !892)
 * Add `--opt-report` and `--codecov` options to `src/midas_build` (#982 and !890)
 * Introduction of filtering criteria to `midas-dfs` program (mask for obs only on oceans and thinning) (#959 and !888)
 * Add `--debug` option to `src/midas_build` (#981 and !889)
 * Ability to recenter ensemble around weekly GIOPS analysis state, netCDF ensemble output (#979 and !886)
 * Introduce scripts to prepare and launch `midas-letkf.Abs` (#974 and !885)
 * Introduction of new radiance bias correction predictors and of the
   possibility to redefine the way the T1 predictor is computed and to
   control which BUFR element define scan position for the CrIS
   instrument (#835 and !881)
 * Correction of pseudo SST observations using freezing point (#977 and !882)

### Changed

 * Modify the computation of SST climatology (#992 and !898)
   * Major impact on results for test `/Tests/SST/SSTtrial` for program `midas-sstTrial`
 * Code precision converted to `real(8)` for SST related subroutines (#987 and !893)
   * minor impact on results
   * The program `midas-sstTrial` now outputs two additional fields in
     the file `analysisAndAnomaly` which are `TM` climatology with the
     etiket `CLIMATO` and typvars `C@` and `@@`.
 * Replacement of tovs indexing by header indexing whenever possible. Minor impact on results (#972 and !891)
 * Improved efficiency of `enkf_LETKFgetMpiGlobalTags` and new test `letkf/glb_10km` (#978 and !884)
 * The code now complies to Fortran 2008 standard (#969 and !883)
 * `midas.launch` provides a single `trlm` file when `filetype = 38` (netCDF) (#971 and !880)
 * Trial filename is computed for oMinusF program (#970 and !879)

### Fixed

 * Deallocating RTTOV cloud profile objects at the end of each outer-loop (#989 and !896)

## [4.0.2]

### Added

 * SST analysis anomaly with respect to climatology (#955 and !874)
 * Added ability to apply random additive inflation to background ensemble in `letkf` (#963 and !876)
 * Add namelist variables to `prepcma` for flexible radiance obs thinning for each instrument (#961 and !873)
 * Introduction of a new logical variable `computeInParallel` in NAMDFS namelist section (#941 and !870)
 * Added `copyCoefficientsToRamDisk` to `NAMTOV` namelist (default is
   `.true.`) and removed `mpiTask0ReadCoeffs` (#954 and !868)
 * Include fasttmp (i.e. ramDisk) memory usage in `msg_memUsage` (#953 and !867)
 * A bullet has been added to the merge request template to encourage
   developers to test programs in debug mode (#951 and !863)
 * Allow user to omit version identifier in build directory name by
   setting `MIDAS_APPEND_VERSION_ID_BUILDDIR=false` (#946 and !861)
 * Set lowest threshold for `QC` before writing the analysis and increment files (#944 and !859)
 * All-sky assimilation for MWHS2 (#942 and !855)

### Changed

 * Modified computation of time for LETKF ocean increments (#964 and !875)
 * Modified functionality of `dateStamp_opt` in `gsv_allocate` (#960 and !872)
 * Optimize writing of ensemble members by distributing all `varLev`s across MPI processes (#943 and !858)
   * New namelist variable `maxVarLevGroups` in `NAMENSSTATE` to control the maximum number of `varLev`s groups.
 * Merge of `tovsNL_mod` and `tovsLin_mod` into `tovs_mod` (#956 and !871)
 * Updated `var/EnVar/gdps` system test configuration and reference data to IC-4 level (#930 and !860)

### Fixed

 * NEMO netCDF file input/output bug fixes (#960 and !872)
 * Dynamically compute dimensions of `procIndexesSendMpiGlobal` (#950 and !866)
 * Added missing file open/close in `bCovarSetupChem_mod.f90` (#949 and !864)
   * Also fixed incorrect intent for `ni/nj/nk` in `utl_fstlir`
 * Corrected netCDF filenames for LETKF increments (#952 and !865)
 * Reading netCDF subroutine is fixed (#947 and !862)

## [4.0.1]

### Added

 * More namelist variables in `nambgck` for all-sky ATMS humidity channels (#935 and !844)
   * Small impact on number of all-sky humidity ATMS observations assimilated
 * Added new program `midas-dfs` to compute DFS and to perform channel selection (#904 and !840)
 * A new variable called `outputFormat` has been added to the namelist `NAMSTIO` which allows to write `RSF` files instead of the default `XDF` format (#922 and !842).
   * If the user chooses to output in `RSF`, we will write in parallel using all OpenMP threads available in the routine `gio_writeToFile`.
 * Add a test `/Tests/letkf/glb_3D` to run LETKF on a single node (#932 and !841)
 * The routine `hco_weight` can now read the grid weights from the file `grid_weight.bin` instead of recomputing them (#928 and !838)
   * If it does compute the weights, then the routine writes them in `grid_weight.bin`.
 * Added namelist variable to control precision of surface fields written to mean/rms files by `ensPostProcess` (#925 and !837)
 * Add namelist variables in `nambgck` and `namoer` for all-sky ATMS humidity channels (#879 and !832)
 * Added support for the special value `build_directory_local_to_the_repository` for the environment variable `MIDAS_COMPILE_DIR_MAIN` (#923 and !835)
 * All-sky assimilation in letkf (#880 and !833)
 * When compiling with debug or code coverage options, we avoid
   running `check` and `clean` tasks in the system tests (#900 and !830)
 * Added `NAMCLIMATOLOGY` namelist variable `inputClimVarNames` to generalize specification of the input climatology file `NOMVAR`s (#921 and !831)
 * Option to not recenter sub-sample used to initialize medium-range forecasts (#918 and !826)
   * New namelist variables `recenterSubSample` and `recenterSubSampleUnPert`

### Changed

 * Minimize MPI communications when writing ensemble members (#934 and !853)
 * Use `varLev` instead of `k` to improve variable naming (#939 and !852)
 * Declare all constants in `mathPhysConstants_mod.f90` as `parameter` (#940 and !851)
   * To keep results unchanged, we needed to declare as `protected` variables `MPC_RGAS_DRY_AIR_R8` and `MPC_MOLAR_MASS_DRY_AIR_R8`.
 * Improve access procedures of `columnData_mod` (#707 and !848)
 * Refactoring of `enkf_mod` (#790 and !845)
   * NOTE: the namelist for `ensembleH` was changed to use the same one as `letkf`
 * Make all public module variables `protected` (#938 and !850)
 * Use LibRMN `20.1.0-a4` to support the RSF files (#929 and !839)
 * Modifications to support GEM-H (without SLEVE) for `letkf` and `ensPostProcess` (#915 and !829)

### Fixed

 * Fix memory deallocation problem in rttovScatt tl and ad leading to crash when assimilating water vapour sensitive channels in allsky mode (#931 and !857)
 * Correct the method for computing R matrix when using simulated observations in `var1D` (#937 and !847)
 * Optional system tests cleanup (#936 and !849)
   * adjointTest was updated and is now mandatory
   * letk/glb_benchmark was removed
 * Fix the documentation generation to use the correct build directory name (#920 and !828)
 * Bug fix for proper use of CLW when both rttov and rttovScatt simulate subset of channels (#919 and !827)

### Removed

 * Removed `thinning` program and replaced with added functionality in `obsSelection` (#775 and !854)

## [4.0.0]

### Added

 * Update documentation for release `v_4.0.0` (#916 and !824)
 * Added the capability to compute EnVar analysis increments on GEM-P levels using a background and ensembles on GEM-H levels (#850 and !820)
   * WARNING: minor impact on results when vertically interpolating the ensembles
 * Added dynamic load balancing option to speed up LETKF weight calculation (#890 and !818)
 * Add climatologies_mod which replaces and generalizes `ozoneClim_mod` (#202 and !772)
   * WARNING: Minor impact on results when using ozone sensitive radiances
 * Added ability to write LETKF analysis increment in netCDF format and compute BG check for NEMO SST files(#872 and !814)
 * Added option to include surface emissivity as an analysis variable in Var1D program (#878 and !812)
 * Introduction of NAMTOV section namelist variable channelsUsingHydrometeors to control which channels are simulated using RttovScatt. Minor or no impact on results depending on settings (#882 and !797)
 * Added latband formulation options in `calcStatsGlb_mod.f90` and also generalized variable specification except with the legacy formulation (#861 and !790)
   * New namelist `NAMCOMPUTEBHILATBANDS` and new possible output files `hCorrelFit.txt` and `vCorrelFit.txt`
 * Added the ability to output the Jacobian for radiance observations (#877 and !786)
 * Option to estimate background error stddev in observation space in Idealized var1D (#874 and !784)
 * All-sky assimilation for ATMS humidity channels (#875 and !787)
 * Added the ability to update header-level SQLite columns (#871 and !779)
   * WARNING: `NAMSQLUPDATE` namelist variable `itemUpdateList` renamed as `itemUpdateBodyList`
   * WARNING: values used for `itemUpdateBodyList` must now match column names in `obsSpaceData_mod`
 * Added option to simulate observation and surface emissivity in var1D program (#865 and !775)
 * Added ability to read netCDF files (#770 and !776)
 * Added option to simulate background in var1D program (#856 and !768)
 * Introduce ability to impose RTTOV limits on humidity for column data objects (#859 and !765)
 * Introduce ability to copy and add column data objects (#858 and !764)
 * Add option to supply external surface pressure for interpolating column data objects (#857 and !763)
 * Option to inflate the background skin temperature error and error correlation (#855 and !762)
 * Added namelist variable `useTovsUtil` to control radiance channel filtering in `var` based on `stats_tovs` UTIL column (#852 and !760)
 * Implemented vertical-scale-dependent vertical localization capability in `bMatrixEnsemble_mod` for 3D variables and TG (#838 and !757)
   * WARNING: `NAMBEN` namelist variables `waveBandPeaks` and `localizationType` are now named `horizWaveBandPeaks` and `horizLocalizationType`, respectively.
 * Update documentation and CI to support the branch `v_3.9` (#851 and !758)
 * Introduction of the possibility for var1D to output the ensemble B matrices used (#818 and !754)
 * Option to reject MHS over sea in clear-sky if Scattering Index is missing (#847 and !756)
   * Added `rejectWhenSiMissing` to `nambgck` namelist. Minor impact on results in HRDPS and GEPS if set to `true`.
 * Added new namelist variables to allow deactivating extra thinning in `prepcma` (#870 and !809)
 * Added the branch v_3.9-RandD in the official documentation and activate the automatic tests for that branche (#888 and !808)
 * Added the ability to compute daily BG std for SST 2D-Var and BG check (#894 and !806)
 * Added ability to compute 4D control member increments (#873 and !803)
 * Added new timing tool to print time and accumulated time to listing (#864 and !798)

### Changed

 * Improve `midas.version` to find the highest reachable semantic version tag in the history line (#1087 and !997)
 * Updating `midas.splitobs.Abs` to `rpn/libs/20231219` (#908 and !822)
 * Updating `rpn/libs` and `rpn/utils` to `20231219` (#906 and !815)
   * Adapting scripts/fortran for the new file type code for sqlite files.
 * Use shared memory for some arrays for `ensembleObservations_mod` (#896 and !807)
 * Read namelists from strings instead of files for improved efficiency (#886 and !794)

### Fixed

 * Bug fix for uninitialized module variable `tvs_mwInstrumUsingHydrometeors_tl` (#889 and !813)
   * WARNING: minor impact on results when assimilating all-sky radiances (i.e. IC4 config of GDPS)
 * Introduction of a major bug fix to correct a problem introduced in merge request !797 (#909 and !817)
 * Removed the possibility of zero-valued pressures from routine `phf_convertZtoPressure` (#892 and !800)
 * Ensure to clean ObsDB tables after thinning in `midas-obsSelection` (#846 and !755)
 * Place the compiled object before the libraries when linking the final absolute (#854 and !766)
 * Fixed directory creation bug in midas.launch (#860 and !767)
 * Introduced some missing `deallocates` to reduce memory usage of 4D-EnVar (#845 and !759)

## [3.10.7]

### Fixed

 * Bug fix in brightness temperatures missing values detection in `brpr_addClouidParametersandEmissivity` (#1219 and !1147)

## [3.10.6]

### Added

 * Add OSCAT-3 scatterometer for the upper-air analysis (#1211 and !1138)

## [3.10.5]

### Added

 * Addition of AMSR3 for the sea ice concentration analysis (#1200 and !1119)

## [3.10.4]

### Fixed

 * The script `tools/midas_scripts/midas.mpirun` now works fine on both
   HPCR-U2 and HPCR-U3 (#1149 and !1076)

## [3.10.3]

### Changed

 * Update the RPN and CMDA libraries and utilities to 20260202 (#1145 and !1070)
   * Set Intel MPI environment variable `I_MPI_PIN_PROCESSOR_EXCLUDE_LIST`
     to ignore some cores when the OpenMP configuration allows MPI ranks
     to be spread over several NUMA nodes on `rhel-9-graniterapids-64`.
 * Add ability to control number of threads used by math library (#1139 and !1065)

### Fixed

 * Add changes to the code needed to compile with `gfortran` (#1141 and !1064)
   * This change is fixing some occasional non-validation observed on HPCR-U3.

### Removed

 * Remove support for HPCR-U2 platform in the CI (#1047 and !1072)

## [3.10.2]

### Added

 * Three tests has been added to cover MIDAS configurations in WEonG (#1127 and !1052)

### Fixed

 * Fix the email sent to report the outliers in `maestro/suites/midas_system_tests/extractRunTime.sh` (#1130 and !1051)
 * Move MPI topology check earlier in execution in `advection_mod` (#1129 and !1047)

## [3.10.1]

### Added

 * Fix library loading and SSM publishing for the platform `rhel-8-icelake-64` (#1100 and !1043)

## [3.10.0]

### Added

 * Add the support of the platform `rhel-9-graniterapids-64` (#1100, !1038 and !1041)
 * Revert the changes made with issues #1049 (!973) and #1112 (!1030) (#1121 and !1037)
   * major impact on results comparing with `v_3.9.7` but no impact
     with respect to operational version `v_3.9.6`.

### Changed

 * Increase hard-coded value of `Nmax` in routine `filt_topoChemistry` (#1118 and !1033)
 * Warning message related to the fix to the RttovScatt bug is only printed once (#1112 and !1030)
 * Create links for all machines when doing the tests suite setup (#1110 and !1024)

### Fixed

 * Fixed bug in function `phf_calcDistance` causing the code to abort due to a rare floating point issue (#1096 and !1008)

### Removed

 * Remove use of MPI derived datatypes for communication in spectral transforms (#1107 and !1017)

## [3.9.7]

### Fixed

 * Fixed bug in RttovScatt that was present from the beginning. Major impact when allSky assimilation of microwave humidity channels is involved (#1049 and !973)

## [3.9.6]

### Added

 * Small modifications are included to enable handling observations from the mwhs2 FY3-D and FY3-E within the assimilation system (#1029 and !974)
 * Add `rarsDetectionCriterium` in `thin_tovs` namelist section to control how to distinguish RARS vs global obs (#1056 and !972)

### Fixed

 * Up to 20 data sources can be specified in the namelist NAMICEBGCHECK (#1055 and !954)

## [3.9.5]

### Changed

 * Updating `rpn/libs` and `rpn/utils` to 20231219 (#1022 and !925)
 * Adapting scripts and fortran code for the new file type code for SQLite files.

## [3.9.4]

### Added

 * Added ability to "pre-thin" observations in `obsSelection` (#1003 and !906)

## [3.9.3]

### Added

 * New treatment of lake ice activated with namelist variable `spreadIceIncOverLakes` (#914 and !834)

## [3.9.2]

### Added

 * The MIDAS scripts have been generalized to support programs that
   only have observation files as output (#913 and !823)

## [3.9.1]

### Changed

 * Reduce slowness due to the creation of many files concurrently during observation splitting in the same working directory (#885 and !802)

### Fixed

 * Fix missing variable in `private` openMP clause in `enkf_mod` (#893 and !801)
 * Fix bug in `fsoi_mod` for calculating the forecast error in terms of humidity (#891 and !799)
 * Fix bug when reading mixture of burp and sqlite files (#887 and !795)
 * Fix array bounds error in `fsoi_mod` (#883 and !792)

## [3.9.0]

### Added

 * Added an extra norm, named stratoNorm, from 100hPa to 1hPa for FSOI(#836 and !785)
 * Added RCM data for sea ice concentration analysis (#848 and !761)
 * Update documentation and CI to support the branch `v_3.9` (#851 and !758)
 * Introduction of the possibility for var1D to output the ensemble B matrices used (#818 and !754)
 * Added the capability to do vertical-scale decomposition in `calcstats` in global mode (#797 and !744)
 * Added ability to specify variable names for obs families being passively assimilated or simulated (#825 and !741)
 * Added namelist variable to scale Lcorr and apply max limit to trial error stddev for analysisErrorOI (#832 and !740)
 * Introduction of variable `passiveChannelList` in namelist section `NAMBIASSAT` (#824 and !737)
 * Added AMSU-A to Obsdb module (#527 and !736)
 * Added analysis error estimation for SST in `analysisErrorOI` (#804 and !726)
 * Added functionality in the letkf for passive assimilation of specified observations (#810 and !734)
   * also simulation functionality is now activated in an analogous fashion
 * Add new variable `rejectNoZTDScore` to `thin_gbgps` namelist (#815 and !729)
 * Added documentation (interpreted by sphinx) for each program (#738 and !683)
 * Add new variable `toleranceFactor` to `thin_raobs` namelist (#763 and !724)
 * Addition of new variables `maxSwath`, `maxPerSwath` to the `namIceBGcheck` namelist (#806 and !715)
 * Added thinning in obsSelection/BgckMwhs2 system test (#795 and !708)
 * Allow user to exclude some cloud fields needed for humidity all sky assimilation (#788 and !705)
 * Background check and assimilation of microwave humidity channels in all-sky mode (#728 and !692)
 * Integrated inovqc program for MWHS2 data (#715 and !705)
 * Added a `msg` subroutine to replace section comments in source (#751 and !702)
 * Added two `gsv` functions to query statevector content (#713 and !703)
 * Added new O-P background check test for GPS-RO data (#753 and !696)
 * Added a scaling factor for the background SST bias term (#781 and !699)
 * Add brief description of all namelist variables (#754 and !698)
 * Added more validity checks in tovs_nl_mod.f90 to prevent RTTOV-13 from aborting. No impact on results. (#759 and !695)
 * Add SLEVE processing capacity for GEM-P trials (#714 and !693)
 * Added guidelines to build a unit test (#588 and !686)
 * Added the capability to compute O-P for ensemble in OminusF (#740 and !684)
 * Added satellite SST data thinning (#748 and !681)
 * Added optional functionality for simulating an observation family (#750 and !679)
 * The recentering coefficient in `ensPostProcess` can now vary in the vertical (#749 and !678)
 * New `-updatedObsFilesNeeded`, `-ensObsDirectory`, and `-trialMeanFile` keys are added to `midas.mpi` script (#742 and !674)
 * First step for background check and assimilation of humidity-channel radiances in all-sky mode (#739 and !672)
 * `midas.check_ensemble` can start search missing members from a member number greater than one (#741 and !673)
 * Using ensembleH to compute O-P for LETKF with grid-space localization (#733 and !670)
 * Added both high-level and `var` program documentation (#731 and !671)
 * Generate modulated ensembles and compute innovations in ensembleH (#737 and !669)
 * Use of hydrometeor fields LWCR, IWCR, RF and SF from GEM outputs instead of zero in RttovScatt mode (#712 and !655)
 * The compiler warnings about unused variables now appear in the `midas_build` compilation listing (#730 and !665)
 * Include 1DVar Bmatrix dump tool under `/scripts` (#727 and !662)
 * Random shuffle of subensembles for letkf with modulate ensembles (#722 and !661)
 * Revised SST satellite data estimation (#723 and !659)
 * Added optional bias correction of radiosonde temperature and humidity data (#545 and !657)
 * grid-space localization in letkf (#609 and !656)
 * Add a [code coverage tool](docs/unitTests.md#activating-the-code-coverage-report) (#680 and !626)
 * Add grid consistency checks in `gsv_copy` and `gsv_copyHeightSfc` (#717 and !658)
 * Introduction of new namelist file flnml_static for dictionary-like namelist sections (#686 and !654)
 * Included and adapted bgck.satqc_mwhs2 program (#702 and !653)
 * Gross error check for sea ice observations (#677 and !652)
 * Separate selection criteria for insitu/satellite SST data for sea/inland waters (#710 and !651)
 * Adapt `thinning_mod` code to insitu SST data (#703 and !649)
 * Added ability to consider vertical coriolis accel to h/p relationship (GPSRO operator only) (#644 and !644)
 * Add ability to produce random ocean perturbations (#652 and !637)
   * minor impact: `randomPert` output files now use 4-digit suffixes, instead of 3
 * Added ability to ignore stdID when removing duplicates in `thinning_mod` (#626 and !641)
 * Wind check to amplify FGE in the SST data background check (#679 and !642)
 * Added a listing output interface with configurable verbosity and intrinsic type string representations (#688 and !639)
 * Added ability to update SQLite columns if they don't previously exist (#601 and !630)
 * Added and improved new observation chemical constituent observation operator options (#18 and !636)
 * Added reverse dependencies graphs in code doc (#685 and !634)
 * Make code doc graphs clickable to browse dependencies (#684 and !629)
 * Add argument `-common_sql_column` to `midas.reunir_obs_mpi` to avoid explicit reference to column name (#667 and !619)
 * Added lat/lon information in data table of diag files for slant path observations (#658 and !615)
 * Added `cleaninst` `make` target to remove all installed programs (#672 and !618)
 * Added a stop-and-wait utility for debugging purposes (#662 and !614)
 * Added ability to spread SST values on neighbouring land points (#660 and !613)
 * Added ability to output trial and analysis ensemble members in obs space to diag files (#621 and !608)
 * Introduction of RTTOV-SCATT controlled by NAMTOV namelist section logical array useRttovScatt (#320 and !607)
 * Added cleaning for ObsDb files after observation thinning (#631 and !604)

### Changed

 * Changes to improve efficiency of `letkf` (#706 and !781)
   * Very small impact on results for some executions, usually only a single variable/level/member
 * Changes to rename body column names from lon/lat to lond/latd in `obsDiagFiles_mod` (#876 and !782)
 * Changed `analysisErrorOI` to be compatible with more than 1 MPI task (#862 and !777)
 * Keep camelCase on main sphinx pages and rename `analysisGrid_mod` (#844 and !753)
 * Improve clarity/consistency of procedure variable declarations (#837 and !749)
 * Enforce camel case naming convention to all filenames in src (#839 and !746)
   * WARNING: includes changing filename `ObsDBColumnTable.dat` to `obsdbColumTable.dat`
 * Upgrade all libraries for ones compiled with `rpn/libs/20230531` (#819 and !745)
 * Change optional argument variable names to include `_opt` suffix (#834 and !742)
 * Option to output obsDB files from scratch (#778 and !727)
   * Impact on results: can affect order of updated obsDB file columns
 * I/O filenames are changed for `analysisErrorOI` (#804 and !726)
 * Add `:Purpose:` and description for arguments to all subroutines in `bgckmicrowave_mod` (#779 and !735)
 * Remove subroutines that copy from/to `obsSpaceData` in `bgckmicrowave_mod` (#779 and !730)
   * Minor impact on results. Change in 2nd decimal of CLW/SI values of some obs due to `r4` -> `r8` switch.
 * Updated threshold value of albedo used in quality-control of hyperspectral radiances (#735 and !728)
   * Minor impact on results
 * Simplify `bgckmicrowave_mod` considering treatment of 1 obs at a time (#779 and !725)
 * Improve code for treating "rdb" format SQLite files (#773 and !718)
   * may require some changes to the namelist
 * Cleaning up `bgckmicrowave_mod` (#779 and !719)
 * Read the namelist file only on first call in some subroutines to speed up `letkf` (#811 and !721)
 * The program `calcstats` now uses only two main modes: BHI and TOOLBOX (#796 and !717)
 * More simplifications to namelists by removing number of items in namelist arrays (#805 and !716)
   * many namelist files will need modification to remove variables, otherwise programs abort
 * The environment variable `CMCCONST` is set instead of `AFSISIO` when loading the MIDAS SSM domain (#799 and !710)
 * Skip `inn_setupColumnsOnAnlIncLev` when there is no obs (#784 and !701)
 * Now using `rpn/libs/20230228-beta4` and `rpn/utils/20230228-beta4` (#782 and !700)
 * Now using `rpn/libs/20230222-beta3` and `rpn/utils/20230222-beta3` (#725 and !694)
 * Remove use of `resume` table in all obsDB/sqlite files; add `MIDAS_DATE` (#761 and !691)
   * Removed date-related namelist variables in NAMTIME, NAMENKF and NAMDIAG
 * Primary keys in MIDAS_HEADER/BODY_OUTPUT tables now unique across split ObsDB files (#765 and !685)
 * Moved the definition of maxNumLevels to verticalcoord_mod (#758 and !688)
 * Centralised and wrapped all `vgd_{levels,dpidpis}` calls in `czp` (#745 and !687)
 * Simplify namelists by removing number of items in namelist arrays (#709 and !675)
   * many namelist files will need modification to remove variables, otherwise programs abort
 * Cleanup and new check for handling namelists in `burpread_mod` (#756 and !680)
   * many namelist files will need modification due to removal of default bufr element IDs
 * Refactored `czp`, `int` and `inc` in preparation of GEM-H support (#466 and !668)
   * minor impact: many programs impacted by non significant numerical differences
 * Changed `var/EnVar/gdps` config to follow ops, updated unit test ref (#720 and !663)
 * Remove variable GLE (#718 and !664)
 * Improve parallelization of reading ensemble (#705 and !650)
 * Split Jacobian cache for GPSRO operators, to avoid potential interference between a) TL, AD operators and b) FGE (#644 and !644)
 * Changed machine and processor topology to speed system test /Tests/extractBmatrixFor1Dvar/globalBnmcLand. (#699 and !645)
 * Removed some observations in the analysisErrorOI test (#698 and !646)
 * Major re-organization of constituents assimilation code, including namelist changes. Minor impact on results. (#18 and !636)
 * Merge contents of `mpi_mod` and `mpivar_mod` into `midasMpi_mod` (#690 and !635)
 * Reorganized development information in `README`, `CONTRIBUTING` and `docs/` (#647 and !632)
 * Improve LETKF efficiency and add global high-res letkf system test (#653 and !631)
 * moved column interpolation in `interpolation_mod` (#683 and !628)
 * SST bias estimation code is more efficient when treating missing data (#678 and !625)
 * SST observation errors are now read from namelist namSSTObsErrors (#676 and !623)

### Fixed

 * Bug fix to prevent shift in negative values when writing to burp (#881 and !788)
   * Minor change in results. Real negative values in btyp=3072 block of burp are now consistent with input.
 * Changes for the new orca12 grid (#863 and !769)
 * Introduced some missing `deallocates` to reduce memory usage of 4D-EnVar (#845 and !759)
 * Initialize BURP parameters in routine `brpr_updateMissingObsFlags` (#842 and !751)
 * Fixed `calcStats/vertModes_glb` unitTest and added some error traps in `calcStatsGlb_mod` (#841 and !750)
 * Fixed incorrect treatment of passive channel bias correction for most of the CSR instruments (#840 and !748)
 * Major bug fixes to the var1D code. Major impact on the results in some configurations (#826 and !743)
 * Fix `ssm/post-install` to set `CMCCONST` if it is not already set (#831 and !739)
 * Fix bug in Fortran documentation page related to the search bar (#817 and !738)
 * Skip reading resume record blocks in `brpf_obsSub_update` (#746 and !732)
 * Dynamic allocation of some arrays in `bgckmicrowave_mod` to prevent abort when more than 13 instrument (#822 and !731)
 * Test `errorStatus` returned by some rttov subroutines (#813 and !722)
 * Fix bug in `physicsfunction_mod` that could cause programs to hang (#814 and !723)
   * also sped up `ensPostProcess` when computing global ensemble statistics
 * Corrected Tetens WV saturation curve, controlled through namelist variable (#757 and !720)
 * Make sure all indexes and valid when fetching values from arrays (#800 and !714)
 * Initialize `atmScatteringIndexFG` for background check of all microwave instruments (#803 and !712)
 * Fix `msg` nml variable `arrayVertical` initialization (#801 and !711)
 * Updated and made corrections related to weighted integration operator of routine `oopc_genoper` (#789 and !707)
 * Set environment variable in midas.launch to get access to the BUFR table (#787 and !704)
 * Fixed bug in observation simulation functionality, including namelist change in `letkf` (#768 and !697)
 * Fixed `midas.mpirun` so that it works with latest version of rpn/libs (#782 and !700)
 * Fixed SSMIS satqc procedure by using biased observations, like in operations (#769 and !690)
 * Fixed `SSTbias` program when some mpi processors don't have data (#772 and !689)
 * Fixed `str` vertical array representation + now configurable in namelist (#704 and !677)
 * Fixed uninitialized variable that impacts the surface emissivity written in SQLite files (#721 and !660)
  * minor impact on results for SQLite outputs on surface emissivity
 * Fixed bug in horizontal interpolation of stddev in `bmatrixchem_mod` (#696 and !643)
 * Fixed outputting of analysis members in observation space (#693 and !638)
 * Impose lower and upper limits on cloud variables (#674 and !622)
 * Fixed code documentation links (#681 and !627)
 * Make thinning algorithm for Satwinds and GB-GPS independent of families considered in same execution (#669 and !620)
 * Reintroduction of the interactive launch of parallel MPI programs (#661 and !616)
 * Add a timeout to makedepf90 to prevent stalling (#671 and !617)
 * Avoid calling `printf` in `tools/midas_scripts/midas.reunir_obs_mpi`
   with potentially very long arguments (#654 and !609)
 * Fixed the documentation generation on U2, removed private variables from API (#627 and !610)

### Removed

 * Removed file `src/modules/obsdbColumnTable.dat` (#843 and !752)
 * Remove LICENSE information from each source file (#823 and !733)
 * Removed namelist variable `bbiton` and `bbitoff` (#786 and !709)
 * Removed unneeded "use" statements and some code (#694 and !648)
 * Removed multi-platform compilation support (#663 and !640)
 * Removed code documentation for `v_3.6` branch (#681 and !627)
 * Removed comment about documentation temporarily pointing to master (#657 and !611)

## [3.8.1]

### Changed

 * Updated radiative transfer code from RTTOV-12 to RTTOV-13. Minor impact on results (#508 and !601)

## [3.8.0]

### Added

 * Added thinning for SSMIS (#452 and !606)
 * S2C consistency check (#645 and !602)
 * Introduction of the ability to use ensemble B matrix to the 1Dvar.Abs code (#533 and !579)
 * Added background check for Doppler Velocity (#634 and !589)
 * A new program computing SST background field (#619 and !586)
 * `make help` provide default values for environment variables (#625 and !581)
 * Add ability to compute and output innovation-predictor covariances and correlations in genCoeff.Abs (#603 and !578)
 * Add MIDAS header table to obsDB files. (#575 and !570)
 * A modified way of computing Liebmann on yin/yang parts of the global grid (#613 and !577)
 * Added warnings on the usage on DEBUG mode (#615 and !573)
 * Added an option dump cores in case of runtime errors in UnitTests (#602 and !568)
 * Added an option dump cores in case of runtime errors in UnitTests (#602 and !567)
 * Enable interpolation of sea-ice analysis in program `SSTbias` (#600 and !556)
 * Migrate the "main" branch to `rhel-8-icelake-64` (#594 and !557)
   * Also, use our version of `mpi_reduce` to avoid machine-dependent results for `genCoeff`
   * Also, fix bug in sqlite_read_mod for reading avhrr table
   * Modified the method for assigning MPI send/recv tags in `enkf_mod`
   * As expected, this change has minor impact on results
 * New filt_radvel for Doppler velocity (#580 and !545)
 * Added ability to compute continous SST field (#571 and !542)
 * Option for `midas_build` to compile only on frontend architecture (#582 and !544)
 * Add an English documentation for `midas.splitobs.Abs` (#577 and !541)
   * when it is called with `-h`, `-help` or `--help`.
 * New subroutine to update the `Days Since Last Obs` in program `midas-analysisErrorOI` (#563 and !540)
   * minor impact only for midas-analysisErrorOI
 * Rejection of GB-GPS ZTD observations without associated ZTD data quality scores (#574 and !539)
   * minor impact on results
 * Added a program to generate pseudo SST observatons (#565 and !534)
 * Added ability to scale (e.g. taper) the LAM Bnmc StdDev in calcStats (#557 and !531)
 * Added ability to use each member for converting LQ to HU for HIP (#551 and !528)
 * SST data background check added to `obsSelection` program (#543 and !519)
 * Added more outer loop flexibility and new NAMCFN namelist for detailed radiance diagnostics (#541 and !516)
 * Output the mean and standard deviation of the ensemble of raw analysis if requested (#548 and !518)
 * script to analyze which absolutes are concerned with new module external dependency  (#549 and !520)
 * Introduce a way to debug MIDAS programs in an interactive job to accelerate the development process (#493 and !517)
 * Introducing support for random 64bit `id_data` and `id_obs` ; `sqlExtraDat` can no longer have "order by" statement (#536 and !515)
 * Mention to test `compile_all_plat.sh` prior to MR in `midas_build` doc (#542 and !514)
 * Changed the merge template to better guide the user when he/she is
   updating the [`CHANGELOG`](CHANGELOG.md) (#539 and !513)
   * A token must be included to show the impact on the results
 * Add error checks for BURP library calls in burpread_mod.f90 (#526 and !512)
 * Satellite SST data bias correction is added to `SSTbias` program (#494 and !511)
 * SST bias estimation program (#461 and !502)
 * Link splitobs compilation to `src/Makefile` (#490 and !499)
 * Implementation of outer-loop for computing analysis increment with results
   of some `var` program changed (#474 and !460)
 * Add namelist variable `dumpToSqliteAfterThinning` to `namBiasSat` (#479 and !497)
 * Add inovQC treatment for SSMIS data to the background check in module `bgckssmis_mod` (#458 and !489)
 * Add option to mask the ensemble of analysis increments for LAM grid (#504 and !488)
 * Add prototype module for reading/updating obsDB files (#470 and !486)
 * `make` removes the corresponding installed program (#513 and !485)
 * Add option to impose a minimum value on HU when using HU as the control variable in `BmatrixEnsemble` (#509 and !481)
 * Add new program `analysisErrorOI` for ice concentration (#488 and !480)
 * Add new programs `var1D` and `extractBmatrixFor1Dvar` to do 1D-Var (#309 and !454)
 * The `midas.splitobs.Abs` program now creates an index for each SQL observation output file (#506 and !479)
 * Add separate ensemble recentering coefficient for soil variables I0/I1 (#501 and !478)
 * Add new program `ensDiagnostics` to measure imbalance in a trial field trajectory (#485 and !472)
 * Add `hInterpolationDegree` to namelist NAMBEN to control interpolation of ensembles (#503 and !475)
 * Update observation heights for Doppler velocity observation sqlite files (#482 and !467)
 * midas_build detects circular dependency error (#498 and !469)
 * make install works on subsets of all programs (#497 and !468)
 * Add ability to include FSO in diagnostic sqlite files. Should no longer be in burp files. (#487 and !463)
 * Add ability to include soil variables with LETKF (#480 and !464)
 * Support for SQLite observations file for Airs and Iasi (#273 and !445)
 * Remove reading subset of the verical levels from trials (#486 and !458)
 * Groundwork to implement outer-loop for computing analysis increment and results
   of `var` program affected when humidity is one of the analysis variables (#474 and !452)
 * Add ability to output on physics grid for LAM (#464 and !451)
 * Add footprint operator for TOVS (#237 and !417)
 * Add allsky background check and assimilation for ATMS (#449 and !429)
 * Add ability to use LETKF for 3D ocean fields (#463 and !439)
 * Add ability to read 3D ocean fields (#392 and !437)
 * Add ability to read variable `AL` (#438 and !435)
 * Add ability to generate the continuous ice concentration field LG (#456 and !431)
 * Added the capability to calculate OMP from radar Doppler velocity (#177 and !416)
 * Include SSMIS backgroundcheck: first step with satqc program (#448 and !426)
 * New compilation solution based on GNU make (#255, #443 and !317)

### Changed

 * Moved subroutines from `obsImpact` program to a new `fsoi_mod` module (#648 and !605)
 * Moved interpolation out of `gridstatevector_mod` into a new module: `interpolation_mod` (#629 and !600)
  * a new namelist `NAMINT`: variable `vInterpCopyLowestLevel` moved from `NAMSTATE`
 * Ensure only first thread calls the tmg_start/stop routines (#636 and !591)
 * split `gridstatevector_mod`: high-level I/O routines moved in `gridstatevectorFileIO_mod` (#599 and !590)
   * new namelist `NAMSTIO`: variable `interpToPhysicsGrid` moved from `NAMSTATE`
 * Allow combined use of GPSRO refractivity and bending profiles when `LEVELGPSRO=3` (#569 and !587)
 * Major overhaul of tmg timing blocks throughout the code (#622 and !583)
 * `oop_HheightCoordObs` replaces `oop_Hzp` to compute simulated geometric-height based observations and similar for adjoint (#593 and !571)
 * Adapted `midas_build` for single architecture U2 (#578 and !562)
 * Applying humidity limits within outer-loop consistent with no outer-loop; write total increment with outer-loop to `rebm_*`; avoid dealloc interpInfo_nl with outer-loop (#585 and !549)
 * Promote `midas_build` in the README as the main compilation tool (#522 and !548)
 * Renamed `findDependentAbs.py` to `analyzeDep.py` and allow direct and reverse dependency analysis (#586 and !547)
 * Change to using `midas_build` in the CI (#447 and !546)
 * Change the command-line option to obtain the French documentation for `midas.splitobs.Abs` (#577 and !541)
   * The French documentation is printed when using `-aide` or `--aide`.
 * Compute non-linear Jo like linearized Jo, including varQC; optionally compute final non-linear Jo after minimization (#572 and !537)
 * Remove reference to any table name when splitting in round-robin mode using `midas.splitobs.Abs` (#573 and !538)
    * The option `-primarykey` has been renamed `-split-on-key`.  This option was added in #570.
 * Generalize the input table names and primary key for program `midas.splitobs.Abs` (#570 and !536)
 * Add MPI support over lat-bands for implicit diffusion solver (#436 and !533)
   * Minor impact on results (only when using implicit diffusion solver)
 * Support to read updated ObsDB SQLite observation tables and columns by use new ascii dictionary ObsDB - ObsSpaceData file (#528 and !524)
 * WGS (World Geodetic System) functions moved to EarthConstants module. Other Earth constants simplified, renamed (#524 and (!522).
 * Keep `ID_DATA` when the `dia*` files are grouped with `midas.reunir_obs_mpi` (#552 and !521)
   * With `dumpToSqliteAfterThinning=.true.` in `NAMBIASSAT`, the output files have the prefix `bcr` and are grouped together in `midas.reunir_obs_mpi`.
 * Improve the documentation on how to start a branch associated to an
   issue from the release branch (#553 and !523)
 * midas_build provide more details on the compilation process (#549 and !520)
 * Renamed module `tt2phi_mod` to `calcHeightAndPressure_mod` and regrouped pressure calculation subroutines (#523 and !504)
 * Consistent application of bias corrections for all observation families (add the correction in OBS_BCOR) (#391 and !506)
 * Clarified code regarding obs and column surface height; new naming convention for columnData variables (#519 and !494)
 * Modifs to accept Doppler Sqlite v1.0.0 for Doppler velocity (#515 and !492)
 * Move `analysisGrid_mod` setup from main programs to lower level and remove `agd_getHco` (#496 and !482)
 * Module `bmatrixchem_mod` is now independent from the meteorological Bnmc (bgcov) file (#505 and !477)
 * Store header and body table primary keys in 64-bit integer arrays (#476 and !450)
 * SST observations now stored in the files separated by instrument name (#467 and !442)
 * Change to some environment variable naming convention: start with `MIDAS_`
   (#255, #443 and !317)
   * Retrocompatibility maintained until next release

### Fixed

 * S2C consistency check v2 (#650 and !603)
 * SST-analysis related bugs (#635 and !595)
 * Fix bug of inconsistent ID_REPORT column in the MIDAS_HEADER_OUTPUT ObsDB table (#637 and !592)
 * Fix use of `sqlExtraHeader` for filtering the reading of SQLite obs (#630 and !588)
 * Fix wind vector rotation to avoid abort when grid point is at the equator (#567 and !564)
 * Fix bug causing zero radiance bias correction when all coefficients missing (#562 and !555)
 * Fix for correctly handling situation where sensor is missing in NAMTOVSINST (#592 and !553)
 * Augment width write format for Jo contributions (#591 and !552)
 * Fix some infrequent listing `mv` error in `midas_build` after an interrupted build (#590)
 * Fix non monotonic pressure profiles in slantpath mode for radiance observations (#564 and !543)
   * Minor impact on results
 * Fix the interpolation of surface pressure in slantpath mode (#525 and !535)
   * Minor impact for radiances and GPS-RO
 * Fix bug in BURP update of high precision radiosonde temperature and dew-point depression observations (#554 and !529)
   * Minor impact on results
 * Fix sqlite read time back to what they were before #536 (#555 and !530)
 * Fix bug where scat wind observations would be ignored if read in the wrong order (#536 and !515)
 * Fix bug in BURP update of high resolution radiosondes (#529 and !512)
 * Fix near-surface extrapolation in GPSRO ObsOperator for bending, caused large erroneous values and an abort (#520 and !510)
 * Fix undefined reference error catching in `midas_build` (#537 and !509)
 * Fix the compilation bug when building from a empty `compiledir`, one without an existing `midas_abs` dir (#534 and !508)
 * Removed non ascii-127 characters from compilation message boxes (#507 and !495)
 * Using new env. variable for `install_suite.sh` + retrocompatibility (#484 and !456)
 * Fix the recursive dependency computation (#483 and !455)
 * Fix the `make --touch` bug (no more spurious empty file created in `src`)
   (#444 and !440)
 * Fix make-based compilation environment passing, doc and other minor issues
   (#457 and !436)
 * Fix calculation of normalization coefficients for explicit diffusion operator with MPI (#426 and !404)
 * Fix bug in call to local subroutine `diagHBHt` in program `diagHBHt` (#441 and !421)
 * Modifications to prevent abort in IR background check mode when extra data is present in the input file (#454 and !425)
 * Fix shell instablity in `src/programs/commons/compile_setup.sh` (#453 and !317)

### Removed

 * removes of `compile_*.sh`, associated files and old env. variable retrocompatibility (#612 and !569)

## [3.7.3]

### Fixed

 * Avoid writing any block from the resume record in the routine `brpr_addElementsToBurp` (#868 and !770)
 * Fix some potential out of bounds array access in midas-obsSelection and midas-genCoeff programs (#701 and !647)

## [3.7.2]

### Added

 * Add allsky cases for sql diagnostic files (#500 and !471)
 * Add ability to include FSO in diagnostic sqlite files (#487 and !463)
    * should no longer be in burp files

## [3.7.1]

### Added

 * Activate the CI on HPCR-U2 (#596 and !582)

### Changed

 * Remove `pbsdsh :` (#628 and !584)

## [3.7.0]

### Added

 * Migrate the whole to `rhel-8-icelake-64` (#559 and !554)
   * As expected, this change has minor impact on results
 * Add support for platform `rhel-8-icelake-64` in `ssm/build_packages` (#606 and !560)
 * Use a topology-independent mpi-reduce operator in `biasCorrectionSat_mod` (#604 and !559)
 * Implement the SSM packaging using shell scripts (#561 and !532)
 * Improve the documentation on how to start a branch associated to an
   issue from the release branch (#553 and !523)

### Changed

 * updated compiler SSM package (#624 and !580)
 * Several improvements (#614 and #618 and !574):
   * convert all scripts to Python 3
   * upgrade to `maestro/1.8.2`
   * add `export POSTINSTALL_PACKAGE_VERSION=${version}` in the SSM publishing scripts

### Fixed

 * Use the environment variable `${PBSTMPFSDIR}` to get the path to the RAMDisk on each node (#598 and !575)
   * The user must use at least this environment profile:  `/fs/ssm/eccc/mrd/ordenv/profile/1.16.0`
 * The script 'tools/midas_scripts/midas.mpirun' was considering both
   `ubuntu-18.04-skylake-64` and `rhel-8-icelake-64` at the same time (#610 and !565)

### Removed

 * Remove further dependencies to `ksh` (#611 and !566)
 * Remove the task `download` from the maestro module `UnitTest` (#595 and !558)
 * Remove any reference to release branch `v_3.4` in the documentation
   (#553 and !523)

## [3.6.8]

### Added

 * Add ability to randomly create subensembles in LETKF with cross validation (#532 and !505)

## [3.6.7]

### Added

 * Namelist variables have been added for blocks `NAMLETKF` and
   `namEnsPostProcModule` to control the etikets in each of the output
   files of the programs `midas-letkf` and `midas-ensPostProcess` (#516 and !490)

### Changed

 * Avoid copying the `.ssm` files under `/fs/ssm/eccc/mrd/rpn/anl/midas` to save disk space (#512 and !483)

## [3.6.6]

### Added

 * The MIDAS scripts can now use the `TMPFSDIR` variable in the
   `prod_persistent` queues (#499 and !473)

### Fixed

 * Bug fix to handle properly CriS observations background check when
   band 1 (LW) is missing. (#502 and !474)

## [3.6.5]

### Fixed

 * Small changes in increment_mod and gridstatevector_mod to fix an abort problem in the var program for UMOS (2D mode). (#495 and !465)
 * Using `eccc/cmd/cmda/libs/19.6.0-2` (#477 and !461)
   * This is fixing an allocation problem in the `burp_module` library.
   * Adapt the [`tools/splitobs/unittest`](tools/splitobs/unittest) for
     this library (#489 and !462)

## [3.6.4]

### Added

 * `tools/midas_scripts/midas.mpi` (#481 and !453)
  * A new environment variable is added to control the number of
    splitting process launched in parallel in `midas.mpi` (see
    [`README.md`](tools/midas_scripts/README.md) for more details):
     * `MIDAS_CONCURRENT_SPLITOBS`

### Fixed

 * Fix tvs_isNameGeostationary method. New namelist NAMGEOBUFR for tvs_isNameGeostationary (#471 and !447).
 * Fix allocation of statevectors for `obsImpact` (#472 and !446)

## [3.6.3]

### Fixed

 * Fix bug affecting background check of GZ observations (#468 and !443)
 * Fix bug deallocating previously unallocated variables in biascorrectionSat_mod.f90 (#465 and !438)

## [3.6.2]

### Fixed

 * Fix near-surface extrapolation in GPSRO ObsOperator, caused large erroneous values and an abort (#460 and !433).
   * The change in !433 can infrequently cause differences in resulting analyses
 * Remove many MIDAS function calls from write statements to avoid recursive I/O (#459 and !427)

## [3.6.1]

### Fixed

 * Modifications to prevent abort in IR background check mode when extra data is present in the input file (#454 and !425)

## [3.6.0]

### Highlights

 * RTTOV now operates directly on the model levels instead of pressure levels
 * Background check now in `midas-obsSelection` for all obs types except SSMIS
   * Includes bias correction, QC and thinning
 * Added all-sky approach for AMSU-A radiances over ocean
 * Added slant-path interpolation for GPS-RO obs
 * Added program `midas-ensPostProcess` for all processing of ensembles
   (replaces `midas-ensManip`)
 * For sea-ice and ocean: can read background state on "Y" grid and explicit
   diffusion solver now MPI compatible
 * Several MIDAS-related scripts and tools were migrated into the git repository
 * Numerous other modifications, bug fixes and efficiency improvements in
   preparation for the IC3 operational delivery

### Added

 * Add ability to copy lowest level during vertical interpolation (#429 and !407)
   * New namelist variable `vInterpCopyLowestLevel` activates it (default is false)
 * Added quality control for CSR data to `obsSelection` (#409 and !406)
 * Add ability to write interpolated Trial ensemble with `ensPostProcess` (#425 and !405)
 * Add robustness to `tools/midas_scripts/midas.mpi` to catch cases
   where the MPI does not start but `r.run_in_parallel` does not
   return any error (#428 and !402)
 * `tools/midas_scripts/midas.interpEnsTrials.ksh` (#423 and !400)
   * Two new environment variables are added to control which
     variables are interpolated in `midas.interpEnsTrials.ksh` (see
     [`README.md`](tools/midas_scripts/README.md) for more details):
     * `MIDAS_INTERPENSTRIALS_VARS_MOMENTUM`
     * `MIDAS_INTERPENSTRIALS_VARS_THERMO`
 * Added allsky obs filenames for amsua: `to_amsua_allsky` (#414 and !393)
   * Also added printing of MIDAS revision number for all programs
 * Added quality control for AMSUB data to `obsSelection` (#398 and !386)
 * Added control on minimum HU value for ensemble B matrix (#399 and !379)
   * Note: The namelist variable `huMinValue` must now appear in NAMBEN,
     otherwise the program will abort.
 * Exclude cloudy observations from bias correction in all-sky using bit=23 (#397 and !376)
 * Inflating observation error at analysis for all-sky assimilation (#372 and !376)
   * Adding new elements to BURP file using NAMADDTOBURP namelist block.
   * Adding extra AMSUA quality control test for all-sky in mwbg_bgCheckMW.
   * FLAG bit=23 is turned on for cloudy observations in all-sky mode.
   * Running non-linear RTTOV second time to compute clear-sky radiances in all-sky mode.
   * CLW is computed even if channel 15 is not available for AMSUA.
   * Model cloud is scaled by 0.5 before using in obs operator in all-sky mode.
   * obsSelection/BgckAmsua unitTest runs in all-sky mode.
 * Added ability to use slant path for GPS-RO observations (#380 and !374)
 * Added quality control for AMSUA and ATMS to `obsSelection` (#335 and !320)
 * Added interpolation from a `Y` grid for the background fields (#385 and !367)
 * When `midas.splitobs` is splitting an SQLite observation file into
   equal parts, we not only process the tables `header` and `data` but
   all the tables containing `id_obs` as a key and we split them in
   the same way as `header` and `data` (#376 and !371).
* The scripts `midas.*` in the directory `tools/midas_scripts` have
   been taught to process the files `obsfiles_${fam}.beforeThinning`
   produced by the program `midas-obsSelection` which are equivalent
   to the `evalalt` files (#375 and !370).
 * Added NAMTOV namelist variables (#386 and !365)
   * doAzimuthCorrection(:) and userDefinedDoAzimuthCorrection to control correction of Satellite Azimuth Angle
   * isAzimuthValid(:) and userDefinedIsAzimuthValid to specify if the azimuth in observation files is valid
 * Added temporal thinning algorithm for surface observations (#381 and !369)
 * Added namelist variable to include year in random seed in `ensPostProcess_mod` (#389 and !368)
 * Added ability to perform background check for SAR winds (wind speed retrieval) (#299 and !364)
 * Added thinning algorithm for radiosondes for use in `obsSelection` program (#373 and !361)
 * Added `crisCloudFractionThreshold` to namelist section `NAMBGCKIR` (#327 and !360)
 * Added thinning for most obs types in `obsSelection` program (#367 and !357)
 * Added thinning algorithms for most obs types (#357 and !355)
 * Incorporated in `tools/splitobs` the program `midas.splitobs` (#362 and !352)
   * extensive tests can be run with `tools/splitobs/unittest` (see [`README`](tools/splitobs/README.md) for more details)
   * those tests will be run automatically by the CI system only when a tag is pushed
 * Added the arguments `-analysis`, `-forecast_a` and `-forecast_b` to `tools/midas_scripts/midas.launch` (#369 and !351)
   * The program `midas-obsImpact` needs them.
 * Incorporated in `tools/midas_scripts` all the helper scripts that was before in `oavar_scripts` (#364 and !349)
   * renamed them from `oavar.*` to `midas.*`
   * renamed `midas.var_mpi` to `midas.mpi` to remove any reference to the VAR program
   * renamed the environment variables from `OAVAR_` to `MIDAS_*`
   * renamed the arguments in the script starting with `oavar_` to `midas_*`
   * modified the SSM publication process to take the scripts directly in the MIDAS code base
 * Added two tools that were maintained separately before: (#363 and !346)
   * `midas.monitor` which monitors a file to react to its content and
   * `midas.findTrials` which finds the trial name extensions in an assimilation window.

### Changed

 * Make case-insentive some `grep` commands which dig into namelists in `tools/midas_scripts/midas.*` scripts
 * Changed the BUFR table element number for the bias corrections applied to GB-GPS ZTD data from `015033` to `015234` (#388 and !413)
 * Use `craype-hugepages16M` in system tests and in `tools/midas_scripts/midas.mpirun` (#433 and !410)
 * Use `cmdn/utils` and `pxs2pxt` SSM domains compiled with `rpn/libs/19.6.0` (#430 and !412)
 * Remove unnecessary setups of 3D heights for slant path (#419 and !398)
   * Also add `numObsBatches` in namelist `NAMINN` to balance memory vs. mpi costs
 * Reduce usage of ramdisk in `letkf` program (#417 and !396)
 * Reduce usage of ramdisk in `ensPostProcess` program (#418 and !397)
 * Increase of `nMaxGst` in  `globalspectraltransform_mod` module from 10 to 20 (#421 and !399)
 * Changed default value for `NAMTOV` section namelist parameter `regLimitExtrap` from `.false.` to `.true.` (#415 and !394)
 * Using `rpn/libs/19.6.0` to compile which does not change the results (#382 and !378)
    * One must use the login profile `1.11.0` (`/fs/ssm/eccc/mrd/ordenv/profile/1.11.0`)
    * On XC50, we compile using Intel compile `19.0.5` and `module load craype-hugepages16M`.
    * On PPP, we compile using `eccc/mrd/rpn/code-tools/1.5.0`.
 * Use the compiler options `-warn all -warn errors` to remove unused variables (#401 and !383)
   * Get rid of the namelist variable `rejectTdZeroC` from `thin_raobs` namelist since it was not used.
   * Added `-fp-speculation=safe -init=snan,arrays` for debug mode
 * Copy the slant profile shape of GPSRO obs from input to output burp files. (#395 and !377)
 * Make diffusion operator B matrix mpi compatible (#355 and !354)
 * Reduce memory requirements for bgck and other programs (in s2c_nl) (#371 and !353)
   * also speed up burp update by using kdtree
 * Move background procedure from `var` to `obsSelection` program (#359 and !347)
 * Improve documentation about SSM publishing for a single user (#363 and !346)
 * RTTOV radiative transfer performed directly on model levels - NOTE: results affected and not backward compatible (#253 and !323)

### Fixed

 * Fix uninitialized `statevector` object in `gsv_readTrials` and activation of
   horizontal padding for limited-area ensembles (#451 and !423)
 * Fixed bug in hypespectral infrared background check related to missing IASI shortwave channels (#446 and !422)
 * Fixed bug in `obsTimeInterp_mod` for reject of obs beyond time window (#442 and !420)
 * Fixed problem with MW thinning when one mpi task has no obs (#440 and !419)
 * Fix reading of special ATMS QC flags needed for background check (#439 and !418)
 * Fix reading of special ATMS QC flags needed for background check (#439 and !418)
 * Fixed `thn_hyperByLatLonBoxes` when no obs on mpi task for a platform (#437 and !415)
 * Fixed `stateToColumn_mod` when no obs on mpi task and slant path (#435 and !414)
 * Fixed the calculation of control member increment (#434 and !411)
 * Fixed calls to routines in `getGridPosition_mod` that are not thread safe (#433 and !410)
 * Fixed two simple bugs that caused aborts during testing (#432 and !409, #431 and !408)
 * An empty `MIDAS_INTERPENSTRIALS_VARS_THERMO` was giving wrong
   arguments to `d.pxs2pxt` (#427 and !403)
 * LETKF program was not correctly assimilating radiances (#424 and !401)
 * Allow `midas.splitobs.Abs` to manage splitting in more than 800 MPI tiles (#417 and !396)
 * Using correct cloud profile and surface type in RTTOV for AMSUA all-sky assimilation (#413 and !392)
 * Clean observation files at the end of program, after all updating finished, in `obsf_cleanObsFiles` (#416 and !395)
 * Increased `tvs_maxNumberOfSensors` and added check on the number of sensors in `stats_tovs` file (#404 and !390)
 * Fix the publishing of the program `midas.monitor.Abs` in SSM domain (#410 and !388)
 * Fixed a bug in ozone climatology interpolation affecting all infrared radiances (#394 and !375)
 * Fixed a bug in `tools/midas_scripts/midas.mpi` (#393 and !373):
   * When an observation file contained less records than the number of MPI tiles, that script was aborting.
 * Fixed bugs in thinning for radiosondes, hyperIR, CSR and aladin observations - changes results (#390 and !366)
 * Fixed bug in `burpClean` that was causing errors for integer valued elements in the data blocks (#373 and !361)
 * Fixed channel indexing bug in hyperspectral IR background check (#379 and !359)
 * Fixed midas.reunir_obs_mpi so as to preserve the content of RESUME and RDB4_SCHEMA tables (#374 and !356)
 * Fixed `ramdisk_mod.copyFile` when file size is bigger than maximum integer (#366 and !350)
 * Fixed bugs introduced during !323 preventing compilation and execution of system tests in debug mode (#365 and !348)

### Removed

 * Removed namelist variables from `NAMBGCK` (#411 and !391).  The variables removed are:
   * `maxNumSat`
   * `maxNumTest`
   * `maxNumChan`
   * `channelOffset`
 * Remove program `bgckMW` since the same functionality now in `obsSelection` (#335 and !320)
 * Remove the programs `write_subdomains` and `reunir_obs` from SSM domain publication (#360, #361 and !345)
 * Compile using only one precision and remove the publication of the MIDAS library (#358 and !344)
   * remove the program `midas-obsIO`
   * convert the program `midas-prepcma` to `CODEPRECISION_OBS_REAL_DOUBLE`
      * this affects the results of the `midas-prepcma`system test
   * remove the automatic generation of the MIDAS library when building the MIDAS SSM domain
   * remove the script `midas.compile.sh` from the SSM domain
      * this script was designed to help users of the MIDAS librairies to compile and link but it has never been used
   * remove the description of the library in the automatic documentation

## [3.5.2]

### Added

 * Add ability to bias correct AI and GP observations in Midas (#305 and !335)
 * Introduction of vertical correlation ansatz functions, with coefficients (one set per satid) in GPSRO namelist (#296 and !332)
 * New namelist variable HTPMAXER in NAMGPSRO namelist section (#343 and !328)
 * Add ability to assimilate ASCAT data (backscatter anisotropy and open water retrievals) for sea ice concentration analysis (#332 and !326)
 * Add ability to generate random perturbations with `LQ` humidity variable in `randomPert` program (#313 and !325 )
 * Add handling of variables needed for land surface analysis, so far only for `ensManip` (#206 and !324)

### Changed

 * Using `oavar_scripts` to version `2.2.7` which includes the following changes since version `2.2.6`:
   * `oavar.launch`:
      - On rend facultatif l'etape `reunir_obs` si on utilise
       `oavar.launch ... -oavar_reunir_obs no`
   * La variable `OAVAR_OBS_MPI_ORDERING` est mise a `regular` par
     d�faut
      - Cela est coh�rent avec le code de MIDAS depuis la version
       `v_3.5.0`.
   * Adaptation des scripts pour pouvoir tourner `midas-genCoeff`
   * `oavar.mpi_barrier`:
      - Le script est beaucoup moins verbose qu'auparavant.  On peut
       utiliser la variable d'environnement
       `OAVAR_MPI_BARRIER_VERBOSE=yes` pour r�activer le `set -x` dans ce
       script.
   * `oavar.launch` et `oavar.var_mpi`:
      - Ajout du mode `distribute` pour `-splitobs_mode` pour distribuer
      les fichiers sur chacune des tuiles MPI plut�t que d'utiliser le
      programme `splitobs.Abs` pour ce faire
   * `oavar.check_ensemble`:
      - Adaptation de la manipulation du namelist pour transformer un
        EnVar en 3D-Var pour les versions apr�s `v_3.4.2`
 * Changed IR quality control and background check to add protection against missing values for angles (#349 and !341)
  * Move RTPP ensemble inflation and it's namelist variable from `letkf` to `ensPostProcess` (#352 and !339)
  * Efficiency improvements (mostly for global EnVar) (#235 and !337):
    * Allow single precision in parts of the code, controlled by environment variables
    * Compute height and pressure increments on the column instead of the grid, controlled by namelist variable
  * Improvement of the filtering functionality of module biascorrection_mod.f90 (#341 and !330)
  * Program `ensPostProcess` can now be used to just do recentering or computing trial mean and spread (#334 and !327)
    * **Note:** changes must be made to namelist block names for the `ensPostProcess` and `letkf` programs!

### Fixed

 * Fix bug in the rejection filter of GPSRO data such that bending angle with missing azimuth is now correctly rejected (#353 and !343)
 * Fix bug in the way radiosonde weights are read and interpolated in genCoeff (#354 and !342)
 * Fix minor bug in `midas-letkf` when no obs near analysis grid point (#352 and !339)

### Removed

 * Remove the programs `addIncrement` and `seaIce` because they are no longer needed (#345 and !334)

## [3.5.1]

### Added

 * Add ability to output unperturbed subspace ensemble (#338 and !322)
 * Add program ensPostProcess for recentering and inflating letkf analysis ensemble (#329 and !314)
 * Add ability to recenter LETKF analysis ensemble on a supplied EnVar analysis (#328 and !313)
 * Addition of the OmP error std dev OBS_OMPE element and its possible use during background check (#246 and !311)
 * Add vertically varying horizontal localization length scale for LETKF (#322 and !305)
 * Add option `fullyUseExtremeTimeBins` (default is `.false.`) to namelist section NAMTIME (#323 and !304)
 * Add ability to "clean" a burp file by removing observations flagged for thinning (#319 and !302)
 * The variable names O3L, CH4L and N2OL included in GEM as of v5.1.a9 are now recognized (#321 and !300)
 * Add check on mpi imbalance of `gridStateVector` object, abort if too imbalanced or allow imbalance with
   `abortOnMpiImbalance` namelist variable in `namstate` (#312 and !298)

### Changed

 * Using `oavar_scripts` to version `2.2.6` which includes the following changes since version `2.2.4`:
       * On a generalise les scripts pour tourner les programmes du LETKF.
         * Ces changements sont compatibles arriere.
       * `oavar.mpirun`: set `TBB_MALLOC_USE_HUGE_PAGES=1` on `sles-15-*`
       * `oavar.var_mpi`: On corrige le mode `fasttmp=no` pour �viter que les
         fichiers complets se retrouvent dans le meme r�pertoire que les
         fichiers splitt�s.
       * `oavar.launch`: Ajout d'une cle `-analinc_mask`
 * Update to `rpn/utils/19.5.1` and `cmda/utils/19.5-3` (#339 and !321)
 * Unify the `bgckMW` program for AMSUA and ATMS QC (#308 and !315)
 * Improve memory usage in `stateToColumn_mod` (#306 and !310)
 * The `midas-prepcma` program is now mpi (#325 and !309)
 * Diag sqlite files now produce unique id_obs, id_data values across mpi tasks (#318 and !303)
 * For consistency with EnKF: (#300 and !293)
   * allow vertical interpolation of HU instead of log(HU) for radiance computation
   * optionally change raobs topo filter
   * read AMV obs error from obsfile
   * apply humidity adjustment before random pert

### Fixed

 * Bug fix to avoid overflow in the computation of secant of sat zenith angle when variable is missing in the obs file (#337 and !318)
 * Fix bugs for the `genCoeff` program and application of bias correction in `var` and `oMinusF` (#330 and !316)
 * Fix global mode for `calcStats` program, which was not working, and make it mpi (#307 and !308)
 * Bug fix for the `genCoeff` program: radiosonde weighting was not working properly (#323 and !304)
 * Fix recently introduced bug in adjoint of HU vertical interp for radiance computation (#314 and !299)

## [3.5.0]

### Highlights

 * Satellite radiance bias correction: apply bias correction and estimate bias correction coefficients
 * Slant-path interpolation operator for use with radiance observations
 * Implementation of LETKF, both standard approach and original approach with cross-validation: `midas-letkf`
 * New observations can be assimilated: MWHS2 radiances, radar-derived precipitation, SAR wind speed
 * Ability to use model ozone, instead of climatology, for RTTOV
 * 2D analyses now possible: near surface atmosphere, sea-ice and SST

### Added

 * Add ability to apply radiance bias correction and estimate bias correction coefficients in the MIDAS framework (#210 and !279)
 * Add missing functionality to `midas-prepcma` program (#260 and !289)
 * Add stochastic LETKF with cross validation algorithm (#276 and !282)
 * An SSM domain is created if a tag is pushed (#292 and !281)
 * Add ability to assimilate of SAR wind speed (#218 and !272)
 * Add ability to assimilate MWHS2 data (#287 and !274)
 * Add ability to read and use 2D-fields of correlation lenth scale and background STD for diffusion B matrix (#274 and !270)
 * Add lake operator (so far only for CIS lake ice obs) for horizontal interpolation from the grid to the observation location (#271 and !256)
 * Add ability to assimilate (log-transformed) precipitation in EnVar and LETKF (#267 and !252)
 * Add ability to use ozone profiles from trial field instead of climatology. Controlled by namelist variable `useO3Climatology`. (#195 and !246)
 * Add ability to use multiple instances of `bMatrixEnsemble_mod` are now possible which enables e.g. scale-dependent localization with spectral localization (SDLwSL) (#198 and !242)
 * Add many new features to the `midas-letkf` program, including a new cross-validation algorithm (#249 and #262, !241)
   * Also includes Yin-Yang grid compatibility and additional procedures for quality control, data selection and modification of obs error to facilitate comparison with the current EnKF
 * Add new variables to varnamelist_mod useful for `midas-ensManip` to compute mean and stddev (HR,TD,PN,PR,I2,I3,I4,I5,I6,I8,DN,FB,FI) (#236 and !240)
 * Implementation of the slant-path radiative transfer for the radiance observations, on background and analysis increment states (#243 and !238).
   * Two new namelists are added: `nams2c` activates the slant-path calculation for background and/or analysis increment states, `namSlantPath` defines the parameters for iterations to resolve the slant line-of-sight.
 * Add first implementation of the Local Ensemble Transform Kalman Filter in MIDAS (#245 and !233)
 * Add footprint operator (so far only for sea ice obs) for horizontal interpolation from the grid to the observation location (#197 and !222)
 * The environment variable `MIDAS_MAKE_LINKS_MACHINE_LIST` can be
   used to control the hosts on which links will be created by
   `install_suite.sh` in the maestro test suite.  By default, only the
   links on which the suite will run are created. (#231 and !216)
 * The logical namelist variable `ltopofilt` has been removed. Note: you probably **must update your namelist** (#225 and !211)
   * The new namelist variable is called `list_topoFilt`. This string array variable allow to activate the topographic rejection criteria for selected observation families. See the namelist in the unit tests from examples.
 * Add ability to define a local domain and control inclusion of each variable for energy norm (#207 and !204)
 * Add the program `midas-prepcma` to reproduce the similar program in the EnKF codebase (#189 and !198)
 * 3DVar analysis of SST data (family 'TM') can now be computed without MPI (#203 and !195)
 * The scripts to build the MIDAS SSM domain are now in the MIDAS
   depot (#187 and !186).  See the [README](README.md) for more information.
 * A column `OBS_CRPS` has been added to `obsSpaceData` (#185 and !188).
 * `bMatrixEnsemble_mod` can now read an ensemble of perturbations like lagged forecast differences (#193 and !190)
 * Variance smoothing is now possible in `bMatrixEnsemble_mod` (#193 and !190)
 * ScaleFactor added to `midas-ensManip` for vertically scaling ensemble perturbations when recentering (#186 and !179)
 * Minor changes to extend capability of generating OmP (and OmA) diagnostics via the CH obs family (#184 and !177)
 * Visibility and wind gust near the surface can now be assimilated (#173 and !176)
 * A sea ice concentration analysis can now be done with CIS daily ice charts (other obs types to come) (#163 and !175)
 * A horizontal land/sea mask can now be included in the analysisgrid file (#163 and !175)
 * The program, `midas_obsSelection`, was created (so far only for aladin HLOS obs), comprising O-P computations, background check, and thinning (#113 and !174)
 * Enable `vcode=5005` for ensemble B matrix (#188 and !173)
 * The aladin HLOS wind observations can now be adjusted to compensate for the observations having been calculated at another meteorolgical facility (#139 and !172)
   * A new namelist, `NAMALADIN_OBS`, is required when there are height-level observations (i.e. aladin) data to be treated.
 * Able to write contents of `obsSpaceData` to simplified sqlite files (useful when using another input file format and sqlite wanted for diagnostics) (#167 and !166)
 * Add observation operator and background check for aladin (HLOS winds) (#114 and !163)
 * Level-dependant steering flow scalefactor capability for advection (#168 and !146)
 * Add checks on humidity limits in `midas-ensManip` (#164 and !143)
 * New script to automatically generate module dependencies: `make_src_files.sh` (#149 and !136)
 * Removal of constraints on spectral truncation and number of levels relative to the MPI topology (#135 and !135)
 * New functionality: now able to read various types of sea ice data (family =*GL*) (#127 and !131)

### Changed

 * Update the expected execution timings for the ones on HPCR-U1 (#298 and !291)
   * On XC50, we use `TBB_MALLOC_USE_HUGE_PAGES=1` to save 7% in execution freely.w
   * Some users are notified when a timing outlier is found.
 * The GitLab runner which runs the continuous integration process is now executed under user `sanl888` (#288 and !277)
 * Also using `eccc/mrd/rpn/anl/rttov/12v1.4` which have been compiled
    with `code-tools/01.3` (#275 and !257)
 * The automated (CI) system tests now runs on both available platforms: HPCR-U0 and HPCR-U1 (#270 and !250)
 * The observation variable transforms was generalized and modernized (#247 and !239).
    * Previously only wind (speed,direction) -> (u,v) was supported. Now users can add (relatively) easily any type of variable transform. For now, only visibility -> log(visibility) was added.
    * An observation transform is activated when an assimilated observation is not found in the observations read from burp or sqlite files.
    * On outputs, the o-p and/or o-a of the transformed variables are converted and added to the original/source variable. In the output burp files, only the source variable appears because it was found too difficult to modify `brpr_updateBurp`. However, both source and transformed variable info are written to the sqlite files.
 * The height/pressure are computed on the grid, before horizontal interpolation to observation locations, to prepare for using slanted columns and footprint operators. (#124 and !220)
    * The height/pressure are part of statevector/columndata main data storage arrays (gd_r4/gd_r8/all) and are calculated for the trial fields and the increments.
    * Allocation of height/pressure is set to true, by default, and it is done if the necessary variables for their calculation are available in the statevector/columndata.
    * Z_M/Z_T and P_M/P_T are the height and pressure on grid on the TH and MM levels in `varNameList_mod`.
    * dPdPsfc is no longer used in any observation operators since the increment of pressure is calculated on the grid and is interpolated to the observation location.
    * Change namelist variable `addGZsfcOffset` to `addHeightSfcOffset`.
    * Variable/function/subroutine names that include `gz` are changed to `height` to reflect the fact that geometric altitude/height is now the primary variable instead of geopotential.
    * Memory requirements are higher for some programs and configurations (but not gdps and rdps configurations).
    * The execution time is also increased for some (e.g. gdps takes ~100 seconds longer, but this can be reduced by increasing number of nodes to 30 or 36).
 * Minor change in `tt2phi_mod` (slightly affects results): now setting near-sfc temperature and momentum altitude levels to their known height offset (#180 and !212).
 * The namelist variable `scaleFactor` in `NAMBHI` must now be specified in all 3DVar configurations because default value was changed from 1.0 to 0.0. (#224 and !209)
 * CalcStats in LAM mode was made MPI compatible (#158 and !202)
 * Replacing the old numerical recipe for generating gaussian random values by a much more efficient method (#82 and !192)
   [`random_tools`](https://gitlab.com/mfvalin/random_tools).
    * This is changing the results only for the program `midas-randomPert`.
 * Changes to the height (GZ) calculation within MIDAS so that GPS-RO and GPS-gb now use same heights as other obs types (#141 and !191)
    * The variable was also changed from geopotential to altitude
    * New namelist variable to allow using static GPS-RO observation error variance
    * Small change to H(x) results due to these modifications for GPS-RO, GPS-gb, GZ and possibly sfc obs
 * When compiling with `COMPILE_MIDAS_ADD_DEBUG_OPTIONS=yes`, the options `-debug -check all -O 0` are added to the compile command (#182 and !187)
 * The body of the program `midas-oMinusF` was extracted into a new module, `ominusf_mod` (#113 and !174)
 * **Major change:** New approach for horizontal/temporal interpolation of background state and increment to observation locations/times (#80 and !147)
    * Changes to how the background state is read; now relies on `gridstatevector_mod`
    * File copy to ramdisk for all files can be done by fortran code (simplifies scripts)
    * Linear time interpolation can be applied to the background state when computing the innovations (controlled by namelist variable, default is nearest neighbour)
    * Small change to results for most applications and some increases in time and memory requirements
 * Use constituent BUFR elements from official tableburp file released 30 Sept 2018 (#150 and !137)
 * The input file trlp is no longer necessary in varbc mode (Slight unsignificant change in the results of varbc) (#145 and !129)

### Fixed

 * Add missing O-P background check for surface (2m) dewpoint depression ES (#294 and !288)
 * Fix bug triggered by GB-GPS reports with missing ZTD in background check of conventional observations (#295 and !287)
 * Correction to the surface humidity (BUFR element 13214) writen in BURP files info block during hyperspectral IR background check. Due to the error introduced in !111 exp(HU) was written instead of HU. (#257 and !247)
 * Fixed bugs, compilation procedure and system tests to allow compatibility on new machines (ppp3/4, banting/daley) - note, only the latest version of the reference results are available on the new machines (#258 and !243)
 * Correction of the conversion factor used to compute air mass predictors in `biascorrection_mod`. Problem introduced in !191. (#219 and !219)
 * Fixed some potential bugs detected while compiling with `-check all` (#182 and !187)
 * Improved efficiency of ensemble amplitude memory access and writing of `rehm` and `anlm` files (#170 and !153)
 * Fix the selection of GPSRO-bending angle observations (#151 and !145)

## [3.4.2]

 * Using `rpn/libs/19.5` instead of `rpn/libs/19.4` (no impact of the results) (#272 and !253)

## [3.4.1]

 * Using `rpn/libs/19.4` instead of `rpn/libs/19.2` (no impact of the results) (#269 and !251)

## [3.4.0]

### Fixed

 * Fixed bugs, compilation procedure and system tests to allow
   compatibility on new machines (ppp3/4, banting/daley) - note, only
   the latest version of the reference results are available on the
   new machines (#234 and !244)
 * This work is aimed to be introduced in a new release branch
   `v_3.4` which origins from `v_3.3.5`.

## [3.3.5]

### Added

 * Added a test 'var/EnVar/geps' to check the configuration used in the Operational ENKF (#241 and !229)

### Fixed

 * Skip update instead of abort in the case where one of the BURP input files contains no valid data (#244 and !231)

## [3.3.4]

### Fixed

 * Reject unknown satellites instead of aborting (#221 et !221)
 * Correction of a bug in the update of cloud parameters and
   emissivity in IR bgcheck mode that was affecting CrIS FSR. (#240 and !223)
 * Adding two files for instrument CrIS FSR for observations inputs in
   case we receive more than 2 satellites.  We already introduced:
    * `obscrisfsr1` and `obscrisfsr2` recently and we add
    * `obscrisfsr3` and `obscrisfsr4`.
 * Bug fix for the BURP cloud parameters and emissivity update bugfix
   above to handle properly missing data cases (#240 and !225)

## [3.3.3]

### Added

 * The analysis increment can now be masked in the blending zone like in the former program `addAnalInc` (#213 and !200)
 * Adding support for CrIS FSR radiances (#205 and !193)
   * It needs a modified version of RTTOV-12.
   * New input files were added to work around the file size limit of
     BURP:
     * `brpcrisfsr`, `brpcrisfsr1`, `brpcrisfsr2`
     * `obscrisfsr`, `obscrisfsr1`, `obscrisfsr2`
 * With GOES-R, it will be ABI instrument instead of `goesimager`.
   The code was modified to account for that. (#211 and !196)

### Removed

 * A quality control test specific to CrIS was forgottten for CrIS FSR (#232 and !219)

## [3.3.2]:

### Changed

 * Initialize 4 variables in routine write_info in the module burpread_mod (#172 and !182)
 * The positional records will now have the same etiket at the fields they represent (#190 and !178)

## [3.3.1]:

### Changed

* `ensManip` now support humidity adjustments in recentering mode (#174 and !157)
* The program `obsIO` is using the value of `OBS_REAL` to work at
  single precision when working with `obsSpaceData_mod`
  (#175 and !161).
   * The module `burpread_mod` now includes the function
     `brpr_getTypeResume` which returns the module private variable
     `TYPE_RESUME`
* Improved efficiency of ensemble amplitude memory access and writing
  of `rehm` and `anlm` files (#170 and !151)

## [3.3.0]:

### Added

* The program `ensManip` can now compute the standard deviation of an
  ensemble of forecasts and recenter the ensemble forecasts around a
  specified mean (#55, #65, #104, #131, !48, !52, !94 and !116).
* The program `ensManip` can now read a file `targetgrid` in the
  working directory on which grid all fields will be interpolated
  (#138 and !128).  By default, all files will be interpolated on the
  grid of the ensemble.
* A program `addIncrement` has been added (#38, #53, #54, #123, #126, !102, !41, !47, !100, !106 and !115)
  * The namelist `NAMADDINC` has been renamed `NAMINC`.  The namelist
    variable `CETIKINC` in namelist `NAMMIN` has been moved to
    `NAMINC` with name `ETIKET_REBM`. The namelist variable
    `WRITEANALYSIS` was moved from `NAMMIN` to `NAMCT0`.
* Variational bias correction functionality have been added (#41 and !43)
* Add a 2D mode (#32, #51, !45)
* Add assimilation of SST observations (code is `22042`) (#111 and !123)
* Add a `thinning_mod` fortran module (#110 and !120)
* First step towards controlling precision (#47 and !46)
* Benjamin Menetrier's localization lengthscale diagnostics is now
  available in global and lam mode in calcstats (#31 and !34)
* Add a new type of global static B matrix with some latitudinal heterogeneity of the
  correlations (#39, #48, !37 and !40)
* Add a new program, `ensembleH`, to apply H to ensemble (#60 and !51)
* Add automatic increment normalization in diagBmatrix
* Allow computation of local horizontal correlation in calcstats for LAM
* Add namelist variables `nelems_altDiffMax`, `list_altDiffMax` and
  `value_altDiffMax` in `NAMFILT` for maximum difference of altitude
  for surface data (#71 and !57)
* Add a program `obsImpact` for FSO (#56, #58, #105, !65, !86 and !103)
* Add a program `adjointTest`
* Add a program `diagHBHt` to compute HBHt using a randomization approach (#72 and !69)
* The documentation is automatically generated for each commit in the `master` branch (#78, #125, !71 and !110)
* Use GitLab-CI to run automatic tests (#88 and !74)
* Add `scaleFactorCC` to `NAMBHI` namelist
* Exclude ensembles for specified variables (#98, !85 and !93)
* Add an implicit version of the diffusion operator (#89 and !88)
* Add new functionality to read and write observations in sqlite format (#64, #117, !98 and !102)
* Add a new program `obsIO` for testing observation I/O routines (#118 and !108)
* Introduce module for computing slant path positions (#116 and !109)
* Include Yin-Yang support in `horizontalCoord_mod` (#134 and !119)
* Include a custom `r.run_in_parallel` based on the one available in
  `rpn/utils/16.2.2` but with changes to use `/bin/bash` instead of
  `/bin/ksh` in the script launched in parallel (#136 and !122)
   * This is to be removed when `r.run_in_parallel` will be officially
     released.

### Changed

* Using RTTOV-12 v1.1 from which `lapack.o` has been removed to use
  the system library which is faster
* The directories have been reorganized (#50 and !42)
* Relax constraints on MPI topology (#49 and !44)
* Make the Bnmc-LAM 2D mode fullly functionnal (#62 and !50)
* Make `controlVector_mod` more general (#73 and !58)
* Refactor all system tests to test directly all the programs (#59 and !60)
* Improve `tim_getDateStampFromFile`: using trial/analysis input file
  to determine the date (#74, #76 and !63)
* Add chemical consituents capacity (#98, !95 and !89)
* Make advection modular and flexible (!87 and !99)
* Improve advection code (#87, #119, !99 and !105)
* `HU` rather than `LQ` in `gridStateVector` outside $`B`$ matrix modules. This
  has significant impact on the results and also requires changes to
  the use of the randomPert program within the EnKF (a background
  state must now be supplied) (#67 and !111).
* The copy of files to RAMDisk is now done directly in the fortran
  code and no longer in the scripts (#133 and !117)
* Removed namelist variable write_mpi from NAMENKF (#134 and !119)
* Centralize unit conversion and convert to Kelvin (#134 and !119)
* Simplify calculations in `windRotation_mod` (#134 and !119)
* Decrease a threshold for vertical interpolation for TOVS (#134 and !119)
* Write the hessian after 'rebm', 'rehm' and 'anlm' files (#142 and !126)

### Fixed

* Reactivation of the Scale-Dependent Localization (#40 and !35)
* Fix and a modification to the LQ to HU tangent-linear transform (#61 and !49)
* Fix for the vertical interpolation of LAM ensembles (#46 and !53)
* Fix bugs in gsv_writeToFile related to tic toc records (#70 and !62)
* Fix the I/O for hessian in LAM mode (#128 and !112)
* Fix to statetocolumn_mod in the extremely rare case where a
  processor had some observations before the load balancing but none
  after (#129 and !113)
* Fix 'get_avhrr_emiss' when some channels are missing (#140 and !125)
* A fix was done to control the minimum value for 'HU' after
  interpolating profiles from background state levels to analysis
  levels (#144 and !127).  This is affecting very weakly the results of
  most test for program `midas-var`.
* Reject observations with unrealistic lat-lon values (#137 and !128)

## [3.2.2] - 2018-05-09

No change to the fortran code so it is equivalent to `v_3.2.1`.

## [3.2.1] - 2018-05-03

### Fixed

- Fix a bug when IASI are missing at the background check step.  It
was causing an aborting in the following analysis.  We also correct a
non-initialized variable.  (#94 and #96)

## [3.2.0] - 2018-03-02

This release comes from `v_3.0.4` to ignore changes with `lapack.o` in
RTTOV-12.

### Fixed

- Fix a bug which affects `BURP_update` (#66 and #79)

## [3.1.0] - 2018-01-28

This version will be ignored.

Since the release `v_3.0.5` has changed the results, we should have
tagged it `v_3.1.0` to follow semantic versioning.

## [3.0.5] - 2018-01-12

This version was not implemented in operations.  This release has been
ignored.

### Changed

Using `rttov/12v1.1` which does not contain `lapack.o`.  We want to
use the system librairies.  This does not impact the timings but the
results are very sligthly changed.

## [3.0.4] - 2017-11-28

### Fixed

- Fix a bug where an assumption was incorrectly made that the number
of vertical levels of the trial field was the same as in the analysis
vertical grid.

## [3.0.3] - 2017-11-28

### Fixed

- Fix the situation where the grid for TG is not the same as for other
     fields like TT.  This is the case where the trial field comes
     from a LAM (#45).

## [3.0.2] - 2017-11-16

### Fixed

- Fix MPI related problems in `tvs_rttov_read_coefs` (!39 and #44)

## [3.0.1] - 2017-11-08

### Fixed

- Fix the rare case where all obs on one mpi task are sent to another
mpi task during the redistribution step (!38 and #42)

## [3.0.0] - 2017-10-30

This is the initial version delivered in final cycles for the GDPS 6.1 project in 2018.

### Added
- Includes backward comptatible changes to conventional observations by St�phane Laroche

### Changed
- Introducing the use of RTTOV-12 library (release `1.0`) (non backward compatible) (Sylvain Heilliette)
- Using `cmda/libs/16.2-6`
- Reduce memory usage for IR bgck by a factor of 5

## 2.2.0 - 2016-09

This is the first version published and use on the HPCR platforms
`ubuntu-14.04-amd64-64` and `sles-11-amd64-64` on the `science.gc.ca`
network.

Some other `v_2.2.*` subsequent versions have been published but we
are not documenting them here.

[Unreleased]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.2.3...main
[4.2.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.2.3...v_4.2.3
[4.2.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.2.1...v_4.2.2
[4.2.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.2.0...v_4.2.1
[4.2.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.9...v_4.2.0
[4.1.9]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.8...v_4.1.9
[4.1.8]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.7...v_4.1.8
[4.1.7]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.6...v_4.1.7
[4.1.6]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.5...v_4.1.6
[4.1.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.4...v_4.1.5
[4.1.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.3...v_4.1.4
[4.1.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.2...v_4.1.3
[4.1.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.1...v_4.1.2
[4.1.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.1.0...v_4.1.1
[4.1.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.0.4...v_4.1.0
[4.0.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.0.3...v_4.0.4
[4.0.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.0.2...v_4.0.3
[4.0.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.0.1...v_4.0.2
[4.0.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_4.0.0...v_4.0.1
[4.0.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.7...v_4.0.0
[3.10.7]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.6...v_3.10.7
[3.10.6]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.5...v_3.10.6
[3.10.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.4...v_3.10.5
[3.10.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.3...v_3.10.4
[3.10.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.2...v_3.10.3
[3.10.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.1...v_3.10.2
[3.10.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.10.0...v_3.10.1
[3.10.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.7...v_3.10.0
[3.9.7]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.6...v_3.9.7
[3.9.6]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.5...v_3.9.6
[3.9.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.4...v_3.9.5
[3.9.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.3...v_3.9.4
[3.9.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.2...v_3.9.3
[3.9.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.1...v_3.9.2
[3.9.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.9.0...v_3.9.1
[3.9.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.8.1...v_3.9.0
[3.8.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.8.0...v_3.8.1
[3.8.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.7.3...v_3.8.0
[3.7.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.7.2...v_3.7.3
[3.7.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.7.1...v_3.7.2
[3.7.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.7.0...v_3.7.1
[3.7.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.8...v_3.7.0
[3.6.8]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.7...v_3.6.8
[3.6.7]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.6...v_3.6.7
[3.6.6]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.5...v_3.6.6
[3.6.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.4...v_3.6.5
[3.6.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.3...v_3.6.4
[3.6.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.2...v_3.6.3
[3.6.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.1...v_3.6.2
[3.6.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.6.0...v_3.6.1
[3.6.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.5.2...v_3.6.0
[3.5.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.5.1...v_3.5.2
[3.5.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.5.0...v_3.5.1
[3.5.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.4.2...v_3.5.0
[3.4.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.4.1...v_3.4.2
[3.4.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.4.0...v_3.4.1
[3.4.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.5...v_3.4.0
[3.3.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.4...v_3.3.5
[3.3.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.3...v_3.3.4
[3.3.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.2...v_3.3.3
[3.3.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.1...v_3.3.2
[3.3.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.3.0...v_3.3.1
[3.3.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.2.2...v_3.3.0
[3.2.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.2.1...v_3.2.2
[3.2.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.2.0...v_3.2.1
[3.2.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.4...v_3.2.0
[3.1.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.5...v_3.1.0
[3.0.5]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.4...v_3.0.5
[3.0.4]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.3...v_3.0.4
[3.0.3]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.2...v_3.0.3
[3.0.2]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.1...v_3.0.2
[3.0.1]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_3.0.0...v_3.0.1
[3.0.0]: https://gitlab.science.gc.ca/atmospheric-data-assimilation/midas/compare/v_2.2.0...v_3.0.0
