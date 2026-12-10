# v00.06.00

* 2026-12-10 Juan Miguel Carceller ([PR#83](https://github.com/key4hep/k4Reco/pull/83))
  - Use Catch2 v3 for the BIBUtils C++ unit tests (`testTrackHelix` and `testCopyLinks`) when `BUILD_TESTING` is enabled.

* 2026-12-03 Juan Miguel Carceller ([PR#87](https://github.com/key4hep/k4Reco/pull/87))
  - Link `k4RecoPlugins` against streamlog, `ROOT::Gpad` and `ROOT::Graf`, which are used by the tracking components but were not linked

* 2026-12-02 Juan Miguel Carceller ([PR#86](https://github.com/key4hep/k4Reco/pull/86))
  - ConformalTracking: when too many tracks are created in a step, skip the remaining steps and keep the tracks found so far, as in the Marlin version, instead of throwing and stopping the job. Fixes #69
   - Use a dedicated exception for too many tracks so that other `std::runtime_error`s are not caught

* 2026-12-02 Giovanni Marchiori ([PR#84](https://github.com/key4hep/k4Reco/pull/84))
  - Store the numbers of hits per subdetector of the pattern recognition and of the fit

* 2026-12-01 Juan Miguel Carceller ([PR#82](https://github.com/key4hep/k4Reco/pull/82))
  - Preserve distinct tracker hits with colliding ObjectIDs in `TrackerHitHelixFilter` and `SplitCollectionByPolarAngle` without dropping or reweighting truth links.

* 2026-11-30 Giovanni Marchiori ([PR#85](https://github.com/key4hep/k4Reco/pull/85))
  - ConformalTracking: skip the fit in the inverted direction (`MaxHitInvertedFit`) when the track already has all its hits, since the inverted fit is only kept if it has more hits.

* 2026-11-20 Juan Miguel Carceller ([PR#80](https://github.com/key4hep/k4Reco/pull/80))
  - Compute the interaction-point track state for inside-out fits with an outside-in refit of the accepted hits. This avoids counting the innermost hits twice and underestimating the d0 and z0 uncertainties.

* 2026-11-18 Juan Miguel Carceller ([PR#78](https://github.com/key4hep/k4Reco/pull/78))
  - Put file-local helpers (sort comparators, kdtree2 helpers) in unnamed namespaces to give them internal linkage. Make `kdtree2::operator<` `static` instead since it is found by ADL.

* 2026-11-04 Juan Miguel Carceller ([PR#77](https://github.com/key4hep/k4Reco/pull/77))
  - Initialize GNU install directories before configuring RPATH (no behavior change).

* 2026-10-29 Juan Miguel Carceller ([PR#76](https://github.com/key4hep/k4Reco/pull/76))
  - Fix CLD reconstruction tests by using `--overlay Skip` instead of deleting Python statements, which left empty `if` blocks and caused an `IndentationError` after https://github.com/key4hep/CLDConfig/pull/98.

* 2026-10-27 Giovanni Marchiori ([PR#75](https://github.com/key4hep/k4Reco/pull/75))
  - This PR fixes a crash in GaudiTrkUtils for detectors with trackers with detector ID > 20 (assumption that was valid for LCIO for ILC detectors but for instance not for the Si wrapper of ALLEGRO and IDEA)

* 2026-10-27 Jackson Carl Burzynski ([PR#74](https://github.com/key4hep/k4Reco/pull/74))
  Store the time resolution as the hit time error in DDPlanarDigi

* 2026-10-21 Federico Meloni ([PR#73](https://github.com/key4hep/k4Reco/pull/73))
  - Add the data folder and md5 files to download the MAIA calorimeter threshold files for the CaloHitSelector (added in https://github.com/key4hep/k4Reco/pull/71) algorithm

# v00.05.00

* 2026-10-14 Federico Meloni ([PR#71](https://github.com/Key4hep/k4Reco/pull/71))
  - Add BIBUtils: Gaudi-native ports of the Muon Collider beam-induced-background cleaning processors (TrackerHitHelixFilter (formerly FilterConeHits), SplitCollectionByPolarAngle, SplitCollectionByLayer, CaloHitConeFilter (formerly CaloConer), CaloHitSelector), with README and example steering files.
  - Require the ROOT Hist component (used for the CaloHitSelector threshold maps).

* 2026-10-08 Giovanni Marchiori ([PR#72](https://github.com/Key4hep/k4Reco/pull/72))
  - Make the systemID of the barrel and ecal calorimeters configurable
  - also install the electromagnetic calorimeters identified by their type flags
  - do not fail the track fit when the track state at the calorimeter face is not found

* 2026-10-02 Thomas Madlener ([PR#70](https://github.com/Key4hep/k4Reco/pull/70))
  - Add the conversion of `TrackerHit3D` in the KalTest machinery to make sure that this works the same as it did in the Marlin version

* 2026-09-10 Jackson Burzynski ([PR#65](https://github.com/Key4hep/k4Reco/pull/65))
  - Added a `CorrectTimeWindowForPropagation` property (default: `true`) to
    `DDPlanarDigi`, which applies the propagation time-of-flight correction to the
    hit time only when evaluating the time window cut. `CorrectTimesForPropagation`
    (default: `false`, unchanged) now only corrects the stored hit times. This
    allows cutting on TOF-corrected times while keeping absolute hit times in the
    output, as needed for time-aware (4D) tracking. Configurations that set
    `CorrectTimesForPropagation=True` behave exactly as before; configurations
    that used a time window without it now cut on TOF-corrected instead of raw
    times.

* 2026-09-04 Thomas Madlener ([PR#66](https://github.com/Key4hep/k4Reco/pull/66))
  - Update github actions for pre-commit and add dependabot config

* 2026-09-04 samf25 ([PR#51](https://github.com/Key4hep/k4Reco/pull/51))
  - Upstream the FastJet Gaudi algorithm from the MuonCollider fork (with quite some refactoring and some testing against its Marlin pendant).

# v00.04.00

* 2026-08-07 David ([PR#64](https://github.com/key4hep/k4Reco/pull/64))
  - Change geometry returned by geosvc to be used as const in TruthTrackFinder.cpp

* 2026-08-01 Juan Miguel Carceller ([PR#62](https://github.com/key4hep/k4Reco/pull/62))
  - Reuse TrackerHit interfaces across ConformalTracking candidates to reduce allocations

* 2026-07-24 Juan Miguel Carceller ([PR#61](https://github.com/key4hep/k4Reco/pull/61))
  - Set the covariance matrix for tracker hits in DDPlanarDigi

* 2026-07-23 Juan Miguel Carceller ([PR#60](https://github.com/key4hep/k4Reco/pull/60))
  - Copy the test environment from k4FWCore, setting also `GAUDI_PLUGIN_PATH`

* 2026-07-23 Leonhard Reichenbach ([PR#58](https://github.com/key4hep/k4Reco/pull/58))
  - Fixed the `ClonesAndSplitTracksFinder` and increased its test coverage

* 2026-05-19 Thomas Madlener ([PR#56](https://github.com/key4hep/k4Reco/pull/56))
  - Cleanup the test environment

* 2026-04-16 Juan Miguel Carceller ([PR#55](https://github.com/key4hep/k4Reco/pull/55))
  - Remove OverlayTiming. It will be moved to k4FWCore in https://github.com/key4hep/k4FWCore/pull/394

* 2026-04-16 Thomas Madlener ([PR#52](https://github.com/key4hep/k4Reco/pull/52))
  - Remove deprecated call to `k4FWCore::getParameter` without passing `this`
  - Switch to new `getCellIDEncoding` functionality

* 2026-04-10 Thomas Madlener ([PR#54](https://github.com/key4hep/k4Reco/pull/54))
  - Make the `clone_CLDConfig` test work on repeated calls
  - Fix a deprecation warning in one of the comparison scripts
  - Replace test dependencies using `DEPENDS` with proper fixtures

* 2026-02-24 Mateusz Jakub Fila ([PR#49](https://github.com/key4hep/k4Reco/pull/49))
  - Remove histogram interface compatibility with Gaudi versions older that v39

* 2025-11-26 Juan Miguel Carceller ([PR#48](https://github.com/key4hep/k4Reco/pull/48))
  - Make sure to only create tracks when fitting is successful

* 2025-11-21 Juan Miguel Carceller ([PR#47](https://github.com/key4hep/k4Reco/pull/47))
  - Fix warning about possible dangling reference, after the warning is allowed since (https://github.com/key4hep/key4hep-dev-utils/pull/15)

# v00.03.00

* 2025-11-18 Juan Miguel Carceller ([PR#46](https://github.com/key4hep/k4Reco/pull/46))
  - Single collections are passed to the algorithms, which is only supported since 1.4 (https://github.com/key4hep/k4FWCore/pull/345)

* 2025-10-15 Juan Miguel Carceller ([PR#43](https://github.com/key4hep/k4Reco/pull/43))
  - Use KeyValue when possible to define a single input or output. This is an example of the changes that can be done after https://github.com/key4hep/k4FWCore/pull/345 for most algorithms here.

* 2025-10-09 Juan Miguel Carceller ([PR#44](https://github.com/key4hep/k4Reco/pull/44))
  - Use get_reader instead of Reader for the script `compare-tracks.py` to be able to read TTrees and RNTuples

* 2025-09-30 Juan Miguel Carceller ([PR#42](https://github.com/key4hep/k4Reco/pull/42))
  - Add an overload for Pandora for the member function propagateToLayer that doesn't take any hits and uses the last hit added to the track to get the track measurement and propagate

* 2025-09-08 jmcarcell ([PR#30](https://github.com/key4hep/k4Reco/pull/30))
  - Add `GaudiLumiCalClusterer`, originally `MarlinLumiCalClusterer`
  - Add a test that runs simulation (making sure there are hits in the LumiCal) and to check that the results are exactly the same as the ones produced by the Marlin wrapper
  - Add a README with a possibly incomplete list with some of the changes with respect to the original processor

* 2025-07-29 jmcarcell ([PR#39](https://github.com/key4hep/k4Reco/pull/39))
  - Use . istead of -> for objects that are not pointers

* 2025-07-16 jmcarcell ([PR#38](https://github.com/key4hep/k4Reco/pull/38))
  - Use `edm4hep::TrackerHit` as arguments in functions belonging to the `GaudiTrkUtils` library, instead of `edm4hep::TrackerHitPlane`.

* 2025-06-25 jmcarcell ([PR#37](https://github.com/key4hep/k4Reco/pull/37))
  - Fix cmake to install k4RecoConfig.cmake and set a version of the package
  - Remove KalTest includes from headers in GaudiDDKalTest and GaudiDDKalTestTrack

* 2025-06-17 jmcarcell ([PR#36](https://github.com/key4hep/k4Reco/pull/36))
  - ConformalTracking: Use the track obtained in the backwards direction when it has more hits than the track in the forward direction.

* 2025-06-13 jmcarcell ([PR#35](https://github.com/key4hep/k4Reco/pull/35))
  - Fix pre-commit after updating to LLVM 20

* 2025-06-06 jmcarcell ([PR#34](https://github.com/key4hep/k4Reco/pull/34))
  - Disable running the overlay in the CLDReconstruction, that can sometimes modify collections in place, making the validation fail since this is not run in Gaudi
  - Change the tests to use underscores instead of spaces in their names

# v00.02.01

* 2025-05-30 jmcarcell ([PR#33](https://github.com/key4hep/k4Reco/pull/33))
  - Add compatibility with Gaudi before v39, that was missing in ConformalTracking because of StaticRootHistogram

# v00.02.00

* 2025-05-28 jmcarcell ([PR#32](https://github.com/key4hep/k4Reco/pull/32))
  - Use ubuntu-latest for running pre-commit

* 2025-05-28 jmcarcell ([PR#31](https://github.com/key4hep/k4Reco/pull/31))
  - Follow https://github.com/iLCSoft/ConformalTracking/pull/63 and fix an out of bounds erase and add an exception if trying to erase out of bounds

* 2025-04-29 jmcarcell ([PR#23](https://github.com/key4hep/k4Reco/pull/23))
  - Add ported processors that are used in tracking: `ConformalTracking`, `ClonesAndSplitTracksFinder`, `RefitFinal` and `TruthTrackFinder`
  - Add ported tracking utilities and tools that are needed for the algorithms
  - Add tests to run the new Gaudi algorithms and compare their output to the output obtained from the Marlin wrapper
  - Add some README files with comments about the stuff that is ported, for example, which parts have not been ported.

* 2025-03-27 jmcarcell ([PR#29](https://github.com/key4hep/k4Reco/pull/29))
  - Rename SimTrackerHitCollectionName to SimTrackHitCollectionName in DDPlanarDigi, because this is the original input name

* 2025-03-25 Mateusz Jakub Fila ([PR#28](https://github.com/key4hep/k4Reco/pull/28))
  - Change PRNGs from `thread_local static` members to execution-local variables
  - Remove `mutable` and don't mutate "PhysicsBX" property during execution

* 2025-03-19 Mateusz Jakub Fila ([PR#26](https://github.com/key4hep/k4Reco/pull/26))
  - Use the properties `Input` and `Output` with `IOSvc` instead of the deprecated `input` and `output`.

* 2025-03-18 jmcarcell ([PR#25](https://github.com/key4hep/k4Reco/pull/25))
  - DDPlanarDigi: Add the option "CellIDBits" to select only some number of bits in the Cell IDs. It can be used for detectors that have segmentation. Note that for this to work, the segmentation bits have to be at the end of the cell ID number, since only the first N bits will be used.

* 2025-03-17 jmcarcell ([PR#24](https://github.com/key4hep/k4Reco/pull/24))
  - Use auto std::uint64_t with cellIDs instead of converting to int in DDPlanarDigi

* 2025-02-12 jmcarcell ([PR#20](https://github.com/key4hep/k4Reco/pull/20))
  - Improve failing when retrieving GeoSvc in DDPlanarDigi

* 2025-02-12 jmcarcell ([PR#19](https://github.com/key4hep/k4Reco/pull/19))
  - Fix setting the time for tracker hits in Overlay

* 2025-02-10 jmcarcell ([PR#18](https://github.com/key4hep/k4Reco/pull/18))
  - Use the usual naming `m_<name>` instead of keeping the name they had in OverlayTiming. Makes it easier to read not to have the two mixed.

* 2024-12-06 jmcarcell ([PR#16](https://github.com/key4hep/k4Reco/pull/16))
  - Add const where possible and improve the names of temporary variables in the Overlay algorithm

* 2024-12-06 jmcarcell ([PR#15](https://github.com/key4hep/k4Reco/pull/15))
  - Set the time for SimTrackerHits and CaloHitContributions from background in the Overlay algorithm

* 2024-11-20 Thomas Madlener ([PR#13](https://github.com/key4hep/k4Reco/pull/13))
  - Make sure to find DD4hep first during CMake configuration to avoid running into issues with different python versions.

* 2024-10-22 jmcarcell ([PR#12](https://github.com/key4hep/k4Reco/pull/12))
  - Add an option to copy CellID metadata when overlaying, so that the new collections can be equivalent to the old ones.

* 2024-10-15 jmcarcell ([PR#11](https://github.com/key4hep/k4Reco/pull/11))
  - Move the check for the end of file before getting the next event, making it possible to run with a bacground file with the same number of events as the signal file (with the option of reusing disabled). Previously the check was happening one event too soon.

* 2024-10-15 jmcarcell ([PR#10](https://github.com/key4hep/k4Reco/pull/10))
  - Fix the steering file for Overlay Timing: Make sure to pass a string for the MCParticle name in the background file and not a list

# v00-01-00

* 2024-09-30 jmcarcell ([PR#9](https://github.com/key4hep/k4Reco/pull/9))
  - Fix the steering file for DDPlanarDigi; remove an unused property

* 2024-09-24 jmcarcell ([PR#8](https://github.com/key4hep/k4Reco/pull/8))
  - Fix histograms after Gaudi v39. RootHistogram has been renamed to StaticHistogram, see https://github.com/key4hep/k4FWCore/pull/239

* 2024-09-19 jmcarcell ([PR#2](https://github.com/key4hep/k4Reco/pull/2))
  - Add an Overlay algorithm, ported from https://github.com/iLCSoft/Overlay/blob/master/include/OverlayTiming.h

* 2024-09-09 jmcarcell ([PR#7](https://github.com/key4hep/k4Reco/pull/7))
  - Use the Key4hepConfig flag to set the standard, compiler flags and rpath magic.

* 2024-08-09 jmcarcell ([PR#6](https://github.com/key4hep/k4Reco/pull/6))
  - Change Associations to Links

* 2024-07-12 jmcarcell ([PR#5](https://github.com/key4hep/k4Reco/pull/5))
  - Don't link to GaudiAlgLib

* 2024-07-07 jmcarcell ([PR#4](https://github.com/key4hep/k4Reco/pull/4))
  - Change the default value for the time resolution to -1, which will mean no time smearing by default.
  - Use the histogram service to save histograms instead of saving our own files (which meant that if the algorithm runs multiple time there will be multiple files, or a single one if the name is the name for all of them with the content of the last one that was saved).
  - Other minor changes like removing an unnecessary header or changing `and` to `&&`.

* 2024-06-27 tmadlener ([PR#3](https://github.com/key4hep/k4Reco/pull/3))
  - Switch from TrackerHit Plane asociation to TrackerHit association, because the former has been removed from EDM4hep in [EDM4hep#331](https://github.com/key4hep/EDM4hep/pull/331)

* 2024-06-24 jmcarcell ([PR#1](https://github.com/key4hep/k4Reco/pull/1))
  - Add the DDPlanarDigi processor as a Gaudi algorithm. It should have exactly the same logic as the original DDPlanarDigiProcessor. There has been a bit of clean up, some parameters have been changed and some variable names have been changed to be in the style of the rest of the key4hep repositories. Ported from https://github.com/iLCSoft/MarlinTrkProcessors/blob/master/source/Digitisers/include/DDPlanarDigiProcessor.h

# v00-01

* This file is also automatically populated by the tagging script