# DEVEL

## Serialization

- cleanup and improve tests
- check if S4 export should always be optional (when opaqueBlobs=T)
- make sure that all workflow objects still work if serialized with opaqueBlobs=F


# General

- predictTox()/predictRespFactors(): SIRIUS methods don't pass some args to parent method (eg parallel)
    - update P method afterwards
- move predictTox() and predictToxP() generic docs to pred-tox
- docs/NEWS/tests
    - new suspect input (string, TPs): add tests, check if docs are correctly updated, add to handbook?, add to NEWS, also check sets, TP gen, iSTDs, ...
    - MF compounds with TP database: test, update eg newProject() and Handbook, add to NEWS
    - fixed: upgrading newProject() settings from version >1 was done incorrectly 
- check/remove random @exports roxygen tags added by LLMs

# workflow

- findFeatures: update docs (fix analysisInfo --> obj), NEWS
- test
    - complex [ method
- docs/NEWS
    - new generics
    - clearly document wrappers that use getWFFGroupsOrFeats()
    - renaming of some first arguments of generics (eg checkFeatures() --> fGroups to obj) --> see workflow.R
        - checkFeatures()/checkComponents(): moved args from generic to fGroups/components methods
    - workflowSet: features can be NULL when makeSet() is called after grouping
    - generateTPsAnnComp and other: clearly document which objects are automatically set
    - report(): renamed fGroups --> obj and moved args from generic to fGroups method: update NEWS and docs
        - also for many other generics
    - Suspect lists can now be read directly from delimited files in suspect screening, TP generation, and internal-standard normalization; sets workflows also support per-set files
    - check if docs related to suspect screening are fine since the file path as input updates
- wfWrap
    - don't wrap analysisInfo?
    - remove? doesn't seem useful if we use magrittr pipes
- report()
    - keep objects configurable?
- sets
    --> for now no default makeSet() calls, as it needs additional args (eg adducts, groupAlgo). Can re-check if we somehow avoid the need.
    - makeSet(): set features slot to getFeatures(fGroups) if using fGroups input?
- predictToxP()/predictRespFactorsP(): make it configurable which objects are used for prediction?
- add missing methods
    - `filter` (non P) & delete
        - or make params for all filters?
    - `spectrumSimilarity`?
    - `spectrumSimilarityIMS`?
    - `plotSpectrum`? to auto add foms/compounds, but a bit inconsistent with no other plotting functions
    - `consensus`?
    - `expandForIMS`?
    - `export`? Maybe later
    - `getXCMSSet`?
    - `getXCMSnExp`?
    - `as.data.table` / `as.data.frame`
        - specify which object(s), and merge results if >1
            - or implement this in fGroups method?
- better handle errors where the user supplies objects through ... (MSPeakLists etc) that are automatically filled in from slots (eg generateComponentsNet())
- add filterP method wrappers for all missing params


## Params

- XCMS3
    - make XCMS3 param defaults nested (like now) or one default for whole param? Or make it an option, also applicable to other params?
    - doc that Lama alignment is not yet supported (needs XCMS4)
- OpenMS components: set potentialAdducts always per ionization mode as list, and remove then unnecessary sets code. Update param.
    - also do this for cliqueMS/adductInfo?
- When function argument docs are removed: check if current descriptions in params are sufficient, and if not add those details in separate sections in the docs (eg components-openms params)
- intclust components: should normalized and average still be flags?
- generateFormulasP: doc that bruker is not supported
- generateTPsBioTransformer(): maxExpGenerations is now additional to generations --> update NEWS and test
- add suspect lists, ISTD lists, TP libraries, logic transformations etc to params?
    - in any case: add string option to load from CSV
- screenSuspectsP(): keep onlyHits and amend in params?
- selectIonsP(): somehow add prefAdduct to param? Maybe split for sets and non sets workflows?
- normIntsP/calculatePeakQualitiesP()
    - make workflow wrapper also be able to call features method only of calculatePeakQualities()?
- move MF, SIR, GF etc params to feature_annotations-param.R?
- assignMobilities: set default peak detection to piek to have easy defaults?
- predictRespFactorsP(): where to put pHAq, eluent, calibrants, organicModifier?
    - these should be specified and cannot be default
    - but moving them to params could be interesting when using the same method often
    - somehow have non-default params?
- FilterFeatGroupsParam/FilterMSPeakListsParam
    - handle results/annotatedBy differently?
    - somehow set ^ in workflow pipelines easily?
- FilterFormulasParam()
    - just does sets now, keep?
    - only have formulasSets method now... add a dummy method for formulas that throwns an informative error?
- add verbose (and other general flags?) to suspect filter param
- rename params --> see md file
- piek: suspects/adducts should be function args
- estimateIDConfidenceP(): put settings file in param? Or put all rules directly into param?
- bug: XCMS3 grouping params for xcms::NearestPeaksParam() include sampleGroups
- configureParams()
    - support widget for eg extraOpts (list of named characters), eg a select box+add/del buttons?
    - cleanup code LLM mess
    - add tests

## newProject()

- estimateIDConf: now always done for all, ignoring UI settings --> make it configurable or remove UI settings?
    - either add separate calls or add `what` like argument
- optionally export config to json instead of .R?
- warn if config dir is going to be cleared/overwritten?
- move data pre-treatment to workflow?


## NEWS / docs

- `generateComponentsRAMClustR()`: set `RCExperimentVals$instrument$ionization` automatically if unspecified.
- normInts and claculatePeakQualities now use match.fun() to allow string input for normFunc/avgFunc
- normIntsP() has adduct argument to make things easier (no need for extraOpts)
- fixed: compounds sets method for estimateIDConfidence didn't take specSimParams arg


# Priority

## general


- BUG: annSim.1 column (in formulas?)?
- reticulate: use py_require()? doesn't seem to be able handle multiple py versions, so no?
- MSTK: PR for centroid status buf for mzXML?
    - saxmzxmlhandler.cpp L158: spec->setCentroid((bool)atoi(getAttrValue("centroided",attr)));


## Maybe

- see if MSPL sets anaInfo can be replaced by non-exported slot with named vector with sets for each ana
    - could be taken from analyses of sets objects
- support filtering feature level peak lists by annotatedBy filter?
    - record group IDs in feature tabs and use them to remove
    - or work with tolerances, so that reAveraged data can work (but may be less accurate)
- FC: select multiple groups and/or anaInfo cols?
- groupBy: fGroups --> fGroup for consistency with anaInfo cols? (set/analysis/replicate)
- report
    - TP structures with fmcsR/depict
    - refactor/redesign
        - prefix cmp, tp etc columns
        - move main_columns to sysdata
        - move all JS callbacks etc to js file(s)?
        - improve code distribution over files
        - finish up
            - make title/href configurable?
    - overview tab of all EICs?
        - needs JS to set imgs from plot table and way to attach titles to imgs
    - comps-clust: don't have imgs double in reportPlots
- TPs
    - add set specific frag/NL matches for candidates
        - report them?
- Possible optimizations
    - Rcpp: see if it makes sense to return lists instead of dataframes, eg to further optimize MS library loading
    - replace makeFileHash() with getMSDataFileHash() on more places?
- msdata
    - store MSPL metadata?
        - better have a util that gets metadata from MS data
        --> remove metadata slot once we have that
    - collapseIMSFiles(): could use MSTK and/or SC for writing
        - both need to write a bit more metadata (instrumentConfiguration and dataProcessing), as OpenMS fails otherwise
        - best would be to do write spectra while reading, so we can do MP
            - or skip MP and do complete batch in C++
        - no support for mzXML
- convertMobilityToCCS() / convertCCSToMobility(): handle Waters data?
- start using saveCacheDataList() on more places?
- basic and default error handling for executeCommand()?
- getEIMs() function?
- add TP-formula filter() method, so parent-duplicates can be removed (ie removeParentIsomers filter)? If so, link to it in ann_form docs like ann_comp
- checkFeatures()
    - optionally disable mobilograms?
    - mobilogram previews?
- EIC optims
    - move filling and calcStats to C++? --> return as attributes?
- plotChroms() etc: mention that only precursors are plot? Now seems confusing as number of fGroups seems less when reporting
- greedy
    - somehow handle cases where...
        1. there is >=1 adjacent feature to the most intense
        2. the most intense groups poorer (more deviation, smaller in size) compared to the adjacent, because the adjacent is closer to the others
    - maybe a comprehensive mode?
        1. make groups for all features: do as now and take best scoring
        2. score groups from high to low
        3. iterate through groups, remove all features from current group that are also in others
        4. go to step 1, but ignore any features still in groups 
- mzRange, mzDefectRange and IMSRangeParams use neutral masses instead of m/z values in sets workflows --> change? (now documented)



## Tests

- Features
    - SAFD?
- Feat Ann
    - MSPL
        - more extensively test filters/summing/averaging
        - further test bbCID data
            - also mixed bbCID/PASEF file (ie with different segments)
            - are m/z ranges always present?
- msdata
    - new verifyFileForFormat() usage in convertMSFiles()
    - file conversion?
        - with anaInfo function to go from eg IMS to centroid
        - testing with pwiz tricky for CI
        - would need raw data for other conversions
        --> check after we have IMS data
- misc
    - generateAnalysisInfo()?
- newProject()
    - see where testing is slow, possibly disable testServer() on CI?


## Docs

- move all plotBPC(), getEIC() etc methods into one doc file?
- add refs to paper: piek, assignMobilities(), peakParams, greedy, IMSCollapse
    - also in in NEWS (IMS, msdata etc)?


## Features


## Ext

- R bundle
    - steps
        - Create a shortcut/batch file?
            - use R.utils::createWindowsShortcut() to link Rgui.exe
- update GHPreRel ref in handbook
- cleanup
    - remove appveyor files/scripts from patRoon/patRoonDeps

## Predict

- general
    - also score formulas?
        - general score mechanism currently not there
    - re-rank after addCompoundScore()
        - would make sense, but might break eg suspect annotation ranks
- quant
    - target RFs: those that are specified by user in a suspect list, to be used directly by calculateConcs()
    - filter suspects/annotations from conc results, ie to remove candidates with very low concs

## General

- add showProgress option for future MP
- ppm spectral averaging (Ricardo)
- SIRIUS5: doc that tool should be present even if host is not a worker. Or another approach?
- No need for R.utils dep if normalizePath() is used everywhere instead of getAbsolutePath()?
- get rid of magrittr dependency?


## Features

- Screening
    - sets: warn that re-grouping (adduct()<- / selectIons) will discard screening results
        - or somehow handle this? re-screen? although original suspects will be lost...
    - function that copies suspect adduct to annotations slot?
        - can only work with exactly one match
            - could throw a warning when this happens
        - tricky with sets
            - doc that screenSuspects need to be re-run?


## TPs

- newProject()
    - selector for CTS transLibrary?


## MS library

- prepareChemTable()
    - skip/warn if obabel is not available?


# Low priority


## General

- add 'keep.rownames = FALSE' to all as.data.table methods (or see if there is a work-around)
- remove mz column from patRoonData suspects?
- convertMSFiles()
    - Agilent .d is also a directory?
    - Remove necessity to have different input/output formats? (at least OK for pwiz)
- delete() for other classes
- generalize makeLegend() to new plot util


## Features

- misc
    - OpenMS: alignment may yield negative RTs...
    - OpenMS MapAligner exception
        - seems to be related when little overlap between sets --> add note in doc?
- adduct annotations
    - selectIons(): prefer adducts based on MS/MS? eg handy for Na/K adducts
    - what to do with unsupported adducts for annotation?
	    - default selectIons() to only consider 'common' adducts? or change default adducts for componentization algos?
	    - check better for what is supported by SIRIUS?
- import XCMS features: verify anaInfo (or remove necessity, eg with importAnaInfo func)
- getFeatureEIXs method for kpic2?
- load OpenMS intensities in parallel
    - either with futures or with MP and cache intensities afterwards
- XCMS: multiple features grouped in same analysis?
    - can be, but now handled by default method="medret" param. Make this configurable?
- updatePICSet(): also sync peaks list? otherwise doc
- Somehow integrate XCMS::fillChromPeaks
- Normalization
    - maybe: allow usage of normalized intensities with filter()?
    - find another way to assign close/far ISTDs: if there are multiple close ones available, it makes more sense to not consider those that are a bit far away.


## Annotation

- SusDat MF support
- parallel MSPeakLists generation?
- somehow handle different fragment formula annotations when making a consensus between formula/compounds objects
- DA formulas: also rank formula results like GF/SIRIUS?
- plotSpectrum/spectrumSimilarity: allow separate MSLevel for comparisons
- Support multiple MS/MS formula annotation candidates (ie same MS/MS peak annotated with different formulas)
    - mainly relevant for GenForm
    

## Components

- feature components
    - cliqueMS
        - change checkPackage GH link once PRs are merged
        - maxCharge --> chargeMax (same as OpenMS)? update docs
- RC: check spearmans correlation
- NT: minimum size argument, combine rows for multiple rGroups?
- int and others: also use calculateComponentIntensities() for intensities?
- intclust
    - optionally take areas instead of intensities
    - cache results
- import check sessions?
    - needs way to match component names
    

## tests

- checkComponents() / checkFeatures()
    - server tests?
    - import
- MSPeakLists and others?: also test object that is fully empty (now still has analyses)
- ensure peaklists are sorted
- features
    - new multiple blank filtering
    - syncing of XCMS/KPIC2 objects
    - check if featindex and groups slots are in sync with features
    - subsetting and groupScores
    - plotInt sets arg?
- components: somehow verify adductConflictsUsePref

## MS library

- library
    - fixup annotation formulas too?
        - for now a little bit in C++ fixAnnFormula(), maybe implement verifyFormulas() in C++ someday?
    - future
        - plotSpectrum, plotVenn, same data format for MSPeakLists
- compounds
    - show mirror spectrum in report?
        - Would need library data somehow --> perhaps compoundsLibrary can include averaged lib spectra


# Future


## General

- test negative subset indices
- convertMSFiles(): Support OpenMS vendor conversion? (eg thermo)
- newProject()
    - also allow suspect annotation with only peak lists? currently only selectable if formulas/compounds selected
- Reduce non-exported class only methods
- future MP
    - delayBetweenProc?
    - batch mode
- msPurity integration
- algorithmObject() generic: for xset, xsa, rc, ...
- more withr wrapping? (par)
- newProject()
    - concentration column for anaInfo
    - generate more detailed script with e.g. commented examples of subsetting, extraction etc
	- import Bruker seq file?
    - fix multi line delete (when possible)


## Features

- makeSet(): also support fGroups method via comparison?
- feature optim:
    - keep retcor_done?
    - get rid of getXCMSSet() calls?
- filter()
    - document which filters work on feature level (e.g. chromWidth)
- integrate OpenMS feature scoring and isotopes and PPS in general (also include filters?)
- OpenMS: Support KD grouper?
- Integration of mzMine features (package pending...), MS-DIAL and peakonly?
- suspect screening
    - automatic suspect list name assignment if that's lacking? might be handy for some NORMAN lists
- topMost filter that accepts rGroups, either as AND or OR

## Annotation

- MSPeakLists
    - isotope tagging is lost after averaging
    - test avg params
    - metadata() generic?
    - DA
        - generateMSPeakListsDA: find precursor masses with larger window
        - tests
            - utils? EICs with export/vdiffr?
            - test MS peak lists deisotoping?
- metadata for Bruker peaklists?
- SIRIUS: use --auto-charge instead of manually fixing charge of fragments (or not? conflicting docs on what it does)
- test score normalization?
- timeouts for SIRIUS?
- do something about negative H explained fragments by MF?
- MetFrag: auto-include suspect results if suspectListScore is selected?
- do something with sirius fingerprints? --> comparison?
- fix compoundViewer
- add new MF HD scorings and make sure default normalization equals that of MF web
- CFM-ID and MS-FINDER integration
- utility functions to make custom DBs for MetFrag and SIRIUS and support to use them with the latter
- DBE calculation for SIRIUS?
- OM reporting

## Suspects

- ID level rules: add scorings for SIRIUS/DA
- interface
    - also convert TASQ?
    - annotateSuspects()
        - check why it's is sometimes slow
            - seems to be logging, disable by default? --> only slow with testthat?
    - don't assign level <1 if suspect is a target? or give the choice (or make filter?)
- misc
    - prepareSuspectList(): export?
        - mainly to allow merging of lists, perhaps make util for that instead? Would also be handy for MF databases
            - could also fix column names, replace "-" with NAs etc
        - if yes, mention in ref docs for screenSuspects()


## components
- mass defect components
- split peak correlation and adduct etc annotation? would allow better non-target integration
- fillPeaks for CAMERA (and RAMClustR?)
- feature components
    - cliqueMS
        - current adduct conversion to this format doesn't mimic Cat and 2H/2Na etc
            - Perhaps just document limitation?
    - minimal annotation abundance across analyses (eg adduct must be annotated in >=X analyses)?
    - prefAdducts: also include eg Na by default?


## Sets
- compound/formula set consensus
    - weights for ranking (like compound consensus)?


## TPs

- filter on stability/persistence/toxicity of TP?

