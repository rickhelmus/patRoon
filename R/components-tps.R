# SPDX-FileCopyrightText: 2016-2026 Rick Helmus <r.helmus@uva.nl>
#
# SPDX-License-Identifier: GPL-3.0-only

#' @include main.R
#' @include components.R
#' @include utils-components.R
#' @include feature_groups-screening.R
#' @include feature_groups-screening-set.R
NULL

genTPSpecSimilarities <- function(obj, groupName1, groupName2, specSimParams, ...)
{
    # NOTE: groupName2 may have duplicate group names, which will be removed by intersect below. We don't need to repeat
    # their calculation. Just re-add them below.
    
    gn1 <- intersect(groupName1, groupNames(obj))
    gn2 <- intersect(groupName2, groupNames(obj))
    otherGN2 <- setdiff(groupName2, groupNames(obj))
    
    getSim <- function(shift)
    {
        sp <- specSimParams
        sp$shift <- shift
        
        if (length(gn1) == 0)
            return(NA_real_)
        
        ret <- numeric()
        if (length(gn2) > 0)
        {
            ret <- drop(spectrumSimilarity(obj, gn1, gn2, MSLevel = 2, drop = FALSE, specSimParams = sp, ...))
            names(ret) <- gn2
        }
        if (length(otherGN2) > 0)
            ret <- c(ret, setNames(rep(NA_real_, length(otherGN2)), otherGN2))
        
        ret <- ret[groupName2] # re-order and re-add duplicate group columns if needed
        
        return(ret)
    }
    
    return(list(specSimilarity = getSim("none"), specSimilarityPrec = getSim("precursor"),
                specSimilarityBoth = getSim("both")))
}

genTPAnnSimilarities <- function(parentFG, TPFGs, MSPeakLists, formulas, compounds)
{
    getAllFragNLs <- function(grp)
    {
        getAllFNs <- function(obj)
        {
            FNs <- if (is.null(obj) || is.null(obj[[grp]]))
                list()
            else
            {
                pruneList(lapply(seq_len(nrow(obj[[grp]])), function(i)
                {
                    fi <- getFragInfo(obj, groupName = grp, index = i)
                    if (is.null(fi))
                        return(NULL)
                    return(list(ion_formula = fi$ion_formula, neutral_loss = fi[nzchar(neutral_loss)]$neutral_loss))
                }))
            }
            ret <- list(frags = unique(unlist(lapply(FNs, `[[`, "ion_formula"))),
                        nls = unique(unlist(lapply(FNs, `[[`, "neutral_loss"))))
            if (length(ret$frags) == 0)
                ret$frags <- character()
            if (length(ret$nls) == 0)
                ret$nls <- character()
            return(ret)
        }
        
        return(list(frags = union(getAllFNs(formulas)$frags, getAllFNs(compounds)$frags),
                    nls = union(getAllFNs(formulas)$nls, getAllFNs(compounds)$nls)))
    }
    
    fragNLsParent <- getAllFragNLs(parentFG)
    
    if (length(fragNLsParent) == 0)
        return(list(totalFragmentMatches = rep(NA_integer_, length(TPFGs)),
                    totalNeutralLossMatches = rep(NA_integer_, length(TPFGs))))
    
    fragNLsTPs <- lapply(TPFGs, getAllFragNLs)
    
    fragMatches <- sapply(fragNLsTPs, function(fn)
    {
        if (length(fn$frags) == 0)
            return(NA_integer_)
        return(sum(unique(fn$frags) %chin% fragNLsParent$frags))
    })
    NLMatches <- sapply(fragNLsTPs, function(fn)
    {
        if (length(fn$nls) == 0)
            return(NA_integer_)
        return(sum(unique(fn$nls) %chin% fragNLsParent$nls))
    })

    return(list(totalFragmentMatches = fragMatches, totalNeutralLossMatches = NLMatches))
}

getTPComponCandidatesScr <- function(prods, TPGroups, MSPeakLists, formulas, compounds, parFG, parFormula, parIK)
{
    if (nrow(prods) == 0)
        return(NULL)
    
    # limit columns a bit to not bloat components too much
    tab <- copy(prods)
    tab <- subsetDTColumnsIfPresent(tab, c("name", "compoundName", "SMILES", "InChI", "InChIKey", "formula",
                                           "molNeutralized", "CID", "mass", "retDir", "trans_add",
                                           "trans_sub", "deltaMZ", "similarity", "annSim", "fitFormula", "fitCompound",
                                           "simSusp", "simSuspSMILES", "simSuspInChI", "simSuspInChIKey", "TPScore",
                                           "mergedBy", "coverage"))
    tab <- unique(tab, by = "name") # omit duplicates from different routes
    setnames(tab, "retDir", "TP_retDir", skip_absent = TRUE)
    if (!is.null(tab[["formula"]]) && !is.null(parFormula))
        tab[, formulaDiff := sapply(formula, getFormulaDiffText, form2 = parFormula)]

    getFragNLsObj <- function(featAnn, grp, UID, ...)
    {
        if (is.null(UID) || is.null(featAnn) || is.null(MSPeakLists) || !grp %chin% groupNames(featAnn))
            return(NULL)
        wh <- which(UID == featAnn[[grp]]$UID)
        if (length(wh) == 0)
            return(NULL)
        fi <- getFragInfo(featAnn, groupName = grp, index = wh)
        return(list(frags = fi$ion_formula, nls = fi[nzchar(neutral_loss)]$neutral_loss))
    }
    getFragNLs <- function(grp, InChIKey, formula)
    {
        ret <- list(frags = character(), nls = character())
        formsFN <- getFragNLsObj(formulas, grp, formula)
        if (!is.null(formsFN))
            ret <- list(frags = formsFN$frags, nls = formsFN$nls)
        compsFN <- getFragNLsObj(compounds, grp, getIKBlock1(InChIKey))
        if (!is.null(compsFN))
            ret <- list(frags = union(ret$frags, compsFN$frags), nls = union(ret$nls, compsFN$nls))
        return(ret)
    }

    hasForm <- !is.null(tab[["formula"]]); hasIK <- !is.null(tab[["InChIKey"]])
    if ((hasForm && !is.null(formulas)) || (hasIK && !is.null(compounds)))
    {
        parFragNLs <- getFragNLs(parFG, parIK, parFormula)    
        
        if (length(parFragNLs$frags) > 0 || length(parFragNLs$nls) > 0)
        {
            tab[, c("fragmentMatches", "neutralLossMatches") := {
                fragNLs <- getFragNLs(TPGroups[.I], if (hasIK) NAToNULL(InChIKey) else NULL,
                                      if (hasForm) NAToNULL(formula) else NULL)
                if (length(fragNLs$frags) > 0 || length(fragNLs$nls) > 0)
                    list(sum(fragNLs$frags %chin% parFragNLs$frags),
                         sum(fragNLs$nls %chin% parFragNLs$nls))
                else
                    list(NA_integer_, NA_integer_)
            }, by = seq_len(nrow(tab))]
        }
    }        
    return(tab)
}

mergeTPComponCandidatesTab <- function(compTab)
{
    if (is.null(compTab[["candidates"]]))
        return(compTab)
        
    compTab[, candidates := Map(name, group, candidates, f = function(cmpName, grp, tab)
    {
        tab <- copy(tab)
        tab[, c("cmpName", "group") := .(cmpName, grp)]
        setnames(tab, "name", "candidate_name")
        return(tab)
    })]
    
    allc <- rbindlist(compTab$candidates, fill = TRUE)
    compTab <- merge(compTab, allc, by.x = c("name", "group"), by.y = c("cmpName", "group"), all.x = TRUE, sort = FALSE)
    
    return(compTab)
}

doGenComponentsTPs <- function(fGroups, fGroupsTPs, TPs, MSPeakLists, formulas, compounds, ignoreParents, minRTDiff,
                               specSimParams, IMS)
{
    doIMSSel <- IMS != "both" && hasIMS(fGroups)
    fGroupsTPsOrig <- NULL
    if (doIMSSel)
    {
        fGroupsTPsOrig <- fGroupsTPs
        fGroups <- selectIMSFilter(fGroups, IMS, verbose = FALSE)
        fGroupsTPs <- selectIMSFilter(fGroupsTPs, IMS, verbose = FALSE)
    }
    
    fromTPs <- !is.null(TPs)
    parFromScr <- fromTPs && parentsFromScreening(TPs)
    TPsFromScr <- fromTPs && TPsFromScreening(TPs)
    
    emptyRet <- componentsTPs(componentInfo = data.table(), components = list(), fromTPs = fromTPs,
                              parentsFromScreening = parFromScr, TPsFromScreening = TPsFromScr)
    
    if (length(fGroups) == 0 || (!is.null(TPs) && length(TPs) == 0))
        return(emptyRet)

    hash <- makeHash(fGroups, fGroupsTPs, TPs, MSPeakLists, formulas, compounds, ignoreParents, minRTDiff, specSimParams)
    cd <- loadCacheData("componentsTPs", hash)
    if (!is.null(cd))
        return(cd)
    
    if (ignoreParents)
        fGroupsTPs <- delete(fGroupsTPs, j = names(fGroups))
    
    if (length(fGroupsTPs) == 0)
    {
        msg <- "fGroupsTPs is doesn't contain any feature groups"
        if (ignoreParents)
            msg <- paste(msg, "or doesn't contain any unique feature groups")
        warning(msg, call. = FALSE)
        
        return(emptyRet)
    }
    
    gInfoParents <- groupInfo(fGroups); gInfoTPs <- groupInfo(fGroupsTPs)
    haveFormulas <- !is.null(formulas) && length(formulas) > 0
    haveCompounds <- !is.null(compounds) && length(compounds) > 0

    cat("Linking parents and TPs ...\n")
    
    prepareComponent <- function(cmp, parentFG)
    {
        # UNDONE: do more checks etc
        
        # dummy intensity value so e.g. plotSpectrum works            
        cmp[, intensity := 1]
        
        cmp[, c("ret", "mz") := gInfoTPs[match(cmp$group, group), c("ret", "mz"), with = FALSE]]
        cmp[, retDiff := ret - gInfoParents[group == parentFG]$ret]
        cmp[, mzDiff := mz - gInfoParents[group == parentFG]$mz]
        
        cmp[, retDir := fcase((retDiff + minRTDiff) < 0, -1,
                             (retDiff - minRTDiff) > 0, 1,
                             default = 0)]
        
        if (!is.null(MSPeakLists))
        {
            if (nrow(cmp) > 0 && !is.null(MSPeakLists[[parentFG]][["MSMS"]]))
            {
                sims <- genTPSpecSimilarities(MSPeakLists, parentFG, cmp$group, specSimParams = specSimParams)
                cmp[, (names(sims)) := sims]
            }
            else
                cmp[, c("specSimilarity", "specSimilarityPrec", "specSimilarityBoth") := NA_real_]

            if (!is.null(formulas) || !is.null(compounds))
            {
                sims <- genTPAnnSimilarities(parentFG, cmp$group, MSPeakLists, formulas, compounds)
                cmp[, (names(sims)) := sims]
            }
        }
        
        return(cmp)
    }
    
    # figure out components
    #   - for scr+unknowns: each component is a unique parent_name/parent_group pair --> parentFGMapping
    #   - for unknowns: each component is a unique susp name/group pair (ie scr table with these 2 cols)
    #   - for full unknowns: each component is a group
    # for each component
    #   - for scr: get products from parent_name, get component fGroups from intersection TPFGMapping/products, make candidates from TP data
    #   - for unknowns with TPs: consider all fGroups with annotation results, calculate their TP scores etc, keep those within thresholds and use calculated values for candidate tables
    #   - for unknowns with scr: same as above
    #   - for full unknowns: simply get component from prepareComponent(), no candidate table

    compInfo <- TPFGMapping <- NULL
    if (fromTPs)
    {
        compInfo <- linkParentsToFGroups(TPs, fGroups)
        setnames(compInfo, paste0("parent_", names(compInfo)))
        pars <- parents(TPs)
        cols <- c("formula", "SMILES", "InChI", "InChIKey", "CID", "neutralMass", "molNeutralized")
        cols <- intersect(names(pars), cols)
        cols <- cols[sapply(cols, function(cl) any(!is.na(pars[[cl]])))]
        targetCols <- paste0("parent_", cols)
        compInfo[, (targetCols) := pars[match(parent_name, pars$name), cols, with = FALSE]]
        compInfo[, c("parent_rt", "parent_mz") := gInfoParents[match(parent_group, group), c("ret", "mz"), with = FALSE]]
        setcolorder(compInfo, c("parent_name", "parent_group", "parent_rt", "parent_mz"))
        TPFGMapping <- linkTPsToFGroups(TPs, fGroupsTPs)
    }
    else
        compInfo <- data.table(parent_group = names(fGroups), parent_name = names(fGroups))

    compList <- doMap(FALSE, compInfo$parent_name, compInfo$parent_group, stripEnv = FALSE, f = function(parn, parfg)
    {
        cmpTab <- NULL
        if (fromTPs)
        {
            parRow <- parents(TPs)[name == parn][1]
            parForm <- NAToNULL(parRow[["formula"]]); parIK <- NAToNULL(parRow[["InChIKey"]])
            allFGCandidates <- unique(TPFGMapping$group)
            allFGCandidates <- setdiff(allFGCandidates, parfg)
            allFGCandidates <- intersect(allFGCandidates, names(fGroupsTPs))
            candidates <- pruneList(sapply(allFGCandidates, function(candFG)
            {
                getTPComponCandidatesScr(products(TPs)[[parn]][name %chin% TPFGMapping[group == candFG]$TP_name],
                                         candFG, MSPeakLists, formulas, compounds, parfg, parForm, parIK)
            }, simplify = FALSE), checkZeroRows = TRUE)
            cmpTab <- data.table(group = names(candidates), candidates = candidates)
        }
        else
        {
            cmpTab <- data.table(group = names(fGroupsTPs))
            cmpTab[, TP_name := paste0(parfg, "-TP", seq_len(nrow(cmpTab)))]
        }
        cmpTab <- prepareComponent(cmpTab, parfg)
        return(cmpTab)
    })
    
    if (nrow(compInfo) > 0)
    {
        compInfo[, size := sapply(compList, nrow)]
        whNotEmpty <- compInfo[size != 0, which = TRUE]
        compList <- compList[whNotEmpty]
        compInfo <- compInfo[whNotEmpty]
        
        compInfo[, name := paste0("CMP", .I)]
        setcolorder(compInfo, "name")
        names(compList) <- compInfo$name

        if (length(compList) == 0)
        {
            compList <- Map(names(compList), compList, f = function(cmpName, cmpTab)
            {
                cmpTab <- copy(cmpTab)
                cmpTab[, links := list(list(character()))]
                return(cmpTab)
            })
        }
        else if (fromTPs)
        {
            # generate candidate links
            
            compListTab <- rbindlist(compList, idcol = "name", fill = TRUE)
            compListTab <- mergeTPComponCandidatesTab(compListTab)
            # UNDONE: change candidate_name to something more unique when we support multiple TPs objects
            compListTab[, links := list(list(unique(name))), by = c("candidate_name", "group")]
            compListTab[, links := Map(links, name, f = setdiff)] # remove self-links
        
            compList <- Map(names(compList), compList, f = function(cmpName, cmpTab)
            {
                cmpTab <- copy(cmpTab)
                cmpTab[, candidates := Map(group, candidates, f = function(grp, ct)
                {
                    ct <- copy(ct)
                    # UNDONE: as above
                    ct[compListTab[name == cmpName & group == grp], links := i.links, on = c(name = "candidate_name")]
                    return(ct)
                })]
                return(cmpTab)
            })
        }
        else
        {
            # generate fGroup links
            compListTab <- rbindlist(compList, idcol = "name", fill = TRUE)
            compListTab[, links := list(list(unique(name))), by = "group"]
            compListTab[, links := Map(links, name, f = setdiff)] # remove self-links

            compList <- Map(names(compList), compList, f = function(cmpName, cmpTab)
            {
                cmpTab <- copy(cmpTab)
                cmpTab[compListTab[name == cmpName], links := i.links, on = "group"]
                return(cmpTab)
            })
        }
        
        # overall links
        compInfo[, links := lapply(name, function(cn) unique(unlist(compListTab[name == cn]$links)))]
    }
    
    # UNDONE: update counting for candidates
    printf("Linked %d parents with %d TPs.\n", nrow(compInfo),
           if (length(compList) > 0) sum(sapply(compList, nrow)) else 0)
    
    ret <- componentsTPs(componentInfo = compInfo[], components = compList, fromTPs = fromTPs,
                         parentsFromScreening = parFromScr, TPsFromScreening = TPsFromScr)
    
    if (doIMSSel)
        ret <- expandForIMS(ret, fGroupsTPsOrig)
    
    saveCacheData("componentsTPs", ret, hash)
    
    return(ret)
}

#' Components based on parent and transformation product (TP) linkage.
#'
#' This class is derived from \code{\link{components}} and is used to store components that result from linking feature
#' groups that are (predicted to be) parents with feature groups that (are predicted to be) transformation products. For
#' more details, see \code{\link{generateComponentsTPs}}.
#'
#' @param x,obj A \code{componentsTPs} object.
#'
#' @slot fromTPs A \code{logical} that is \code{TRUE} when the componentization was performed with
#'   \code{\link{transformationProducts}} data (\emph{i.e.} the TPs argument was not \code{NULL}).
#' @slot parentsFromScreening A \code{logical} that is \code{TRUE} when the parents were obtained from screening data.
#' @slot TPsFromScreening A \code{logical} that is \code{TRUE} when the TPs were obtained from screening data.
#'
#' @seealso \code{\link{components}} for other relevant methods and \code{\link{generateComponents}}
#'
#' @templateVar class componentsTPs
#' @template class-hierarchy
#'
#' @template components_noint
#' @export
componentsTPs <- setClass("componentsTPs", contains = "components", slots = c(fromTPs = "logical",
                                                                              parentsFromScreening = "logical",
                                                                              TPsFromScreening = "logical"))

setMethod("initialize", "componentsTPs",
          function(.Object, ...) callNextMethod(.Object, ..., algorithm = "tp"))

.componentsTPsSchema <- list(
    class = "componentsTPs",
    version = 1L,
    description = "Transformation product components.",
    include = "components",
    fields = list(fromTPs = "logical", parentsFromScreening = "logical", TPsFromScreening = "logical"),
    optional = character(),
    tables = list()
)

setMethod("groupNamesResults", "componentsTPs", function(obj)
{
    if (length(obj) == 0)
        return(character())
    return(union(componentInfo(obj)$parent_group, groupNames(obj)))
})

setMethod("parentsFromScreening", "componentsTPs", function(obj) obj@parentsFromScreening)
setMethod("TPsFromScreening", "componentsTPs", function(obj) obj@TPsFromScreening)

#' @describeIn componentsTPs Returns all component data as a \code{\link{data.table}}.
#' @param candidates If \code{TRUE} then candidate specific tables are merged in the result table. See
#'   \code{\link{generateComponentsTPs}} (\verb{Result columns} section) for more details.
#' @export
setMethod("as.data.table", "componentsTPs", function(x, candidates = FALSE)
{
    checkmate::assertFlag(candidates)
    
    # get rid of double links column when merging components / componentInfo
    if (length(x) > 0)
        x@componentInfo <- x@componentInfo[, -"links"]
    
    ret <- callNextMethod(x)
    
    if (candidates)
        ret <- mergeTPComponCandidatesTab(ret)
    
    ret <- removeDTColumnsIfPresent(ret, "candidates")
    
    return(ret)
})

#' @describeIn componentsTPs Provides various rule based filtering options to clean and prioritize TP data.
#'
#' @param \dots,verbose Further arguments passed to the base \code{\link[=filter,components-method]{filter method}}.
#' @param retDirMatch If set to \code{TRUE}, only keep TPs for which the \link[=retDir]{retention order direction} from
#'   feature group data matches that of the expected values from TP data (\code{retDir} and \code{TP_retDir} columns).
#'   TPs will never be removed if either of the directions is \samp{0} (\emph{i.e.} unknown or not significantly
#'   different than the parent).
#' @param minSpecSim,minSpecSimPrec,minSpecSimBoth The minimum spectral similarity of a TP compared to its parent
#'   (\samp{0-1}). The \code{minSpecSimPrec} and \code{minSpecSimBoth} apply to binned data that is shifted with the
#'   \code{"precursor"} and \code{"both"} method, respectively (see \link[=specSimParams]{MS spectral similarity
#'   parameters} for more details). Set to \code{NULL} to ignore.
#' @param minTotFragMatches,minTotNLMatches,minFragMatches,minNLMatches Minimum number of (total) parent/TP fragment and
#'   neutral loss matches. Set to \code{NULL} to ignore. See the \verb{Result columns} section in
#'   \code{\link{generateComponentsTPs}} for more details.
#' @param formulas A \code{\link{formulas}} object. The formula annotation data in this object is to verify if elemental
#'   additions/subtractions from metabolic logic reactions are possible (hence, it only works with data from
#'   \code{\link{generateTPsLogic}}). To verify elemental additions, only TPs with at least one candidate formula that
#'   has these elements are kept. Similarly, for elemental subtractions, any of the parent candidate formulae must
#'   contain the subtraction elements. Note that TPs are currently not filtered if either the parent or the TP has no
#'   formula annotations. Set to \code{NULL} to ignore.
#' @param negate If \code{TRUE} then filters are applied in opposite manner.
#'
#' @return \code{filter} returns a filtered \code{componentsTPs} object.
#'
#' @export
setMethod("filter", "componentsTPs", function(obj, ..., retDirMatch = FALSE,
                                              minSpecSim = NULL, minSpecSimPrec = NULL, minSpecSimBoth = NULL,
                                              minTotFragMatches = NULL, minTotNLMatches = NULL,
                                              minFragMatches = NULL, minNLMatches = NULL, formulas = NULL,
                                              verbose = TRUE, negate = FALSE)
{
    # UNDONE: optionally remove TPs with equal formula as parent (how likely are these?)
    # UNDONE: if formulas is set, also remove fGroups without assignment? Otherwise document!
    # UNDONE: also filter set separate similarities?
    
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertNumber, . ~ minSpecSim + minSpecSimPrec + minSpecSimBoth + minTotFragMatches +
               minTotNLMatches + minFragMatches + minNLMatches, lower = 0, finite = TRUE, null.ok = TRUE,
           fixed = list(add = ac))
    checkmate::assertClass(formulas, "formulas", null.ok = TRUE, add = ac)
    aapply(checkmate::assertFlag, . ~ retDirMatch + verbose + negate, fixed = list(add = ac))
    checkmate::reportAssertions(ac)
    
    if (length(obj) == 0)
        return(obj)
    
    hasCandidates <- !is.null(obj[[1]][["candidates"]])
    
    if (!is.null(formulas) && (!hasCandidates || is.null(obj[[1]]$candidates[[1]][["trans_add"]])))
        stop("formula filter is only available for logic TP products")
    
    old <- obj
    
    minColFilter <- function(ct, col, val)
    {
        if (!is.null(val) && val > 0)
        {
            if (!is.null(ct[[col]]))
            {
                if (negate)
                    pred <- function(x, v) is.na(x) | x < v
                else
                    pred <- function(x, v) !is.na(x) & numGTE(x, v)
                ct[keep == TRUE, keep := pred(get(col), val)]
            }
        }
        return(ct)
    }
    
    anyTPFilters <- retDirMatch || !is.null(minSpecSim) || !is.null(minSpecSimPrec) || !is.null(minSpecSimBoth) ||
        !is.null(minTotFragMatches) || !is.null(minTotNLMatches) || !is.null(minFragMatches) || !is.null(minNLMatches) ||
        !is.null(formulas)
    
    if (anyTPFilters)
    {
        obj <- delete(obj, j = function(ct, cmp, ...)
        {
            ct <- copy(ct)
            ct[, keep := TRUE]
            
            ct <- minColFilter(ct, "specSimilarity", minSpecSim)
            ct <- minColFilter(ct, "specSimilarityPrec", minSpecSimPrec)
            ct <- minColFilter(ct, "specSimilarityBoth", minSpecSimBoth)
            ct <- minColFilter(ct, "totalFragmentMatches", minTotFragMatches)
            ct <- minColFilter(ct, "totalNeutralLossMatches", minTotNLMatches)
            
            return(!ct$keep)
        })
        
        if (retDirMatch || !is.null(minFragMatches) || !is.null(minNLMatches) || !is.null(formulas))
        {
            # check if subtracting is possible, ie by checking if subtraction doesn't lead to negative element
            # counts
            canSub <- function(f, ft)
            {
                if (is.null(ft) || length(f) == 0 || !nzchar(f))
                    return(TRUE) # UNDONE?
                candidateForms <- unique(ft$neutral_formula)
                for (cf in candidateForms)
                {
                    fl <- splitFormulaToList(subtractFormula(cf, f))
                    if (all(fl >= 0))
                        return(TRUE)
                }
                return(FALSE)
            }
            if (negate)
                canSub <- Negate(canSub)
            
            obj@components <- Map(names(obj), componentTable(obj), f = function(cmpName, cmpTab)
            {
                cmpTab <- copy(cmpTab)
                parentFG <- componentInfo(obj)[name == cmpName]$parent_group
                    
                cmpTab[, candidates := Map(group, candidates, retDir, f = function(grp, ct, rd)
                {
                    ct <- copy(ct)
                    ct[, keep := TRUE]

                    if (retDirMatch && rd != 0)
                    {
                        if (negate)
                            ct[TP_retDir != 0, keep := TP_retDir != rd]
                        else
                            ct[TP_retDir != 0, keep := TP_retDir == rd]
                    }
                    
                    ct <- minColFilter(ct, "fragmentMatches", minFragMatches)
                    ct <- minColFilter(ct, "neutralLossMatches", minNLMatches)
                    
                    if (!is.null(formulas))
                    {
                        if (!is.null(formulas[[parentFG]]))
                        {
                            # filter results where subtraction of any of the parent formulas is impossible
                            ct[keep == TRUE & nzchar(trans_sub), keep := sapply(trans_sub, canSub, formulas[[parentFG]])]
                        }
                        
                        # filter results where addition is not part of TP candidate formulas
                        ct[keep == TRUE & nzchar(trans_add), keep := sapply(trans_add, canSub, annotations(formulas)[[grp]])]
                    }
                    
                    return(ct[keep == TRUE][, keep := NULL])
                })]
                
                return(cmpTab)
            })
            
            # prune component rows w/out candidates
            obj <- delete(obj, j = function(ct, ...)
            {
                return(sapply(ct$candidates, function(cand) nrow(cand) == 0))
            })
        }
        
        if (verbose)
        {
            printComponentsFiltered(old, obj)
            
            if (hasCandidates)
            {
                oldcn <- nrow(as.data.table(old, candidates = TRUE)); newcn <- nrow(as.data.table(obj, candidates = TRUE))
                printf("Removed %d (%.2f%%) TP candidates.\n", oldcn - newcn, if (oldcn == 0) 0 else (oldcn - newcn) * 100 / oldcn)
            }
        }
    }
    
    if (...length() > 0)
        return(callNextMethod(obj, ..., verbose = verbose, negate = negate))
    
    return(obj)
})

#' @export
setMethod("filterP", "componentsTPs", function(obj, param = NULL, ..., formulas = NULL)
{
    do.call(filter, c(list(obj, formulas = formulas), prepAndVerifyParamForCall(param, "FilterComponentsTPsParam", ...)))
})

#' @describeIn componentsTPs Plots an interactive network graph for linked components. Components are linked with each
#'   other if one or more transformation products overlap. The graph is constructed with the \pkg{\link{igraph}} package
#'   and rendered with \pkg{\link{visNetwork}}.
#'
#' @param onlyLinked If \code{TRUE} then only components with links are plotted.
#' 
#' @template plotGraph
#'
#' @references \addCitations{igraph}
#' 
#' @export
setMethod("plotGraph", "componentsTPs", function(obj, onlyLinked = TRUE, width = NULL, height = NULL)
{
    checkmate::assertFlag(onlyLinked)

    cInfo <- componentInfo(obj)
    cTable <- componentTable(obj)
    
    titles <- sprintf("<b>%s</b> (%s - %s)<br>TPs: <i>%s (%s)</i>",
                      names(obj), cInfo$parent_name, cInfo$parent_group,
                      sapply(cTable, function(cmp) paste0(cmp$TP_name, collapse = ", ")),
                      sapply(cTable, function(cmp) paste0(unique(cmp$group), collapse = ", ")))
    makeGraph(obj, onlyLinked, titles, width, height)
})

#' Generate components of transformation products
#'
#' Generates components by linking feature groups of transformation products and their parents.
#'
#' @templateVar algo transformation product screening
#' @templateVar do generate components
#' @templateVar generic generateComponents
#' @templateVar algoParam tp
#' @template algo_generator
#'
#' @details This method typically employs data from \link[=generateTPs]{generated transformation products} to find
#'   parents and their TPs. However, this data is not necessary, and components can also be made based on MS/MS
#'   similarity and/or other annotation similarities between the parent and its TPs. For more details see the
#'   \verb{Linking parents and transformation products} section below.
#'
#' @param fGroups The input \code{\link{featureGroups}} for componentization. See \code{fGroupsTPs}.
#' @param fGroupsTPs A \code{\link{featureGroups}} object containing the feature groups that are expected to be
#'   transformation products. If a distinction between parents and TPs is not yet known, \code{fGroupsTPs} should equal
#'   the \code{fGroups} argument. Otherwise, \code{fGroups} should only contain the parent feature groups, and both
#'   \code{fGroups} and \code{fGroupsTPs} \emph{must} be a subset of the same \code{\link{featureGroups}} object.
#' @param ignoreParents If \code{TRUE} then feature groups present in both \code{fGroups} and \code{fGroupsTPs} are not
#'   considered as TPs.
#' @param TPs A \code{\link{transformationProducts}} object. Set to \code{NULL} to perform linking without this data.
#' @param MSPeakLists,formulas,compounds A \code{\link{MSPeakLists}}/\code{\link{formulas}}/\code{\link{compounds}}
#'   object to calculate MS/MS or annotation similarities between parents and TPs. If \code{NULL} then this data is not
#'   calculated. For more details see the \verb{Linking parents and transformation products} section below.
#' @param minRTDiff Minimum retention time (in seconds) difference between the parent and a TP to calculate the
#'   \link[=retDir]{retention order direction}.
#'
#' @template specSimParams-arg
#'
#' @templateVar consider for componentization
#' @template IMS-arg
#'
#' @note The \code{shift} parameter of \code{specSimParams} is ignored by \code{generateComponentsTPs}, since it always
#'   calculates similarities with all supported options.
#'
#' @return The components are stored in objects derived from \code{\link{componentsTPs}}.
#'
#' @section Linking parents and transformation products: Each component consists of feature groups that are considered
#'   to be transformation products for one parent (the parent that 'belongs' to the component can be retrieved with the
#'   \code{\link{componentInfo}} method). The parent feature groups are taken from the \code{fGroups} parameter, while
#'   the feature groups for TPs are taken from \code{fGroupsTPs}. If a feature group occurs in both variables, it may
#'   therefore be considered as both a parent or TP.
#'
#'   If transformation product data is given, \emph{i.e.} the \code{TPs} argument is set, then a suspect screening of
#'   the parents and/or TPs may need to be performed in advance to facilitate linkage. This depends on the algorithm
#'   that was used to generate the TPs: \itemize{
#'
#'     \item the parents need to be screened for all algorithms except \code{logic} (\code{\link{generateTPsLogic}})
#'
#'     \item the TPs need to be screened for all algorithms except \code{ann_form} and \code{ann_comp}
#'     (\code{\link{generateTPsAnnForm}} and \code{\link{generateTPsAnnComp}}).
#'   }
#'
#'   See \code{\link{screenSuspects}} to perform the screening and \code{\link{convertToSuspects}} to create the suspect
#'   list. To include parents make sure to set \code{includeParents=TRUE} when calling \code{convertToSuspects} or first
#'   screen for the parents and then amend the screening object with TP screening results by setting \code{amend=TRUE}
#'   to \code{screenSuspects}. If the the suspect screening yields multiple TP hits, all will be reported. Similarly, if
#'   the suspect screening contains multiple hits for a parent, a component is made for each of the parent hits.
#'
#'   In case no transformation product data is provided (\code{TPs=NULL}), the componentization algorithm simply assumes
#'   that each feature group from \code{fGroupsTPs} is a potential TP for every parent feature group in \code{fGroups}.
#'   For this reason, it is highly recommended to specify which feature groups are parents/TPs (see the
#'   \code{fGroupsTPs} argument description above) and \emph{crucial} that the data is post-processed, for instance by
#'   only retaining TPs that have high annotation similarity with their parents (see the
#'   \code{\link[=filter,componentsTPs-method]{filter}} method for \code{\link{componentsTPs}}).
#'
#'   A typical way to distinguish which feature groups are parents or TPs from two different (groups of) samples is by
#'   calculating Fold Changes (see the \code{\link[=as.data.table,featureGroups-method]{as.data.table}} method for
#'   feature groups and \code{\link{plotVolcano}}). Of course, other statistical techniques from \R are also suitable.
#'
#' @section Result columns: During componentization, several characteristics are calculated which may be useful for
#'   post-processing. These can be obtained with \emph{e.g.}
#'   \code{\link[=as.data.table,componentsTPs-method]{as.data.table}} or \code{\link{componentTable}}. The properties
#'   are either reported for each feature group in a component, or for each candidate of a feature group in a component
#'   (only if \code{TPs} was set).
#'
#'   The following properties may be reported for each feature group: \itemize{
#'
#'     \item \code{specSimilarity}: the MS/MS spectral similarity between the feature groups of the TP and its parent
#'     (\samp{0-1}).
#'
#'     \item \code{specSimilarityPrec},\code{specSimilarityBoth}: as \code{specSimilarity}, but calculated with binned
#'     data using the \code{"precursor"} and \code{"both"} method, respectively (see \link[=specSimParams]{MS spectral
#'     similarity parameters} for more details).
#'
#'     \item \code{totalFragmentMatches} The total number of MS/MS fragment annotations that overlap between \emph{all}
#'     feature annotation candidates for the TP feature group and the feature annotations specifically for the parent
#'     (based on the assigned fragment formula). If both the \code{formulas} and \code{compounds} arguments are
#'     specified then the annotation data is pooled prior to calculation. Each unique match is only counted once.
#'
#'     \item \code{totalNeutralLossMatches} As \code{totalFragmentMatches}, but counting overlapping neutral loss
#'     formulae.
#'
#'     \item \code{retDir},\code{TP_retDir} The \link[=retDir]{retention order direction} derived from the feature groups
#'     (\code{retDir}) or the (expected) value from TP data (\code{TP_retDir}).
#'
#'     \item \code{retDiff},\code{mzDiff}, The retention time and \emph{m/z} difference between the parent and TP.
#'
#'   }
#'
#'   The candidate specific properties are stored inside the \code{candidates} column in component tables, and can be
#'   obtained with \code{as.data.table} by setting \code{candidates=TRUE}. The following properties may be present: \itemize{
#'
#'     \item \code{fragmentMatches},\code{neutralLossMatches} As \code{totalFragmentMatches} and
#'     \code{totalNeutralLossMatches}, but only considering the feature annotations specifically for this candidate.
#'
#'     \item \code{formulaDiff} The formula difference between the parent and TP (if formula data is available).
#'
#'     \item \code{TPScore},\code{annSim},\code{fitFormula},\code{fitCompound},\code{simSusps}: TP scoring properties,
#'     see \code{\link{generateTPsAnnForm}} and \code{\link{generateTPsAnnComp}}.
#'
#'   }
#'
#' @template compon_ims_expand
#'
#' @section IMS workflows: \strong{NOTE}: IMS expansion by \code{\link{expandForIMS}} only expands results for TP
#'   candidates, \emph{i.e.} no new components from parents assigned to IMS feature groups will be added.
#'
#'
#' @section Sets workflows: In a \link[=sets-workflow]{sets workflow} the component tables are amended with extra
#'   information such as overall/specific set spectrum similarities. As sets data is mixed, transformation products are
#'   able to be linked with a parent, even if they were not measured in the same set.
#'
#' @templateVar what generateComponentsTPs
#' @template main-rd-method
#' @export
setMethod("generateComponentsTPs", "featureGroups", function(fGroups, fGroupsTPs = fGroups, TPs = NULL,
                                                             MSPeakLists = NULL, formulas = NULL, compounds = NULL,
                                                             ignoreParents = FALSE, minRTDiff = 20,
                                                             specSimParams = getDefSpecSimParams(), IMS = "maybe")
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertClass, . ~ fGroupsTPs + TPs + MSPeakLists + formulas + compounds,
           c("featureGroups", "transformationProducts", "MSPeakLists", "formulas", "compounds"),
           null.ok = c(FALSE, TRUE, TRUE, TRUE, TRUE), fixed = list(add = ac))
    checkmate::assertFlag(ignoreParents, add = add)
    checkmate::assertNumber(minRTDiff, lower = 0, finite = TRUE, add = add)
    assertSpecSimParams(specSimParams, add = ac)
    assertIMSArg(IMS, add = ac)
    checkmate::reportAssertions(ac)
    
    if (!is.null(TPs) && (parentsFromScreening(TPs) || TPsFromScreening(TPs)) &&
        (!isScreening(fGroups) || !isScreening(fGroupsTPs)))
        stop("Input feature groups need to be screened for parents/TPs!")

    return(doGenComponentsTPs(fGroups, fGroupsTPs, TPs, MSPeakLists, formulas, compounds, ignoreParents, minRTDiff,
                              specSimParams, IMS))
})

#' @rdname generateComponentsTPs
#' @export
setMethod("generateComponentsTPs", "featureGroupsSet", function(fGroups, fGroupsTPs = fGroups, TPs = NULL,
                                                                MSPeakLists = NULL, formulas = NULL, compounds = NULL,
                                                                ignoreParents = FALSE, minRTDiff = 20,
                                                                specSimParams = getDefSpecSimParams(), IMS = "maybe")
{
    ac <- checkmate::makeAssertCollection()
    aapply(checkmate::assertClass, . ~ fGroupsTPs + TPs + MSPeakLists + formulas + compounds,
           c("featureGroupsSet", "transformationProducts", "MSPeakListsSet", "formulasSet", "compoundsSet"),
           null.ok = c(FALSE, TRUE, TRUE, TRUE, TRUE), fixed = list(add = ac))
    checkmate::assertFlag(ignoreParents, add = add)
    checkmate::assertNumber(minRTDiff, lower = 0, finite = TRUE, add = add)
    assertSpecSimParams(specSimParams, add = ac)
    assertIMSArg(IMS, add = ac)
    checkmate::reportAssertions(ac)

    if (!is.null(TPs) && (parentsFromScreening(TPs) || TPsFromScreening(TPs)) &&
        (!isScreening(fGroups) || !isScreening(fGroupsTPs)))
        stop("Input feature groups need to be screened for parents/TPs!")
    
    ret <- doGenComponentsTPs(fGroups, fGroupsTPs, TPs, MSPeakLists, formulas, compounds, ignoreParents, minRTDiff,
                              specSimParams, IMS)
    
    # UNDONE: more efficient method to get set specific fGroups?
    gNamesTPsSets <- sapply(sets(fGroupsTPs), function(s) names(fGroupsTPs[, sets = s]), simplify = FALSE)
    
    unsetMSPeakLists <- checkAndUnSetOther(sets(fGroupsTPs), MSPeakLists, "MSPeakLists", TRUE)
    unsetFormulas <- checkAndUnSetOther(sets(fGroupsTPs), formulas, "formulas", TRUE)
    unsetCompounds <- checkAndUnSetOther(sets(fGroupsTPs), compounds, "compounds", TRUE)

    cat("Adding sets related data...\n")
    if (length(ret) > 0)
    {
        ret@components <- withProg(length(ret), FALSE, Map(ret@components, ret@componentInfo$parent_group, f = function(cmp, parentFG)
        {
            # mark set presence
            cmp[, set := sapply(group, function(g)
            {
                paste0(names(which(sapply(gNamesTPsSets, function(n) g %chin% n))), collapse = ",")
            })]
            
            for (s in sets(fGroupsTPs))
            {
                if (!is.null(unsetMSPeakLists[[s]]))
                {
                    # calculate per set spectrum similarities
                    simColNames <- paste0(c("specSimilarity", "specSimilarityPrec", "specSimilarityBoth"), "-", s)
                    # NOTE: do _not_ use intersect below, since we want to keep duplicate group names (ie if multiple
                    # TPs are assigned to a same feat group) so that similarities are are returned for all.
                    grpsInSet <- cmp$group[cmp$group %in% groupNames(unsetMSPeakLists[[s]])]
                    
                    if (length(grpsInSet) > 0 && !is.null(unsetMSPeakLists[[s]][[parentFG]][["MSMS"]]))
                    {
                        sims <- genTPSpecSimilarities(unsetMSPeakLists[[s]], parentFG, grpsInSet,
                                                      specSimParams = specSimParams)
                        cmp[group %in% grpsInSet, (simColNames) := sims]
                    }
                    else
                        cmp[, (simColNames) := NA_real_]
                    
                    if (!is.null(unsetFormulas[[s]]) || !is.null(unsetCompounds[[s]]))
                    {
                        # calculate per set ann similarities
                        # UNDONE: also for each candidate?
                        sims <- genTPAnnSimilarities(parentFG, cmp$group, unsetMSPeakLists[[s]], unsetFormulas[[s]],
                                                     unsetCompounds[[s]])
                        annColNames <- paste0(c("totalFragmentMatches", "totalNeutralLossMatches"), "-", s)
                        cmp[, (annColNames) := sims]
                    }
                }
                
                # move spec similarity columns to end
                setcolorder(cmp, setdiff(names(cmp), grep("^specSimilarity", names(cmp), value = TRUE)))
                
                # ... and annotation sim columns after that
                setcolorder(cmp, setdiff(names(cmp), grep("Matches", names(cmp), fixed = TRUE, value = TRUE)))
                
                doProgress()
            }
            
            return(cmp)
        }))
    }
    
    return(ret)
})

#' @rdname generateComponentsTPs
#' @export
setMethod("generateComponentsPTPs", "featureGroups", function(obj, param, ..., fGroupsTPs = obj, TPs = NULL,
                                                              MSPeakLists = NULL, formulas = NULL, compounds = NULL)
{
    do.call(generateComponentsTPs, c(list(obj, fGroupsTPs = fGroupsTPs, TPs = TPs, MSPeakLists = MSPeakLists,
                                          formulas = formulas, compounds = compounds),
                                     prepAndVerifyParamForCall(param, "ComponentsTPsParam", ...)))
})

#' @rdname generateComponentsTPs
#' @export
setMethod("generateComponentsP", c("featureGroups", "ComponentsTPsParam"), function(obj, param, ...,
                                                                                    fGroupsTPs = obj, TPs = NULL,
                                                                                    MSPeakLists = NULL, formulas = NULL,
                                                                                    compounds = NULL)
{
    do.call(generateComponentsTPs, c(list(obj, fGroupsTPs = fGroupsTPs, TPs = TPs, MSPeakLists = MSPeakLists,
                                          formulas = formulas, compounds = compounds),
                                     prepAndVerifyParamForCall(param, "ComponentsTPsParam", ...)))
})
