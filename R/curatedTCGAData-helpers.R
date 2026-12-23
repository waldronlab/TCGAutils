## GenomicFeatures, GenomicDataCommons, GenomeInfoDb, MultiAssayExperiment,
## rvest and xml2 are called with `::` on purpose: importing them doubles
## the package load time.

#' @import methods
#' @importFrom GenomicRanges GRanges GRangesList makeGRangesListFromDataFrame
#' @importFrom GenomicRanges granges
#' @importFrom Seqinfo genome genome<-
#' @importFrom utils data head read.delim
#' @importFrom stats as.formula na.omit setNames
#' @importFrom SummarizedExperiment SummarizedExperiment mcols mcols<- rowData
#' @importFrom SummarizedExperiment rowData<-
#' @importFrom S4Vectors isSingleNumber isSingleInteger isSingleString
#' @importFrom S4Vectors DataFrame
NULL

## Helpers for downloaded objects

## Which experiments in a MultiAssayExperiment are RaggedExperiment objects
.isRaggedExperiment <- function(mae) {
    vapply(
        MultiAssayExperiment::experiments(mae),
        inherits,
        logical(1L),
        "RaggedExperiment"
    )
}

## colnames() silently returns character(0) for a RaggedExperiment read from
## disk when the package that provides its methods is not loaded
.loadRaggedExperiment <- function(mae) {
    if (any(.isRaggedExperiment(mae)))
        loadNamespace("RaggedExperiment")
    invisible(NULL)
}


#' @name curatedTCGAData-helpers
#'
#' @title Helper functions for managing MultiAssayExperiment from
#' curatedTCGAData
#'
#' @aliases getSubtypeMap
#'
#' @description
#' Additional helper functions for cleaning and uncovering metadata
#' within a downloaded `MultiAssayExperiment` from `curatedTCGAData`.
#'
#' @details Note that for `getSubtypeMap`, the column of in-data variable names
#'   may need to go through `make.names` to be found in the `colData` of the
#'   `MultiAssayExperiment`.
#'
#' @section getSubtypeMap: provides a two column `data.frame` with
#'   interpreted names and in-data variable names. 'Name' usually refers to the
#'   `colData` row names a.k.a. the `patientID`.
#'
#' @section getClinicalNames: provides a vector of common variable names that
#'   exist in the `colData` `DataFrame` of a `curatedTCGAData`
#'   `MultiAssayExperiment` object. These variables are directly obtained
#'   from the BroadFirehose clinical data (downloaded with
#'   \link[RTCGAToolbox]{getFirehoseData}) and tend to be present across cancer
#'   disease codes.
#'
#' @param multiassayexperiment A
#'   [`MultiAssayExperiment`][MultiAssayExperiment::MultiAssayExperiment-class]
#'   object
#'
#' @examples
#'
#' library(curatedTCGAData)
#'
#' gbm <- curatedTCGAData("GBM", c("RPPA*", "CNA*"), version = "2.0.1", FALSE)
#'
#' getSubtypeMap(gbm)
#'
#' sampleTables(gbm)
#'
#' TCGAsplitAssays(gbm, c("01", "10"))
#'
#' @return \itemize{
#'     \item{getSubtypeMap}: A `data.frame` with explanatory names
#'     and their in-data variable names. They may not be present for all
#'     cancer types.
#'     \item{getClinicalNames}: A `vector` of common variable names that
#'     may be found across several cancer disease codes.
#' }
#'
#' @export
getSubtypeMap <- function(multiassayexperiment) {
    if (!is(multiassayexperiment, "MultiAssayExperiment"))
        stop("Provide a 'MultiAssayExperiment' object")

    frameMap <- S4Vectors::metadata(
        MultiAssayExperiment::colData(multiassayexperiment)
    )[["subtypes"]]
    frameMap[] <- lapply(frameMap, as.character)

    if (is.null(frameMap))
        return(message("No subtype data available"))

    subColIdx <- grep("subtype", names(frameMap))

    pats <-
        frameMap[[subColIdx]] %in% c("patient", "SAMPLE", "Complete TCGA ID")

    frameMap[pats, subColIdx] <- "patientID"
    frameMap
}

#' @rdname curatedTCGAData-helpers
#'
#' @param diseaseCode A TCGA cancer code (e.g., "BRCA")
#' @examples
#' getClinicalNames("COAD")
#'
#' @export
getClinicalNames <- function(diseaseCode) {
    stopifnot(S4Vectors::isSingleString(diseaseCode))
    env <- new.env(parent = emptyenv())
    data("clinicalNames", envir = env)
    clinNames <- env[["clinicalNames"]]
    clinNames[[diseaseCode]]
}

.samplesInData <- function(mae) {
    IRanges::CharacterList(lapply(sampleTables(mae), names))
}

.checkSampleCodes <-
    function(sampleCodes, type = "'sampleCodes'", strict = FALSE) {
        FUN <- if (strict) any else all
        env <- new.env(parent = emptyenv())
        data("sampleTypes", envir = env, package = "TCGAutils")
        sampleTypes <- env[["sampleTypes"]]
        if (FUN(!sampleCodes %in% sampleTypes[["Code"]]))
            stop("Provide valid TCGA 'sampleCodes' in ", type)
    }

.checkCodesAgainstData <- function(samplist, sampleCodes) {
    invalidCodes <- IRanges::LogicalList(lapply(samplist, function(acode) {
        !sampleCodes %in% acode
    }))

    if (all(all(invalidCodes) & lengths(invalidCodes)))
        stop(
            "'sampleCodes' not found in assay data, check 'sampleTables()'",
            "\n    and see the 'data(\"sampleTypes\")' table",
            call. = FALSE
        )

    if (any(any(invalidCodes))) {
        missingcodes <-
            IRanges::CharacterList(lapply(
                invalidCodes[any(invalidCodes)],
                function(inv) sampleCodes[inv]
            ))
        warning("Some 'sampleCodes' not found in assays", call. = FALSE)
    }
}

.addLeadingZero <- function(vect) {
    vect <- as.character(vect)
    singleDigits <- nchar(vect) < 2L
    if (any(singleDigits)) {
        vect <- replace(vect, singleDigits, paste0("0", vect[singleDigits]))
    }
    vect
}

#' @rdname curatedTCGAData-helpers
#'
#' @param sampleCodes character (default NULL) A string of sample type codes
#' (refer to `data(sampleTypes)`; `TCGAsplitAssays` section)
#' @param exclusive logical (default FALSE) Whether to return only assays that
#' contain all codes in `sampleCodes`
#'
#' @section TCGAsplitAssays:
#'     Separates samples by indicated sample codes into different assays
#'     in a `MultiAssayExperiment`. Refer to the `sampleTypes`
#'     data object for a list of available codes. This operation generates
#'     \strong{n} times the number of assays based on the number of sample codes
#'     entered. By default, all assays will be split by samples present in
#'     the data.
#'
#' @importFrom BiocBaseUtils setSlots
#'
#' @export
TCGAsplitAssays <- function(
    multiassayexperiment,
    sampleCodes = NULL,
    exclusive = FALSE
) {
    if (!is(multiassayexperiment, "MultiAssayExperiment"))
        stop("Provide a 'MultiAssayExperiment' object")

    sampList <- .samplesInData(multiassayexperiment)
    .checkSampleCodes(
        unique(unlist(sampList)),
        "colnames(MultiAssayExperiment)"
    )

    if (!is.null(sampleCodes)) {
        sampleCodes <- .addLeadingZero(sampleCodes)
        .checkSampleCodes(sampleCodes)
        .checkCodesAgainstData(sampList, sampleCodes)
        if (exclusive) {
            inCodes <-
                S4Vectors::`%in%`(IRanges::CharacterList(sampleCodes), sampList)
            sampList <- sampList[all(inCodes)]
        }
        if (!length(sampList))
            stop("Not all 'sampleCodes' were found in data")
        subCodes <- S4Vectors::`%in%`(sampList, sampleCodes)
        sampList <- sampList[subCodes]
    }

    validExp <- Filter(length, sampList)
    exps <- MultiAssayExperiment::experiments(multiassayexperiment)
    exps <- exps[names(exps) %in% names(validExp)]

    egroups <- unlist(
        Map(
            function(exprmt, sampcodes, ename) {
                expnames <- setNames(sampcodes, paste0(sampcodes, "_", ename))
                lapply(expnames, function(code) {
                    logitype <- TCGAsampleSelect(colnames(exprmt), code)
                    exprmt[, logitype, drop = FALSE]
                })
            },
            exprmt = exps,
            sampcodes = validExp,
            ename = names(validExp),
            USE.NAMES = FALSE
        ),
        recursive = FALSE
    )

    sampmap <- generateMap(
        experiments = egroups,
        colData = MultiAssayExperiment::colData(multiassayexperiment),
        idConverter = TCGAbarcode
    )

    setSlots(
        object = multiassayexperiment,
        ExperimentList = MultiAssayExperiment::ExperimentList(egroups),
        sampleMap = sampmap
    )
}

#' @rdname curatedTCGAData-helpers
#' @param vial (logical default FALSE) whether to display vials in the
#' table output
#'
#' @section sampleTables:
#'     Display all the available samples in each of the assays
#' @export
sampleTables <- function(multiassayexperiment, vial = FALSE) {
    .loadRaggedExperiment(multiassayexperiment)
    lapply(colnames(multiassayexperiment), function(x) {
        scodes <- TCGAbarcode(x, participant = FALSE, sample = TRUE)
        if (!vial) {
            scodes <- substr(scodes, 1L, 2L)
        }
        table(unname(scodes))
    })
}
