test_that("generateMap converts identifiers separately for each assay", {
    aliquots <- c(
        "TCGA-3X-AAV9-01A-72R-A41I-07", "TCGA-3X-AAVA-01A-11R-A41I-07"
    )
    samples <- c("TCGA-3X-AAVA-01", "TCGA-3X-AAV9-01")
    patients <- c("TCGA-3X-AAV9", "TCGA-3X-AAVA")
    makeAssay <- function(cnames) {
        matrix(
            seq_along(cnames), nrow = 1L, dimnames = list("gene1", cnames)
        )
    }
    pheno <- data.frame(age = c(50, 60), row.names = patients)

    expect_no_warning(
        smap <- generateMap(
            list(long = makeAssay(aliquots), short = makeAssay(samples)),
            pheno, idConverter = TCGAbarcode
        )
    )
    expect_identical(
        as.character(smap[["assay"]]), rep(c("long", "short"), each = 2L)
    )
    expect_identical(smap[["primary"]], c(patients, rev(patients)))
    expect_identical(smap[["colname"]], c(aliquots, samples))

    ## arguments in '...' are passed to 'idConverter'
    spheno <- data.frame(age = 50, row.names = "TCGA-3X-AAV9-01A")
    smap <- generateMap(
        list(long = makeAssay(aliquots[1L])), spheno,
        idConverter = TCGAbarcode, index = 1:4
    )
    expect_identical(smap[["primary"]], "TCGA-3X-AAV9-01A")

    ## mixed lengths within an assay are still reported
    expect_warning(
        generateMap(
            list(mixed = makeAssay(c(aliquots[1L], "TCGA-3X-AAVA-01A"))),
            pheno, idConverter = function(x) {
                TCGAutils:::.checkBarcodes(x)
                substr(x, 1L, 12L)
            }
        ),
        "Inconsistent barcode lengths"
    )
})

test_that("generateMap allows assays without samples", {
    full <- matrix(
        1:2, nrow = 1L,
        dimnames = list("gene1", c("TCGA-3X-AAV9-01", "TCGA-3X-AAVA-01"))
    )
    pheno <- data.frame(
        age = c(50, 60), row.names = c("TCGA-3X-AAV9", "TCGA-3X-AAVA")
    )
    smap <- generateMap(
        list(empty = full[, 0L, drop = FALSE], full = full),
        pheno, idConverter = TCGAbarcode
    )
    expect_identical(as.character(smap[["assay"]]), c("full", "full"))
    expect_identical(smap[["primary"]], rownames(pheno))
})
