## 'ragged-mae.rds' holds a small MultiAssayExperiment with a matrix and a
## RaggedExperiment. It is read from disk, rather than built here, so that these
## tests do not load RaggedExperiment themselves.
test_that("sample functions work when RaggedExperiment is not loaded", {
    mae <- readRDS(test_path("fixtures", "ragged-mae.rds"))

    tables <- sampleTables(mae)
    expect_identical(names(tables), c("AA_RNASeq", "AA_CNASNP"))
    for (tab in tables) {
        expect_identical(c(tab), c("01" = 2L, "11" = 1L))
    }

    primary <- TCGAprimaryTumors(mae)
    expect_identical(
        unname(lengths(colnames(primary))),
        c(2L, 2L)
    )

    splits <- TCGAsplitAssays(mae, c("01", "11"))
    expect_setequal(
        names(splits),
        c("01_AA_RNASeq", "11_AA_RNASeq", "01_AA_CNASNP", "11_AA_CNASNP")
    )
})
