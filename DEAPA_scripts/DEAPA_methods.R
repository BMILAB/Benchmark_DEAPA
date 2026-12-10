DEAPA_METHODS <- c(
  "satuRn", "edgeR", "DTUrtle", "limma", "swish",
  "satuRn_bulk", "edgeR_bulk", "DTUrtle_bulk", "limma_bulk", "swish_bulk",
  "DEXSeq_bulk", "DoubleExpSeq_bulk", "rats_bulk", "NBSplice_bulk",
  "fisher.test_DEPA_bulk", "SCAPE", "PASTA",
  "RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD",
  "LABRAT_bulk", "fisher.test_DEAPA_bulk"
)
stopifnot(length(DEAPA_METHODS) == 25L, !anyDuplicated(DEAPA_METHODS))

deapa_dependencies <- function(methods = DEAPA_METHODS) {
  stopifnot(all(methods %in% DEAPA_METHODS))
  packages <- c("movAPA", "Matrix", "dplyr")
  dtu <- sub("_bulk$", "", methods)
  if (any(dtu %in% c(
    "satuRn", "edgeR", "DTUrtle", "limma", "DEXSeq", "DoubleExpSeq", "rats",
    "NBSplice", "swish"
  ))) {
    packages <- c(packages, "DRIMSeq", "SummarizedExperiment", "tibble")
  }
  for (m in intersect(dtu, c(
    "satuRn", "edgeR", "DTUrtle", "limma", "DEXSeq", "DoubleExpSeq",
    "rats", "NBSplice"
  ))) {
    packages <- c(packages, m)
  }
  if (any(dtu %in% c("satuRn", "limma"))) {
    packages <- c(packages, "limma", "edgeR")
  }
  if ("swish" %in% dtu) {
    packages <- c(packages, "fishpond")
  }
  if ("rats" %in% dtu) {
    packages <- c(packages, "data.table")
  }
  if ("NBSplice" %in% dtu) {
    packages <- c(packages, "BiocParallel")
  }
  if ("SCAPE" %in% methods) {
    packages <- c(packages, "BayesFactor")
  }
  if ("PASTA" %in% methods) {
    packages <- c(packages, "Seurat", "tidyr", "MGLM", "gplm")
  }
  if (any(methods %in% c("RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD", "fisher.test_DEAPA_bulk"))) {
    packages <- c(packages, "movAPA", "stringr", "data.table")
  }
  packages <- unique(packages)
  data.frame(package = packages, installed = vapply(packages, requireNamespace, logical(1),
    quietly = TRUE
  ))
}

.deapa_load_packages <- function(methods) {
  deps <- deapa_dependencies(methods)
  if (any(!deps$installed)) {
    stop("Missing R packages: ", paste(deps$package[!deps$installed], collapse = ", "))
  }
  attach <- intersect(c(
    "movAPA", "dplyr", "tidyr", "SummarizedExperiment", "Seurat", "MGLM",
    "gplm"
  ), deps$package)
  for (pkg in attach) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# Random cell partitions are pseudoreplicates.
create_pseudo_bulk <- function(
  counts, samples, population.1 = NULL, population.2 = NULL,
  num.splits = 6L, seed.use = 1L, replicates.1 = NULL, replicates.2 = NULL
) {
  if (length(num.splits) != 1L || is.na(num.splits) || num.splits < 1L || num.splits !=
    as.integer(num.splits)) {
    stop("num.splits must be a positive integer")
  }
  if (is.null(rownames(counts)) || is.null(colnames(counts))) {
    stop("counts needs row and column names")
  }
  if (anyDuplicated(samples$sample_id)) {
    stop("Duplicate sample IDs")
  }
  if (!all(colnames(counts) %in% samples$sample_id)) {
    stop("Missing sample annotations")
  }
  condition <- samples$condition[match(colnames(counts), samples$sample_id)]
  select_cells <- function(population) {
    if (length(population) == 1L) {
      colnames(counts)[condition == population]
    } else {
      population
    }
  }
  cells1 <- select_cells(population.1)
  cells2 <- if (is.null(population.2)) {
    setdiff(colnames(counts), cells1)
  } else {
    select_cells(population.2)
  }
  set.seed(seed.use)
  partition <- function(cells, reps) {
    if (!is.null(reps)) {
      return(reps)
    }
    if (length(cells) < num.splits) {
      stop("Each condition needs at least num.splits cells")
    }
    cells <- sample(cells, length(cells))
    split(cells, sort(seq_along(cells) %% num.splits))
  }
  r1 <- partition(cells1, replicates.1)
  r2 <- partition(cells2, replicates.2)
  all_cells <- unlist(c(r1, r2), use.names = FALSE)
  if (!length(r1) || !length(r2) || anyDuplicated(all_cells) || !all(all_cells %in% colnames(counts))) {
    stop("Invalid or overlapping replicate cell sets")
  }
  aggregate_sets <- function(sets, prefix) {
    out <- do.call(cbind, lapply(sets, function(ids) {
      if (!length(ids)) {
        stop("Empty pseudobulk replicate")
      }
      Matrix::rowSums(counts[, ids, drop = FALSE])
    }))
    dimnames(out) <- list(rownames(counts), paste0(prefix, seq_along(sets)))
    out
  }
  cbind(aggregate_sets(r1, "Population1_"), aggregate_sets(r2, "Population2_"))
}

prepare_DEAPA_pac <- function(pac) {
  if (!requireNamespace("movAPA", quietly = TRUE) || !requireNamespace("Matrix", quietly = TRUE)) {
    stop("PACdataset inputs require movAPA and Matrix")
  }
  anno <- as.data.frame(pac@anno)
  if (!"peak" %in% names(anno)) {
    if (!all(c("chr", "coord", "strand") %in% names(anno))) {
      stop("Annotation needs peak or chr/coord/strand")
    }
    anno$peak <- paste(anno$chr, anno$coord, anno$strand, sep = ":")
  }
  if (!"gene" %in% names(anno) && "gene_id" %in% names(anno)) {
    anno$gene <- anno$gene_id
  }
  if (!"gene" %in% names(anno)) {
    stop("Annotation needs gene or gene_id")
  }
  i <- match(rownames(pac@counts), rownames(anno))
  if (anyNA(i)) {
    i <- match(rownames(pac@counts), anno$peak)
  }
  if (anyNA(i)) {
    stop("Count rows cannot be matched to annotation")
  }
  anno <- anno[i, , drop = FALSE]
  if (anyNA(anno$peak) || anyDuplicated(anno$peak)) {
    stop("Peak IDs must be unique and nonmissing")
  }
  rownames(anno) <- rownames(pac@counts) <- as.character(anno$peak)
  cd <- as.data.frame(pac@colData)
  if (!"sample_id" %in% names(cd)) {
    cd$sample_id <- cd$barcode
  }
  if (!"condition" %in% names(cd)) {
    cd$condition <- cd$celltype
  }
  if (!all(c("sample_id", "condition") %in% names(cd))) {
    stop("Missing sample IDs or conditions")
  }
  if (anyNA(cd$sample_id) || anyDuplicated(cd$sample_id) || anyNA(cd$condition)) {
    stop("Invalid sample metadata")
  }
  j <- match(as.character(cd$sample_id), colnames(pac@counts))
  if (anyNA(j)) {
    stop("Sample IDs cannot be matched to count columns")
  }
  pac@counts <- pac@counts[, j, drop = FALSE]
  pac@anno <- anno
  pac@colData <- data.frame(
    sample_id = as.character(cd$sample_id), condition = as.character(cd$condition),
    row.names = cd$sample_id
  )
  pac
}

run_DEAPA_25 <- function(
  pac, methods = DEAPA_METHODS, groups = NULL, num_splits = 6L, seed = 1L,
  max_cells_per_chunk = 4000L, out_dir = NULL, py_bin = Sys.which("python"), labrat_script = "LABRAT_25.py",
  stop_on_error = FALSE
) {
  if (!length(methods) || anyNA(methods) || anyDuplicated(methods) || !all(methods %in%
    DEAPA_METHODS)) {
    stop("methods must be a nonempty unique subset of DEAPA_METHODS")
  }
  pac <- prepare_DEAPA_pac(pac)
  if (is.null(groups)) {
    groups <- unique(pac@colData$condition)
  }
  if (length(groups) != 2L || anyNA(groups) || groups[1] == groups[2] || !all(groups %in%
    pac@colData$condition)) {
    stop("Select exactly two distinct conditions")
  }
  samples <- pac@colData[pac@colData$condition %in% groups, , drop = FALSE]
  pac@counts <- pac@counts[, samples$sample_id, drop = FALSE]
  pac@colData <- samples
  gene <- as.character(pac@anno$gene)
  keep <- !is.na(gene) & nzchar(gene)
  keep[keep] <- ave(pac@anno$peak[keep], gene[keep], FUN = length) > 1L
  pac@counts <- pac@counts[keep, , drop = FALSE]
  pac@anno <- pac@anno[keep, , drop = FALSE]
  if (!nrow(pac@counts)) {
    stop("No multi-site genes remain")
  }
  count_values <- if (inherits(pac@counts, "sparseMatrix")) {
    pac@counts@x
  } else {
    pac@counts
  }
  if (any(!is.finite(count_values)) || any(count_values < 0) || any(count_values != round(count_values))) {
    stop("Counts must be finite nonnegative integers")
  }
  key <- data.frame(peak = pac@anno$peak, gene_id = as.character(pac@anno$gene))
  cts <- NULL
  pseudo_counts <- NULL
  pseudo_samples <- NULL
  mov_methods <- c("RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD")
  raw <- converted <- stats::setNames(vector("list", length(methods)), methods)
  status <- vector("list", length(methods))
  work <- tempfile("deapa25_")
  dir.create(work, recursive = TRUE)
  work <- normalizePath(work, winslash = "/", mustWork = TRUE)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  for (i in seq_along(methods)) {
    method <- methods[i]
    message("Running ", method, " (", i, "/", length(methods), ")")
    start <- Sys.time()
    error <- NA_character_
    warns <- character()
    value <- tryCatch(withCallingHandlers(
      {
        .deapa_load_packages(method)
        set.seed(seed)
        is_bulk <- grepl("_bulk$", method)
        if (is_bulk && is.null(pseudo_counts)) {
          pm <- create_pseudo_bulk(pac@counts, samples, groups[1], groups[2],
            num.splits = num_splits,
            seed.use = seed
          )
          pseudo_counts <- data.frame(
            peak = rownames(pm), gene_id = key$gene_id, pm,
            check.names = FALSE
          )
          pseudo_samples <- data.frame(sample_id = colnames(pm), condition = ifelse(grepl(
            "^Population1_",
            colnames(pm)
          ), "a", "b"))
        }
        set.seed(seed)
        if (method %in% mov_methods) {
          old_wd <- getwd()
          ans <- tryCatch(
            {
              setwd(work)
              run_movAPA(
                cts_data = key, samples_data = samples, pacds = pac, conds = groups,
                methods = method
              )[[method]]
            },
            finally = setwd(old_wd)
          )
        } else if (method == "PASTA") {
          ans <- DEAPA_PASTA_chunked(pac@counts, samples, key,
            ident.1 = groups[1],
            ident.2 = groups[2], max_cells_per_chunk = max_cells_per_chunk, seed = seed
          )
        } else if (method == "SCAPE") {
          if (is.null(cts)) {
            cts <- data.frame(key, as.matrix(pac@counts), check.names = FALSE)
          }
          ans <- DEAPA_SCAPE(cts, samples, key, groups[1], groups[2])
        } else if (method %in% c("fisher.test_DEPA_bulk", "fisher.test_DEAPA_bulk")) {
          bp <- pac
          bp@counts <- as.matrix(pseudo_counts[, pseudo_samples$sample_id, drop = FALSE])
          rownames(bp@counts) <- key$peak
          bp@colData <- pseudo_samples
          rownames(bp@colData) <- pseudo_samples$sample_id
          sample_file <- file.path(work, "samples.tsv")
          write.table(pseudo_samples, sample_file, sep = "\t", quote = FALSE, row.names = FALSE)
          fun <- if (method == "fisher.test_DEPA_bulk") {
            run_DEPAfisher_pac
          } else {
            run_DEAPAfisher_pac
          }
          ans <- fun(bp, sample_file, c("a", "b"))
        } else if (method == "LABRAT_bulk") {
          if (!file.exists(labrat_script)) {
            stop("LABRAT script not found: ", labrat_script)
          }
          # Copy to the temporary work directory for Windows locale compatibility.
          py_copy <- file.path(work, "pesudo_LABRAT.py")
          if (!file.copy(labrat_script, py_copy, overwrite = TRUE)) {
            stop("Cannot copy LABRAT script")
          }
          ans <- run_one_labrat_current(
            "analysis", pseudo_counts, pseudo_samples,
            pac, work, py_copy, py_bin, "a", "b"
          )$result
        } else {
          if (!is_bulk && is.null(cts)) {
            cts <- data.frame(key, as.matrix(pac@counts), check.names = FALSE)
          }
          base_method <- sub("_bulk$", "", method)
          ans <- run_all_DTU_methods(if (is_bulk) {
            pseudo_counts
          } else {
            cts
          }, if (is_bulk) {
            pseudo_samples
          } else {
            samples
          }, key, if (is_bulk) {
            "bulk"
          } else {
            "single"
          }, methods = base_method)[[base_method]]
        }
        if (is.list(ans) && !is.data.frame(ans) && !is.null(ans$error)) {
          stop(ans$error)
        }
        if (!is.data.frame(ans)) {
          stop("Method did not return a data.frame")
        }
        ans
      },
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ), error = function(e) {
      error <<- conditionMessage(e)
      NULL
    })
    raw[i] <- list(value)
    if (!is.null(value)) {
      gene_result <- if (method %in% c(mov_methods, "LABRAT_bulk", "fisher.test_DEAPA_bulk")) {
        value
      } else {
        DEPA2DEAPA_one(value, key, method)
      }
      if (is.list(gene_result) && !is.data.frame(gene_result) && !is.null(gene_result$error)) {
        error <- paste("Gene-level conversion failed:", gene_result$error)
      }
      converted[i] <- list(gene_result)
    }
    status[[i]] <- data.frame(
      method = method, status = if (!is.na(error)) {
        "error"
      } else if (!nrow(value)) {
        "empty_result"
      } else {
        "success"
      }, rows = if (is.null(value)) {
        NA_integer_
      } else {
        nrow(value)
      }, elapsed_seconds = as.numeric(difftime(Sys.time(), start, units = "secs")),
      error = error, warnings = paste(unique(warns), collapse = " | ")
    )
    if (!is.null(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(list(result = value, DEAPA = converted[[i]]), file.path(out_dir, paste0(
        method,
        ".rds"
      )))
      write.csv(do.call(rbind, status[seq_len(i)]), file.path(out_dir, "status.csv"),
        row.names = FALSE
      )
    }
    if (!is.na(error) && isTRUE(stop_on_error)) {
      stop(method, ": ", error)
    }
  }
  result <- list(
    results = raw, DEAPA_results = converted, status = do.call(rbind, status),
    configuration = list(
      methods = methods, groups = groups, num_splits = num_splits,
      seed = seed, max_cells_per_chunk = max_cells_per_chunk, cells = ncol(pac@counts),
      peaks = nrow(pac@counts)
    )
  )
  if (!is.null(out_dir)) {
    saveRDS(result, file.path(out_dir, "DEAPA_25_results.rds"))
  }
  result
}

run_all_DTU_methods <- function(
  counts, samples, tx2gene, data_type = c("bulk", "single"),
  methods = NULL
) {
  data_type <- match.arg(data_type)
  # Normalize condition labels for model contrasts.
  samples <- as.data.frame(samples[, c("sample_id", "condition"), drop = FALSE])
  levels <- unique(as.character(samples$condition))
  if (length(levels) != 2L) {
    stop("DTU methods require exactly two conditions")
  }
  samples$condition <- factor(c("a", "b")[match(samples$condition, levels)], levels = c(
    "a",
    "b"
  ))
  counts <- counts[, c("gene_id", "peak", as.character(samples$sample_id)), drop = FALSE]
  tx2gene <- tx2gene[match(counts$peak, tx2gene$peak), c("peak", "gene_id"), drop = FALSE]
  if (is.null(methods)) {
    methods <- switch(data_type,
      bulk = c(
        "DEXSeq", "satuRn", "edgeR", "DoubleExpSeq",
        "limma", "DTUrtle", "NBSplice", "swish", "rats"
      ),
      single = c(
        "satuRn", "edgeR",
        "DTUrtle", "limma", "swish"
      )
    )
  }

  message("Analysis type: ", data_type)
  message("Requested methods: ", paste(methods, collapse = ", "))

  PreInput <- function(counts, samples, tx2gene) {
    list(counts = counts, samples = samples, tx2gene = tx2gene)
  }

  input_data <- PreInput(counts, samples, tx2gene)

  run_DEXSeq <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    samples <- data.frame(
      sample_id = input_data$samples$sample_id, group = input_data$samples$condition,
      stringsAsFactors = FALSE
    )
    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"
    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = input_data$samples)
    # Synthetic IDs avoid DEXSeq's removal of ':' from feature names.
    feature_ids <- paste0("site", seq_len(nrow(input_data$counts)))
    gene_ids <- unique(as.character(input_data$counts$gene_id))
    dxd <- DEXSeq::DEXSeqDataSet(
      countData = round(as.matrix(DRIMSeq::counts(dmdata)[
        ,
        -c(1:2)
      ])), sampleData = samples, design = ~ sample + exon + group:exon, featureID = feature_ids,
      groupID = paste0("gene", match(DRIMSeq::counts(dmdata)$gene_id, gene_ids))
    )

    dxd <- DEXSeq::estimateSizeFactors(dxd)
    dxd <- DEXSeq::estimateDispersions(dxd)
    dxd <- DEXSeq::testForDEU(dxd, reducedModel = ~ sample + exon)

    dxr <- DEXSeq::DEXSeqResults(dxd, independentFiltering = FALSE)
    ResDEXSeq <- as.data.frame(dxr)
    colnames(ResDEXSeq)[colnames(ResDEXSeq) == "featureID"] <- "peak"
    colnames(ResDEXSeq)[colnames(ResDEXSeq) == "groupID"] <- "gene_id"
    original <- match(as.character(ResDEXSeq$peak), feature_ids)
    if (anyNA(original)) {
      stop("Cannot restore DEXSeq feature identifiers")
    }
    ResDEXSeq$peak <- input_data$counts$feature_id[original]
    ResDEXSeq$gene_id <- input_data$counts$gene_id[original]

    return(ResDEXSeq)
  }

  run_satuRn <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    samples <- data.frame(
      sample_id = input_data$samples$sample_id, group = input_data$samples$condition,
      stringsAsFactors = FALSE
    )
    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"
    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = input_data$samples)

    counts_SA <- as.matrix(DRIMSeq::counts(dmdata)[, -c(1:2), drop = FALSE])
    rownames(counts_SA) <- DRIMSeq::counts(dmdata)$feature_id
    colnames(counts_SA) <- as.character(dmdata@samples$sample_id)

    satuRn_coldata <- S4Vectors::DataFrame(dmdata@samples)
    rownames(satuRn_coldata) <- colnames(counts_SA)
    satuRn_rowdata <- S4Vectors::DataFrame(
      gene_id = DRIMSeq::counts(dmdata)$gene_id,
      isoform_id = DRIMSeq::counts(dmdata)$feature_id, row.names = rownames(counts_SA)
    )

    sumExp <- SummarizedExperiment::SummarizedExperiment(
      assays = list(counts = counts_SA),
      colData = satuRn_coldata, rowData = satuRn_rowdata
    )

    metadata(sumExp)$formula <- ~ as.factor(colData(sumExp)$condition)
    sumExp <- satuRn::fitDTU(object = sumExp, formula = ~ 0 + condition)

    design <- model.matrix(~ 0 + condition, data = colData(sumExp))
    levels <- as.character(unique(dmdata@samples$condition))
    contr <- limma::makeContrasts(contrasts = paste("condition", levels[1], "-condition",
      levels[2],
      sep = ""
    ), levels = colnames(design))

    sumExp <- satuRn::testDTU(object = sumExp, contrasts = contr)

    saturnres <- rowData(sumExp)[[4]]
    saturnres$padj <- p.adjust(saturnres$pval, method = "BH")
    saturnres <- tibble::rownames_to_column(saturnres, var = "peak")
    saturnres <- merge(saturnres, input_data$tx2gene, by = "peak")
    RessatuRn <- dplyr::select(saturnres, gene_id, peak, everything())
    colnames(RessatuRn)[colnames(RessatuRn) == "pval"] <- "pvalue"

    return(RessatuRn)
  }

  run_edgeR <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    samples <- data.frame(
      sample_id = input_data$samples$sample_id, group = input_data$samples$condition,
      stringsAsFactors = FALSE
    )
    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"
    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = input_data$samples)

    x <- edgeR::DGEList(
      counts = as.matrix(DRIMSeq::counts(dmdata)[, -c(1:2)]), samples = dmdata@samples,
      genes = DRIMSeq::counts(dmdata)[, c(1, 2)]
    )

    rownames(x) <- DRIMSeq::counts(dmdata)$feature_id
    x <- edgeR::calcNormFactors(x)

    design <- model.matrix(~condition, x$samples)
    x <- edgeR::estimateDisp(x, design)
    qlfit <- edgeR::glmQLFit(x, design)

    sp <- edgeR::diffSpliceDGE(qlfit, geneid = qlfit$genes$gene_id, exonid = qlfit$genes$feature_id)
    tsdge <- edgeR::topSpliceDGE(sp, test = "simes", number = Inf)
    tsdge.tx <- edgeR::topSpliceDGE(sp, test = "exon", number = Inf)
    tsdge.tx$padj <- p.adjust(tsdge.tx$P.Value, method = "BH")
    colnames(tsdge.tx)[colnames(tsdge.tx) == "feature_id"] <- "peak"
    colnames(tsdge.tx)[colnames(tsdge.tx) == "P.Value"] <- "pvalue"
    ResedgeR <- tsdge.tx

    return(ResedgeR)
  }

  run_DoubleExpSeq <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    tx2gene <- input_data$tx2gene
    samples <- data.frame(
      sample_id = input_data$samples$sample_id, group = input_data$samples$condition,
      stringsAsFactors = FALSE
    )
    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"
    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = input_data$samples)

    countData <- DRIMSeq::counts(dmdata)
    row.names(countData) <- countData$feature_id
    countData <- countData[, -(1:2)]
    geneForEachTx <- tx2gene$gene_id[match(rownames(countData), tx2gene$peak)]
    geneIndices <- split(1:nrow(countData), geneForEachTx)
    totalCount <- do.call(rbind, lapply(geneIndices, function(idx) {
      repTotal <- colSums(countData[idx, , drop = FALSE])
      matrix(rep(repTotal, each = length(idx)), nrow = length(idx), dimnames = list(
        rownames(countData)[idx],
        colnames(countData)
      ))
    }))
    totalCount <- totalCount[rownames(countData), ]
    group <- as.factor(samples$group)
    mDouble <- suppressWarnings(DoubleExpSeq::DBGLM1(y = countData, m = totalCount, groups = group))

    ResDoubleExpSeq <- as.data.frame(mDouble$All)
    ResDoubleExpSeq <- tibble::rownames_to_column(ResDoubleExpSeq, var = "peak")
    ResDoubleExpSeq <- merge(ResDoubleExpSeq, input_data$tx2gene, by = "peak")
    ResDoubleExpSeq <- dplyr::select(ResDoubleExpSeq, "gene_id", "peak", everything())
    colnames(ResDoubleExpSeq)[colnames(ResDoubleExpSeq) == "pVal"] <- "pvalue"
    colnames(ResDoubleExpSeq)[colnames(ResDoubleExpSeq) == "Adj.pVal"] <- "padj"

    return(ResDoubleExpSeq)
  }

  run_DTUrtle <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    tx2gene <- input_data$tx2gene
    samples <- data.frame(
      sample_id = input_data$samples$sample_id, group = input_data$samples$condition,
      stringsAsFactors = FALSE
    )

    conds <- unique(samples$group)
    cond_levels <- c(tail(conds, 1), head(conds, 1))

    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"

    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = samples)

    cts <- as.matrix(DRIMSeq::counts(dmdata))
    rownames(cts) <- DRIMSeq::counts(dmdata)[, 2]
    cts <- cts[, -c(1:2)]
    cts <- apply(cts, MARGIN = c(1, 2), as.numeric)

    samples$sample_id <- as.character(samples$sample_id)

    dturtle <- DTUrtle::run_drimseq(
      counts = cts, tx2gene = tx2gene, pd = samples, id_col = "sample_id",
      cond_col = "group", cond_levels = cond_levels, filtering_strategy = "own"
    )

    dturtle <- DTUrtle::posthoc_and_stager(dturtle = dturtle, ofdr = 0.05, posthoc = 0.1)
    dturtle <- DTUrtle::create_dtu_table(dturtle = dturtle)
    ResDTUrtle <- dturtle$drim@results_feature
    ResDTUrtle <- dplyr::rename(ResDTUrtle, peak = feature_id, padj = adj_pvalue)

    return(ResDTUrtle)
  }

  run_limma <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    colnames(input_data$counts)[colnames(input_data$counts) == "peak"] <- "feature_id"
    dmdata <- DRIMSeq::dmDSdata(counts = input_data$counts, samples = input_data$samples)

    y <- edgeR::DGEList(
      counts = as.matrix(DRIMSeq::counts(dmdata)[, -c(1:2)]), samples = dmdata@samples,
      genes = DRIMSeq::counts(dmdata)[, c(1, 2)]
    )
    y <- edgeR::calcNormFactors(y)
    design <- model.matrix(~condition, data = DRIMSeq::samples(dmdata))

    v <- limma::voom(y, design, plot = FALSE)
    fit <- limma::lmFit(v, design)
    ex <- limma::diffSplice(fit, geneid = "gene_id", verbose = F)

    Reslimma <- limma::topSplice(ex, coef = 2, test = "t", number = Inf)
    Reslimma$padj <- p.adjust(Reslimma$P.Value, method = "BH")
    Reslimma <- dplyr::rename(Reslimma, peak = feature_id, pvalue = P.Value)

    return(Reslimma)
  }

  run_rats <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    annot <- data.frame(target_id = input_data$tx2gene$peak, parent_id = input_data$tx2gene$gene_id)
    group_A <- input_data$samples$sample_id[input_data$samples$condition == "a"]
    group_B <- input_data$samples$sample_id[input_data$samples$condition == "b"]

    dt_A <- data.table::data.table(target = input_data$counts$peak, input_data$counts[
      ,
      group_A
    ])
    dt_B <- data.table::data.table(target = input_data$counts$peak, input_data$counts[
      ,
      group_B
    ])

    dtu_results <- rats::call_DTU(
      annot = annot, count_data_A = dt_A, count_data_B = dt_B,
      scaling = 1, varname = "condition", qboot = FALSE
    )

    Resrats <- dtu_results$Transcripts
    Resrats$padj <- p.adjust(Resrats$pval, method = "BH")
    Resrats <- dplyr::rename(Resrats, peak = target_id, gene_id = parent_id, pvalue = pval)

    return(Resrats)
  }

  run_NBSplice <- function(input_data) {
    # Use serial execution for NBSplice constructors, filters and tests.
    old_backend <- BiocParallel::bpparam()
    BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
    on.exit(BiocParallel::register(old_backend, default = TRUE), add = TRUE)

    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    rownames(input_data$counts) <- input_data$counts$peak
    NBcounts <- input_data$counts[, -(1:2)]
    NBcounts <- round(NBcounts)

    colnames(input_data$samples) <- c("id", "condition")
    rownames(input_data$samples) <- input_data$samples$id
    input_data$samples$condition <- as.factor(input_data$samples$condition)

    geneIso <- data.frame(
      gene_id = input_data$tx2gene$gene_id, isoform_id = input_data$tx2gene$peak,
      row.names = input_data$tx2gene$peak
    )

    colName <- "condition"
    myIsoDataSet <- NBSplice::IsoDataSet(NBcounts, input_data$samples, colName, geneIso)
    myIsoDataSet <- NBSplice::buildLowExpIdx(myIsoDataSet, colName, BPPARAM = BiocParallel::SerialParam())
    myDSResults <- NBSplice::NBTest(myIsoDataSet, colName, test = "F", BPPARAM = BiocParallel::SerialParam())

    ResNBSplice <- NBSplice::results(myDSResults, filter = FALSE)
    ResNBSplice$padj <- p.adjust(ResNBSplice$pval, method = "BH")
    ResNBSplice <- dplyr::rename(ResNBSplice, peak = iso, pvalue = pval, gene_id = gene)

    return(ResNBSplice)
  }

  run_swish <- function(input_data) {
    input_data <- list(counts = input_data$counts, samples = input_data$samples, tx2gene = input_data$tx2gene)

    tx2gene <- input_data$tx2gene
    rownames(input_data$counts) <- input_data$counts$peak
    counts_mat <- input_data$counts[, -(1:2)]

    se <- SummarizedExperiment(
      assays = list(counts = as.matrix(counts_mat)), colData = input_data$samples,
      rowData = tx2gene[match(rownames(counts_mat), tx2gene$peak), ]
    )
    se$condition <- factor(se$condition)

    cts <- assays(se)[["counts"]]
    cts <- as.matrix(cts)
    rownames(cts) <- rownames(se)
    colnames(cts) <- colnames(se)

    # Identical count copies do not estimate inferential uncertainty.
    for (i in 1:30) {
      assays(se, withDimnames = FALSE)[[paste0("infRep", i)]] <- cts
    }

    se <- fishpond::labelKeep(se)
    iso <- fishpond::isoformProportions(se)
    iso <- fishpond::swish(iso, x = "condition")

    Resswish <- as.data.frame(iso@elementMetadata@listData)
    Resswish$padj <- p.adjust(Resswish$pvalue, method = "BH")

    return(Resswish)
  }

  results_list <- list()
  run_safely <- function(fun, method_name) {
    tryCatch(fun(input_data), error = function(e) {
      warning(method_name, " failed: ", conditionMessage(e))
      list(error = conditionMessage(e))
    })
  }

  if ("DEXSeq" %in% methods) {
    message("Running DEXSeq...")
    results_list$DEXSeq <- run_safely(run_DEXSeq, "DEXSeq")
  }

  if ("satuRn" %in% methods) {
    message("Running satuRn...")
    results_list$satuRn <- run_safely(run_satuRn, "satuRn")
  }

  if ("edgeR" %in% methods) {
    message("Running edgeR...")
    results_list$edgeR <- run_safely(run_edgeR, "edgeR")
  }

  if ("DoubleExpSeq" %in% methods) {
    message("Running DoubleExpSeq...")
    results_list$DoubleExpSeq <- run_safely(run_DoubleExpSeq, "DoubleExpSeq")
  }

  if ("DTUrtle" %in% methods) {
    message("Running DTUrtle...")
    results_list$DTUrtle <- run_safely(run_DTUrtle, "DTUrtle")
  }

  if ("limma" %in% methods) {
    message("Running limma")
    results_list$limma <- run_safely(run_limma, "limma")
  }

  if ("rats" %in% methods) {
    message("Running rats")
    results_list$rats <- run_safely(run_rats, "rats")
  }

  if ("NBSplice" %in% methods) {
    message("Running NBSplice")
    results_list$NBSplice <- run_safely(run_NBSplice, "NBSplice")
  }

  if ("swish" %in% methods) {
    message("Running swish")
    results_list$swish <- run_safely(run_swish, "swish")
  }

  return(results_list)
}


DEAPA_SCAPE <- function(cts, samples, PA2gene, group1, group2) {
  FindBF <- function(
    psi_matrix, meta_data, group_col = "group", group1, group2 = NULL,
    seedUse = 1
  ) {
    set.seed(seedUse)

    if (is.null(group2)) {
      group2 <- setdiff(unique(meta_data[[group_col]]), group1)
    }

    cells.1 <- meta_data$sample_id[meta_data[[group_col]] == group1]
    cells.2 <- meta_data$sample_id[meta_data[[group_col]] %in% group2]

    all_cells <- intersect(colnames(psi_matrix), c(cells.1, cells.2))
    psi_matrix <- psi_matrix[, all_cells, drop = FALSE]

    mat.idents.1 <- psi_matrix[, cells.1, drop = FALSE]
    mat.idents.2 <- psi_matrix[, cells.2, drop = FALSE]

    res <- lapply(rownames(psi_matrix), function(x) {
      val_1 <- na.omit(as.numeric(mat.idents.1[x, ]))
      val_2 <- na.omit(as.numeric(mat.idents.2[x, ]))

      if (length(val_1) < 2 || length(val_2) < 2) {
        return(c(BayesFactor = NA, Delta_psi = NA, log2FC = NA, p.value = NA))
      }

      bf_val <- tryCatch(
        {
          bf_obj <- BayesFactor::ttestBF(x = val_1, y = val_2)
          as.numeric(BayesFactor::extractBF(bf_obj)$bf)
        },
        error = function(e) NA
      )

      delta_psi <- mean(val_1) - mean(val_2)
      log2FC <- log2((mean(val_1) + 1e-06) / (mean(val_2) + 1e-06))
      p_val <- tryCatch(
        {
          t.test(val_1, val_2)$p.value
        },
        error = function(e) NA
      )

      c(BayesFactor = bf_val, Delta_psi = delta_psi, log2FC = log2FC, p.value = p_val)
    })

    res_df <- as.data.frame(do.call(rbind, res))
    res_df$padj <- p.adjust(res_df$p.value, method = "BH")
    res_df$polyA_ID <- rownames(psi_matrix)

    return(res_df)
  }

  compute_PSI <- function(cts, samples) {
    gene_total <- cts %>%
      group_by(gene_id) %>%
      summarise(across(where(is.numeric), sum, .names = "total_{.col}"), .groups = "drop")

    cts_usage <- left_join(cts, gene_total, by = "gene_id")

    usage <- cts_usage %>%
      mutate(across(.cols = all_of(samples$sample_id), .fns = ~ .x / get(paste0(
        "total_",
        cur_column()
      )), .names = "{.col}"))

    PSI <- usage %>%
      select(peak, gene_id, everything(), -starts_with("total_"))

    PSI <- as.data.frame(as.matrix(PSI))
    rownames(PSI) <- PSI$peak
    PSI <- PSI[, -c(1, 2)]

    return(PSI)
  }

  PSI <- compute_PSI(cts, samples)
  Res_SCAPE <- FindBF(
    psi_matrix = PSI, meta_data = samples, group_col = "condition", group1 = group1,
    group2 = group2
  )
  colnames(Res_SCAPE)[colnames(Res_SCAPE) == "polyA_ID"] <- "peak"
  return(Res_SCAPE)
}

DEAPA_PASTA <- function(cts, samples, PA2gene, background = NULL, ident.1, ident.2) {
  cts_mat <- as.matrix(cts[, -c(1, 2)])
  rownames(cts_mat) <- cts$peak
  seu <- CreateSeuratObject(
    counts = CreateAssayObject(counts = cts_mat), assay = "polyA",
    meta.data = samples
  )

  colnames(seu) <- seu$sample_id

  seu[["polyA"]]@meta.features <- PA2gene %>%
    tibble::as_tibble() %>%
    separate(peak, into = c("chr", "pos", "strand"), sep = ":", remove = FALSE) %>%
    tibble::column_to_rownames("peak") %>%
    .[rownames(seu[["polyA"]]), , drop = FALSE]

  Idents(seu) <- seu$condition

  CalcPolyAResiduals <- function(
    object, assay = "polyA", features = NULL, background = NULL,
    gene.names = "Gene_Symbol", min.counts.background = 5, min.variance = 0.1, sample.n = 1000,
    do.scale = FALSE, do.center = FALSE, residuals.max = NULL, residuals.min = NULL,
    number.bins = 30, verbose = TRUE
  ) {
    if (verbose) {
      message("Calculating background distribution")
    }

    if (is.null(features)) {
      features <- rownames(LayerData(object, assay = assay, layer = "counts"))
    }

    if (is.null(background)) {
      message("Using all cells in order to estimate background distribution")
      object$dummy <- "all"
      Idents(object) <- object$dummy
      background.use <- "all"
    } else {
      background.use <- background
      if (!(background %in% unique(Idents(object)))) {
        stop("background must be one of the Idents of seurat object")
      }
      message(paste0("Using ", background, " as background distribution"))
    }

    if (!(gene.names %in% colnames(object[[assay]]@meta.features))) {
      stop("Gene.names column not found in meta.features, please make sure
         you are specific gene.names correctly")
    }

    if (sum(is.na(object[[assay]]@meta.features[features, gene.names])) > 0) {
      features.no.anno <- features[is.na(object[[assay]]@meta.features[features, gene.names])]
      message(paste0("Removing ", length(features.no.anno), " sites without a gene annotation"))
      features <- setdiff(features, features.no.anno)
    }

    background.dist <- GetBackgroundDist(
      object = object, features = features, background = background.use,
      gene.names = gene.names, assay = assay, min.counts.background = min.counts.background
    )

    background.dist <- subset(background.dist, gene != "_-")
    background.dist <- subset(background.dist, gene != "_+")
    features.use <- background.dist$peak

    m <- LayerData(object = object, assay = assay, layer = "counts")
    m <- m[background.dist$peak, ]

    gene.sum <- rowsum(as.matrix(m), group = background.dist$gene)
    genes <- rownames(gene.sum)

    if (verbose) {
      message("Running Dirichlet Multionmial Regression")
    }

    ncells <- dim(object)[2]
    background.cells <- WhichCells(object, idents = background)
    m.background <- as.matrix(m[, background.cells], nrow = nrow(m))

    res <- lapply(genes, DirichletMultionmial,
      background.dist = background.dist, m.background = m.background,
      gene.sum = gene.sum, ncells = ncells
    )

    ec <- res[[1]]$ec
    var <- res[[1]]$var
    for (i in 2:length(res)) {
      if (!(is.null(res[[i]]))) {
        ec <- cbind(ec, res[[i]]$ec)
        var <- cbind(var, res[[i]]$var)
      }
    }

    ec <- t(ec)
    var <- t(var)
    colnames(ec) <- colnames(object)
    colnames(var) <- colnames(object)

    m <- m[rownames(ec), ]

    if (verbose) {
      message("Regularizing Dirichlet Multionmial Variance")
    }

    var.reg <- RegDMVar(
      ec = ec, var = var, m = m, m.background = m.background, background.dist = background.dist,
      gene.sum = gene.sum, background.cells = background.cells, min.variance = min.variance,
      number.bins = number.bins, sample.n = sample.n
    )

    residual.matrix <- (m - ec) / sqrt(var.reg)
    residual.matrix <- as.matrix(residual.matrix, nrow = nrow(residual.matrix))

    features.order <- rownames(residual.matrix)[order(match(
      rownames(residual.matrix),
      rownames(LayerData(object = object, assay = assay, layer = "counts"))
    ))]
    residual.matrix <- residual.matrix[features.order, ]
    residual.matrix <- scale(residual.matrix, center = do.center, scale = do.scale)
    if (!is.null(residuals.max)) {
      residual.matrix[residual.matrix > residuals.max] <- residuals.max
    }

    if (!is.null(residuals.min)) {
      residual.matrix[residual.matrix < residuals.min] <- residuals.min
    }

    DefaultAssay(object = object) <- assay

    LayerData(object, layer = "scale.data") <- residual.matrix
    object <- LogSeuratCommand(object = object)
  }

  GetBackgroundDist <- function(object, features, background, gene.names, assay, min.counts.background) {
    suppressMessages(nt.pseudo <- AverageExpression(object,
      features = features, assays = assay,
      slot = "counts"
    ))
    nt.pseudo <- data.frame(background = nt.pseudo[[1]][, background])
    nt.pseudo$background <- nt.pseudo$background * sum(Idents(object) == background)
    nt.pseudo$gene <- paste0(
      object[[assay]]@meta.features[features, gene.names], "_",
      object[[assay]]@meta.features[features, "strand"]
    )
    nt.pseudo$peak <- rownames(nt.pseudo)

    nt.pseudo <- nt.pseudo[nt.pseudo$background > min.counts.background, ]
    genes.use <- nt.pseudo$gene[duplicated(nt.pseudo$gene)]
    nt.pseudo <- nt.pseudo[nt.pseudo$gene %in% genes.use, ]

    if (length(genes.use) == 0) {
      stop("Found no genes with more than 2 features within a gene. Please make sure you are including
         all peaks within a gene you would like to include.")
    }

    tmp <- aggregate(nt.pseudo$background, list(nt.pseudo$gene), FUN = sum)
    colnames(tmp) <- c("gene", "sum")
    nt.pseudo <- merge(nt.pseudo, tmp, by = "gene")
    nt.pseudo$frac <- nt.pseudo$background / nt.pseudo$sum
    return(nt.pseudo)
  }

  DirichletMultionmial <- function(
    gene.test, background.dist, m.background, gene.sum,
    ncells
  ) {
    peaks <- background.dist$peak[background.dist$gene == gene.test]
    t <- m.background[rownames(m.background) %in% peaks, ]
    t <- t(t)
    fit <- try(compareFit <- suppressWarnings(MGLMfit(t, dist = "DM")), silent = TRUE)

    if (!inherits(fit, "try-error")) {
      param <- compareFit@estimate
      sum.p <- sum(param)
      n <- as.numeric(gene.sum[gene.test, ])
      expect.tmp <- data.frame(matrix(nrow = ncells, ncol = length(peaks)))
      var.tmp <- data.frame(matrix(nrow = ncells, ncol = length(peaks)))

      for (i in 1:length(peaks)) {
        expect.x <- n * param[i] / sum.p
        var.x <- expect.x * (1 - param[i] / sum.p) * (n + sum.p) / (1 + sum.p)
        expect.tmp[, i] <- expect.x
        var.tmp[, i] <- var.x
      }
      colnames(expect.tmp) <- peaks
      colnames(var.tmp) <- peaks
      return(list(ec = expect.tmp, var = var.tmp))
    }
  }

  RegDMVar <- function(
    ec, var, m, m.background, background.dist, gene.sum, background.cells,
    min.variance = min.variance, number.bins = number.bins, sample.n = 1000
  ) {
    expected.counts.df <- data.frame(expected.counts = matrix(ec, ncol = 1))
    expected.counts.df$actual <- matrix(m[rownames(ec), ], ncol = 1)
    expected.counts.df$md.var <- matrix(var, ncol = 1)

    background.dist.tmp <- background.dist[background.dist$peak %in% rownames(ec), ]
    tmp <- gene.sum[background.dist.tmp$gene, ]
    expected.counts.df$n <- matrix(tmp, ncol = 1)

    ec.background <- ec[, background.cells]
    ec.background <- matrix(ec.background, ncol = 1)
    ec.background <- data.frame(expected.counts = ec.background)
    ec.background$peak <- rownames(ec)
    ec.background$actual <- matrix(m.background[rownames(ec), ], ncol = 1)
    ec.background$md.var <- matrix(var[, background.cells], ncol = 1)

    tmp <- gene.sum[background.dist.tmp$gene, background.cells]
    ec.background$n <- matrix(tmp, ncol = 1)

    ec.background.sub <- ec.background[ec.background$n > 0, ]
    cutoff.ec <- quantile(ec.background.sub$expected.counts, 0.99)
    cutoff.n <- quantile(ec.background.sub$n, 0.99)
    max.n <- max(ec.background.sub$n[ec.background.sub$n < cutoff.n])
    max.ec <- max(ec.background.sub$expected.counts[ec.background.sub$expected.counts <
      cutoff.ec])

    min.n <- min(ec.background.sub$n[ec.background.sub$n < cutoff.n])
    min.ec <- min(ec.background.sub$expected.counts[ec.background.sub$expected.counts <
      cutoff.ec])

    lx <- number.bins
    ly <- number.bins
    n_step <- (max.n - min.n) / lx
    n_grid <- min.n + n_step * 0:lx
    ec_step <- (max.ec - min.ec) / ly
    ec_grid <- min.ec + ec_step * 0:ly

    tmp <- findInterval(ec.background.sub$expected.counts, ec_grid)
    tmp2 <- findInterval(ec.background.sub$n, n_grid)

    ec.background.sub$ec.bin <- tmp
    ec.background.sub$n.bin <- tmp2

    ec.background.sub$ec_n <- paste0(ec.background.sub$ec.bin, "_", ec.background.sub$n.bin)
    df.sub <- ec.background.sub[unlist(lapply(split(1:nrow(ec.background.sub), ec.background.sub$ec_n),
      sample_within_groups,
      sample.n = sample.n
    )), ]
    x.matrix <- matrix(cbind(df.sub$n, df.sub$expected.counts), ncol = 2)

    n_grid_midpoints <- calculate_midpoints(min.n, max.n, lx)
    ec_grid_midpoints <- calculate_midpoints(min.ec, max.ec, ly)

    grid <- matrix(cbind(rep(n_grid_midpoints, length(ec_grid_midpoints)), rep(NA, length(n_grid_midpoints))),
      ncol = 2
    )
    grid[, 2] <- rep(ec_grid_midpoints, each = length(n_grid_midpoints))

    mh <- kreg(x = x.matrix, y = df.sub$md.var, grid = grid)
    grid.var <- data.frame(reg.var = mh$y)
    grid.out <- mh$x
    colnames(grid.out) <- c("n", "ec")
    grid.var <- cbind(grid.var, grid.out)
    grid.var$n_bin <- rep(1:length(n_grid_midpoints), each = length(ec_grid_midpoints))
    grid.var$ec_bin <- rep(1:length(ec_grid_midpoints), length(n_grid_midpoints))
    grid.var$ec_n <- paste0(grid.var$ec_bin, "_", grid.var$n_bin)

    expected.counts.df$ec.bin <- findInterval(expected.counts.df$expected.counts, ec_grid)
    expected.counts.df$n.bin <- findInterval(expected.counts.df$n, n_grid)
    expected.counts.df$ec_n <- paste0(expected.counts.df$ec.bin, "_", expected.counts.df$n.bin)

    t3 <- left_join(expected.counts.df, grid.var, by = "ec_n")
    t3$reg.var[is.na(t3$reg.var)] <- t3$md.var[is.na(t3$reg.var)]
    t3$reg.var.new <- t3$reg.var
    t3$reg.var.new[t3$reg.var < min.variance] <- min.variance
    var.fit <- matrix(t3$reg.var.new, nrow = nrow(ec), ncol = ncol(ec))
    return(var.fit)
  }

  calculate_midpoints <- function(a, b, n_intervals) {
    width <- (b - a) / n_intervals
    first_point <- a + width / 2
    midpoints <- seq(first_point, by = width, length.out = n_intervals)
    return(midpoints)
  }

  sample_within_groups <- function(x, sample.n) {
    if (length(x) <= sample.n) {
      return(x)
    }
    x[x %in% sample(x, sample.n)]
  }

  FindDifferentialPolyA <- function(
    object, assay = "polyA", ident.1, ident.2, features = NULL,
    covariates = NULL, gene.names = "Gene_Symbol"
  ) {
    if (dim(LayerData(object, layer = "scale.data", assay = assay))[1] == 0) {
      stop("No features found in scale.data layer for specified assay. Run CalcPolyAResiduals prior to FindPolyASites")
    }

    if (!(gene.names %in% colnames(object[[assay]][[]]))) {
      stop("Gene.names column not found in meta.features, please make sure
         you are specific gene.names correctly")
    }

    if (!(ident.1 %in% unique(Idents(object)))) {
      stop("ident.1 not found in object")
    }
    df <- data.frame(ident = Idents(object))

    if (!is.null(covariates)) {
      for (i in 1:length(covariates)) {
        if (is.na(match(covariates[[i]], colnames(object[[]])))) {
          stop("Covariates are not found in meta data, please make sure you are specifying correctly.")
        }
        df[, i + 1] <- object[[]][, match(covariates[[i]], colnames(object[[]]))]
      }
      colnames(df) <- c("ident", covariates)
    }

    features <- features %||% rownames(x = object[[assay]]@scale.data)
    r.matrix <- object[[assay]]@scale.data
    df$ident <- relevel(df$ident, ref = ident.2)

    sub <- subset(df, ident %in% c(ident.1, ident.2))
    r.matrix.sub <- r.matrix[features, rownames(sub)]

    all.models <- lapply(X = 1:nrow(x = r.matrix.sub), FUN = function(i) {
      sub$residuals <- as.numeric(r.matrix.sub[i, ])
      model <- lm(residuals ~ ., data = sub)

      to_return <- data.frame(summary(model)$coefficients)
      to_return$coefficients <- rownames(to_return)
      colnames(to_return) <- c("Estimate", "std_error", "t", "p.value", "coefficient")
      to_return$peak <- rownames(r.matrix.sub)[i]
      return(to_return)
    })
    results <- do.call(rbind, all.models)
    main.effects <- results[grep("ident", results$coefficient), ]

    gene.idx <- match(gene.names, colnames(object[[assay]][[]]))
    main.effects$symbol <- object[[assay]][[]][main.effects$peak, gene.idx]

    features.all.genes <- rownames(object[[assay]][[]][object[[assay]][[]][[gene.names]] %in%
      unique(main.effects$symbol), ])
    features.all.genes <- intersect(features.all.genes, rownames(LayerData(object[[assay]],
      layer = "scale.data"
    )))

    percent.1 <- percentage.usage(object,
      assay = assay, cells = WhichCells(object, idents = ident.1),
      features = features.all.genes, gene.names = gene.names
    )
    main.effects$percent.1 <- percent.1[main.effects$peak]
    percent.2 <- percentage.usage(object,
      assay = assay, cells = WhichCells(object, idents = ident.2),
      features = features.all.genes, gene.names = gene.names
    )
    main.effects$percent.2 <- percent.2[main.effects$peak]
    main.effects$padj <- main.effects$p.value * nrow(object[[assay]]@scale.data)
    main.effects$padj[main.effects$padj > 1] <- 1

    rownames(main.effects) <- main.effects$peak
    colnames(main.effects)[colnames(main.effects) == "symbol"] <- "gene_id"
    main.effects.return <- main.effects[, c(
      "Estimate", "p.value", "padj", "percent.1",
      "percent.2", "gene_id"
    )]
    main.effects.return <- main.effects %>%
      tibble::rownames_to_column("polyA_ID") %>%
      select(polyA_ID, Estimate, p.value, padj, percent.1, percent.2, gene_id) %>%
      arrange(gene_id, polyA_ID, Estimate, p.value, padj, percent.1, percent.2)

    main.effects.return <- main.effects.return[with(main.effects.return, order(
      padj,
      -Estimate
    )), ]
    return(main.effects.return)
  }

  percentage.usage <- function(object, assay = "polyA", cells, features, gene.names = "Gene_Symbol") {
    df <- data.frame(peak = features)
    meta <- object[[assay]]@meta.features
    df$symbol <- meta[features, gene.names]
    df$counts1 <- rowSums(object[[assay]]@counts[df$peak, cells])
    sum1 <- aggregate(df$counts1, by = list(gene = df$symbol), FUN = sum)
    colnames(sum1) <- c("symbol", "sum")
    df <- merge(df, sum1, by = "symbol")
    df$frac <- df$counts1 / df$sum
    rownames(df) <- df$peak
    df <- df[features, ]
    df$frac[df$sum == 0] <- 0
    v <- as.vector(df$frac)
    names(v) <- features
    return(v)
  }

  seu <- CalcPolyAResiduals(
    object = seu, assay = "polyA", gene.names = "gene_id", background = background,
    do.center = TRUE, do.scale = TRUE, verbose = TRUE
  )
  Idents(seu) <- seu$condition
  ident.1 <- ident.1
  ident.2 <- ident.2
  Res_PASTA <- FindDifferentialPolyA(
    object = seu, assay = "polyA", ident.1 = ident.1,
    ident.2 = ident.2, gene.names = "gene_id"
  )
  colnames(Res_PASTA)[colnames(Res_PASTA) == "p.value"] <- "pvalue"
  colnames(Res_PASTA)[colnames(Res_PASTA) == "polyA_ID"] <- "peak"
  return(Res_PASTA)
}

DEAPA_PASTA_chunked <- function(
  counts, samples, PA2gene, background = NULL, ident.1, ident.2,
  max_cells_per_chunk = 4000L, seed = 1L
) {
  stopifnot(ncol(counts) == nrow(samples))
  if (is.null(colnames(counts))) {
    stop("counts must have cell column names")
  }
  samples <- as.data.frame(samples, stringsAsFactors = FALSE)
  rownames(samples) <- samples$sample_id
  counts <- counts[, samples$sample_id, drop = FALSE]

  n_chunks <- max(1L, ceiling(nrow(samples) / as.integer(max_cells_per_chunk)))
  set.seed(seed)
  chunk_id <- integer(nrow(samples))
  for (grp in unique(samples$condition)) {
    idx <- which(samples$condition == grp)
    idx <- sample(idx, length(idx))
    chunk_id[idx] <- rep(seq_len(n_chunks), length.out = length(idx))
  }

  chunk_results <- vector("list", n_chunks)
  chunk_sizes <- integer(n_chunks)
  for (k in seq_len(n_chunks)) {
    cells <- samples$sample_id[chunk_id == k]
    chunk_sizes[k] <- length(cells)
    message(sprintf("PASTA memory-safe chunk %d/%d: %d cells", k, n_chunks, length(cells)))
    chunk_mat <- counts[, cells, drop = FALSE]

    chunk_cts <- data.frame(
      peak = rownames(chunk_mat), gene_id = PA2gene$gene_id[match(
        rownames(chunk_mat),
        PA2gene$peak
      )], as.data.frame(as.matrix(chunk_mat), check.names = FALSE), check.names = FALSE,
      stringsAsFactors = FALSE
    )
    chunk_results[[k]] <- DEAPA_PASTA(chunk_cts, samples[cells, , drop = FALSE], PA2gene,
      background = background, ident.1 = ident.1, ident.2 = ident.2
    )
    rm(chunk_mat, chunk_cts)
    gc(verbose = FALSE)
  }

  if (n_chunks == 1L) {
    return(chunk_results[[1]])
  }
  # Combine chunks with signed, size-weighted Stouffer statistics.
  stacked <- do.call(rbind, lapply(seq_along(chunk_results), function(k) {
    z <- chunk_results[[k]]
    z$.chunk <- k
    z$.weight <- chunk_sizes[k]
    z
  }))
  by_peak <- split(stacked, stacked$peak)
  combined <- lapply(by_peak, function(z) {
    p <- pmin(pmax(as.numeric(z$pvalue), .Machine$double.xmin), 1)
    direction <- sign(as.numeric(z$Estimate))
    direction[direction == 0] <- 1
    w <- sqrt(as.numeric(z$.weight))
    zi <- stats::qnorm(p / 2, lower.tail = FALSE) * direction
    zc <- sum(w * zi, na.rm = TRUE) / sqrt(sum(w[is.finite(zi)]^2))
    ww <- as.numeric(z$.weight) / sum(as.numeric(z$.weight))
    data.frame(
      peak = z$peak[1], Estimate = sum(ww * as.numeric(z$Estimate), na.rm = TRUE),
      pvalue = 2 * stats::pnorm(-abs(zc)), percent.1 = sum(ww * as.numeric(z$percent.1),
        na.rm = TRUE
      ), percent.2 = sum(ww * as.numeric(z$percent.2), na.rm = TRUE),
      gene_id = as.character(z$gene_id[1]), stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, combined)
  rownames(out) <- NULL
  out$padj <- stats::p.adjust(out$pvalue, method = "BH")
  out <- out[, c("peak", "Estimate", "pvalue", "padj", "percent.1", "percent.2", "gene_id")]
  out[order(out$padj, -out$Estimate), , drop = FALSE]
}


run_movAPA <- function(cts_path = NULL, samples_path = NULL, pacds_rds = NULL, conds = c(
                         "Atrichoblast",
                         "Trichoblast"
                       ), out_rds = NULL, cts_data = NULL, samples_data = NULL, pacds = NULL, methods = NULL) {
  suppressPackageStartupMessages({
    library(movAPA)
    library(dplyr)
    library(stringr)
  })

  cov_19 <- if (is.null(cts_data)) {
    read.csv(cts_path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    as.data.frame(cts_data, check.names = FALSE)
  }
  cov_samples <- if (is.null(samples_data)) {
    read.csv(samples_path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    as.data.frame(samples_data, check.names = FALSE)
  }
  PACds <- if (is.null(pacds)) {
    readRDS(pacds_rds)
  } else {
    pacds
  }

  available_methods <- c("RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD")
  if (is.null(methods)) {
    methods <- available_methods
  }
  methods <- unique(as.character(methods))
  unknown_methods <- setdiff(methods, available_methods)
  if (length(unknown_methods)) {
    stop("Unknown movAPA methods: ", paste(unknown_methods, collapse = ", "))
  }
  if (!length(methods)) {
    return(list())
  }

  if (!"sample_id" %in% names(cov_samples) && ncol(cov_samples) >= 3) {
    cov_samples <- cov_samples[, -1, drop = FALSE]
  }

  cov_samples$sample_id <- make.names(as.character(cov_samples$sample_id), unique = TRUE)
  colnames(PACds@counts) <- make.names(colnames(PACds@counts), unique = TRUE)

  PACds_sub <- PACds[rownames(PACds@counts) %in% cov_19$peak, colnames(PACds@counts) %in%
    cov_samples$sample_id]

  rownames(cov_samples) <- cov_samples$sample_id

  common_samples <- intersect(cov_samples$sample_id, colnames(PACds_sub@counts))
  cov_samples <- cov_samples[common_samples, , drop = FALSE]
  PACds_sub@counts <- PACds_sub@counts[, common_samples, drop = FALSE]
  PACds_sub@colData <- cov_samples
  PACds_sub@colData$condition <- factor(PACds_sub@colData$condition, levels = conds)

  needs_3utr_ds <- any(methods %in% c("RUD", "sRUD", "RUP", "PSI", "wPSI", "LinearTD"))
  ds <- if (needs_3utr_ds) {
    get3UTRAPAds(PACds_sub, sortPA = TRUE)
  } else {
    NULL
  }

  .wilcox2 <- function(mtx) {
    gA <- rownames(ds@colData)[ds@colData$condition == conds[1]]
    gB <- rownames(ds@colData)[ds@colData$condition == conds[2]]
    a <- t(apply(mtx, 1, function(x) {
      xa <- x[gA]
      xb <- x[gB]
      if (length(na.omit(xa)) < 1 || length(na.omit(xb)) < 1) {
        return(c(p = NA, delta = NA))
      }
      c(p = suppressWarnings(wilcox.test(xa, xb, exact = FALSE)$p.value), delta = median(xb,
        na.rm = TRUE
      ) - median(xa, na.rm = TRUE))
    }))
    a <- as.data.frame(a)
    a$padj <- p.adjust(a$p, "BH")
    a$change <- ifelse(a$delta > 0, "1", "-1")
    a
  }

  res <- list()
  if ("RUD" %in% methods) {
    res$RUD <- .wilcox2(movAPAindex(ds, method = "rud"))
  }
  if ("sRUD" %in% methods) {
    res$sRUD <- .wilcox2(movAPAindex(get3UTRAPApd(PACds_sub), method = "smart", sRUD.oweight = FALSE))
  }
  if ("RUP" %in% methods) {
    res$RUP <- .wilcox2(movAPAindex(ds, method = "rup"))
  }
  if ("PSI" %in% methods) {
    res$PSI <- .wilcox2(movAPAindex(ds, method = "psi"))
  }
  if ("wPSI" %in% methods) {
    res$wPSI <- .wilcox2(movAPAindex(ds, method = "wpsi"))
  }

  if ("LinearTD" %in% methods) {
    LinearTD <- {
      ds_ab3u <- subsetPACds(ds, group = "condition", conds = conds, pool = TRUE, clearPAT = 1)
      as.data.frame(movUTRtrend(
        ds_ab3u, group = "condition", method = "linearTrend",
        avgPACtag = 5, avgGeneTag = 10
      )@fullList[[paste0(conds[2], ".", conds[1])]])
    }
    res$LinearTD <- LinearTD
  }

  res <- res[methods]

  if (!is.null(out_rds)) {
    saveRDS(res, out_rds)
  }
  return(res)
}

run_DEAPAfisher_pac <- function(pac, samples_tsv, groups) {
  library(movAPA)
  library(data.table)

  library(dplyr)

  fisher_test_by_cell_type <- function(mtx, cell_type_map, conditions = groups) {
    if (ncol(mtx) <= 1) {
      warning("Skipping a gene with only one pA site")
      return(NULL)
    }

    cell_type_map <- cell_type_map[rownames(mtx), ]

    row_name <- cell_type_map[, 2]
    mtx <- apply(mtx, 2, as.numeric)
    rownames(mtx) <- row_name

    ct_mtx <- rowsum(mtx, group = rownames(mtx))

    ct_mtx <- ct_mtx[conditions, ]

    if (any(rowSums(ct_mtx) == 0)) {
      warning("All sites have zero counts in a condition; skipping this gene")
      temp <- data.frame(pa.num = ncol(ct_mtx), odds.ratio = NA, fisher.p = NA)
    } else {
      if (ncol(ct_mtx) == 2) {
        test.res <- fisher.test(ct_mtx, simulate.p.value = TRUE)

        temp <- data.frame(
          pa.num = ncol(ct_mtx), odds.ratio = test.res$estimate,
          fisher.p = test.res$p.value
        )
      } else if (ncol(ct_mtx) >= 3) {
        test.res <- fisher.test(ct_mtx, simulate.p.value = TRUE)

        temp <- data.frame(pa.num = ncol(mtx), odds.ratio = NA, fisher.p = test.res$p.value)
      }
    }

    return(temp)
  }

  cell.anno <- read.csv2(samples_tsv, sep = "\t")

  loc <- match(pac@colData$sample_id, cell.anno$sample_id)
  pac@colData$condition <- cell.anno$condition[loc]

  counts <- pac@counts

  gene_pas_map <- list()

  tx2gene <- data.frame(gene_id = pac@anno$gene)

  unique_genes <- unique(tx2gene$gene_id)
  unique_genes <- unique(pac@anno$gene)

  for (gene in unique_genes) {
    pas <- pac@anno$peak[pac@anno$gene == gene]
    gene_pas_map[[gene]] <- pas
  }

  counts <- t(counts)

  grouped_cts <- lapply(gene_pas_map, function(cols) {
    counts[, cols, drop = FALSE]
  })

  cell_type_map <- as.data.frame(pac@colData)

  res <- data.frame()

  for (i in 1:length(grouped_cts)) {
    gene_name <- names(grouped_cts)[i]

    temp.res <- fisher_test_by_cell_type(
      mtx = grouped_cts[[i]], cell_type_map = cell_type_map,
      conditions = groups
    )
    if (is.null(temp.res)) {
      next
    }

    temp.res$gene <- gene_name
    temp.res <- temp.res[, c("gene", "pa.num", "odds.ratio", "fisher.p")]
    res <- rbind(res, temp.res)

    row.names(res) <- NULL
  }

  res$p.adj <- p.adjust(res$fisher.p, method = "fdr")
  res
}

run_DEPAfisher_pac <- function(pac, samples_tsv, groups) {
  if (length(groups) != 2L) {
    stop("groups must contain exactly two conditions")
  }
  cell_anno <- read.csv2(samples_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("sample_id", "condition") %in% colnames(cell_anno))) {
    stop("samples_tsv must contain sample_id and condition")
  }

  pac_samples <- as.character(pac@colData$sample_id)
  loc <- match(pac_samples, cell_anno$sample_id)
  if (anyNA(loc)) {
    stop("Some PAC sample IDs are missing from samples_tsv")
  }
  pac@colData$condition <- cell_anno$condition[loc]

  counts_t <- t(as.data.frame(as.matrix(pac@counts), check.names = FALSE))
  tx2gene <- data.frame(
    peak = as.character(pac@anno$peak), gene_id = as.character(pac@anno$gene),
    stringsAsFactors = FALSE
  )
  if (!all(tx2gene$peak %in% colnames(counts_t))) {
    stop("PAC annotation peaks do not match count row names")
  }

  fisher_one_peak <- function(mtx) {
    sample_condition <- pac@colData$condition[match(rownames(mtx), pac_samples)]
    if (anyNA(sample_condition)) {
      stop("Count samples cannot be matched to PAC colData")
    }
    grouped <- rowsum(mtx, group = sample_condition, reorder = FALSE)
    if (!all(groups %in% rownames(grouped))) {
      stop("Requested groups are missing from sample annotations")
    }
    grouped <- grouped[groups, , drop = FALSE]
    if (any(rowSums(grouped) == 0)) {
      return(data.frame(odds.ratio = NA_real_, fisher.p = NA_real_))
    }
    test <- stats::fisher.test(grouped, simulate.p.value = TRUE)
    data.frame(odds.ratio = unname(test$estimate), fisher.p = test$p.value)
  }

  result <- lapply(unique(tx2gene$gene_id), function(gene) {
    gene_peaks <- tx2gene$peak[tx2gene$gene_id == gene]
    if (length(gene_peaks) < 2L) {
      return(NULL)
    }
    do.call(rbind, lapply(seq_along(gene_peaks), function(i) {
      current_peak <- gene_peaks[i]
      other_peaks <- gene_peaks[-i]
      current_expr <- counts_t[, current_peak, drop = FALSE]
      other_expr <- matrix(Matrix::rowSums(counts_t[, other_peaks, drop = FALSE]),
        ncol = 1L, dimnames = list(rownames(counts_t), paste0("Other_", gene, "_PAs"))
      )
      test_result <- fisher_one_peak(cbind(current_expr, other_expr))
      data.frame(
        peak = current_peak, gene_id = gene, odds.ratio = test_result$odds.ratio,
        fisher.p = test_result$fisher.p, stringsAsFactors = FALSE
      )
    }))
  })

  result <- Filter(Negate(is.null), result)
  if (!length(result)) {
    return(data.frame(
      peak = character(), gene_id = character(), odds.ratio = numeric(),
      fisher.p = numeric(), padj = numeric()
    ))
  }
  result <- do.call(rbind, result)
  rownames(result) <- NULL
  result$padj <- stats::p.adjust(result$fisher.p, method = "fdr")
  result
}

export_anno_tsv <- function(pacd, out_anno) {
  anno <- as.data.frame(pacd@anno)

  if (!"peak" %in% colnames(anno)) {
    need_make_peak <- c("chr", "coord", "strand")
    if (!all(need_make_peak %in% colnames(anno))) {
      stop("anno needs peak or chr/coord/strand to generate peak IDs")
    }
    anno$peak <- paste(anno$chr, anno$coord, anno$strand, sep = ":")
  }

  need <- c("peak", "gene", "strand", "coord")
  if (!all(need %in% colnames(anno))) {
    stop("anno is missing required columns: ", paste(setdiff(need, colnames(anno)), collapse = ", "))
  }

  anno2 <- anno[, need, drop = FALSE]
  write.table(anno2, out_anno, sep = "\t", quote = FALSE, row.names = FALSE)
}

run_one_labrat_current <- function(
  dataset_name, pseudo_counts, pseudo_samples, pacd, out_root,
  py_script, py_bin = Sys.which("python"), conditionA = NULL, conditionB = NULL
) {
  if (!nzchar(py_bin)) {
    stop("Python was not found; supply py_bin explicitly")
  }

  pseudo_counts <- as.data.frame(pseudo_counts, check.names = FALSE)
  pseudo_samples <- as.data.frame(pseudo_samples, check.names = FALSE)

  out_dir <- file.path(out_root, dataset_name, "LABRAT_run")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cts_tsv <- file.path(out_dir, "cts.tsv")

  must_cols <- c("peak", "gene_id")
  if (!all(must_cols %in% colnames(pseudo_counts))) {
    stop(dataset_name, ": pseudo_counts is missing columns: ", paste(setdiff(
      must_cols,
      colnames(pseudo_counts)
    ), collapse = ", "))
  }

  pseudo_counts2 <- pseudo_counts[, c("gene_id", "peak", setdiff(
    colnames(pseudo_counts),
    c("gene_id", "peak")
  )), drop = FALSE]

  write.table(pseudo_counts2, cts_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

  samples_tsv <- file.path(out_dir, "samples.tsv")

  if (!all(c("sample_id", "condition") %in% colnames(pseudo_samples))) {
    stop(dataset_name, ": pseudo_samples must contain sample_id and condition")
  }

  write.table(pseudo_samples, samples_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

  anno_tsv <- file.path(out_dir, "anno.tsv")
  export_anno_tsv(pacd, anno_tsv)

  cond_levels <- unique(as.character(pseudo_samples$condition))
  if (length(cond_levels) != 2) {
    stop(dataset_name, ": pseudo_samples must have two conditions; found: ", paste(cond_levels,
      collapse = ", "
    ))
  }

  if (is.null(conditionA)) {
    conditionA <- cond_levels[1]
  }
  if (is.null(conditionB)) {
    conditionB <- cond_levels[2]
  }

  out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
  cts_tsv <- normalizePath(cts_tsv, winslash = "/", mustWork = TRUE)
  samples_tsv <- normalizePath(samples_tsv, winslash = "/", mustWork = TRUE)
  anno_tsv <- normalizePath(anno_tsv, winslash = "/", mustWork = TRUE)
  py_script <- normalizePath(py_script, winslash = "/", mustWork = TRUE)
  old <- getwd()
  setwd(out_dir)
  on.exit(setwd(old), add = TRUE)

  t0 <- Sys.time()

  args <- c(
    "--cts", cts_tsv, "--anno", anno_tsv, "--samples", samples_tsv, "--conditionA",
    conditionA, "--conditionB", conditionB, "--librarytype", "3pseq", "--lengthfilter",
    "25"
  )

  cmd <- paste(shQuote(py_bin), shQuote(py_script), paste(shQuote(args), collapse = " "))
  log <- system2(py_bin, shQuote(c(py_script, args)), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status")) && attr(log, "status") != 0L) {
    stop("LABRAT Python failed: ", paste(log, collapse = "\n"))
  }

  t1 <- Sys.time()

  result_file <- file.path(out_dir, "LABRAT.psis.pval")
  if (!file.exists(result_file)) {
    stop(
      dataset_name, ": Result file was not generated: ", result_file, "\nLog:\n",
      paste(log, collapse = "\n")
    )
  }

  res <- read.table(result_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

  list(
    result = res, time_sec = as.numeric(difftime(t1, t0, units = "secs")), cmd = cmd,
    log = log, files = list(
      cts_tsv = cts_tsv, anno_tsv = anno_tsv, samples_tsv = samples_tsv,
      py_script = py_script, result_file = result_file
    )
  )
}


# Summarize sites by minimum adjusted p-value or maximum Bayes factor.
DEPA2DEAPA_one <- function(df, PA2gene, method_name = "") {
  if (is.null(df)) {
    return(NULL)
  }
  if (is.list(df) && !is.data.frame(df) && !is.null(df$error)) {
    return(df)
  }
  if (!is.data.frame(df)) {
    return(list(error = "Result is not a data.frame"))
  }

  names(df) <- tolower(names(df))
  if (!"gene_id" %in% names(df)) {
    if ("gene" %in% names(df)) {
      df$gene_id <- as.character(df$gene)
    } else if ("peak" %in% names(df)) {
      df$gene_id <- PA2gene$gene_id[match(as.character(df$peak), PA2gene$peak)]
    } else {
      return(list(error = "Result needs gene_id, gene or peak for gene-level conversion"))
    }
  }
  df <- df[!is.na(df$gene_id) & nzchar(as.character(df$gene_id)), , drop = FALSE]
  if (!nrow(df)) {
    return(data.frame(gene_id = character()))
  }

  if (grepl("scape", method_name, ignore.case = TRUE) && "bayesfactor" %in% names(df)) {
    out <- dplyr::summarise(dplyr::group_by(df, gene_id), BayesFactor = if (all(is.na(bayesfactor))) {
      NA_real_
    } else {
      max(bayesfactor, na.rm = TRUE)
    }, n_peaks = dplyr::n(), .groups = "drop")
    return(out)
  }

  adjusted_candidates <- c("padj", "p.adj", "adj_pvalue", "adj.p.val", "fdr")
  raw_candidates <- c("pvalue", "p.value", "pval", "fisher.p", "p_value")
  p_col <- adjusted_candidates[adjusted_candidates %in% names(df)][1]
  if (is.na(p_col)) {
    raw_col <- raw_candidates[raw_candidates %in% names(df)][1]
    if (is.na(raw_col)) {
      return(list(error = "No recognized significance column in result"))
    }
    df$padj_depa2deapa <- stats::p.adjust(as.numeric(df[[raw_col]]), method = "BH")
    p_col <- "padj_depa2deapa"
  }

  p_values <- suppressWarnings(as.numeric(df[[p_col]]))
  df$.depa_padj <- p_values
  dplyr::summarise(dplyr::group_by(df, gene_id), padj = if (all(is.na(.depa_padj))) {
    NA_real_
  } else {
    min(.depa_padj, na.rm = TRUE)
  }, n_peaks = dplyr::n(), peaks = if ("peak" %in% names(df)) {
    paste(unique(peak), collapse = ";")
  } else {
    NA_character_
  }, .groups = "drop")
}

DEPA2DEAPA_list <- function(DEPA_results, PA2gene) {
  stats::setNames(lapply(names(DEPA_results), function(nm) {
    DEPA2DEAPA_one(DEPA_results[[nm]], PA2gene, method_name = nm)
  }), paste0(names(DEPA_results), "_DEPA2DEAPA"))
}
