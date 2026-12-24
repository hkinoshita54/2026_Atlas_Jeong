# Harmonize gene symbols in an unprocessed Seurat object.
# Requires a single joined counts layer.
# Recreates the Seurat object; existing analyses and other assays are not preserved.
# Ambiguous/unmapped symbols retain their original names.
# Duplicate final symbols are collapsed by summing counts.

harmonize_symbols <- function(seu, assay = "RNA", species = "human") {
  
  # Require a single counts layer
  layers <- Layers(seu, assay = assay, search = "^counts")
  if (length(layers) != 1L) {
    stop("Expected one counts layer.")
  }
  
  counts <- LayerData(seu, assay = assay, layer = "counts")
  original <- rownames(counts)
  
  # Check gene symbols
  chk <- HGNChelper::checkGeneSymbols(
    original,
    species = species,
    unmapped.as.na = TRUE
  )
  
  new_symbols <- chk$Suggested.Symbol
  
  # Identify ambiguous and unmapped symbols
  ambiguous <- !is.na(new_symbols) &
    grepl(" /// ", new_symbols, fixed = TRUE)
  
  unmapped <- is.na(new_symbols)
  
  # Create report
  issues <- data.frame(
    original = original[ambiguous | unmapped],
    suggested = new_symbols[ambiguous | unmapped],
    status = ifelse(
      ambiguous[ambiguous | unmapped],
      "ambiguous", "unmapped"
    )
  )
  
  # Print summary
  message("Ambiguous symbols: ", sum(ambiguous))
  message("Unmapped symbols: ", sum(unmapped))
  
  message("\nAmbiguous mappings:")
  print(issues[issues$status == "ambiguous", ],
        row.names = FALSE)
  
  message("\nUnmapped symbols (first 20):")
  print(head(issues[issues$status == "unmapped", ], 20),
        row.names = FALSE)
  
  # Retain original symbols when mapping is uncertain
  new_symbols[ambiguous | unmapped] <-
    original[ambiguous | unmapped]
  
  # Collapse duplicated symbols
  f <- factor(new_symbols, levels = unique(new_symbols))
  
  G <- Matrix::sparseMatrix(
    i = seq_along(f),
    j = as.integer(f),
    x = 1,
    dims = c(length(f), nlevels(f)),
    dimnames = list(original, levels(f))
  )
  
  collapsed <- Matrix::t(G) %*% counts
  
  message("Symbols changed: ",
          sum(new_symbols != original))
  message("Duplicate rows collapsed: ",
          length(original) - nrow(collapsed))
  
  # Recreate Seurat object
  seu_new <- CreateSeuratObject(
    counts = collapsed,
    assay = assay,
    project = Project(seu),
    meta.data = seu[[]]
  )
  
  # Recalculate QC metrics after gene collapsing
  seu_new[[paste0("nFeature_", assay)]] <-
    Matrix::colSums(collapsed > 0)
  
  seu_new[[paste0("nCount_", assay)]] <-
    Matrix::colSums(collapsed)
  
  # Store reports for later inspection
  seu_new@misc$symbol_issues <- issues
  seu_new@misc$symbol_mapping <- data.frame(
    original = original,
    suggested = chk$Suggested.Symbol,
    final = new_symbols
  )
  
  return(seu_new)
}
