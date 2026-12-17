# Two omics feature constructions written as tidymodels recipe steps, as an analyst without pipeML would write them
# to learn the features inside each resample (Supplementary File 1 of the paper, used in R3.Rmd).
#
#   step_deg()   genes selected by differential expression (limma) between the two classes
#   step_wgcna() WGCNA module eigengenes
#
# Each step has two parts:
#   - ANALYSIS: what the features are (fit on training samples, projection of other samples). This code is needed in
#     any framework.
#   - TIDYMODELS: what tidymodels needs to run it inside a recipe: the step constructor, prep() and bake() methods,
#     print() and tidy() methods, tunable() and one dials parameter per tunable argument, required_pkgs(), and the
#     S3 registration (outside a package).
# Data: one data frame, samples in rows, one column per gene (log expression) and the outcome (a factor).

# =====================================================================================================================
# Shared helpers
# =====================================================================================================================

# ---- ANALYSIS ----

# Genes with the highest variance across the samples of X (samples x genes)
top_variable <- function(X, n) {
  v <- apply(X, 2, stats::var)
  names(sort(v, decreasing = TRUE))[seq_len(min(n, ncol(X)))]
}

# limma between the two classes of y: table of all the genes sorted by p-value (t statistic and logFC)
limma_table <- function(X, y) {
  design <- stats::model.matrix(~ y)
  fit <- limma::eBayes(limma::lmFit(t(X), design))
  de <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")
  data.frame(gene = rownames(de), logFC = de$logFC, t = de$t, p_value = de$P.Value, row.names = NULL)
}

# ---- TIDYMODELS ----

# Columns of the step as a samples x genes matrix. Recipes pass tibbles, which have no sample names: the rows are
# named so that tools that match samples by name keep them
as_gene_matrix <- function(data, columns) {
  X <- as.matrix(as.data.frame(data)[, columns, drop = FALSE])
  rownames(X) <- paste0("sample", seq_len(nrow(X)))
  X
}

# Outcome of the training data (the step needs it to select genes; bake() never gets it)
recipe_outcome <- function(training, info) {
  outcome <- info$variable[info$role == "outcome"]
  if (length(outcome) != 1) stop("The recipe needs one outcome.")
  factor(training[[outcome]])
}

# Replaces the gene columns of new_data by the new features
swap_columns <- function(new_data, columns, features) {
  new_data <- new_data[, setdiff(names(new_data), columns), drop = FALSE]
  dplyr::bind_cols(new_data, tibble::as_tibble(as.data.frame(features), .name_repair = "minimal"))
}

# =====================================================================================================================
# 1. Differentially expressed genes (limma)
# =====================================================================================================================

# ---- ANALYSIS ----

deg_fit <- function(X, y, n_genes) {
  de <- limma_table(X, y)
  list(de = de, genes = de$gene[seq_len(min(n_genes, nrow(de)))])
}

deg_project <- function(fitted, X) X[, fitted$genes, drop = FALSE]

# ---- TIDYMODELS ----

step_deg <- function(recipe, ..., role = "predictor", trained = FALSE, n_genes = 50, columns = NULL, fitted = NULL,
                     skip = FALSE, id = recipes::rand_id("deg")) {
  recipes::add_step(recipe, step_deg_new(terms = rlang::enquos(...), role = role, trained = trained,
                                         n_genes = n_genes, columns = columns, fitted = fitted, skip = skip, id = id))
}

step_deg_new <- function(terms, role, trained, n_genes, columns, fitted, skip, id) {
  recipes::step(subclass = "deg", terms = terms, role = role, trained = trained, n_genes = n_genes,
                columns = columns, fitted = fitted, skip = skip, id = id)
}

prep.step_deg <- function(x, training, info = NULL, ...) {
  columns <- recipes::recipes_eval_select(x$terms, training, info)
  fitted <- deg_fit(as_gene_matrix(training, columns), recipe_outcome(training, info), x$n_genes)
  step_deg_new(terms = x$terms, role = x$role, trained = TRUE, n_genes = x$n_genes, columns = columns,
               fitted = fitted, skip = x$skip, id = x$id)
}

bake.step_deg <- function(object, new_data, ...) {
  swap_columns(new_data, object$columns, deg_project(object$fitted, as_gene_matrix(new_data, object$columns)))
}

print.step_deg <- function(x, width = max(20, options()$width - 30), ...) {
  cat("Top", x$n_genes, "differentially expressed genes (limma)\n")
  invisible(x)
}

tidy.step_deg <- function(x, ...) {
  if (!x$trained) return(tibble::tibble(gene = character(), logFC = double(), t = double(), p_value = double(),
                                        selected = logical(), id = character()))
  tibble::tibble(x$fitted$de, selected = x$fitted$de$gene %in% x$fitted$genes, id = x$id)
}

tunable.step_deg <- function(x, ...) {
  tibble::tibble(name = "n_genes", call_info = list(list(pkg = NULL, fun = "deg_n_genes")), source = "recipe",
                 component = "step_deg", component_id = x$id)
}

deg_n_genes <- function(range = c(10L, 200L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(deg_n_genes = "Number of DE genes"))
}

required_pkgs.step_deg <- function(x, ...) c("limma")

# =====================================================================================================================
# 2. WGCNA module eigengenes
# =====================================================================================================================

# ---- ANALYSIS ----

wgcna_fit <- function(X, n_genes, power, minModuleSize, mergeCutHeight, deepSplit) {
  genes <- top_variable(X, n_genes)
  X <- X[, genes, drop = FALSE]
  cor <- WGCNA::cor   # blockwiseModules() needs WGCNA's cor()
  net <- WGCNA::blockwiseModules(X, power = power, TOMType = "unsigned", minModuleSize = minModuleSize,
                                 mergeCutHeight = mergeCutHeight, deepSplit = deepSplit, numericLabels = TRUE,
                                 verbose = 0)
  modules <- stats::setNames(net$colors, genes)
  modules <- modules[modules != 0]                     # grey module: unassigned genes
  if (length(modules) == 0) stop("WGCNA found no module.")
  center <- colMeans(X[, names(modules), drop = FALSE])
  scale <- apply(X[, names(modules), drop = FALSE], 2, stats::sd)
  scale[scale == 0] <- 1
  # eigengene = first principal component of the standardized genes of each module
  loadings <- lapply(split(names(modules), modules), function(g) {
    Z <- sweep(sweep(X[, g, drop = FALSE], 2, center[g]), 2, scale[g], "/")
    stats::setNames(stats::prcomp(Z, center = FALSE)$rotation[, 1], g)
  })
  names(loadings) <- paste0("ME", names(loadings))
  list(modules = modules, center = center, scale = scale, loadings = loadings)
}

wgcna_project <- function(fitted, X) {
  sapply(fitted$loadings, function(w) {
    g <- names(w)
    Z <- sweep(sweep(X[, g, drop = FALSE], 2, fitted$center[g]), 2, fitted$scale[g], "/")
    drop(Z %*% w)
  })
}

# ---- TIDYMODELS ----

step_wgcna <- function(recipe, ..., role = "predictor", trained = FALSE, n_genes = 5000, power = 6,
                       minModuleSize = 30, mergeCutHeight = 0.25, deepSplit = 2, columns = NULL, fitted = NULL,
                       skip = FALSE, id = recipes::rand_id("wgcna")) {
  recipes::add_step(recipe, step_wgcna_new(terms = rlang::enquos(...), role = role, trained = trained,
                                           n_genes = n_genes, power = power, minModuleSize = minModuleSize,
                                           mergeCutHeight = mergeCutHeight, deepSplit = deepSplit,
                                           columns = columns, fitted = fitted, skip = skip, id = id))
}

step_wgcna_new <- function(terms, role, trained, n_genes, power, minModuleSize, mergeCutHeight, deepSplit, columns,
                           fitted, skip, id) {
  recipes::step(subclass = "wgcna", terms = terms, role = role, trained = trained, n_genes = n_genes, power = power,
                minModuleSize = minModuleSize, mergeCutHeight = mergeCutHeight, deepSplit = deepSplit,
                columns = columns, fitted = fitted, skip = skip, id = id)
}

prep.step_wgcna <- function(x, training, info = NULL, ...) {
  columns <- recipes::recipes_eval_select(x$terms, training, info)
  fitted <- wgcna_fit(as_gene_matrix(training, columns), x$n_genes, x$power, x$minModuleSize, x$mergeCutHeight,
                      x$deepSplit)
  step_wgcna_new(terms = x$terms, role = x$role, trained = TRUE, n_genes = x$n_genes, power = x$power,
                 minModuleSize = x$minModuleSize, mergeCutHeight = x$mergeCutHeight, deepSplit = x$deepSplit,
                 columns = columns, fitted = fitted, skip = x$skip, id = x$id)
}

bake.step_wgcna <- function(object, new_data, ...) {
  swap_columns(new_data, object$columns, wgcna_project(object$fitted, as_gene_matrix(new_data, object$columns)))
}

print.step_wgcna <- function(x, width = max(20, options()$width - 30), ...) {
  cat("WGCNA module eigengenes (power", x$power, ")\n")
  invisible(x)
}

tidy.step_wgcna <- function(x, ...) {
  if (!x$trained) return(tibble::tibble(gene = character(), module = character(), id = character()))
  tibble::tibble(gene = names(x$fitted$modules), module = paste0("ME", x$fitted$modules), id = x$id)
}

tunable.step_wgcna <- function(x, ...) {
  tibble::tibble(
    name = c("power", "minModuleSize", "mergeCutHeight", "deepSplit"),
    call_info = list(list(pkg = NULL, fun = "wgcna_power"), list(pkg = NULL, fun = "wgcna_min_module_size"),
                     list(pkg = NULL, fun = "wgcna_merge_cut_height"), list(pkg = NULL, fun = "wgcna_deep_split")),
    source = "recipe", component = "step_wgcna", component_id = x$id)
}

wgcna_power <- function(range = c(4L, 12L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_power = "WGCNA soft-thresholding power"))
}
wgcna_min_module_size <- function(range = c(10L, 100L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_min_module_size = "WGCNA minimum module size"))
}
wgcna_merge_cut_height <- function(range = c(0.1, 0.5), trans = NULL) {
  dials::new_quant_param(type = "double", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_merge_cut_height = "WGCNA module merging height"))
}
wgcna_deep_split <- function(range = c(0L, 4L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_deep_split = "WGCNA deepSplit"))
}

required_pkgs.step_wgcna <- function(x, ...) c("WGCNA")

# =====================================================================================================================
# S3 registration: needed when the steps are sourced from a script instead of a package
# =====================================================================================================================

for (s in c("deg", "wgcna")) {
  cls <- paste0("step_", s)
  registerS3method("prep", cls, get(paste0("prep.", cls)), envir = asNamespace("recipes"))
  registerS3method("bake", cls, get(paste0("bake.", cls)), envir = asNamespace("recipes"))
  registerS3method("print", cls, get(paste0("print.", cls)))
  registerS3method("tidy", cls, get(paste0("tidy.", cls)), envir = asNamespace("generics"))
  registerS3method("tunable", cls, get(paste0("tunable.", cls)), envir = asNamespace("generics"))
  registerS3method("required_pkgs", cls, get(paste0("required_pkgs.", cls)), envir = asNamespace("generics"))
}
