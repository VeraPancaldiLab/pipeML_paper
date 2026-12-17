# Functions shared by the scripts of the paper

library(ggplot2)

# Packages used only through pipeML or to render the scripts, listed so that renv records them (never run)
if (FALSE) {
  library(multideconv); library(easier); library(easierData); library(NMF); library(nnls); library(GSVA)
  library(msigdbr); library(limma); library(WGCNA); library(sva); library(cancerdata); library(rmarkdown)
  library(knitr); library(reticulate); library(C50); library(randomForest); library(xgboost); library(kernlab)
  library(ranger); library(pamr); library(spls); library(sda); library(naivebayes); library(ipred); library(rpart)
}

# ---- Figure colours and theme ----

ARM_COLORS = c("Leakage-free" = "#0072B2", "Leakage" = "#D55E00")
FRAMEWORK_COLORS = c(pipeML = "#009E73", tidymodels = "#56B4E9")
FEATURE_COLORS = c(GSVA = "#E69F00", KMedoids = "#CC79A7", WGCNA = "#7B5CC4")
FEATURE_SHAPES = c(GSVA = 16, KMedoids = 17, WGCNA = 15)
SET_COLORS = c("CV (training set)" = "#9DB4D3", "Test set" = "#2F5A8C")

theme_paper = function(base_size = 10, grid = "y") {
  g = element_line(colour = "grey90", linewidth = 0.3)
  theme_classic(base_size = base_size) +
    theme(axis.line = element_line(colour = "grey25", linewidth = 0.3),
          axis.ticks = element_line(colour = "grey25", linewidth = 0.3),
          axis.text = element_text(colour = "grey20"),
          panel.grid.major.x = if (grepl("x", grid)) g else element_blank(),
          panel.grid.major.y = if (grepl("y", grid)) g else element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", hjust = 0, size = rel(1)),
          legend.position = "top",
          legend.key.size = unit(0.9, "lines"),
          legend.margin = margin(0, 0, 0, 0))
}

# ---- Features learned outside the CV (leakage arm) ----

# Learns the features of a pipeML fold function on all the samples of x (as for the final model)
learn_features = function(ff, x, y, positive = "R", cohort = NULL) {
  data = as.data.frame(x, check.names = FALSE)
  data$target = factor(ifelse(y == positive, "yes", "no"), levels = c("no", "yes"))
  out = ff$build(data, bestune = data.frame(none = 1), cohort = cohort)
  features = out[[1]]
  features$target = NULL
  list(features = features, fitted = out[[2]])
}

# CV AUROC of every model and hyperparameter setting of a train_models() result
cv_grid = function(res) {
  dplyr::bind_rows(lapply(names(res$ML_Models), function(m) {
    r = as.data.frame(res$ML_Models[[m]]$results)
    hp = setdiff(names(r), grep("^(Mean|SD)_", names(r), value = TRUE))
    data.frame(Model = m, Setting = do.call(paste, c(lapply(hp, function(h) paste0(h, "=", r[[h]])), sep = ", ")),
               CV_AUROC = r$Mean_AUROC)
  }))
}

# ---- R5: GSVA, K-medoids and WGCNA features (pipeML fold functions and tidymodels recipe steps) ----

# Most variable genes of x (samples x genes), chosen on the training samples of each fold
top_variable_columns = function(x, n = 5000) {
  if (is.null(n) || n >= ncol(x)) return(colnames(x))
  v = apply(x, 2, var, na.rm = TRUE)
  names(sort(v, decreasing = TRUE))[seq_len(n)]
}

# Counts the feature builds and their time (timer[[step]], timer[[paste0(step, "_calls")]])
timed = function(timer, step, expr) {
  if (is.null(timer)) return(expr)
  t0 = proc.time()[["elapsed"]]
  out = expr
  timer[[step]] = (if (is.null(timer[[step]])) 0 else timer[[step]]) + proc.time()[["elapsed"]] - t0
  calls = paste0(step, "_calls")
  timer[[calls]] = (if (is.null(timer[[calls]])) 0 else timer[[calls]]) + 1
  out
}

# counts: genes x samples
compute_gsva_features = function(counts) {
  kegg = msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
  gene_sets = split(kegg$gene_symbol, kegg$gs_name)
  param = GSVA::gsvaParam(exprData = counts, geneSets = gene_sets, kcdf = "Gaussian")
  utils::capture.output(scores <- suppressMessages(suppressWarnings(GSVA::gsva(param, verbose = FALSE))))
  data.frame(t(scores))
}

compute_kmedoids_features = function(counts, k = 50, clusters = NULL) {
  rownames(counts) = gsub("-", ".", rownames(counts))
  if (is.null(clusters)) clusters = cluster::clara(counts, k = k, samples = 10)$clustering
  features = sapply(unique(clusters), function(cl) colMeans(counts[names(clusters[clusters == cl]), , drop = FALSE]))
  colnames(features) = paste0("Cluster_", seq_len(ncol(features)))
  list(features = features, clusters = clusters)
}

# mergeCutHeight 0.15: default of WGCNA::blockwiseModules()
compute_wgcna_features = function(counts, power = 6, TOMType = "unsigned", minModuleSize = 30,
                                  mergeCutHeight = 0.15, deepSplit = 2, modules = NULL) {
  rownames(counts) = gsub("-", ".", rownames(counts))
  datExpr = t(counts)
  cor = WGCNA::cor
  if (is.null(modules)) {
    net = WGCNA::blockwiseModules(datExpr, power = power, TOMType = TOMType, minModuleSize = minModuleSize,
                                  mergeCutHeight = mergeCutHeight, deepSplit = deepSplit, verbose = 0)
    modules = net$colors
    names(modules) = colnames(datExpr)
  }
  features = sapply(unique(modules), function(mod) prcomp(datExpr[, names(modules[modules == mod]), drop = FALSE])$x[, 1])
  colnames(features) = paste0("Module_", seq_len(ncol(features)))
  list(features = as.matrix(features), modules = modules)
}

gsva_folds = function(n_genes = 5000, timer = NULL) {
  pipeML::fold_features(
    fit = function(x, n_genes) timed(timer, "fit", {
      genes = top_variable_columns(x, n_genes)
      list(features = compute_gsva_features(t(x[, genes, drop = FALSE])), genes = genes)
    }),
    project = function(fitted, x) timed(timer, "project", {
      compute_gsva_features(t(x[, fitted$genes, drop = FALSE]))[, colnames(fitted$features), drop = FALSE]
    }),
    fixed = list(n_genes = n_genes))
}

kmedoids_folds = function(k = 50, n_genes = 5000, timer = NULL) {
  pipeML::fold_features(
    fit = function(x, k, n_genes) timed(timer, "fit", {
      genes = top_variable_columns(x, n_genes)
      c(compute_kmedoids_features(t(x[, genes, drop = FALSE]), k = k), list(genes = genes))
    }),
    project = function(fitted, x) timed(timer, "project", {
      compute_kmedoids_features(t(x[, fitted$genes, drop = FALSE]), clusters = fitted$clusters)$features
    }),
    fixed = list(k = k, n_genes = n_genes))
}

# WGCNA parameters given in tunable are tuned with the model hyperparameters
wgcna_folds = function(power = 6, TOMType = "unsigned", n_genes = 5000, tunable = NULL, timer = NULL) {
  pipeML::fold_features(
    fit = function(x, power = 6, TOMType = "unsigned", minModuleSize = 30, mergeCutHeight = 0.15, deepSplit = 2,
                   n_genes = 5000) timed(timer, "fit", {
      genes = top_variable_columns(x, n_genes)
      c(compute_wgcna_features(t(x[, genes, drop = FALSE]), power = power, TOMType = TOMType,
                               minModuleSize = minModuleSize, mergeCutHeight = mergeCutHeight, deepSplit = deepSplit),
        list(genes = genes))
    }),
    project = function(fitted, x) timed(timer, "project", {
      compute_wgcna_features(t(x[, fitted$genes, drop = FALSE]), modules = fitted$modules)$features
    }),
    fixed = if (is.null(tunable)) list(power = power, n_genes = n_genes) else list(TOMType = TOMType, n_genes = n_genes),
    tunable = tunable)
}

# Recipe steps: prep() learns on the training samples of a resample, bake() builds the features of any samples.
# recipe_calls counts the prep() and bake() calls.
recipe_calls = new.env()
count_call = function(what) recipe_calls[[what]] = (if (is.null(recipe_calls[[what]])) 0 else recipe_calls[[what]]) + 1
step_matrix = function(data, columns) as.matrix(as.data.frame(data)[, columns, drop = FALSE])
replace_columns = function(new_data, columns, features) {
  new_data = new_data[, setdiff(names(new_data), columns), drop = FALSE]
  dplyr::bind_cols(new_data, tibble::as_tibble(as.data.frame(features), .name_repair = "minimal"))
}

step_gsva_kegg = function(recipe, ..., role = "predictor", trained = FALSE, n_genes = 5000, columns = NULL,
                          genes = NULL, skip = FALSE, id = recipes::rand_id("gsva_kegg")) {
  recipes::add_step(recipe, recipes::step(subclass = "gsva_kegg", terms = rlang::enquos(...), role = role,
                                          trained = trained, n_genes = n_genes, columns = columns, genes = genes,
                                          skip = skip, id = id))
}
prep.step_gsva_kegg = function(x, training, info = NULL, ...) {
  count_call("gsva_prep")
  x$columns = recipes::recipes_eval_select(x$terms, training, info)
  x$genes = top_variable_columns(step_matrix(training, x$columns), x$n_genes)
  x$trained = TRUE
  x
}
bake.step_gsva_kegg = function(object, new_data, ...) {
  count_call("gsva_bake")
  replace_columns(new_data, object$columns, compute_gsva_features(t(step_matrix(new_data, object$genes))))
}

step_kmedoids = function(recipe, ..., role = "predictor", trained = FALSE, k = 50, n_genes = 5000, columns = NULL,
                         genes = NULL, clusters = NULL, skip = FALSE, id = recipes::rand_id("kmedoids")) {
  recipes::add_step(recipe, recipes::step(subclass = "kmedoids", terms = rlang::enquos(...), role = role,
                                          trained = trained, k = k, n_genes = n_genes, columns = columns,
                                          genes = genes, clusters = clusters, skip = skip, id = id))
}
prep.step_kmedoids = function(x, training, info = NULL, ...) {
  count_call("kmedoids_prep")
  x$columns = recipes::recipes_eval_select(x$terms, training, info)
  X = step_matrix(training, x$columns)
  x$genes = top_variable_columns(X, x$n_genes)
  x$clusters = compute_kmedoids_features(t(X[, x$genes, drop = FALSE]), k = x$k)$clusters
  x$trained = TRUE
  x
}
bake.step_kmedoids = function(object, new_data, ...) {
  count_call("kmedoids_bake")
  replace_columns(new_data, object$columns,
                  compute_kmedoids_features(t(step_matrix(new_data, object$genes)), clusters = object$clusters)$features)
}

step_wgcna = function(recipe, ..., role = "predictor", trained = FALSE, power = 6, TOMType = "unsigned",
                      minModuleSize = 30, mergeCutHeight = 0.25, deepSplit = 2, n_genes = 5000, columns = NULL,
                      genes = NULL, modules = NULL, skip = FALSE, id = recipes::rand_id("wgcna")) {
  recipes::add_step(recipe, recipes::step(subclass = "wgcna", terms = rlang::enquos(...), role = role,
                                          trained = trained, power = power, TOMType = TOMType,
                                          minModuleSize = minModuleSize, mergeCutHeight = mergeCutHeight,
                                          deepSplit = deepSplit, n_genes = n_genes, columns = columns, genes = genes,
                                          modules = modules, skip = skip, id = id))
}
prep.step_wgcna = function(x, training, info = NULL, ...) {
  count_call("wgcna_prep")
  x$columns = recipes::recipes_eval_select(x$terms, training, info)
  X = step_matrix(training, x$columns)
  x$genes = top_variable_columns(X, x$n_genes)
  x$modules = compute_wgcna_features(t(X[, x$genes, drop = FALSE]), power = x$power, TOMType = x$TOMType,
                                     minModuleSize = x$minModuleSize, mergeCutHeight = x$mergeCutHeight,
                                     deepSplit = x$deepSplit)$modules
  x$trained = TRUE
  x
}
bake.step_wgcna = function(object, new_data, ...) {
  count_call("wgcna_bake")
  replace_columns(new_data, object$columns,
                  compute_wgcna_features(t(step_matrix(new_data, object$genes)), modules = object$modules)$features)
}
tunable.step_wgcna = function(x, ...) {
  tibble::tibble(name = c("power", "minModuleSize", "mergeCutHeight", "deepSplit"),
                 call_info = list(list(pkg = NULL, fun = "wgcna_power"), list(pkg = NULL, fun = "wgcna_min_module_size"),
                                  list(pkg = NULL, fun = "wgcna_merge_cut_height"), list(pkg = NULL, fun = "wgcna_deep_split")),
                 source = "recipe", component = "step_wgcna", component_id = x$id)
}
wgcna_power = function(range = c(4L, 12L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_power = "WGCNA power"))
}
wgcna_min_module_size = function(range = c(10L, 100L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_min_module_size = "WGCNA minimum module size"))
}
wgcna_merge_cut_height = function(range = c(0.1, 0.5), trans = NULL) {
  dials::new_quant_param(type = "double", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_merge_cut_height = "WGCNA merge height"))
}
wgcna_deep_split = function(range = c(0L, 4L), trans = NULL) {
  dials::new_quant_param(type = "integer", range = range, inclusive = c(TRUE, TRUE), trans = trans,
                         label = c(wgcna_deep_split = "WGCNA deepSplit"))
}

registerS3method("prep", "step_gsva_kegg", prep.step_gsva_kegg, envir = asNamespace("recipes"))
registerS3method("bake", "step_gsva_kegg", bake.step_gsva_kegg, envir = asNamespace("recipes"))
registerS3method("prep", "step_kmedoids", prep.step_kmedoids, envir = asNamespace("recipes"))
registerS3method("bake", "step_kmedoids", bake.step_kmedoids, envir = asNamespace("recipes"))
registerS3method("prep", "step_wgcna", prep.step_wgcna, envir = asNamespace("recipes"))
registerS3method("bake", "step_wgcna", bake.step_wgcna, envir = asNamespace("recipes"))
registerS3method("tunable", "step_wgcna", tunable.step_wgcna, envir = asNamespace("generics"))
