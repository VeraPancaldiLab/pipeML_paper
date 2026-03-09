
evaluate_sample_dependency <- function(df, custom_function, split_n = 5, tolerance = 1e-6, seed = 42) {
  set.seed(seed)
  
  n_samples <- ncol(df)
  
  # Compute full dataset results (samples x features)
  full_result <- custom_function(df)
  full_result <- as.matrix(full_result)
  
  # Check dimensions
  if(nrow(full_result) != n_samples) {
    stop("custom_function must return a matrix/data.frame with rows = samples")
  }
  
  n_features <- ncol(full_result)
  
  # Assign samples to folds
  fold_ids <- sample(1:split_n, n_samples, replace = TRUE)
  
  # Initialize split_result
  split_result <- matrix(NA, nrow = n_samples, ncol = n_features)
  
  # Compute function on each fold
  for(i in 1:split_n) {
    fold_cols <- which(fold_ids == i)
    if(length(fold_cols) > 0) {
      subset_df <- df[, fold_cols, drop = FALSE]  # features x samples subset
      fold_result <- custom_function(subset_df)   # should return samples x features
      fold_result <- as.matrix(fold_result)
      
      # Check rows
      if(nrow(fold_result) != length(fold_cols)) {
        stop("custom_function output rows must match number of samples in subset")
      }
      
      split_result[fold_cols, ] <- fold_result
    }
  }
  
  # Compare full vs split
  diff_matrix <- full_result - split_result
  fraction_changed <- mean(abs(diff_matrix) > tolerance)
  mean_abs_diff <- mean(abs(diff_matrix))

  list(
    fraction_changed = fraction_changed,
    mean_abs_diff = mean_abs_diff,
    diff_matrix = diff_matrix
  )
}

select_top_variable_genes <- function(counts, n = 5000) {
  
  counts <- as.matrix(counts)
  
  # compute variance across samples
  gene_var <- apply(counts, 1, var, na.rm = TRUE)
  
  # select top genes
  top_genes <- names(sort(gene_var, decreasing = TRUE))[1:n]
  
  counts[top_genes, , drop = FALSE]
}

pca_from_counts <- function(counts_matrix, n_pc = 10, min_var = NULL, top_var_genes = NULL) {
  
  # Remove genes with zero variance
  gene_var <- apply(counts_matrix, 2, var)
  
  if (!is.null(min_var)) {
    keep <- gene_var > min_var
    counts_matrix <- counts_matrix[, keep, drop = FALSE]
    gene_var <- gene_var[keep]
  }
  
  # Select top variable genes
  if (!is.null(top_var_genes)) {
    ord <- order(gene_var, decreasing = TRUE)
    top_var_genes <- min(top_var_genes, length(ord))

    if(top_var_genes != 0){
       counts_matrix <- counts_matrix[,ord[seq_len(top_var_genes)], drop = FALSE]
    }
  }
  
  # Transpose: samples as rows, genes as columns (not necessary)
  counts_t <- counts_matrix
  
  # Perform PCA
  pca_res <- prcomp(counts_t, center = TRUE, scale. = FALSE)
  
  # Extract top n_pc principal components
  pc_df <- as.data.frame(pca_res$x[, 1:n_pc])
  
  return(list(pcs = pc_df, pca = pca_res))
}

prepare_PCA_folds <- function(data, folds = NULL, n_pc = 10, min_var = NULL,
                              top_var_genes = NULL, bestune = NULL) {

  if (!is.null(bestune)) {
    # Compute PCA on full dataset
    obs_train <- data$target
    data$target <- NULL
    
    pca_result <- pca_from_counts(data, n_pc, min_var = min_var, top_var_genes = top_var_genes)
    train_cell_data_final = pca_result$pcs
    train_cell_data_final$target <- obs_train
    
    custom_output = pca_result
    
    return(list(train_cell_data_final, custom_output, bestune))
    
  } else {
    # Fold-based PCA computation
    processed_folds <- list()
    
    for (i in seq_along(folds)) {
      train_idx <- folds[[i]]
      test_idx  <- setdiff(seq_len(nrow(data)), train_idx)
      
      # Subset counts for train and test
      train_data <- data[train_idx, , drop = FALSE]
      obs_train <- train_data$target
      train_data$target <- NULL
      
      # Compute SD features on train
      pca_result <- pca_from_counts(train_data, n_pc, min_var, top_var_genes)
      train_sd = pca_result$pcs
      train_sd$target <- obs_train  # add target
      
      test_data  <- data[test_idx, , drop = FALSE]
      obs_test <- test_data$target
      test_data$target <- NULL
      
      test_data = test_data[,colnames(test_data) %in% rownames(pca_result$pca$rotation)]
      test_sd <- as.data.frame(as.matrix(test_data) %*% pca_result$pca$rotation)
      
      # Save processed fold
      processed_folds[[i]] <- list(
        train_data = train_sd,
        test_data  = test_sd,
        obs_test   = obs_test,
        rowIndex   = test_idx,
        fold_name  = names(folds)[i]
      )
    }
    
    ### Save folds
    for (i in seq_along(processed_folds)) {
      filename = file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
      saveRDS(processed_folds[[i]], file = filename)
    }
    
    return(processed_folds)
  }
}

compute_gsva_features <- function(counts, species = "Homo sapiens") {
  
  # counts: features rows and samples as column
  
  # Get KEGG gene sets
  kegg_sets <- msigdbr::msigdbr(
    species = species,
    category = "C2",
    subcategory = "CP:KEGG"
  )
  
  gene_sets <- kegg_sets %>%
    dplyr::select(gs_name, gene_symbol) %>%
    split(x = .$gene_symbol, f = .$gs_name)
  
  param <- GSVA::gsvaParam(
    exprData = counts,
    geneSets = gene_sets,
    kcdf = "Gaussian"
  )
  
  gsva_scores <- GSVA::gsva(param)
  
  # Return samples × pathways
  gsva_scores <- data.frame(t(gsva_scores))
  
  return(gsva_scores)
}

compute_kmedoids_features <- function(counts, k = 50, clusters = NULL) {
  
  # counts: features rows and samples as column
  rownames(counts) <- gsub("-", ".", rownames(counts)) #to standarize genes with "-"
  
  # TRAINING MODE
  if (is.null(clusters)) {
    
    clara_fit <- cluster::clara(
      counts,
      k = k,
      samples = 10
    )
    
    clusters <- clara_fit$clustering
  }
  
  # compute cluster features
  cluster_features <- sapply(unique(clusters), function(cl) {
    
    genes <- names(clusters[clusters == cl])
    
    colMeans(counts[genes, , drop = FALSE])
    
  })
  
  colnames(cluster_features) <- paste0("Cluster_", seq_len(ncol(cluster_features)))
  
  return(list(
    features = cluster_features,
    clusters = clusters
  ))
}

compute_wgcna_features <- function(counts, power = 6, modules = NULL) {
  
  # counts: features rows and samples as column 
  
  rownames(counts) <- gsub("-", ".", rownames(counts)) #to standarize genes with "-"
  
  datExpr <- t(counts)
  
  cor <- WGCNA::cor
  
  # TRAINING MODE
  if (is.null(modules)) {
    
    net <- WGCNA::blockwiseModules(
      datExpr,
      power = power,
      TOMType = "unsigned",
      minModuleSize = 30,
      verbose = 0
    )
    
    modules <- net$colors
    names(modules) <- colnames(datExpr)
    
  }
  
  # compute module eigengenes
  module_features <- sapply(unique(modules), function(mod) {
    
    genes <- names(modules[modules == mod])
    
    pc <- prcomp(datExpr[, genes, drop = FALSE])
    
    pc$x[,1]
    
  })
  
  colnames(module_features) <- paste0("Module_", seq_len(ncol(module_features)))
  
  return(list(
    features = as.matrix(module_features),
    modules = modules
  ))
}

prepare_KMedoids_folds <- function(data, folds = NULL, k = 50, bestune = NULL) {
  
  if (!is.null(bestune)) {
    
    # Compute k-medoids on full dataset
    obs_train <- data$target
    data$target <- NULL
    
    kmed_result <- compute_kmedoids_features(t(data), k = k) #need genes as rows
    
    train_cell_data_final <- as.data.frame(kmed_result$features)
    train_cell_data_final$target <- obs_train
    
    custom_output <- kmed_result
    
    return(list(train_cell_data_final, custom_output, bestune))
    
  } else {
    
    processed_folds <- list()
    
    for (i in seq_along(folds)) {
      
      train_idx <- folds[[i]]
      test_idx  <- setdiff(seq_len(nrow(data)), train_idx)
      
      # ---- TRAIN DATA ----
      train_data <- data[train_idx, , drop = FALSE]
      obs_train <- train_data$target
      train_data$target <- NULL
      
      kmed_train <- compute_kmedoids_features(t(train_data), k = k) #need genes as rows
      
      train_features <- as.data.frame(kmed_train$features)
      train_features$target <- obs_train
      
      # ---- TEST DATA (projection) ----
      test_data <- data[test_idx, , drop = FALSE]
      obs_test <- test_data$target
      test_data$target <- NULL
      
      kmed_test <- compute_kmedoids_features(
        t(test_data),
        clusters = kmed_train$clusters
      )
      
      test_features <- as.data.frame(kmed_test$features)
      
      # ---- SAVE FOLD ----
      processed_folds[[i]] <- list(
        train_data = train_features,
        test_data  = test_features,
        obs_test   = obs_test,
        rowIndex   = test_idx,
        fold_name  = names(folds)[i]
      )
    }
    
    # Save folds
    for (i in seq_along(processed_folds)) {
      filename <- file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
      saveRDS(processed_folds[[i]], file = filename)
    }
    
    return(processed_folds)
  }
}

prepare_GSVA_folds <- function(data, folds = NULL, bestune = NULL) {
  
  if (!is.null(bestune)) {
    
    # Compute GSVA on full dataset
    obs_train <- data$target
    data$target <- NULL
    
    train_features <- compute_gsva_features(t(data)) 
    
    train_cell_data_final <- as.data.frame(train_features)
    train_cell_data_final$target <- obs_train
    
    custom_output <- NULL
    
    return(list(train_cell_data_final, custom_output, bestune))
    
  } else {
    
    # Fold-based GSVA computation
    processed_folds <- list()
    
    for (i in seq_along(folds)) {
      
      train_idx <- folds[[i]]
      test_idx  <- setdiff(seq_len(nrow(data)), train_idx)
      
      # ---- TRAIN DATA ----
      train_data <- data[train_idx, , drop = FALSE]
      obs_train <- train_data$target
      train_data$target <- NULL
      
      train_features <- compute_gsva_features(t(train_data))
      train_features$target <- obs_train
      
      # ---- TEST DATA ----
      test_data <- data[test_idx, , drop = FALSE]
      obs_test <- test_data$target
      test_data$target <- NULL
      
      test_features <- compute_gsva_features(t(test_data))
      
      # ---- SAVE FOLD ----
      processed_folds[[i]] <- list(
        train_data = train_features,
        test_data  = test_features,
        obs_test   = obs_test,
        rowIndex   = test_idx,
        fold_name  = names(folds)[i]
      )
    }
    
    # Save folds
    for (i in seq_along(processed_folds)) {
      filename <- file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
      saveRDS(processed_folds[[i]], file = filename)
    }
    
    return(processed_folds)
  }
}

prepare_WGCNA_folds <- function(data, folds = NULL, power = 6, bestune = NULL) {
  
  if (!is.null(bestune)) {
    
    # ---- Full dataset ----
    obs_train <- data$target
    data$target <- NULL
    
    wgcna_result <- compute_wgcna_features(t(data), power = power)
    
    train_cell_data_final <- as.data.frame(wgcna_result$features)
    train_cell_data_final$target <- obs_train
    
    custom_output <- wgcna_result
    
    return(list(train_cell_data_final, custom_output, bestune))
    
  } else {
    
    processed_folds <- list()
    
    for (i in seq_along(folds)) {
      
      train_idx <- folds[[i]]
      test_idx  <- setdiff(seq_len(nrow(data)), train_idx)
      
      # ---- TRAIN DATA ----
      train_data <- data[train_idx, , drop = FALSE]
      obs_train <- train_data$target
      train_data$target <- NULL
      
      wgcna_train <- compute_wgcna_features(t(train_data), power = power)
      
      train_features <- as.data.frame(wgcna_train$features)
      train_features$target <- obs_train
      
      # ---- TEST DATA (projection) ----
      test_data <- data[test_idx, , drop = FALSE]
      obs_test <- test_data$target
      test_data$target <- NULL
      
      wgcna_test <- compute_wgcna_features(
        t(test_data),
        modules = wgcna_train$modules
      )
      
      test_features <- as.data.frame(wgcna_test$features)
      
      # ---- SAVE FOLD ----
      processed_folds[[i]] <- list(
        train_data = train_features,
        test_data  = test_features,
        obs_test   = obs_test,
        rowIndex   = test_idx,
        fold_name  = names(folds)[i]
      )
    }
    
    # ---- Save folds ----
    for (i in seq_along(processed_folds)) {
      filename <- file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
      saveRDS(processed_folds[[i]], file = filename)
    }
    
    return(processed_folds)
  }
}