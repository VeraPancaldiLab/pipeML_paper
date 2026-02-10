prepare_immunoscores_folds <- function(data, folds) {
  
  processed_folds <- list()
  
  for (i in seq_along(folds)) {
    
    train_idx <- folds[[i]]
    test_idx <- setdiff(seq_len(nrow(data)), train_idx)
    
    ## Subset data
    train_data <- data[train_idx, , drop = FALSE]
    obs_train <- train_data$target
    train_data$target <- NULL
    
    ## Run Immunoscores once
    hallmarks_of_immune_response <- c("CYT", "Roh_IS", "chemokines", "Davoli_IS", "IFNy", "Ayers_expIS", "RIR", "TLS")
    train_processed <- compute_scores_immune_response(RNA_tpm = t(train_data), selected_scores = hallmarks_of_immune_response) %>%
      dplyr::select(-dplyr::any_of(c("resF_up", "resF_down", "resF")))
    
    train_cell_data <- train_processed %>%
      dplyr::mutate(target = obs_train)
    
    ## Prepare test data using trained info
    obs_test <- data$target[test_idx]
    test_counts <- data[test_idx, , drop = FALSE]
    test_counts$target <- NULL
    
    test_data <- compute_scores_immune_response(RNA_tpm = t(test_counts), selected_scores = hallmarks_of_immune_response) %>%
      dplyr::select(-dplyr::any_of(c("resF_up", "resF_down", "resF")))
    
    processed_folds[[i]] <- list(
      train_data = train_cell_data,
      test_data = test_data,
      obs_test = obs_test,
      rowIndex = test_idx,
      fold_name = names(folds)[i]
    )
  }
  
  # Run immunoscores on the full training set
  obs_train = data$target
  data$target = NULL
  
  train_processed_final <- compute_scores_immune_response(RNA_tpm = t(data), selected_scores = hallmarks_of_immune_response) %>%
    dplyr::select(-dplyr::any_of(c("resF_up", "resF_down", "resF")))
  
  # Get features
  train_cell_data_final <- train_processed_final %>%
    dplyr::mutate(target = obs_train)
  
  custom_output = train_processed_final
  
  return(list(processed_folds, train_cell_data_final, custom_output))
}

prepare_pathways_folds <- function(data, folds = NULL, bestune = NULL, 
                                   ncores = NULL, time_var = NULL, 
                                   event_var = NULL, pathway.universe = NULL,
                                   trait.positive = NULL){
  
  ### =============== CASE 1: bestune provided → compute full training once ===============
  if (!is.null(bestune)) {
    
    # Extract target / time-event
    obs_train <- NULL
    
    if ("target" %in% colnames(data)) {
      obs_train <- data$target
      data$target <- NULL
      
    } else if (!is.null(time_var) && !is.null(event_var)) {
      obs_train <- list(
        time  = time_var,
        event = as.numeric(event_var == trait.positive)
      )
      
    } else {
      stop("Either 'target' or both 'time_var' and 'event_var' must be provided.")
    }
    
    # Compute pathway activities (full dataset)
    train_processed_final <- compute.pathway.activity(
      RNA.tpm = t(data), paths = pathway.universe
    )
    
    colnames(train_processed_final) <- gsub("[- +]", ".", colnames(train_processed_final)) ## Just to change special characters (ignore in other cases)
    train_cell_data_final <- train_processed_final %>% data.frame()
    
    # Reattach target / survival info
    if (is.list(obs_train)) {
      train_cell_data_final <- train_cell_data_final %>%
        dplyr::mutate(time = obs_train$time, event = obs_train$event)
    } else {
      train_cell_data_final <- train_cell_data_final %>%
        dplyr::mutate(target = obs_train)
    }
    
    custom_output <- NULL
    
    return(list(train_cell_data_final, custom_output, bestune))
  }
  
  ### =============== CASE 2: bestune NOT provided → compute folds ===============
  
  ### Handle parallelization
  if (is.null(ncores)) ncores <- parallel::detectCores() - 2
  cl <- parallel::makeCluster(ncores)
  doParallel::registerDoParallel(cl)
  
  processed_folds <- foreach::foreach(
    i = seq_along(folds),
    .packages = c("dplyr", "CellTFusion")
  ) %dopar% {
    cat("Starting fold", names(folds)[i], "\n")
    
    train_idx <- folds[[i]]
    test_idx  <- setdiff(seq_len(nrow(data)), train_idx)
    
    # Subset training
    train_data <- data[train_idx, , drop = FALSE]
    
    # Get target or time/event
    if ("target" %in% colnames(train_data)) {
      obs_train <- train_data$target
      train_data$target <- NULL
      
    } else if (!is.null(time_var) && !is.null(event_var)) {
      obs_train <- list(
        time  = time_var[train_idx],
        event = as.numeric(event_var[train_idx] == trait.positive)
      )
    } else {
      stop("Either 'target' or both 'time_var' and 'event_var' must be provided.")
    }
    
    # Compute training pathways
    train_processed <- compute.pathway.activity(
      RNA.tpm = t(train_data), paths = pathway.universe
    )
    
    colnames(train_processed) <- gsub("[- +]", ".", colnames(train_processed)) ## Just to change special characters (ignore in other cases)
    train_cell_data <- train_processed %>% data.frame()
    
    # Reattach survival or target
    if (is.list(obs_train)) {
      train_cell_data <- train_cell_data %>% 
        dplyr::mutate(time = obs_train$time, event = obs_train$event)
    } else {
      train_cell_data <- train_cell_data %>%
        dplyr::mutate(target = obs_train)
    }
    
    # TEST DATA
    obs_test <- if ("target" %in% colnames(data)) {
      data$target[test_idx]
    } else if (!is.null(time_var) && !is.null(event_var)) {
      list(
        time  = time_var[test_idx],
        event = as.numeric(event_var[test_idx] == trait.positive)
      )
    }
    
    test_data <- data[test_idx, , drop = FALSE]
    if ("target" %in% colnames(test_data)) test_data$target <- NULL
    
    test_processed <- compute.pathway.activity(
      RNA.tpm = t(test_data), paths = pathway.universe
    )
    
    colnames(test_processed) <- gsub("[- +]", ".", colnames(test_processed)) ## Just to change special characters (ignore in other cases)
    
    # Add survival info to test
    if (is.list(obs_test)) {
      test_processed <- test_processed %>% 
        dplyr::mutate(time = obs_test$time, event = obs_test$event)
    }
    
    list(
      train_data = train_cell_data,
      test_data  = test_processed,
      obs_test   = obs_test,
      rowIndex   = test_idx,
      fold_name  = names(folds)[i]
    )
  }
  
  parallel::stopCluster(cl)
  unregister_dopar()
  
  ### Save folds
  for (i in seq_along(processed_folds)) {
    filename = file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
    saveRDS(processed_folds[[i]], file = filename)
  }
  
}


prepare_TFs_folds <- function(data, folds = NULL, bestune = NULL, ncores = NULL, time_var = NULL, 
                              event_var = NULL, trait.positive = NULL, tfs.universe = NULL) {
  
  if(!is.null(bestune)){
    # Run TFs on the full training set
    obs_train <- NULL
    
    if ("target" %in% colnames(data)) {
      obs_train <- data$target
      data$target <- NULL
    } else if (!is.null(time_var) && !is.null(event_var)) {
      obs_train <- list(time = time_var, event = as.numeric(event_var == trait.positive))
    } else {
      stop("Either 'target' or both 'time_var' and 'event_var' must be provided.")
    }
    
    ############# MISSING TO PUT THE PARAMETERS
    train_processed_final <- CellTFusion::compute.TFs.activity(t(data), universe = tfs.universe) ################################ User can change this part
    colnames(train_processed_final) <- gsub("[- +]", ".", colnames(train_processed_final)) ## Just to change special characters (ignore in other cases)
    
    # Get features
    train_cell_data_final <- train_processed_final %>% data.frame()
    
    if (is.list(obs_train)) {
      train_cell_data_final <- train_cell_data_final %>%
        dplyr::mutate(time = obs_train$time, event = obs_train$event)
    } else {
      train_cell_data_final <- train_cell_data_final %>%
        dplyr::mutate(target = obs_train)
    }
    
    custom_output = NULL
    res = list(train_cell_data_final, custom_output, bestune)
    
    return(res)
    
  } else { ### Means best tune need to be find
    
    ### Implement parallelization
    if(is.null(ncores) == TRUE){
      ncores = parallel::detectCores() - 2
    }
    
    cl <- parallel::makeCluster(ncores)
    doParallel::registerDoParallel(cl)
    
    # Parallelize over folds
    processed_folds <- foreach::foreach(i = seq_along(folds), .packages = c("dplyr", "CellTFusion")) %dopar% {
      
      cat("Starting fold", names(folds)[i], "\n")
      
      train_idx <- folds[[i]]
      test_idx <- setdiff(seq_len(nrow(data)), train_idx)
      
      ## Subset data
      train_data <- data[train_idx, , drop = FALSE]
      
      # Determine target or time/event
      if ("target" %in% colnames(train_data)) {
        obs_train <- train_data$target
        train_data$target <- NULL
      } else if (!is.null(time_var) && !is.null(event_var)) {
        obs_train <- list(
          time  = time_var[train_idx],
          event = as.numeric(event_var[train_idx] == trait.positive)
        )
      } else {
        stop("Either 'target' or both 'time_var' and 'event_var' must be provided.")
      }
      
      ## Run TFs once
      train_processed <- CellTFusion::compute.TFs.activity(t(train_data), return = F, universe = tfs.universe) ##################### User can change this part
      colnames(train_processed) <- gsub("[- +]", ".", colnames(train_processed)) ## Just to change special characters (ignore in other cases)
      
      train_cell_data <- train_processed %>% data.frame()
      
      if (is.list(obs_train)) {
        train_cell_data <- train_cell_data %>%
          dplyr::mutate(time = obs_train$time, event = obs_train$event)
      } else {
        train_cell_data <- train_cell_data %>%
          dplyr::mutate(target = obs_train)
      }
      
      ## Prepare test data using trained info
      obs_test <- if ("target" %in% colnames(data)) {
        data$target[test_idx]
      } else if (!is.null(time_var) && !is.null(event_var)) {
        list(time = time_var[test_idx], event = as.numeric(event_var[test_idx] == trait.positive))
      } else {
        NULL
      }
      
      test_data <- data[test_idx, , drop = FALSE]
      if ("target" %in% colnames(test_data)) test_data$target <- NULL
      
      test_data <- CellTFusion::compute.TFs.activity(t(test_data), return = F, universe = tfs.universe) ########################## User can change this part
      colnames(test_data) <- gsub("[- +]", ".", colnames(test_data)) ## Just to change special characters (ignore in other cases)
      
      if (is.list(obs_test)) {
        test_data <- test_data %>%
          dplyr::mutate(time = obs_test$time, event = obs_test$event)
      }
      
      list(
        train_data = train_cell_data,
        test_data = test_data,
        obs_test = obs_test,
        rowIndex = test_idx,
        fold_name = names(folds)[i]
      )
      
    }
    
    parallel::stopCluster(cl)
    unregister_dopar() #Stop Dopar from running in the background
    
    for (i in seq_along(processed_folds)) {
      filename = file.path("Results", paste0("fold_", names(folds)[i], ".rds"))
      saveRDS(processed_folds[[i]], file = filename)
    }
  }
}

prepare_LR_folds <- function(data, folds) {
  
  processed_folds <- list()
  
  for (i in seq_along(folds)) {
    
    train_idx <- folds[[i]]
    test_idx <- setdiff(seq_len(nrow(data)), train_idx)
    
    ## Subset data
    train_data <- data[train_idx, , drop = FALSE]
    obs_train <- train_data$target
    train_data$target <- NULL
    
    ## Run LR once
    train_processed <- compute_LR_pairs(RNA_tpm = t(train_data), cancer_type = "pancan")
    colnames(train_processed) <- gsub("[- +]", ".", colnames(train_processed))
    
    train_cell_data <- train_processed %>%
      dplyr::mutate(target = obs_train)
    
    ## Prepare test data using trained info
    obs_test <- data$target[test_idx]
    test_data <- data[test_idx, , drop = FALSE]
    test_data$target <- NULL
    test_data <- compute_LR_pairs(RNA_tpm = t(test_data), cancer_type = "pancan")
    colnames(test_data) <- gsub("[- +]", ".", colnames(test_data))
    
    processed_folds[[i]] <- list(
      train_data = train_cell_data,
      test_data = test_data,
      obs_test = obs_test,
      rowIndex = test_idx,
      fold_name = names(folds)[i]
    )
  }
  
  # Run LR on the full training set
  obs_train = data$target
  data$target = NULL
  
  train_processed_final <- compute_LR_pairs(RNA_tpm = t(data), cancer_type = "pancan")
  
  colnames(train_processed_final) <- gsub("[- +]", ".", colnames(train_processed_final))
  
  # Get features
  train_cell_data_final <- train_processed_final %>%
    dplyr::mutate(target = obs_train)
  
  custom_output = train_processed_final
  
  return(list(processed_folds, train_cell_data_final, custom_output))
}

prepare_CC_folds <- function(data, folds) {
  
  processed_folds <- list()
  
  for (i in seq_along(folds)) {
    
    train_idx <- folds[[i]]
    test_idx <- setdiff(seq_len(nrow(data)), train_idx)
    
    ## Subset data
    train_data <- data[train_idx, , drop = FALSE]
    obs_train <- train_data$target
    train_data$target <- NULL
    
    ## Run LR once
    lrpair_weights_train <- compute_LR_pairs(RNA_tpm = t(train_data), cancer_type = "pancan")
    train_processed <- compute_CC_pairs(lrpairs = lrpair_weights_train, cancer_type = "pancan")
    colnames(train_processed) <- gsub("[- +]", ".", colnames(train_processed))
    
    train_cell_data <- train_processed %>%
      dplyr::mutate(target = obs_train)
    
    ## Prepare test data using trained info
    obs_test <- data$target[test_idx]
    test_data <- data[test_idx, , drop = FALSE]
    test_data$target <- NULL
    lrpair_weights_test <- compute_LR_pairs(RNA_tpm = t(test_data), cancer_type = "pancan")
    test_data <- compute_CC_pairs(lrpairs = lrpair_weights_test, cancer_type = "pancan")
    colnames(test_data) <- gsub("[- +]", ".", colnames(test_data))
    
    processed_folds[[i]] <- list(
      train_data = train_cell_data,
      test_data = test_data,
      obs_test = obs_test,
      rowIndex = test_idx,
      fold_name = names(folds)[i]
    )
  }
  
  # Run LR on the full training set
  obs_train = data$target
  data$target = NULL
  
  lrpair_weights <- compute_LR_pairs(RNA_tpm = t(data), cancer_type = "pancan")
  train_processed_final <- compute_CC_pairs(lrpairs = lrpair_weights, cancer_type = "pancan")
  
  colnames(train_processed_final) <- gsub("[- +]", ".", colnames(train_processed_final))
  
  # Get features
  train_cell_data_final <- train_processed_final %>%
    dplyr::mutate(target = obs_train)
  
  custom_output = train_processed_final
  
  return(list(processed_folds, train_cell_data_final, custom_output))
}

compute_pca_analysis <- function(data, coldata, trait, trait2 = NULL, ncomp = 5, cortype = "pearson"){
  require(PCAtools)
  require(ggfortify)
  
  #data: genes as rows and samples as columns
  pca_res <- prcomp(t(data))
  coldata[,colnames(coldata)%in%trait] = factor(coldata[,colnames(coldata)%in%trait])
  print(autoplot(pca_res, data = coldata, colour = trait, shape = trait2, size  = 3))
  
  p <- PCAtools::pca(data, metadata = coldata, removeVar = 0.1)
  
  peigencor  <- eigencorplot(p,
                             components = PCAtools::getComponents(p, 1:ncomp),
                             metavars = colnames(coldata),
                             col = c('white', 'cornsilk1', 'gold', 'forestgreen', 'darkgreen'),
                             cexCorval = 1.2,
                             fontCorval = 2,
                             posLab = 'all',
                             rotLabX = 45,
                             scale = TRUE,
                             main = paste("Principal component", cortype, "r^2 clinical correlates"),
                             plotRsquared = TRUE,
                             corFUN = cortype,
                             corUSE = 'pairwise.complete.obs',
                             corMultipleTestCorrection = 'BH',
                             signifSymbols = c('****', '***', '**', '*', ''),
                             signifCutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1))
  
  print(peigencor)
}

feature.selection.boruta <- function(train_data, iterations = 50, fix = TRUE, thres = 0.5, file_name, return = T) {
  library(Boruta)
  library(dplyr)
  results_list <- list()
  imps_list <- list()
  
  cat('\nComputing Boruta algorithm with bootstraps...................................\n\n')
  
  if(fix){
    cat('\nApplying Rough Fix in Boruta...................................\n\n')
  }
  
  for (i in 1:iterations) {
    set.seed(sample.int(100000, 1))
    boruta_output <- Boruta(target ~ ., data = train_data, doTrace = 0)
    
    if (fix) {
      roughFixMod <- TentativeRoughFix(boruta_output)
      boruta_output <- roughFixMod
    }
    
    imps <- attStats(boruta_output)
    results_list[[i]] <- as.character(imps$decision)
    imps_list[[i]] <- imps %>%
      data.frame() %>%
      tibble::rownames_to_column("Variable") %>%
      dplyr::select(-decision)
  }
  
  boruta = merge_boruta_results(importance_values = imps_list, decisions = results_list, file_name, iterations = iterations, threshold = thres, return_plot = return)
  
  return(boruta)
}

merge_boruta_results = function(importance_values, decisions, file_name, iterations, threshold = 0.8, return_plot = T){
  
  ### Construct matrix of importance
  combined_importance <- do.call(rbind, importance_values)
  combined_results_long <- combined_importance %>% #Matrix for plotting
    tidyr::pivot_longer(cols = meanImp, names_to = "Measure", values_to = "Value")
  
  median_df <- combined_importance %>% #Calculate the median for each column, grouped by the variable name
    dplyr::group_by(Variable) %>%
    dplyr::summarize(across(everything(), median, na.rm = TRUE))
  
  ### Retrieve important and tentatives variables
  combined_results <- do.call(cbind, decisions)
  rownames(combined_results) = median_df$Variable
  decisions_summary <- apply(combined_results, 1, function(x) {
    table(factor(x, levels = c("Confirmed", "Tentative", "Rejected")))
  })
  confirmed_vars <- names(which(decisions_summary["Confirmed",] >= round(threshold*iterations))) 
  tentative_vars <- names(which(decisions_summary["Tentative",] >= round(threshold*iterations))) 
  
  # For plotting
  combined_results_long$Decision = "Rejected"
  combined_results_long$Decision[which(combined_results_long$Variable %in% confirmed_vars)] = "Confirmed"
  combined_results_long$Decision[which(combined_results_long$Variable %in% tentative_vars)] = "Tentative"
  
  mean_order <- median_df %>% #Extract the order of variables for plotting
    dplyr::arrange(meanImp) %>%
    dplyr::pull(Variable)
  
  # For result 
  median_df$Decision = "Rejected"
  median_df$Decision[which(median_df$Variable %in% confirmed_vars)] = "Confirmed"
  median_df$Decision[which(median_df$Variable %in% tentative_vars)] = "Tentative"
  
  if(return_plot == T){
    # Plot variable importance boxplots
    pdf(paste0("Results/Boruta_variable_importance_", file_name, ".pdf"), width = 8, height = 12)
    print(ggplot(combined_results_long, aes(x = factor(Variable, levels = mean_order), y = Value, fill = Decision)) +
            geom_bar(stat = "identity", position = "dodge") +
            theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
            coord_flip() +
            labs(x = "Features", y = "Importance", title = paste0("Variable Importance by Boruta after ", iterations, " bootstraps\n", file_name)) +
            scale_fill_manual(values = c("Confirmed" = "green", "Tentative" = "yellow", "Rejected" = "red")) +
            facet_wrap(~ Measure, scales = "free_y"))
    dev.off()
  }
  
  cat('\nCell groups selected across different training sets:\n\n')
  print(median_df[which(median_df$Decision %in% c("Confirmed", "Tentative")),])
  
  return(list(Confirmed = confirmed_vars, Tentative = tentative_vars, Matrix_Importance = median_df))
}

compute.survival.analysis = function(survival.data, PFS, PFS_event, file_name = NULL, 
                                     features = NULL, p.value = 0.05, thres = 0.5, group_column = NULL) {
  require(survival)
  
  # Prepare the data for survival analysis
  data_for_model <- data.frame("time" = survival.data[,PFS],
                               "status" = survival.data[,PFS_event]) 
  
  ###### CASE 1: Use predefined groups (like patient clusters or risk groups)
  if (!is.null(group_column)) {
    
    # Use an existing column in survival.data to define patient groups
    data_for_model$coxHL <- paste0("Group_", survival.data[[group_column]])
    
    # Fit Kaplan–Meier survival curves across groups
    km_fit <- survival::survfit(survival::Surv(time, status) ~ coxHL, data = data_for_model)
    
    #median PFS 
    medians <- survminer::surv_median(km_fit)
    
    median_text <- paste0(
      paste0(medians$strata, ": mPFS = ", round(medians$median, 2), 
             " (", round(medians$lower,2), "-", round(medians$upper, 2), ")"),
      collapse = "\n"
    )
    
    #median follow-up (reverse KM) 
    rev_km <- survfit(Surv(time, 1 - status) ~ 1, data = data_for_model)
    median_follow_up <- summary(rev_km)$table["median"]
    
    followup_text <- paste0("Median follow-up = ", round(median_follow_up, 2))
    
    # Log-rank test for survival difference among groups
    pval <- survminer::surv_pvalue(km_fit, data = data_for_model)$pval 
    
    # Extract group names for plot legend
    strata_names <- gsub("coxHL=", "", names(km_fit$strata)) 
    legend_labels <- strata_names
    legend.labs = legend_labels
    
    p = survminer::ggsurvplot(km_fit,
                              data = data_for_model,
                              size = 1,
                              conf.int.style = "step",
                              pval = TRUE,
                              risk.table = TRUE,
                              risk.table.col = "strata",
                              legend.labs = legend.labs,
                              risk.table.height = 0.3,
                              ggtheme = theme_grey(),
                              title = paste0("Cox PH for Surv(time, status) ~ ", group_column),
                              xlab = "Time to death/recurrence/progression"
    )
    
    p$table <- p$table + theme(legend.position = "none")
    
    combined <- gridExtra::arrangeGrob(p$plot, p$table, ncol = 1, heights = c(2/3, 1/3))
    ggsave(
      filename = paste0("Results/SurvPlot_", group_column, "_", file_name, ".svg"),
      plot = combined,
      width = 10,
      height = 5,
      units = "in",
      device = "svg"
    )
    
    return(list(
      km_plot = p,
      median_PFS = medians,
      p_value = pval,
      median_follow_up = median_follow_up
    ))
    
  } 
  
  ###### CASE 2: Use features to define high/low groups automatically
  else if (!is.null(features)) {
    significant_combinations <- list() # To store significant feature combinations
    contador = 1
    
    n_features = ncol(features)
    
    for (n in 1:n_features) {
      
      # Create a formula 
      formula <- as.formula(paste("Surv(time, status) ~", colnames(features)[n]))
      
      # Prepare the dataset containing survival time, event status, and feature values
      data_for_model <- data.frame("time" = survival.data[,PFS],
                                   "status" = survival.data[,PFS_event]) 
      
      # Compute the quantile cutoff used to split the feature into high vs. low groups
      quantiles <- quantile(features[,n], thres) 
      
      # Divide patients into high and low groups based on the quantile threshold of the feature
      data_for_model$coxHL <- factor(ifelse(features[,n] >= quantiles, paste0('High_', colnames(features)[n]), paste0("Low_", colnames(features)[n]))) 
      
      # Fit Kaplan–Meier survival curves for the high and low feature groups
      km_fit <- survival::survfit(survival::Surv(time, status) ~ coxHL, data = data_for_model)
      
      #  #Performs log-rank test to see whether both survival curves are significantly different between the groups
      pval <- survminer::surv_pvalue(km_fit, data = data_for_model)$pval
      
      if (!is.na(pval) && pval < p.value) {
        
        significant_combinations[[contador]] <- formula
        names(significant_combinations)[contador] = colnames(features)[n]
        
        ### Set colors of each curve with the correct order 
        strata_names <- gsub("coxHL=", "", names(km_fit$strata)) 
        legend_labels <- strata_names
        legend.labs = legend_labels
        
        p = survminer::ggsurvplot(km_fit,
                                  data = data_for_model,
                                  size = 1,
                                  palette = c("#E7B800", "#2E9FDF"),
                                  conf.int.style = "step",
                                  pval = TRUE,
                                  risk.table = TRUE,
                                  risk.table.col = "strata",
                                  legend.labs = legend.labs,
                                  risk.table.height = 0.3,
                                  ggtheme = theme_grey(),
                                  title = paste0("Cox PH for Surv(time, status) ~", colnames(features)[n]),
                                  xlab = "Time to death/recurrence/progression")
        
        p$table <- p$table + theme(legend.position = "none")
        combined <- gridExtra::arrangeGrob(p$plot, p$table, ncol = 1, heights = c(2/3, 1/3))
        ggsave(
          filename = paste0("Results/SurvPlot_", names(significant_combinations)[contador], "_", file_name, ".svg"),
          plot = combined,
          width = 10,
          height = 5,
          units = "in",
          device = "svg"
        )
        
        contador = contador + 1
      }
    }
    
    if (length(significant_combinations) == 0) {
      print("No significant combinations found.")
    } else {
      return(significant_combinations)
    }
    
  } else {
    stop("Please provide either 'group_column' for predefined groups or 'features' for feature-based analysis.")
  }
}

unregister_dopar <- function() {
  if (!is.null(foreach::getDoParRegistered())) {
    # switch back to sequential backend
    foreach::registerDoSEQ()
    gc()
  }
}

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
