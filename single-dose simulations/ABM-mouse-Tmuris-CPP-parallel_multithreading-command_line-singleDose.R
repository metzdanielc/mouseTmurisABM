### This version: single-dose simulation ###

library(parallel)
library(foreach)
library(doParallel)
library(tidyr)
library(dplyr)

### Arguments for cluster ####
args <- commandArgs(trailingOnly = TRUE)

# Defaults
parameter_grid_file <- NULL
x_param <- "I12"
y_param <- "I21"
z_param <- NULL  # Optional 3rd parameter for file naming
# n_cores <- 5
n_replicates <- 10
output_every <- 10

# Detect the number of cores assigned by Slurm
n_cores <- Sys.getenv("SLURM_CPUS_PER_TASK")

# Check if the environment variable was set, otherwise use a default
if (nchar(n_cores) > 0) {
  n_cores <- as.numeric(n_cores)
} else {
  n_cores <- 5 # Default to 5 if not running under Slurm or variable is missing
}

# Parse args 
for (arg in args) {
  kv <- strsplit(arg, "=", fixed = TRUE)[[1]]
  if (length(kv) == 2) {
    key <- kv[1]
    val <- kv[2]
    
    if (key == "grid") parameter_grid_file <- val
    if (key == "x") x_param <- val
    if (key == "y") y_param <- val
    if (key == "z") z_param <- val  # Parse z parameter
    # if (key == "cores") n_cores <- as.integer(val)
    if (key == "reps") n_replicates <- as.integer(val)
  }
}



### Simulation helper functions ####
# Function to extract and format data from Rcpp simulation results
extract_simulation_data <- function(rcpp_results, patch_dim, ntick, patch_output_every = NULL) {
  
  # Extract mouse data and combine into single dataframe
  mouse_list <- rcpp_results$mouse_output
  out.mousemat <- do.call(rbind, mouse_list)
  
  # Rename columns
  colnames(out.mousemat) <- gsub("_", ".", colnames(out.mousemat))
  
  # Convert to data frame if not already
  out.mousemat <- as.data.frame(out.mousemat)
  
  # Extract patch data and format
  patch_list <- rcpp_results$patch_output
  
  # Only extract patch data if it was stored
  if(!is.null(patch_list) && length(patch_list) > 0) {
    
    out.patchmat <- NULL
    
    for(i in 1:length(patch_list)) {
      patch_matrix <- patch_list[[i]]
      
      # Calculate the actual tick number for this snapshot
      # First snapshot (i=1) is at tick 0
      # Subsequent snapshots are at ticks: patch_output_every, 2*patch_output_every, etc.
      if(!is.null(patch_output_every)) {
        actual_tick <- (i - 1) * patch_output_every
      } else {
        # If patch_output_every not provided, just use index
        actual_tick <- i - 1
      }
      
      # Add tick as the last column
      patch_with_tick <- cbind(patch_matrix, rep(actual_tick, nrow(patch_matrix)))
      out.patchmat <- rbind(out.patchmat, patch_with_tick)
    }
  } else {
    out.patchmat <- NULL
  }
  
  # Return both datasets in a list
  return(list(
    out.mousemat = out.mousemat,
    out.patchmat = out.patchmat,
    patch.dim = patch_dim,
    ntick = ntick
  ))
}

## Biomass calculations ###
mdat <- read.csv("data-joined-burdenMorphoMeta-23_24.csv")

mdat.bm <- mdat[!is.na(mdat$vol.total.um3),] %>% 
  group_by(mouse.id.unique, stage) %>% 
  summarise(
    burden = mean(worm.burden), 
    stage.count = n(), 
    avg.biovolume.mm3 = (sum(vol.total.um3)/10^9)/stage.count 
  )
mdat.bm <- mdat.bm[mdat.bm$stage != "",]

# bm.mod <- lm(log10(avg.biovolume.mm3) ~ burden * stage, data = mdat.bm)

# summary(bm.mod)
# bm.mod2 <- update(bm.mod, ~. -burden:stage)
# summary(bm.mod2)
# bm.mod2

# ### burden has no effect
# bm.mod3 <- update(bm.mod2, ~. -burden)
# summary(bm.mod3)

### simply find the average biovolume by stage
mdat.bm.avg <- mdat.bm %>% group_by(stage) %>% 
  summarise(
    avg.vol.m3 = mean(avg.biovolume.mm3,),
    variance.vol = var(avg.biovolume.mm3)
  )

mass.L1 <- 0.2 * (mean(c(mdat[mdat$stage == "l2",]$width.anterior.um, mdat[mdat$stage == "l2",]$width.posterior.um), na.rm = T)/1000/2)^2 * pi ## From Panesar: avg L1 length ~ 0.2 mm. No data on width, but our data show L2s have a mean width of mean(c(mdat[mdat$stage == "l2",]$width.anterior.um, mdat[mdat$stage == "l2",]$width.posterior.um), na.rm = T) = 42.2 um or 0.042 mm. Conservatively halving this width and onverting to a cylinder gives 0.2 * 0.021^2 * pi = 0.00028 mm^3
mass.L2 <- mdat.bm.avg[mdat.bm.avg$stage == "l2",]$avg.vol.m3 
mass.L3 <- mdat.bm.avg[mdat.bm.avg$stage == "l3",]$avg.vol.m3
mass.L4 <- mdat.bm.avg[mdat.bm.avg$stage == "l4",]$avg.vol.m3
mass.adult <- mdat.bm.avg[mdat.bm.avg$stage == "a",]$avg.vol.m3

### molt rate ####
# molt.L1 <- 10 ## from Fahmey (1957) & Panesar (1989), L1s molt at day 10
# molt.L2 <- 5 ## Panesar (1989) thought L2s molted at day 20. However, our data showed a mix of L2s (93%) and L3s (7%) at week 2 (14 dpi) and a mix of L2s (7%), L3s (25%) and L4s (68%) at week 3 (21 dpi). So our data support a faster molt rate from L2 to L3 of about 5 days. There seemed to be no effect of rewilding or dose on early molt rates. 
# molt.L3 <- 8 ## we start to see an effect of dose (e.g., immune response) on L3 -> L4 molt rates in our data. At week 3, about 75% of worms in the lowest-dose mice (12 eggs) were L4s. In contrast, about 50% of worms in the highest-dose (200 eggs) mice were L4s. No effect of rewilding. Thus, some combination of crowding and immune response seems to be driving this relationship. We'll assume the baseline molt rate is 8 days (since 6 days after the L2 molt (at 15 dpi), 75% had molted to L4s... 6/0.75 = 8). This rate will then be inhibited by Th2. 
# molt.L4 <- 8 ## From Panesar (1989) outbred mouse data. L4s molted 7-8 days after the L3 molt. No evidence of molt inhibition, but it's likely. Worms seem to be expelled before adulthood is reached. 

molt.L1 <- 10
molt.L2 <- 10
molt.L3 <- 9
molt.L4 <- 4


# intrinsic worm mortality
death.adult <- 200 # 400 day lifespan after reaching adulthood (patent infections can last 10+ months)
death.L4 <- 30 # L4s have a chance of dying, just to give Th2 something to modify


### Function to handle issues with case-sensitive filenames ####
rename_param_for_filename <- function(param_name) {
  # Add "halfSat" to case-sensitive half-saturation constants
  uppercase_params <- c("C1", "C2", "S1", "S2")
  
  if (param_name %in% uppercase_params) {
    return(paste0(param_name, "halfSat"))
  } else {
    return(param_name)
  }
}

### Helper function to create z_param suffix for filenames ####
create_z_param_suffix <- function(z_param, parameter_grid) {
  if (is.null(z_param) || z_param == "") {
    return("")
  }
  
  # Check if z_param exists in parameter_grid
  if (!z_param %in% names(parameter_grid)) {
    warning(paste("z_param", z_param, "not found in parameter grid. Ignoring."))
    return("")
  }
  
  # Get unique values of z_param in the grid
  z_values <- unique(parameter_grid[[z_param]])
  
  # If there's only one unique value, include it in the filename
  if (length(z_values) == 1) {
    z_value <- z_values[1]
    # Format the value nicely (remove trailing zeros for decimals)
    if (is.numeric(z_value)) {
      z_value_str <- format(z_value, scientific = FALSE, drop0trailing = TRUE)
    } else {
      z_value_str <- as.character(z_value)
    }
    return(paste0("_", rename_param_for_filename(z_param), "_", z_value_str))
  } else {
    # If there are multiple values, just include the parameter name
    warning(paste("z_param", z_param, "has multiple values in grid. Including parameter name only."))
    return(paste0("_", rename_param_for_filename(z_param), "_MULTI"))
  }
}

### Generalized function for parallel parameter sweeps ####
run_parallel_parameter_sweep_with_replicates <- function(
    parameter_grid,           # data.frame with columns for each parameter to vary
    base_params = list(),     # list of fixed parameters
    n_replicates = 10,       # number of replicates per parameter combination
    n_cores = 6,             # number of cores to use
    output_prefix = "sim",   # prefix for output files
    save_plots = TRUE,       # whether to save plots automatically
    return_results = FALSE   # whether to return all simulation results (memory intensive)
) {
  
  # Set up parallel cluster
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  
  # Export necessary objects to cluster
  clusterEvalQ(cl, {
    library(Rcpp)
    library(RcppArmadillo)
    library(ggplot2)
    library(tidyr)
    library(dplyr)
    sourceCpp("ABM-mouse-Tmuris-CPP-memSav-hardAges-singleDose-L2mort.cpp")
  })
  
  # Export base parameters and functions to workers
  clusterExport(cl, c("base_params", "extract_simulation_data"), 
                envir = environment())
  
  # Create expanded grid with replicates
  replicate_grid <- parameter_grid[rep(1:nrow(parameter_grid), each = n_replicates), ]
  replicate_grid$replicate_id <- rep(1:n_replicates, times = nrow(parameter_grid))
  replicate_grid$param_set_id <- rep(1:nrow(parameter_grid), each = n_replicates)
  
  cat(sprintf("Running %d parameter combinations × %d replicates = %d total simulations\n",
              nrow(parameter_grid), n_replicates, nrow(replicate_grid)))
  
  # Create temporary directory for replicate data
  temp_dir <- paste0(output_prefix, "_temp_replicates")
  dir.create(temp_dir, showWarnings = FALSE)
  
  
  results_list <- foreach(
    i = 1:nrow(replicate_grid), 
    .packages = c("Rcpp", "RcppArmadillo", "tidyr", "dplyr"),
    .combine = 'rbind'
  ) %dopar% {
    
    # Get parameters for this simulation
    varying_params <- as.list(replicate_grid[i, setdiff(names(replicate_grid), 
                                                        c("replicate_id", "param_set_id"))])
    all_params <- modifyList(base_params, varying_params)
    
    # Run simulation
    result <- do.call(run_worm_simulation, all_params)
    
    # Extract data
    extracted <- extract_simulation_data(result, 
                                         patch_dim = all_params$patch_dim, 
                                         ntick = all_params$ntick,
                                         patch_output_every = all_params$patch_output_every)
    
    # Write mouse data to CSV immediately
    mouse_file <- file.path(temp_dir, 
                            sprintf("mouse_p%d_r%d.csv", 
                                    replicate_grid$param_set_id[i],
                                    replicate_grid$replicate_id[i]))
    write.csv(extracted$out.mousemat, mouse_file, row.names = FALSE)
    
    # Write patch data to CSV if patch data exists
    if (!is.null(extracted$out.patchmat) && nrow(extracted$out.patchmat) > 0) {
      patch_file <- file.path(temp_dir,
                              sprintf("patch_p%d_r%d.csv",
                                      replicate_grid$param_set_id[i],
                                      replicate_grid$replicate_id[i]))
      write.csv(extracted$out.patchmat, patch_file, row.names = FALSE)
    }
    
    # Return only lightweight metadata
    data.frame(
      param_set_id = replicate_grid$param_set_id[i],
      replicate_id = replicate_grid$replicate_id[i],
      param_id = paste(names(varying_params), varying_params, sep = "=", collapse = ", "),
      varying_params,
      stringsAsFactors = FALSE
    )
  }
  
  results_list <- as.data.frame(results_list, stringsAsFactors = FALSE)
  
  # Stop cluster
  stopCluster(cl)
  
  cat("Collecting individual replicate patch data...\n")
  
  # Read patch data from CSV files and combine
  all_patch_data <- list()
  for (i in 1:nrow(results_list)) {
    varying_params <- as.list(replicate_grid[i, setdiff(names(replicate_grid), 
                                                        c("replicate_id", "param_set_id"))])
    
    patch_file <- file.path(temp_dir,
                            sprintf("patch_p%d_r%d.csv",
                                    results_list$param_set_id[i],
                                    results_list$replicate_id[i]))
    
    if (file.exists(patch_file)) {
      patch_df <- read.csv(patch_file)
      # Add metadata columns
      for (p in names(varying_params)) {
        patch_df[[p]] <- results_list[i, p]
      }
      patch_df$param_set_id <- results_list$param_set_id[i]
      patch_df$replicate_id <- results_list$replicate_id[i]
      all_patch_data[[length(all_patch_data) + 1]] <- patch_df
    }
  }
  
  cat("Individual replicate patch data collected.\n")
  
  cat("Aggregating replicates and saving time-series...\n")
  
  results_by_param <- split(results_list, results_list$param_set_id)
  
  time_series_out <- list()
  
  for (param_set_id in names(results_by_param)) {
    
    param_metadata <- results_by_param[[param_set_id]]
    
    # Get parameter values from first row
    param_cols <- setdiff(names(param_metadata), c("param_set_id", "replicate_id", "param_id"))
    params <- as.list(param_metadata[1, param_cols])
    
    # Get replicate IDs
    replicate_ids <- param_metadata$replicate_id
    
    # Determine patch_dim 
    if ("patch_dim" %in% names(params)) {
      patch_dim <- params$patch_dim
    } else {
      patch_dim <- base_params$patch_dim
    }
    
    # Determine ntick 
    if ("ntick" %in% names(params)) {
      ntick <- params$ntick
    } else {
      ntick <- base_params$ntick
    }
    
    # Call the updated aggregate function
    aggregated <- aggregate_replicate_data(
      param_set_id = as.numeric(param_set_id),
      temp_dir = temp_dir,
      replicate_ids = replicate_ids,
      params = params,
      ntick = ntick,
      patch_dim = patch_dim
    )
    
    mouse_df <- aggregated$out.mousemat
    
    # Add parameter values
    for (p in names(params)) {
      mouse_df[[p]] <- params[[p]]
    }
    
    mouse_df$param_set_id <- as.numeric(param_set_id)
    mouse_df$param_id <- param_metadata$param_id[1]
    
    time_series_out[[length(time_series_out) + 1]] <- mouse_df
  }
  
  ## write CSVs
  # Create output directory if it doesn't exist
  if (!dir.exists(output_prefix)) {
    dir.create(output_prefix, recursive = TRUE)
  }
  
  time_series_out <- do.call(rbind, time_series_out)
  write.csv(
    time_series_out,
    file.path(output_prefix, paste0(output_prefix, "_time-series-data.csv")),
    row.names = FALSE
  )
  
  # Save all patch data to a single file
  if (length(all_patch_data) > 0) {
    all_patch_data <- do.call(rbind, all_patch_data)
    write.csv(
      all_patch_data,
      file.path(output_prefix, paste0(output_prefix, "_patch-data.csv")),
      row.names = FALSE
    )
    cat("Saved:\n",
        " - ", file.path(output_prefix, paste0(output_prefix, "_time-series-data.csv\n")),
        " - ", file.path(output_prefix, paste0(output_prefix, "_patch-data.csv\n"))
    )
  } else {
    cat("Saved:\n",
        " - ", file.path(output_prefix, paste0(output_prefix, "_time-series-data.csv\n"))
    )
  }
  
  
  summary_df <- results_list
  
  return(list(
    summary = summary_df,
    results = if(return_results) results_list else NULL,
    ntick = param_metadata$ntick,
    patch_dim = param_metadata$patch_dim,
    temp_dir = temp_dir # took me forever to find this... need to save temp dir for later use
  ))
}

# Function to aggregate data across replicates
aggregate_replicate_data <- function(param_set_id, temp_dir, replicate_ids, params, ntick, patch_dim) {
  
  # Read mouse data for this parameter set from CSV files
  all_mouse_data <- do.call(rbind, lapply(replicate_ids, function(rep_id) {
    mouse_file <- file.path(temp_dir, 
                            sprintf("mouse_p%d_r%d.csv", param_set_id, rep_id))
    mouse_df <- read.csv(mouse_file)
    mouse_df$replicate <- rep_id
    mouse_df
  }))
  
  # Read patch data for this parameter set from CSV files
  all_patch_data <- do.call(rbind, lapply(replicate_ids, function(rep_id) {
    patch_file <- file.path(temp_dir,
                            sprintf("patch_p%d_r%d.csv", param_set_id, rep_id))
    if (file.exists(patch_file)) {
      patch_df <- read.csv(patch_file)
      patch_df$replicate <- rep_id
      return(patch_df)
    } else {
      return(NULL)
    }
  }))
  
  # Remove NULL entries
  all_patch_data <- all_patch_data[!sapply(all_patch_data, is.null)]
  
  cat("Summarizing mouse data...\n")
  
  mouse_summary_by_replicate <- all_mouse_data %>%
    group_by(tick, replicate) %>%
    summarise(
      worm.mass_rep = mean(worm.mass, na.rm = TRUE),
      Th1_rep = mean(Th1, na.rm = TRUE),
      Th2_rep = mean(Th2, na.rm = TRUE),
      adult.worms_rep = mean(adult.worms, na.rm = TRUE),
      L1_rep = mean(L1, na.rm = TRUE),
      L2_rep = mean(L2, na.rm = TRUE),
      L3_rep = mean(L3, na.rm = TRUE),
      L4_rep = mean(L4, na.rm = TRUE),
      .groups = 'drop'
    )
  
  mouse_summary <- mouse_summary_by_replicate %>%
    group_by(tick) %>%
    summarise(
      # Worm mass
      worm.mass_mean = mean(worm.mass_rep, na.rm = TRUE),
      worm.mass_sd = sd(worm.mass_rep, na.rm = TRUE),
      worm.mass_se = sd(worm.mass_rep, na.rm = TRUE) / sqrt(n()),
      worm.mass_ci_lower = worm.mass_mean - 1.96 * worm.mass_se,
      worm.mass_ci_upper = worm.mass_mean + 1.96 * worm.mass_se,
      
      # Th cell count
      Th1_mean = mean(Th1_rep, na.rm = TRUE),
      Th1_sd = sd(Th1_rep, na.rm = TRUE),
      Th1_se = sd(Th1_rep, na.rm = TRUE) / sqrt(n()),
      Th1_ci_lower = Th1_mean - 1.96 * Th1_se,
      Th1_ci_upper = Th1_mean + 1.96 * Th1_se,
      Th2_mean = mean(Th2_rep, na.rm = TRUE),
      Th2_sd = sd(Th2_rep, na.rm = TRUE),
      Th2_se = sd(Th2_rep, na.rm = TRUE) / sqrt(n()),
      Th2_ci_lower = Th2_mean - 1.96 * Th2_se,
      Th2_ci_upper = Th2_mean + 1.96 * Th2_se,
      
      # Life stages
      adult.worms_mean = mean(adult.worms_rep, na.rm = TRUE),
      L1_mean = mean(L1_rep, na.rm = TRUE),
      L2_mean = mean(L2_rep, na.rm = TRUE),
      L3_mean = mean(L3_rep, na.rm = TRUE),
      L4_mean = mean(L4_rep, na.rm = TRUE),
      
      n_replicates = n(),
      .groups = 'drop'
    )
  
  # Calculate prevalence and adult proportion statistics
  all_mouse_data$inf <- ifelse(all_mouse_data$worm.mass == 0, "N", "Y")
  all_mouse_data$adult.prop <- all_mouse_data$adult.worms / 
    (all_mouse_data$adult.worms + all_mouse_data$L1 + all_mouse_data$L2 + 
       all_mouse_data$L3 + all_mouse_data$L4)
  
  prevalence_summary <- all_mouse_data %>%
    group_by(tick, replicate) %>%
    summarise(
      total = n(),
      infected = sum(inf == "Y", na.rm = TRUE),
      prevalence = infected / total,
      adult.proportion = mean(adult.prop, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    group_by(tick) %>%
    summarise(
      prevalence_mean = mean(prevalence, na.rm = TRUE),
      prevalence_sd = sd(prevalence, na.rm = TRUE),
      prevalence_se = sd(prevalence, na.rm = TRUE) / sqrt(n()),
      prevalence_ci_lower = prevalence_mean - 1.96 * prevalence_se,
      prevalence_ci_upper = prevalence_mean + 1.96 * prevalence_se,
      
      adult.proportion_mean = mean(adult.proportion, na.rm = TRUE),
      adult.proportion_sd = sd(adult.proportion, na.rm = TRUE),
      adult.proportion_se = sd(adult.proportion, na.rm = TRUE) / sqrt(n()),
      adult.proportion_ci_lower = adult.proportion_mean - 1.96 * adult.proportion_se,
      adult.proportion_ci_upper = adult.proportion_mean + 1.96 * adult.proportion_se,
      
      .groups = 'drop'
    )
  
  ## Previous version wasn't including prevalence & adult proportion in time series CSVs
  mouse_summary <- mouse_summary %>%
    left_join(
      prevalence_summary %>%
        select(
          tick,
          prevalence_mean,
          prevalence_ci_lower,
          prevalence_ci_upper,
          adult.proportion_mean,
          adult.proportion_ci_lower,
          adult.proportion_ci_upper
        ),
      by = "tick"
    )
  
  cat("Summarizing patch data...\n")
  
  
  
  saved_every <- 10   # must match C++ decimation rate
  
  requested_ticks <- c(10, round(ntick / 2), ntick)
  
  tvec <- unique(
    saved_every * round(requested_ticks / saved_every)
  )
  
  # # Keep only ticks that actually exist
  # available_ticks <- unique(all_patch_data[, patch_dim + 1])
  # tvec <- intersect(tvec, available_ticks)
  
  # cat(sprintf("Summarizing patch data for %d...\n", param_set_id))
  
  # For patch data - only process if available
  if(!is.null(all_patch_data) && length(all_patch_data) > 0 && nrow(all_patch_data) > 0) {
    patch_subset <- all_patch_data[all_patch_data[, patch_dim + 1] %in% tvec, ]
    
    # Calculate mean across replicates for each x, y, tick combination
    patch_summary <- patch_subset %>%
      group_by(across(all_of(c(1:patch_dim, patch_dim + 1)))) %>%
      summarise(
        across(everything(), ~mean(.x, na.rm = TRUE)),
        .groups = 'drop'
      )
    
    # Convert back to matrix format
    patch_summary <- as.matrix(patch_summary[, 1:(patch_dim + 1)])
  } else {
    patch_summary <- NULL
  }
  
  # Keep the full raw data
  all_mouse_data_raw <- all_mouse_data  
  
  
  # Return in same format as extract_simulation_data
  return(list(
    out.mousemat = mouse_summary,
    out.patchmat = patch_summary,
    patch.dim = patch_dim,
    ntick = ntick,
    prevalence_data = prevalence_summary,
    all_mouse_raw = all_mouse_data_raw,
    is_summary = TRUE
  ))
}

# Helper function for null coalescing
`%||%` <- function(x, y) if(is.null(x)) y else x


#### Data for 6-panel heatmaps plot w/ histograms ####
create_6_panel_heatmaps <- function(results_list, 
                                    temp_dir,
                                    x_param = "I12",
                                    y_param = "I21") {
  
  cat("Extracting summary statistics from all parameter combinations...\n")
  
  # Group metadata by parameter set ID
  metadata_by_param_set <- split(results_list, results_list$param_set_id)
  
  # Extract comprehensive statistics from each unique parameter set
  summary_stats <- do.call(rbind, lapply(metadata_by_param_set, function(param_metadata) {
    
    # Get parameter values from first row (all rows have same params for this param_set_id)
    param_set_id <- param_metadata$param_set_id[1]
    
    # Extract parameter columns (excluding identifiers)
    param_cols <- setdiff(names(param_metadata), c("param_set_id", "replicate_id", "param_id"))
    params <- as.list(param_metadata[1, param_cols])
    
    # Get all replicate IDs for this parameter set
    replicate_ids <- param_metadata$replicate_id
    
    # Process each replicate by reading its CSV file
    replicate_summaries <- do.call(rbind, lapply(replicate_ids, function(rep_id) {
      
      # Read mouse data from CSV
      mouse_file <- file.path(temp_dir, 
                              sprintf("mouse_p%d_r%d.csv", param_set_id, rep_id))
      
      if (!file.exists(mouse_file)) {
        warning(sprintf("Missing file: %s", mouse_file))
        return(NULL)
      }
      
      mouse_df <- read.csv(mouse_file)
      
      final_data <- mouse_df
      
      # Handle both raw and summarized data
      if ("worm.mass_mean" %in% names(final_data)) {
        final_data$worm.mass_val <- final_data$worm.mass_mean
        final_data$Th1_val <- final_data$Th1_mean
        final_data$Th2_val <- final_data$Th2_mean
      } else {
        final_data$worm.mass_val <- final_data$worm.mass
        final_data$Th1_val <- final_data$Th1
        final_data$Th2_val <- final_data$Th2
      }
      
      final_data$infected <- final_data$worm.mass_val > 0
      
      # Calculate means for this replicate
      prevalence <- mean(final_data$infected, na.rm = TRUE)
      # mean_worm_mass <- mean(final_data[final_data$worm.mass_val > 0, ]$worm.mass_val, na.rm = TRUE)
      mean_worm_mass <- mean(final_data$worm.mass_val, na.rm = TRUE)
      
      inf_stats <- final_data %>%
        group_by(infected) %>%
        summarise(
          Th1 = mean(Th1_val, na.rm = TRUE),
          Th2 = mean(Th2_val, na.rm = TRUE),
          .groups = 'drop'
        )
      
      Th1_infected <- inf_stats$Th1[inf_stats$infected == TRUE]
      Th2_infected <- inf_stats$Th2[inf_stats$infected == TRUE]
      Th1_uninfected <- inf_stats$Th1[inf_stats$infected == FALSE]
      Th2_uninfected <- inf_stats$Th2[inf_stats$infected == FALSE]
      
      Th1_infected <- ifelse(length(Th1_infected) == 0, NA, Th1_infected)
      Th2_infected <- ifelse(length(Th2_infected) == 0, NA, Th2_infected)
      Th1_uninfected <- ifelse(length(Th1_uninfected) == 0, NA, Th1_uninfected)
      Th2_uninfected <- ifelse(length(Th2_uninfected) == 0, NA, Th2_uninfected)
      
      data.frame(
        prevalence = prevalence,
        Th1_infected = Th1_infected,
        Th2_infected = Th2_infected,
        Th1_uninfected = Th1_uninfected,
        Th2_uninfected = Th2_uninfected,
        mean_worm_mass = mean_worm_mass
      )
    }))
    
    # Remove NULL entries (from missing files)
    replicate_summaries <- replicate_summaries[!sapply(replicate_summaries, is.null), ]
    
    # Now calculate means and CIs across replicates
    n_reps <- nrow(replicate_summaries)
    
    result_df <- as.data.frame(params)
    
    # Prevalence
    result_df$prevalence <- mean(replicate_summaries$prevalence, na.rm = TRUE)
    result_df$prevalence_se <- sd(replicate_summaries$prevalence, na.rm = TRUE) / sqrt(n_reps)
    result_df$prevalence_ci <- 1.96 * result_df$prevalence_se
    
    # Th1 infected
    result_df$Th1_infected <- mean(replicate_summaries$Th1_infected, na.rm = TRUE)
    result_df$Th1_infected_se <- sd(replicate_summaries$Th1_infected, na.rm = TRUE) / sqrt(n_reps)
    result_df$Th1_infected_ci <- 1.96 * result_df$Th1_infected_se
    
    # Th2 infected
    result_df$Th2_infected <- mean(replicate_summaries$Th2_infected, na.rm = TRUE)
    result_df$Th2_infected_se <- sd(replicate_summaries$Th2_infected, na.rm = TRUE) / sqrt(n_reps)
    result_df$Th2_infected_ci <- 1.96 * result_df$Th2_infected_se
    
    # Th1 uninfected
    result_df$Th1_uninfected <- mean(replicate_summaries$Th1_uninfected, na.rm = TRUE)
    result_df$Th1_uninfected_se <- sd(replicate_summaries$Th1_uninfected, na.rm = TRUE) / sqrt(n_reps)
    result_df$Th1_uninfected_ci <- 1.96 * result_df$Th1_uninfected_se
    
    # Th2 uninfected
    result_df$Th2_uninfected <- mean(replicate_summaries$Th2_uninfected, na.rm = TRUE)
    result_df$Th2_uninfected_se <- sd(replicate_summaries$Th2_uninfected, na.rm = TRUE) / sqrt(n_reps)
    result_df$Th2_uninfected_ci <- 1.96 * result_df$Th2_uninfected_se
    
    # Worm mass
    result_df$mean_worm_mass <- mean(replicate_summaries$mean_worm_mass, na.rm = TRUE)
    result_df$mean_worm_mass_se <- sd(replicate_summaries$mean_worm_mass, na.rm = TRUE) / sqrt(n_reps)
    result_df$mean_worm_mass_ci <- 1.96 * result_df$mean_worm_mass_se
    
    result_df
  }))
  
  # Verify that x_param and y_param exist in the data
  if (!x_param %in% names(summary_stats)) {
    stop(paste("x_param", x_param, "not found in parameter grid"))
  }
  if (!y_param %in% names(summary_stats)) {
    stop(paste("y_param", y_param, "not found in parameter grid"))
  }
  
  
  # Calculate shared limits for Th1/Th2 plots (p2, p3, p4, p5)
  th_min <- min(c(summary_stats$Th1_infected, summary_stats$Th2_infected,
                  summary_stats$Th1_uninfected, summary_stats$Th2_uninfected), na.rm = TRUE)
  th_max <- max(c(summary_stats$Th1_infected, summary_stats$Th2_infected,
                  summary_stats$Th1_uninfected, summary_stats$Th2_uninfected), na.rm = TRUE)
  
  # Calculate max burden for text
  
  burden_max <- max(summary_stats$mean_worm_mass, na.rm = TRUE)
  
  summary_stats$text_prev <- ifelse(is.na(summary_stats$prevalence), "black",
                                    ifelse(summary_stats$prevalence > 0.50, "black", "white"))
  summary_stats$text_burd <- ifelse(is.na(summary_stats$mean_worm_mass), "black",
                                    ifelse(summary_stats$mean_worm_mass > 1/2 * burden_max, "black", "white"))
  summary_stats$text_Th1INF <- ifelse(is.na(summary_stats$Th1_infected), "black",
                                      ifelse(summary_stats$Th1_infected > 1/3 * th_max, "black", "white"))
  summary_stats$text_Th1UN <- ifelse(is.na(summary_stats$Th1_uninfected), "black",
                                     ifelse(summary_stats$Th1_uninfected > 1/3 * th_max, "black", "white"))
  summary_stats$text_Th2INF <- ifelse(is.na(summary_stats$Th2_infected), "black",
                                      ifelse(summary_stats$Th2_infected > 1/3 * th_max, "black", "white"))
  summary_stats$text_Th2UN <- ifelse(is.na(summary_stats$Th2_uninfected), "black",
                                     ifelse(summary_stats$Th2_uninfected > 1/3 * th_max, "black", "white"))
  
  
  final_day_data <- do.call(rbind, lapply(unique(results_list$param_set_id), function(param_set_id) {
    
    # Get metadata for this parameter set
    param_meta <- results_list[results_list$param_set_id == param_set_id, ]
    replicate_ids <- param_meta$replicate_id
    
    # Get parameter values
    param_cols <- setdiff(names(param_meta), c("param_set_id", "replicate_id", "param_id"))
    params <- as.list(param_meta[1, param_cols])
    
    # Read and combine data from all replicates for this parameter set
    param_final_day <- do.call(rbind, lapply(replicate_ids, function(rep_id) {
      
      # Read mouse data from CSV
      mouse_file <- file.path(temp_dir, 
                              sprintf("mouse_p%d_r%d.csv", param_set_id, rep_id))
      mouse_df <- read.csv(mouse_file)
      
      # Get last saved tick
      last_tick <- max(mouse_df$tick)
      final_day <- mouse_df
      
      # Add identifiers
      final_day$replicate <- rep_id
      final_day$param_set_id <- param_set_id
      
      final_day
    }))
    
    # Add parameter values to all rows
    for(param_name in names(params)) {
      param_final_day[[param_name]] <- params[[param_name]]
    }
    
    param_final_day
  }))
  
  # Merge summary stats with final day data for plotting
  final_day_data[[x_param]] <- as.factor(final_day_data[[x_param]])
  final_day_data[[y_param]] <- as.factor(final_day_data[[y_param]])
  summary_stats[[x_param]] <- as.factor(summary_stats[[x_param]])
  summary_stats[[y_param]] <- as.factor(summary_stats[[y_param]])
  
  plot_data <- merge(final_day_data, summary_stats, 
                     by = c(x_param, y_param), 
                     suffixes = c("", "_summary"))
  
  # # Calculate global limits
  # global_xlim <- range(plot_data$worm.mass, na.rm = TRUE)
  
  
  ### Get heatmap + histo data:
  
  summary_stats$mean_worm_mass2 <- round(summary_stats$mean_worm_mass, digits = 1)
  if(any(is.na(summary_stats$mean_worm_mass2))) {
    summary_stats$mean_worm_mass2[is.na(summary_stats$mean_worm_mass2)] <- 0
  }
  
  summary_stats$mean_worm_mass_ci2 <- round(summary_stats$mean_worm_mass_ci, digits = 1)
  if(any(is.na(summary_stats$mean_worm_mass_ci2))) {
    summary_stats$mean_worm_mass_ci2[is.na(summary_stats$mean_worm_mass_ci2)] <- 0
  }
  
  x_range <- range(plot_data$worm.mass, na.rm = TRUE)
  
  
  return(list(plot_data = plot_data, summary_stats = summary_stats))
}

#### Parameter specification ####
custom_sweep <- function(
    x_param = "I12", 
    y_param = "I21",
    z_param = NULL,  # Optional 3rd parameter for file naming
    n_cores = 5,
    n_replicates = 10,
    parameter_grid_file = NULL
) {
  
  start_time <- proc.time()
  
  # Define parameter grid
  if (!is.null(parameter_grid_file)) {
    parameter_grid <- read.csv(parameter_grid_file, stringsAsFactors = FALSE)
    
    if (nrow(parameter_grid) == 0) {
      stop("Parameter grid file '", parameter_grid_file, "' is empty or failed to load")
    }
    
    cat("Loaded", nrow(parameter_grid), "parameter combinations from", parameter_grid_file, "\n")
    cat("Grid columns:", paste(names(parameter_grid), collapse = ", "), "\n")
    
  } else {
    parameter_grid <- expand.grid(
      b1 = c(1, 33, 66, 100),
      s1 = c(400),
      s2 = c(400),
      S1 = c(500),
      S2 = c(500),
      c1 = c(50),
      c2 = c(50),
      I12 = c(60),
      I21 = c(50, 100),
      stringsAsFactors = FALSE
    )
  }
  
  # Verify that specified parameters are in the grid
  if (!x_param %in% names(parameter_grid)) {
    stop(paste("x_param", x_param, "not found in parameter grid"))
  }
  if (!y_param %in% names(parameter_grid)) {
    stop(paste("y_param", y_param, "not found in parameter grid"))
  }
  
  # Create z_param suffix for filenames
  z_suffix <- create_z_param_suffix(z_param, parameter_grid)
  
  # Base parameters from script
  base_params <- list(
    output_every = 1,
    store_patch_history = FALSE,
    patch_output_every = 100,  # Save patch data every 100 ticks (only used if store_patch_history = TRUE)
    ntick = 500, #1000 years = 365000 ticks
    Npop = 1000,
    K = 1000,
    speed = 1,
    Th2_bias = 1.0,
    Th2_bias_variance = 0.01,
    # mouse_lifespan = 500,
    mouse_birthrate = 0,
    virulence_halfsat = 50000000, ## Increased to remove chance of death for single-dose sims
    patch_dim = 100,
    eggs_per_adult = 0, # 2000 in main sim
    decay_rate = 0.0125,
    infectivity = 0, # 0.000005 in main sim
    mass_L1 = mass.L1,
    mass_L2 = mass.L2,
    mass_L3 = mass.L3,
    mass_L4 = mass.L4,
    mass_adult = mass.adult,
    molt_L1 = molt.L1,
    molt_L2 = molt.L2,
    molt_L3 = molt.L3,
    molt_L4 = molt.L4,
    death_adult = death.adult,
    death_L4 = death.L4,
    b1 = 0,
    c1 = 200,
    C1 = 15,
    s1 = 50,
    S1 = 100,
    I12 = 100,
    apop1 = 0.4,
    b2 = 0,
    c2 = 35,
    C2 = 1,
    s2 = 50,
    S2 = 100,
    I21 = 100,
    apop2 = 0.2,
    p = 2,
    q = 1,
    ml3 = 0.00125,
    ml4 = 0.00125,
    im_mort_adult = 1000, # Th2-mediated worm mortality half-sat
    im_mort_larvae = 100 # Th2-mediated worm mortality half-sat
  )
  
  # Create output prefix with optional z_param
  output_prefix <- paste0(
    "parameter_sweep_", 
    rename_param_for_filename(x_param), 
    "_vs_", 
    rename_param_for_filename(y_param),
    z_suffix,  # This will be "" if z_param is NULL
    "_", 
    n_cores, 
    "cores_", 
    n_replicates, 
    "reps"
  )
  
  results <- run_parallel_parameter_sweep_with_replicates(
    parameter_grid = parameter_grid,
    base_params = base_params,
    n_replicates = n_replicates,
    n_cores = n_cores,
    output_prefix = output_prefix,
    return_results = TRUE  # Need this to create heatmaps
  )
  
  hist_6panel_output <- create_6_panel_heatmaps(
    results_list = results$summary,
    temp_dir = results$temp_dir, 
    x_param = x_param,
    y_param = y_param
  )
  
  # # Create output directory with the same naming scheme
  # output_dir <- output_prefix
  # if (!dir.exists(output_dir)) {
  #   dir.create(output_dir, recursive = TRUE)
  # }
  
  # Save the summary data with z_param in filename
  write.csv(hist_6panel_output$summary_stats, 
            file.path(output_prefix, paste0(output_prefix, "-summary_stats.csv")), 
            row.names = FALSE)
  
  # Save the histogram plot data with z_param in filename
  write.csv(hist_6panel_output$plot_data, 
            file.path(output_prefix, paste0(output_prefix, "-plot_data.csv")), 
            row.names = FALSE)
  
  elapsed <- (proc.time() - start_time)["elapsed"]
  
  cat(sprintf("Function took %.3f seconds\n", elapsed))
  
  return(list(
    sweep_results = results,
    hist_6panel_output = hist_6panel_output
  ))
}

## Execute simulation
## Change filenames above
results <- custom_sweep(x_param = x_param, y_param = y_param, z_param = z_param, n_cores = n_cores, n_replicates = n_replicates, parameter_grid_file = parameter_grid_file)

# # Clean up temp dir
# unlink(temp_dir, recursive = TRUE)

### restart R session after each sweep to avoid memory crashes

#### bash script to submit:
#### Make sure to specify x and y paramters! 
# Rscript ABM-mouse-Tmuris-CPP-parallel_multithreading-10-command_line.R \
# grid=grid.csv \
# x=I12 \
# y=I21 \
# z=c2 \
# cores=16 \
# reps=50
