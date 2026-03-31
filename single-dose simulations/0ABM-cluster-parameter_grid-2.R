#!/usr/bin/env Rscript

#################################################
### Flexible Parameter Grid Generator ###########
#################################################
## Usage examples:
## Rscript 0ABM-cluster-parameter_grid-2.R output=grid.csv b1=1,33,66,100 I21=50,100
## Rscript generate_grid.R output=my_params.csv infectivity=0.1,0.5,1.0 s1=10,20,30 s2=5
## Rscript generate_grid.R b1=1:100:33 I21=50,100  # generates b1 sequence from 1 to 100 by 33

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  cat("Error: No arguments provided.\n\n")
  cat("Usage: Rscript generate_grid.R [output=filename.csv] param1=val1,val2,... param2=val1,val2,...\n\n")
  cat("Examples:\n")
  cat("  Rscript generate_grid.R b1=1,33,66,100 I21=50,100\n")
  cat("  Rscript generate_grid.R output=grid.csv b1=1,33,66,100 I21=50,100 alpha=0.1,0.5\n")
  cat("  Rscript generate_grid.R b1=1:100:10 I21=50,100  # b1 from 1 to 100 by 10\n\n")
  cat("Note: If output is not specified, defaults to 'grid.csv'\n")
  quit(status = 1)
}

# Initialize variables
output_file <- "grid.csv"
param_list <- list()

# Parse each argument
for (arg in args) {
  # Split by '=' sign
  parts <- strsplit(arg, "=", fixed = TRUE)[[1]]
  
  if (length(parts) != 2) {
    cat(sprintf("Warning: Ignoring malformed argument '%s'\n", arg))
    next
  }
  
  param_name <- parts[1]
  param_values <- parts[2]
  
  # Check if this is the output file specification
  if (param_name == "output") {
    output_file <- param_values
    next
  }
  
  # Check if using sequence notation (start:end:by)
  if (grepl(":", param_values)) {
    seq_parts <- strsplit(param_values, ":", fixed = TRUE)[[1]]
    
    if (length(seq_parts) == 2) {
      # start:end (by=1)
      param_list[[param_name]] <- seq(as.numeric(seq_parts[1]), 
                                      as.numeric(seq_parts[2]))
    } else if (length(seq_parts) == 3) {
      # start:end:by
      param_list[[param_name]] <- seq(as.numeric(seq_parts[1]), 
                                      as.numeric(seq_parts[2]), 
                                      by = as.numeric(seq_parts[3]))
    } else {
      cat(sprintf("Warning: Invalid sequence notation for '%s'\n", param_name))
    }
  } else {
    # Parse comma-separated values
    values <- strsplit(param_values, ",", fixed = TRUE)[[1]]
    
    # Try to convert to numeric, keep as character if that fails
    numeric_values <- suppressWarnings(as.numeric(values))
    if (all(!is.na(numeric_values))) {
      param_list[[param_name]] <- numeric_values
    } else {
      param_list[[param_name]] <- values
    }
  }
}

# Check if we have any parameters
if (length(param_list) == 0) {
  cat("Error: No valid parameters specified.\n")
  quit(status = 1)
}

# Generate grid
cat("Generating parameter grid with:\n")
for (name in names(param_list)) {
  cat(sprintf("  %s: %s\n", name, paste(param_list[[name]], collapse = ", ")))
}

grid <- do.call(expand.grid, param_list)

# Write to CSV
write.csv(grid, output_file, row.names = FALSE)

cat(sprintf("\nGrid with %d combinations saved to '%s'\n", nrow(grid), output_file))
cat(sprintf("Columns: %s\n", paste(names(grid), collapse = ", ")))