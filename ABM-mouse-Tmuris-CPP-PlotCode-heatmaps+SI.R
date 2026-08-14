library(ggplot2)
library(patchwork)
library(viridis)
library(stringr)
library(dplyr)
library(here)


i_am("ABM-mouse-Tmuris-CPP-PlotCode-heatmapsOnly.R")

# Define simulation runs for plotting
# Uncomment one fnames block at a time
# fnames <- c(
#   "parameter_sweep_b1_vs_C1halfSat_16cores_100reps",
#   "parameter_sweep_b1_vs_s1_16cores_100reps",
#   "parameter_sweep_b1_vs_S1halfSat_16cores_100reps"
# )
# 
# fnames <- c(
#   "parameter_sweep_b1_vs_C2halfSat_16cores_100reps",
#   "parameter_sweep_b1_vs_s2_16cores_100reps",
#   "parameter_sweep_b1_vs_S2halfSat_16cores_100reps"
# )

fnames <- c(
  "parameter_sweep_b1_vs_b2_16cores_100reps",
  "parameter_sweep_b1_vs_I12_16cores_100reps",
  "parameter_sweep_b1_vs_I21_16cores_100reps"
)

# fnames <- c(
#   "parameter_sweep_b1_vs_infectivity_16cores_100reps",
#   "parameter_sweep_b1_vs_K_16cores_100reps",
#   "parameter_sweep_b1_vs_speed_16cores_100reps"
# )

# fnames <- c(
#   "parameter_sweep_b1_vs_speed_16cores_100reps",
#   "parameter_sweep_b1_vs_im_mort_larvae_16cores_100reps",
#   "parameter_sweep_b1_vs_infectivity_16cores_100reps"
# )


# Function to parse filename and load data
load_simulation_data <- function(fname) {
  # Updated pattern to handle optional z_param
  # Matches: parameter_sweep_X_vs_Y_[Z_VALUE_]Ncores_Mreps
  # The z_param part is optional (captured in group 3 and 4)
  pattern <- "^parameter_sweep_(.+?)_vs_(.+?)(?:_(.+?)_(\\d+(?:\\.\\d+)?|MULTI))?_(\\d+)cores_(\\d+)reps"
  
  m <- str_match(fname, pattern)
  
  nout <- list(
    x_param      = m[2],
    y_param      = m[3],
    z_param      = if(!is.na(m[4])) m[4] else NULL,  # z parameter name
    z_value      = if(!is.na(m[5])) m[5] else NULL,  # z parameter value
    n_cores      = as.integer(m[6]),
    n_replicates = as.integer(m[7])
  )
  
  # Create file_stub that matches the actual filename
  if (!is.null(nout$z_param)) {
    file_stub <- sprintf(
      "parameter_sweep_%s_vs_%s_%s_%s_%dcores_%dreps",
      nout$x_param,
      nout$y_param,
      nout$z_param,
      nout$z_value,
      nout$n_cores,
      nout$n_replicates
    )
  } else {
    file_stub <- sprintf(
      "parameter_sweep_%s_vs_%s_%dcores_%dreps",
      nout$x_param,
      nout$y_param,
      nout$n_cores,
      nout$n_replicates
    )
  }
  
  summary_stats <- read.csv(
    here(
      "results-cluster","results-cluster", file_stub,
      paste0(file_stub, "-summary_stats.csv")
    ),
    stringsAsFactors = FALSE
  )
  
  plot_data <- read.csv(
    here(
      "results-cluster","results-cluster", file_stub,
      paste0(file_stub, "-plot_data.csv")
    ),
    stringsAsFactors = FALSE
  )
  
  plot_data$intensity <- plot_data$L1 + plot_data$L2 + plot_data$L3 + plot_data$L4 + plot_data$adult.worms
  
  return(list(
    nout = nout,
    file_stub = file_stub,
    summary_stats = summary_stats,
    plot_data = plot_data
  ))
}

# Load all three datasets
data1 <- load_simulation_data(fnames[1])
data2 <- load_simulation_data(fnames[2])
data3 <- load_simulation_data(fnames[3])


# ## Remove b1=1 from simulation to create 4x4 plots (originally 5x5)
# data1$summary_stats <- data1$summary_stats[data1$summary_stats$b1 != 1,]
# data2$summary_stats <- data2$summary_stats[data2$summary_stats$b1 != 1,]
# data3$summary_stats <- data3$summary_stats[data3$summary_stats$b1 != 1,]
# 
# data1$plot_data <- data1$plot_data[data1$plot_data$b1 != 1,]
# data2$plot_data <- data2$plot_data[data2$plot_data$b1 != 1,]
# data3$plot_data <- data3$plot_data[data3$plot_data$b1 != 1,]
# 
# ### Uncomment for the appropriate data block
# # ### Block 1: C1, s1, S1 ####
# # ## Remove C1 half saturation values = 5
# # data1$summary_stats <- data1$summary_stats[data1$summary_stats$C1 != 5,]
# # # data2$summary_stats <- data2$summary_stats[data2$summary_stats$C1 != 2,]
# # # data3$summary_stats <- data3$summary_stats[data3$summary_stats$C1 != 2,]
# # 
# # data1$plot_data <- data1$plot_data[data1$plot_data$C1 != 5,]
# # # data2$plot_data <- data2$plot_data[data2$plot_data$C1 != 2,]
# # # data3$plot_data <- data3$plot_data[data3$plot_data$C1 != 2,]
# # 
# # ## Remove s1 = 75
# # # data1$summary_stats <- data1$summary_stats[data1$summary_stats$s1 != 75,]
# # data2$summary_stats <- data2$summary_stats[data2$summary_stats$s1 != 75,]
# # # data3$summary_stats <- data3$summary_stats[data3$summary_stats$s1 != 75,]
# # 
# # # data1$plot_data <- data1$plot_data[data1$plot_data$s1 != 75,]
# # data2$plot_data <- data2$plot_data[data2$plot_data$s1 != 75,]
# # # data3$plot_data <- data3$plot_data[data3$plot_data$s1 != 75,]
# # 
# # ## Remove S1 half sat = 5
# # # data1$summary_stats <- data1$summary_stats[data1$summary_stats$S1 != 5,]
# # # data2$summary_stats <- data2$summary_stats[data2$summary_stats$S1 != 5,]
# # data3$summary_stats <- data3$summary_stats[data3$summary_stats$S1 != 5,]
# # 
# # # data1$plot_data <- data1$plot_data[data1$plot_data$S1 != 5,]
# # # data2$plot_data <- data2$plot_data[data2$plot_data$S1 != 5,]
# # data3$plot_data <- data3$plot_data[data3$plot_data$S1 != 5,]
# 
# 
# ### Block 2: C2, s2, S2 ####
# ## Remove C2 half saturation values = 5
# data1$summary_stats <- data1$summary_stats[data1$summary_stats$C2 != 2,]
# # data2$summary_stats <- data2$summary_stats[data2$summary_stats$C2 != 5,]
# # data3$summary_stats <- data3$summary_stats[data3$summary_stats$C2 != 2,]
# 
# data1$plot_data <- data1$plot_data[data1$plot_data$C2 != 2,]
# # data2$plot_data <- data2$plot_data[data2$plot_data$C2 != 5,]
# # data3$plot_data <- data3$plot_data[data3$plot_data$C2 != 2,]
# 
# ## Remove s2 = 75
# # data1$summary_stats <- data1$summary_stats[data1$summary_stats$s2 != 75,]
# data2$summary_stats <- data2$summary_stats[data2$summary_stats$s2 != 75,]
# # data3$summary_stats <- data3$summary_stats[data3$summary_stats$s2 != 75,]
# 
# # data1$plot_data <- data1$plot_data[data1$plot_data$s2 != 75,]
# data2$plot_data <- data2$plot_data[data2$plot_data$s2 != 75,]
# # data3$plot_data <- data3$plot_data[data3$plot_data$s2 != 75,]
# 
# ## Remove S2 half sat = 5
# # data1$summary_stats <- data1$summary_stats[data1$summary_stats$S2 != 5,]
# # data2$summary_stats <- data2$summary_stats[data2$summary_stats$S2 != 5,]
# data3$summary_stats <- data3$summary_stats[data3$summary_stats$S2 != 5,]
# 
# # data1$plot_data <- data1$plot_data[data1$plot_data$S2 != 5,]
# # data2$plot_data <- data2$plot_data[data2$plot_data$S2 != 5,]
# data3$plot_data <- data3$plot_data[data3$plot_data$S2 != 5,]
# 
# 
# # ### Block 3: b2, I12, I21 ####
# # ## Remove b2 = 1
# # data1$summary_stats <- data1$summary_stats[data1$summary_stats$b2 != 1,]
# # # data2$summary_stats <- data2$summary_stats[data2$summary_stats$b2 != 1,]
# # # data3$summary_stats <- data3$summary_stats[data3$summary_stats$b2 != 1,]
# # 
# # data1$plot_data <- data1$plot_data[data1$plot_data$b2 != 1,]
# # # data2$plot_data <- data2$plot_data[data2$plot_data$b2 != 1,]
# # # data3$plot_data <- data3$plot_data[data3$plot_data$b2 != 1,]
# # 
# # ## Remove I12 = 150
# # # data1$summary_stats <- data1$summary_stats[data1$summary_stats$I12 != 150,]
# # data2$summary_stats <- data2$summary_stats[data2$summary_stats$I12 != 150,]
# # # data3$summary_stats <- data3$summary_stats[data3$summary_stats$I12 != 150,]
# # 
# # # data1$plot_data <- data1$plot_data[data1$plot_data$I12 != 150,]
# # data2$plot_data <- data2$plot_data[data2$plot_data$I12 != 150,]
# # # data3$plot_data <- data3$plot_data[data3$plot_data$I12 != 150,]
# # 
# # ## Remove I21 = 150
# # # data1$summary_stats <- data1$summary_stats[data1$summary_stats$I21 != 150,]
# # # data2$summary_stats <- data2$summary_stats[data2$summary_stats$I21 != 150,]
# # data3$summary_stats <- data3$summary_stats[data3$summary_stats$I21 != 150,]
# # 
# # # data1$plot_data <- data1$plot_data[data1$plot_data$I21 != 150,]
# # # data2$plot_data <- data2$plot_data[data2$plot_data$I21 != 150,]
# # data3$plot_data <- data3$plot_data[data3$plot_data$I21 != 150,]




### Summary stats ####
all_summary <- bind_rows(
  data1$summary_stats,
  data2$summary_stats,
  data3$summary_stats
)



burden_min <- min(all_summary$mean_worm_mass, na.rm = TRUE)
burden_max <- max(all_summary$mean_worm_mass, na.rm = TRUE)

# Midpoint of global burden scale
burden_mid <- burden_min + 0.5 * (burden_max - burden_min)

# Overwrite text_burd based on global midpoint
update_text_color <- function(summary_stats, midpoint) {
  summary_stats$text_burd <- ifelse(
    summary_stats$mean_worm_mass <= midpoint,
    "white",   # bottom 50% of global range
    "black"    # top 50%
  )
  return(summary_stats)
}

# Update burden text
data1$summary_stats <- update_text_color(data1$summary_stats, burden_mid)
data2$summary_stats <- update_text_color(data2$summary_stats, burden_mid)
data3$summary_stats <- update_text_color(data3$summary_stats, burden_mid)

# Get nice labels for axes
param_labels <- list(
  virulence_halfsat = "Worm mass (mg) where mouse death is 50% per day",
  K = "Mouse density (mice/ha.)",
  speed = "Mouse movement (sq. m/day)",
  decay_rate = "Egg decay rate (prob./day)",
  infectivity = "Egg infectivity",
  b1 = expression("Microbial challenge b"[1]),
  b2 = expression("Background Th2 activation b"[2]),
  apop1 = expression("Th1 apoptosis rate a"[1]),
  apop2 = expression("Th2 apoptosis rate a"[2]),
  c1 = expression("Worm-induced Th1 response c"[1]),
  c2 = expression("Worm-induced Th2 response c"[2]),
  C1halfSat = expression("Worm-induced Th1 response half-saturation C"[1]),
  C2halfSat = expression("Worm-induced Th2 response half-saturation C"[2]),    
  s1 = expression("Th1 self-activation rate s"[1]),
  s2 = expression("Th2 self-activation rate s"[2]),
  S1halfSat = expression("Th1 self-activation half-saturation S"[1]),
  S2halfSat = expression("Th2 self-activation half-saturation S"[2]),
  I12 = expression("Th2→Th1 inhibition sensitivity I"[12]),
  I21 = expression("Th1→Th2 inhibition sensitivity I"[21]),
  im_mort_adult = "Th2 cell density where worm death is 50% per day",
  im_mort_larvae = "Th2 density where larval death is 50% per day"
)

#### Functions ####
# Helper function to convert halfSat parameters to their base form for data parsing
strip_halfsat <- function(param_name) {
  if (grepl("halfSat$", param_name)) {
    return(sub("halfSat$", "", param_name))
  }
  return(param_name)
}

# Function to create a prevalence heatmap
create_prevalence_plot <- function(data, panel_letter, show_y_label = TRUE, show_legend = TRUE) {
  nout <- data$nout
  summary_stats <- data$summary_stats
  
  x_param <- nout$x_param
  y_param <- nout$y_param
  
  # Create versions for parsing data (without halfSat)
  x_param_data <- strip_halfsat(x_param)
  y_param_data <- strip_halfsat(y_param)
  
  x_label <- param_labels[[x_param]] %||% x_param
  y_label <- param_labels[[y_param]] %||% y_param
  
  # Create plot title/subtitle with z_param info if present
  if (!is.null(nout$z_param)) {
    z_label <- param_labels[[nout$z_param]] %||% nout$z_param
    plot_subtitle <- sprintf("%s = %s", z_label, nout$z_value)
  } else {
    plot_subtitle <- NULL
  }
  
  p <- ggplot(summary_stats, aes(x = factor(.data[[x_param_data]]), 
                                  y = factor(.data[[y_param_data]]), 
                                  fill = prevalence)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f\n±%.2f", prevalence, prevalence_ci),
                  color = text_prev), 
              size = 4, fontface = "bold") +
    scale_color_identity() +
    scale_fill_viridis_c(option = "inferno", na.value = "grey50", limits=c(0,1)) +
    labs(
      title = panel_letter,
      x = x_label, 
      y = if(show_y_label) y_label else "", 
      fill = "Prevalence",
      subtitle = plot_subtitle
    ) +
    theme_minimal(base_size = 14) + # was 12
    scale_x_discrete(position = "top") +
    scale_y_discrete(position = "right") +
    theme(
      plot.title = element_text(size = 22),
      legend.position = if(show_legend) "right" else "none",
      axis.text.y.left = element_blank(),
      axis.ticks.y.right = element_blank(),
      axis.ticks.x.top = element_blank(),
      axis.ticks.y.left = element_blank(),
      axis.ticks.x.bottom = element_blank(),
      axis.text.x.bottom = element_blank(),
      axis.title.y.right = element_text(angle = 270, vjust = 0),
      axis.text.y.right = element_text(angle = 270, hjust = 0.5, vjust = -2, size = 12),
      axis.text.x.top = element_text(hjust = 0.5, vjust = -2, size = 12),
      plot.margin = margin(0,0,0,0),
      panel.grid = element_blank()
    )
  
  return(p)
}

# Function to create a burden heatmap w/ histograms
create_burden_plot <- function(data, panel_letter, show_x_label = TRUE, show_legend = TRUE,
                               burden_limits = NULL)
{
  nout <- data$nout
  summary_stats <- data$summary_stats
  # plot_data <- data$plot_data
  plot_data <- data$plot_data[data$plot_data$tick == 36500,]
  
  x_param <- nout$x_param
  y_param <- nout$y_param
  
  # Create versions for parsing data (without halfSat)
  x_param_data <- strip_halfsat(x_param)
  y_param_data <- strip_halfsat(y_param)
  
  x_label <- param_labels[[x_param]] %||% x_param
  y_label <- param_labels[[y_param]] %||% y_param
  
  # Create plot title/subtitle with z_param info if present
  if (!is.null(nout$z_param)) {
    z_label <- param_labels[[nout$z_param]] %||% nout$z_param
    plot_subtitle <- sprintf("%s = %s", z_label, nout$z_value)
  } else {
    plot_subtitle <- NULL
  }
  
  p <- ggplot(
    data = plot_data, 
    aes(x = worm.mass)) +
    # aes(x = intensity)) +
    # Add colored background tiles using geom_rect
    geom_rect(aes(fill = mean_worm_mass), 
              xmin = -Inf, xmax = Inf,
              ymin = -Inf, ymax = Inf,
              alpha = 0.8) +
    # Histogram on top
    geom_histogram(
      binwidth = 0.6, # originally 0.8; adjusted to be closer on-page to Fig 4D
      fill = "white", 
      alpha = 0.6, 
      color = "gray20", 
      linewidth = 0.1
    ) +
    geom_text(data = summary_stats,
              aes(label = sprintf("%.1f\n±%.2f", mean_worm_mass, mean_worm_mass_ci),
                  x = Inf, y = Inf, hjust = 1.2, vjust = 1.5,
                  color = text_burd), size = 4, fontface = "bold", inherit.aes = FALSE) +
    scale_color_identity() +
    facet_grid(
      factor(.data[[y_param_data]], levels = rev(sort(unique(summary_stats[[y_param_data]])))) ~ 
        factor(.data[[x_param_data]], levels = sort(unique(summary_stats[[x_param_data]]))), 
    ) +
    scale_fill_viridis_c(
      option = "inferno",
      na.value = "grey50",
      limits = burden_limits
    ) +
    scale_x_continuous(
      breaks = scales::pretty_breaks(n = 3),
      # breaks = c(0,2,4),
      sec.axis = sec_axis(~ ., name = if(show_x_label) x_label else "")
    ) +
    scale_y_continuous(
      breaks = scales::breaks_extended(n = 4),
      expand = expansion(mult = c(0.06, 0.06)),
      sec.axis = sec_axis(~ ., name = y_label)
    ) +
    labs(
      title = panel_letter,
      x = if(show_x_label) "Worm burden (mg biomass)" else "",
      # x = if(show_x_label) "Intensity" else "",
      y = "Frequency",
      fill = "Mean\nburden\n(mg)", 
      subtitle = plot_subtitle
    ) +
    theme_minimal(base_size = 14) + # was 12
    theme(
      legend.position = if(show_legend) "right" else "none",
      plot.title = element_text(size = 22),
      strip.text = element_text(size = 12), # was 9
      panel.spacing = unit(0.05, "lines"),
      panel.border = element_rect(color = "white", fill = NA, linewidth = 0.1),
      # axis.text = element_blank(),
      axis.title.x.top = element_text(hjust = 0.5, vjust = 0.5, size = 14),
      axis.title.x = element_text(hjust = 0.5, size = 15),
      axis.text.x.top = element_blank(),  # Hide top axis text
      axis.ticks.x.top = element_blank(),  # Hide top axis ticks
      axis.title.y = element_text(hjust = 0.5, size = 15),
      axis.title.y.right = element_text(hjust = 0.5, size = 14),
      axis.text.y.right = element_blank(),  # Hide right axis text
      axis.ticks.y.right = element_blank(),  # Hide right axis ticks
      plot.margin = margin(0,0,0,0) # trying to slightly reduce this panel's size relative to other panels
    )
  
  # Adjust axis labels based on position
  if (!show_x_label) {
    p <- p + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank()
    )
  }
  
  return(p)
}

# Function to create a pooled burden histogram for one dataset,
# fixed at a single x_param value, pooled across all y_param values
create_burden_histogram_pooled <- function(data, panel_letter, x_value, show_legend = FALSE) {
  nout <- data$nout
  plot_data <- data$plot_data[data$plot_data$tick == 36500, ]
  
  x_param <- nout$x_param
  y_param <- nout$y_param
  x_param_data <- strip_halfsat(x_param)
  y_param_data <- strip_halfsat(y_param)
  
  y_label <- param_labels[[y_param]] %||% y_param
  
  # Filter to the desired x_param value; this pools across ALL y_param
  # values (and all replicates) at that column
  # pooled_data <- plot_data[plot_data[[x_param_data]] == x_value, ]
  
  # Alternative: pool all data associated with the given y_param
  pooled_data <- plot_data
  
  if (nrow(pooled_data) == 0) {
    warning(sprintf("No data found for %s = %s in %s -- skipping",
                    x_param_data, x_value, data$file_stub))
    return(NULL)
  }
  
  # Pooled mean burden + 95% CI across all pooled rows
  pooled_stats <- pooled_data %>%
    summarise(
      mean_wm = mean(worm.mass, na.rm = TRUE),
      se_wm   = sd(worm.mass, na.rm = TRUE) / sqrt(sum(!is.na(worm.mass))),
      ci_wm   = 1.96 * se_wm,
      var_wm = var(worm.mass, na.rm = TRUE)
    )
  
  y_label_expr <- if (is.expression(y_label)) y_label[[1]] else y_label
  
  plot_subtitle <- bquote( .(y_label_expr) )
  
  p <- ggplot(pooled_data, aes(x = worm.mass)) +
    geom_histogram(
      binwidth = 0.6,           # matches original D-F panel binwidth
      fill = "gray40",
      color = "white",
      linewidth = 0.1
    ) +
    geom_text(
      data = pooled_stats,
      aes(label = sprintf("mean = %.1f (±%.2f)\nvariance = %.2f", mean_wm, ci_wm, var_wm)),
      x = Inf, y = Inf, hjust = 1.2, vjust = 1.5,
      size = 4, fontface = "bold", color = "black",
      inherit.aes = FALSE
    ) +
    labs(
      title = panel_letter,
      x = "Worm burden (mg biomass)",
      y = "Frequency",
      subtitle = plot_subtitle
    ) +
    theme_classic(base_size = 16) +
    theme(
      legend.position = if (show_legend) "right" else "none",
      plot.title = element_text(size = 22),
      plot.subtitle = element_text(size = 12.5),
      axis.title.x = element_text(hjust = 0.5, size = 17),
      axis.title.y = element_text(hjust = 0.5, size = 17),
      plot.margin = margin(5, 5, 5, 5)
    )
  
  return(p)
}

### Generate all 6 plots ####

# Top row: Prevalence plots for all 3 runs
p1 <- create_prevalence_plot(data1, "A", show_y_label = TRUE, show_legend = FALSE)
p2 <- create_prevalence_plot(data2, "B", show_y_label = TRUE, show_legend = FALSE)
p3 <- create_prevalence_plot(data3, "C", show_y_label = TRUE, show_legend = TRUE)

# Bottom row: Burden plots for all 3 runs
p4 <- create_burden_plot(data1, "D", show_x_label = TRUE,  show_legend = FALSE,
                         burden_limits = c(burden_min, burden_max)) 

p5 <- create_burden_plot(data2, "E", show_x_label = TRUE, show_legend = FALSE,
                         burden_limits = c(burden_min, burden_max))

p6 <- create_burden_plot(data3, "F", show_x_label = TRUE, show_legend = TRUE,
                         burden_limits = c(burden_min, burden_max))


## Uncomment for Fig 2 p4: need custom bins & axis ticks

create_burden_plot_p4 <- function(data, panel_letter, show_x_label = TRUE, show_legend = TRUE,
                               burden_limits = NULL)
{
  nout <- data$nout
  summary_stats <- data$summary_stats
  plot_data <- data$plot_data

  x_param <- nout$x_param
  y_param <- nout$y_param

  # Create versions for parsing data (without halfSat)
  x_param_data <- strip_halfsat(x_param)
  y_param_data <- strip_halfsat(y_param)

  x_label <- param_labels[[x_param]] %||% x_param
  y_label <- param_labels[[y_param]] %||% y_param

  # Create plot title/subtitle with z_param info if present
  if (!is.null(nout$z_param)) {
    z_label <- param_labels[[nout$z_param]] %||% nout$z_param
    plot_subtitle <- sprintf("%s = %s", z_label, nout$z_value)
  } else {
    plot_subtitle <- NULL
  }

  p <- ggplot(
    # plot_data <- data$plot_data,
    plot_data <- data$plot_data[data$plot_data$tick == 36500,],
    aes(x = worm.mass)) +
    # Add colored background tiles using geom_rect
    geom_rect(aes(fill = mean_worm_mass),
              xmin = -Inf, xmax = Inf,
              ymin = -Inf, ymax = Inf,
              alpha = 0.8) +
    # Histogram on top
    geom_histogram(
      binwidth = 1.5,
      # binwidth = 2, 
      fill = "white",
      alpha = 0.6,
      color = "gray20",
      linewidth = 0.1
    ) +
    geom_text(data = summary_stats,
              aes(label = sprintf("%.1f\n±%.2f", mean_worm_mass, mean_worm_mass_ci),
                  x = Inf, y = Inf, hjust = 1.2, vjust = 1.5,
                  color = text_burd), size = 4, fontface = "bold", inherit.aes = FALSE) +
    scale_color_identity() +
    facet_grid(
      factor(.data[[y_param_data]], levels = rev(sort(unique(summary_stats[[y_param_data]])))) ~
        factor(.data[[x_param_data]], levels = sort(unique(summary_stats[[x_param_data]]))),
    ) +
    scale_fill_viridis_c(
      option = "inferno",
      na.value = "grey50",
      limits = burden_limits
    ) +
    scale_x_continuous(
      # breaks = scales::pretty_breaks(n = 3),
      breaks = c(0,9,18),
      sec.axis = sec_axis(~ ., name = if(show_x_label) x_label else "")
    ) +
    scale_y_continuous(
      breaks = scales::breaks_extended(n = 4),
      # breaks = c(0,5,10,15),
      expand = expansion(mult = c(0.06, 0.06)),
      sec.axis = sec_axis(~ ., name = y_label)
    ) +
    labs(
      title = panel_letter,
      x = if(show_x_label) "Worm burden (mg biomass)" else "",
      y = "Frequency",
      fill = "Mean\nburden\n(mg)",
      subtitle = plot_subtitle
    ) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = if(show_legend) "right" else "none",
      plot.title = element_text(size = 22),
      strip.text = element_text(size = 12), # was 9
      panel.spacing = unit(0.05, "lines"),
      panel.border = element_rect(color = "white", fill = NA, linewidth = 0.1),
      # axis.text = element_blank(),
      axis.title.x.top = element_text(hjust = 0.5, vjust = 0.5, size = 14),
      axis.title.x = element_text(hjust = 0.5, size = 15),
      axis.text.x.top = element_blank(),  # Hide top axis text
      axis.ticks.x.top = element_blank(),  # Hide top axis ticks
      axis.title.y = element_text(hjust = 0.5, size = 15),
      axis.title.y.right = element_text(hjust = 0.5, size = 14),
      axis.text.y.right = element_blank(),  # Hide right axis text
      axis.ticks.y.right = element_blank(),  # Hide right axis ticks
      plot.margin = margin(0,0,0,0) # trying to slightly reduce this panel's size relative to other panels
    )

  # Adjust axis labels based on position
  if (!show_x_label) {
    p <- p + theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank()
    )
  }

  return(p)
}
# 
# p4 <- create_burden_plot_p4(data1, "D", show_x_label = TRUE,  show_legend = FALSE,
#                          burden_limits = c(burden_min, burden_max))

# p5 <- create_burden_plot_p4(data2, "E", show_x_label = TRUE,  show_legend = FALSE,
#                             burden_limits = c(burden_min, burden_max))

# Combine into 6-panel figure
combined <- cowplot::plot_grid(
  p1, NULL, p2, NULL, p3,
  p4, NULL, p5, NULL, p6,
  ncol = 5,
  align = "hv",
  axis = "tblr",
  rel_widths = c(1, -0.12, 1, -0.12, 1),
  rel_heights = c(1, 1),
  greedy = TRUE
) 

# library(patchwork)
# 
# combined <- (p1 | p2 | p3) / (p4 | p5 | p6) +
#   plot_layout(
#     widths = c(1, 1, 1),
#     heights = c(1, 1)
#   ) + 
#   theme(plot.margin = unit(c(1,1,1,1), "pt"))

# Create output filename (using first file_stub as base)
output_filename <- paste0(data1$file_stub, "_4x4_c1_200c2_40s1s2_5S2_650mL120mA1k-MAIN.png")

# Save as PNG
ggsave(
  filename = here("figures", output_filename),
  combined,
  width = 16,
  height = 10,
  dpi = 300,
  bg = "white"
)


# # # Generate the 3 pooled histogram panels at x_param (b1) = 33
# # p1_pooled <- create_burden_histogram_pooled(data1, "A", x_value = 66)
# # p2_pooled <- create_burden_histogram_pooled(data2, "B", x_value = 66)
# # p3_pooled <- create_burden_histogram_pooled(data3, "C", x_value = 66)
# 
# # Generate the 3 pooled histogram panels
# p1_pooled <- create_burden_histogram_pooled(data1, "A")
# p2_pooled <- create_burden_histogram_pooled(data2, "B")
# p3_pooled <- create_burden_histogram_pooled(data3, "C")
# 
# # Combine into a single 3-panel figure
# combined_pooled <- cowplot::plot_grid(
#   p1_pooled, p2_pooled, p3_pooled,
#   ncol = 3,
#   align = "hv",
#   axis = "tblr"
# )
# 
# # Save
# output_filename_pooled <- paste0(output_filename, "_pooled_histograms.png")
# 
# ggsave(
#   filename = here("figures", output_filename_pooled),
#   combined_pooled,
#   width = 14,
#   height = 5,
#   dpi = 300,
#   bg = "white"
# )
