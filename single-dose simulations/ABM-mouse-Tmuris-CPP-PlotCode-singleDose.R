######## Plot code for single-dose simulations ###############

library(ggplot2)
library(patchwork)
library(viridis)
library(stringr)
library(dplyr)
library(here)
library(gtable)
library(grid)

setwd("G:/My Drive/FandM/Projects/Mouse immunology/ABM simulation/ABM in R/single dose simulations")

plot_tick_val <- 35 # Time point to plot (in days post-infection)

i_am("ABM-mouse-Tmuris-CPP-PlotCode-singleDose.R")

fname <- "parameter_sweep_init_worm_burden_vs_b1_5cores_1reps"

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
    # "results-cluster","out-b1sweep",
    paste0(file_stub),
    paste0(file_stub, "-summary_stats.csv")
  ),
  stringsAsFactors = FALSE
)

plot_data <- read.csv(
  here(
    # "results-cluster","out-b1sweep",
    paste0(file_stub),
    paste0(file_stub, "-plot_data.csv")
  ),
  stringsAsFactors = FALSE
)

out.mousemat <- read.csv(
  here(
    # "results-cluster","out-b1sweep",
    paste0(file_stub),
    paste0(file_stub, "_time-series-data.csv")
  ),
  stringsAsFactors = FALSE
)

# out.patchmat <- read.csv(
#   here(
#     "results-cluster","out-100reps",
#     paste0(file_stub, "_patch-data.csv")
#   ),
#   stringsAsFactors = FALSE
# )


ntick <- out.mousemat[1,]$ntick
# patch.dim <- ncol(out.patchmat) - 4


# Get nice labels for axes
param_labels <- list(
  virulence_halfsat = "Worm mass (mg) where mouse death is 50% per day",
  K = "Mouse density (mice/ha.)",
  speed = "Mouse movement (sq. m/day)",
  decay_rate = "Egg decay rate (prob./day)",
  infectivity = "Egg infectivity",
  b1 = "Microbial challenge (b1)",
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
  im_mort_larvae = "Th2 cell density where larval death is 50% per day",
  Th2_bias_variance = "Init. immune varnc.",
  init_worm_burden = "Dose"
)

# Helper function to convert halfSat parameters to their base form for data parsing
strip_halfsat <- function(param_name) {
  if (grepl("halfSat$", param_name)) {
    return(sub("halfSat$", "", param_name))
  }
  return(param_name)
}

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

# Create faceting formula and labels
# Combine x and y parameters to create unique parameter combinations
out.mousemat <- out.mousemat %>%
  mutate(
    param_combo = paste0(
      x_param, " = ", get(x_param_data), "\n",
      y_param, " = ", get(y_param_data)
    )
  )

#### Plots ####

# # Plot 1: Worm biomass over time (faceted by parameter combo)
# gp <- ggplot(
#   data = plot_data,
#   aes(
#     x = tick,
#     y = worm.mass,
#     col = as.factor(mouseID)
#   )
# ) + 
#   geom_line() +
#   facet_wrap(init_worm_burden ~ Th2_bias_variance, scales = "free_y") +
#   theme_classic() + 
#   # coord_cartesian(
#   #   xlim = c(200, 400),
#   #   ylim = c(0, 3.5)
#   # ) +
#   # scale_y_continuous(transform = "log10") +
#   theme(
#     legend.position = "none",
#     strip.background = element_rect(fill = "grey90", color = "black"),
#     strip.text = element_text(size = 9)
#   ) +
#   labs(
#     title = "Worm Biomass Over Time",
#     y = "Worm mass (mg)",
#     x = "Day"
#   )
# gp
# 
# 
# # Plot 2: Th1 & Th2 numbers (faceted by parameter combo)
# plot_data$mouseID <- factor(plot_data$mouseID)
# 
# x_values <- unique(plot_data[[x_param_data]])
# y_values <- unique(plot_data[[y_param_data]])
# 
# x_lookup <- setNames(paste0(x_label, " = ", x_values), x_values)
# y_lookup <- setNames(paste0(y_label, " = ", y_values), y_values)
# 
# all_lookups <- c(x_lookup, y_lookup)
# 
# bp2 <- ggplot(
#   data = plot_data[plot_data$replicate == 1,],
#   aes(
#     x = tick,
#     group = mouseID,
#   )
# ) +
#   geom_line(
#     aes(
#       y = Th1
#     ),
#     color = "red",
#     show.legend = F
#   ) +
#   geom_line(
#     aes(
#       y = Th2
#     ),
#     color = "blue",
#     show.legend = F
#   ) +
#   facet_grid(
#     rows = vars(.data[[x_param_data]]), 
#     cols = vars(.data[[y_param_data]]),
#     # as_labeller looks up the value in our combined named vector
#     labeller = as_labeller(all_lookups),
#     axes = "all",           
#     axis.labels = "margins"  
#   ) +
#   theme_classic() +
#   theme(
#     strip.background = element_rect(fill = "grey90", color = "black"),
#     strip.text = element_text(size = 9)
#   ) +
#   labs(
#     title = "Th1 (red) & Th2 (blue) Densities",
#     y = "x1000 Cells",
#     x = "Day"
#   )
# # bp2
# 
# bp2
# # gp

# # Plot 2: Th1 & Th2 numbers (faceted by parameter combo)
# plot_data$mouseID <- factor(plot_data$mouseID)
# x_values <- sort(unique(plot_data[[x_param_data]]))  # Sort to ensure consistent order
# y_values <- sort(unique(plot_data[[y_param_data]]))  # Sort to ensure consistent order
# x_lookup <- setNames(paste0(x_label, " = ", x_values), x_values)
# y_lookup <- setNames(paste0(y_label, " = ", y_values), y_values)
# 
# all_lookups <- c(x_lookup, y_lookup)
# 
# melt.dat <- tidyr::pivot_longer(plot_data, 
#                                 cols = c(Th1, Th2),
#                                 names_to = "Effector",
#                                 values_to = "value")
# 
# # Create all combinations in the order that facet_grid displays them
# # facet_grid with rows/cols arranges: top-left, top-right, middle-left, middle-right, etc.
# facet_combinations <- expand.grid(
#   y_val = y_values,  
#   x_val = x_values   
# )
# 
# # For histograms - panel labels in reading order: A, B (top row), E, F (middle), I, J (bottom)
# hist_labels <- facet_combinations
# hist_labels$panel_label <- c("A", "B", "E", "F", "I", "J")
# names(hist_labels) <- c(y_param_data, x_param_data, "panel_label")
# 
# # Update label_data to match all facet combinations
# label_data <- facet_combinations
# label_data$label <- paste0("Dose = ", facet_combinations$x_val, ", b1 = ", facet_combinations$y_val)
# names(label_data)[1:2] <- c(y_param_data, x_param_data)
# 
# 
# 
# hp <- ggplot(
#   data = plot_data[plot_data$tick %in% 35, ],
#   aes(x = worm.mass)
# ) + 
#   geom_histogram(
#     fill = "grey40",
#     color = "white"
#   ) +
#   geom_text(
#     data = label_data,
#     aes(x = Inf, y = Inf, label = label),
#     hjust = 1.1,
#     vjust = 1.5,
#     size = 3
#   ) +
#   geom_text(
#     data = hist_labels,
#     aes(x = -Inf, y = Inf, label = panel_label),
#     hjust = -0.5,
#     vjust = 1.5,
#     size = 5,
#   ) +
#   facet_grid(
#     rows = vars(.data[[x_param_data]]), 
#     cols = vars(.data[[y_param_data]]),
#     labeller = as_labeller(all_lookups),
#     axes = "all",           
#     axis.labels = "margins"  
#   ) +
#   ylim(0,200) +
#   labs(
#     x = "Worm mass (mg)",
#     y = "Frequency",
#   ) +
#   theme_classic() +
#   theme(
#     legend.position = "none",
#     strip.background = element_blank(),
#     strip.text = element_blank(),
#   )
# 
# # For boxplots - panel labels: C, D (top row), G, H (middle), K, L (bottom)
# box_labels <- facet_combinations
# box_labels$panel_label <- c("C", "D", "G", "H", "K", "L")
# names(box_labels) <- c(y_param_data, x_param_data, "panel_label")
# 
# # Update label_data to match all facet combinations
# label_data <- facet_combinations
# label_data$label <- paste0("Dose = ", facet_combinations$x_val, ", b1 =", facet_combinations$y_val)
# names(label_data)[1:2] <- c(y_param_data, x_param_data)
# 
# bp2 <- ggplot(
#   data = melt.dat[melt.dat$replicate == 1 & melt.dat$tick == 35,],
#   aes(
#     x = Effector,
#     y = value,
#     group = Effector,
#     color = Effector
#   )
# ) +
#   geom_boxplot(
#     outliers = F
#   ) +
#   geom_point(
#     position = position_jitterdodge(),
#     shape = 1
#   ) +
#   geom_text(
#     data = label_data,
#     aes(x = Inf, y = Inf, label = label),
#     hjust = 1.1,
#     vjust = 1.5,
#     size = 3,
#     color = "black",
#     inherit.aes = FALSE  # Add this line
#   ) +
#   geom_text(
#     data = box_labels,
#     aes(x = -Inf, y = Inf, label = panel_label),
#     hjust = -0.5,
#     vjust = 1.5,
#     size = 5,
#     color = "black",  
#     inherit.aes = FALSE
#   ) +
#   facet_grid(
#     rows = vars(.data[[x_param_data]]),
#     cols = vars(.data[[y_param_data]]),
#     labeller = as_labeller(all_lookups),
#     axes = "all",           
#     axis.labels = "margins"  
#   ) +
#   ylim(0,450) +
#   theme_classic() +
#   theme(
#     legend.position = "none",
#     strip.background = element_blank(),
#     strip.text = element_blank()
#   ) +
#   labs(
#     y = "x1000 Cells",
#   )
# 
# cp <- cowplot::plot_grid(hp, bp2, 
#                          align = "hv",
#                          axis = "tblr"
# )
# 
# cp
# 
# ggsave(cp, file = "figure-dose_response-s1s2_50-C2_1-c2_41-C1_20-c1_200-immortlarv_100.png")
# 
# # ggsave(bp2, file = "Th_variance_vs_dose_I21-95_c2-35_larvMort2k_adMort5k_L2mort.png", width = 6, height = 4, units = "in")
# # ggsave(hp, file = "histo-burden-variance_vs_dose_I21-95_c2-35_larvMort2k_adMort5k_L2mort.png", width = 6, height = 4, units = "in")
# 


# ### Dual-axis panels: histogram (primary) + boxplot (secondary)
# offset <- 50
# scale_factor <- (170 - offset) / 450  # maps cell counts (0-450) onto 50-170
# 
# xmax_val <- round(max(plot_data[plot_data$tick %in% 35, ]$worm.mass))
# 
# # Fixed x positions for the boxplots (Th1 and Th2)
# th1_x <- 11
# th2_x <- 18
# panel_list <- list()
# panel_letters <- c("A","B","C","D","E","F","G","H","I","J","K","L")
# idx <- 0
# 
# for (xv in x_values) {
#   for (yv in y_values) {
#     idx <- idx + 1
#     
#     hist_sub <- plot_data[
#       plot_data$tick == 35 &
#         plot_data[[x_param_data]] == xv &
#         plot_data[[y_param_data]] == yv,
#     ]
#     
#     box_sub <- melt.dat[
#       melt.dat$replicate == 1 &
#         melt.dat$tick == 35 &
#         melt.dat[[x_param_data]] == xv &
#         melt.dat[[y_param_data]] == yv,
#     ]
#     
#     # Compute boxplot stats manually, scaled to primary axis
#     box_stats <- box_sub %>%
#       group_by(Effector) %>%
#       summarise(
#         lower  = quantile(value, 0.25) * scale_factor + offset,
#         middle = median(value)         * scale_factor + offset,
#         upper  = quantile(value, 0.75) * scale_factor + offset,
#         ymin   = min(value)            * scale_factor + offset,
#         ymax   = max(value)            * scale_factor + offset,
#         .groups = "drop"
#       ) %>%
#       mutate(x = ifelse(Effector == "Th1", th1_x, th2_x))
#     
#     # Jittered points, also scaled
#     box_points <- box_sub %>%
#       mutate(
#         x        = ifelse(Effector == "Th1", th1_x, th2_x) +
#           runif(n(), -0.15 * th1_x, 0.15 * th1_x),
#         y_scaled = value * scale_factor + offset
#       )
#     
#     panel_title <- panel_letters[idx]
#     panel_label <- paste0(x_label, " = ", xv, ",  ", y_label, " = ", yv)
#     
#     col_idx <- which(y_values == yv)
#     
#     p <- ggplot() +
#       # Histogram on primary y-axis
#       geom_histogram(
#         data  = hist_sub,
#         aes(x = worm.mass),
#         fill  = "grey40",
#         color = "white",
#       ) +
#       # Boxplots (manually drawn, scaled to primary y)
#       geom_boxplot(
#         data = box_stats,
#         aes(
#           x      = x,
#           ymin   = ymin,
#           lower  = lower,
#           middle = middle,
#           upper  = upper,
#           ymax   = ymax,
#           fill   = Effector
#         ),
#         stat  = "identity",
#         width = 5,
#         alpha = 0.6
#       ) +
#       # Jittered points
#       geom_point(
#         data  = box_points,
#         aes(x = x, y = y_scaled, color = Effector),
#         shape = 1,
#         size  = 1.5
#       ) +
#       # # Effector labels below the boxplots
#       # annotate(
#       #   "text",
#       #   x     = c(th1_x, th2_x),
#       #   y     = offset - 8,
#       #   label = c("Th1", "Th2"),
#       #   size  = 3,
#       #   color = c("firebrick", "steelblue")
#       # ) +
#       # Effector labels just below the lowest data point
#       geom_text(
#         data = box_stats,
#         aes(
#           x     = x,
#           y     = ymin - 15,
#           label = Effector,
#           color = Effector
#         ),
#         size = 4
#       ) +
#       # scale_fill_manual(values  = c(Th1 = "firebrick",  Th2 = "steelblue")) +
#       # scale_color_manual(values = c(Th1 = "firebrick",  Th2 = "steelblue")) +
#       scale_y_continuous(
#         name     = "Frequency",
#         limits   = c(-12, 170),
#         sec.axis = sec_axis(
#           transform = ~ (. - offset) / scale_factor,
#           name      = "x1000 Cells",
#           breaks    = seq(0, 400, by = 100)
#         )
#       ) +
#       scale_x_continuous(
#         name   = "Worm mass (mg)",
#         limits = c(0, xmax_val)
#       ) +
#       # inside ggplot(), replace labs(title = panel_title) with:
#       labs(title = panel_title) +
#       annotate(
#         "text",
#         x     = Inf,
#         y     = Inf,
#         label = panel_label,
#         hjust = 1.05,
#         vjust = 1,
#         size  = 4,
#         color = "grey30"
#       ) +
#       theme_classic() +
#       theme(
#         legend.position = "none",
#         plot.title = element_text(size = 20),
#         axis.text.x = element_text(size = 12),
#         axis.title.x = element_text(size = 14),
#         # Left column: hide secondary axis text only
#         axis.title.y.right = if (col_idx == 1) element_blank() else element_text(size = 14),
#         axis.text.y.right = if (col_idx == 1) element_blank() else element_text(size = 12),
#         axis.ticks.y.right = element_line(color = "grey30"),
#         # Right column: hide primary axis text only
#         axis.title.y.left = if (col_idx == 2) element_blank() else element_text(size = 14),
#         axis.text.y.left = if (col_idx == 2) element_blank() else element_text(size = 12),
#         axis.ticks.y.left = element_line(color = "grey30"),
#         plot.margin = margin(t = 5, r = if (col_idx == 1) 0 else 5,
#                              b = 5, l = if (col_idx == 2) 0 else 5)
#       )
#     
#     panel_list[[idx]] <- p
#     
#   }
# }
# 
# panel_list_spaced <- list()
# for (r in seq_len(n_rows)) {
#   for (c in seq_len(n_cols)) {
#     panel_list_spaced <- c(panel_list_spaced, list(panel_list[[(r - 1) * n_cols + c]]))
#     if (c < n_cols) {
#       panel_list_spaced <- c(panel_list_spaced, list(NULL))
#     }
#   }
# }

#### Boxplots as insets ####
x_values <- sort(unique(plot_data[[x_param_data]]))  # Sort to ensure consistent order
y_values <- sort(unique(plot_data[[y_param_data]]))  # Sort to ensure consistent order
x_lookup <- setNames(paste0(x_label, " = ", x_values), x_values)
y_lookup <- setNames(paste0(y_label, " = ", y_values), y_values)

all_lookups <- c(x_lookup, y_lookup)

melt.dat <- tidyr::pivot_longer(plot_data,
                                cols = c(Th1, Th2),
                                names_to = "Effector",
                                values_to = "value")

# Create all combinations in the order that facet_grid displays them
# facet_grid with rows/cols arranges: top-left, top-right, middle-left, middle-right, etc.
facet_combinations <- expand.grid(
  y_val = y_values,
  x_val = x_values
)

# For histograms - panel labels in reading order: A, B (top row), E, F (middle), I, J (bottom)
hist_labels <- facet_combinations
hist_labels$panel_label <- c("A", "B", "E", "F", "I", "J")
names(hist_labels) <- c(y_param_data, x_param_data, "panel_label")

# Update label_data to match all facet combinations
label_data <- facet_combinations
label_data$label <- paste0("Dose = ", facet_combinations$x_val, ", b1 = ", facet_combinations$y_val)
names(label_data)[1:2] <- c(y_param_data, x_param_data)

xmax_val <- round(max(plot_data[plot_data$tick %in% plot_tick_val, ]$worm.mass))

panel_list <- list()
panel_letters <- c("A","B","C","D","E","F","G","H","I","J","K","L")
idx <- 0

for (xv in x_values) {
  for (yv in y_values) {
    idx <- idx + 1
    
    hist_sub <- plot_data[
      plot_data$tick == plot_tick_val &
        plot_data[[x_param_data]] == xv &
        plot_data[[y_param_data]] == yv,
    ]
    
    box_sub <- melt.dat[
      melt.dat$replicate == 1 &
        melt.dat$tick == plot_tick_val &
        melt.dat[[x_param_data]] == xv &
        melt.dat[[y_param_data]] == yv,
    ]
    
    panel_title <- panel_letters[idx]
    panel_label <- paste0(x_label, " = ", xv, ",  ", y_label, " = ", yv)
    
    col_idx <- which(y_values == yv)
    
    # Build inset boxplot
    inset <- ggplot(
      data = box_sub,
      aes(x = Effector, y = value, fill = Effector, color = Effector)
    ) +
      geom_boxplot(
        alpha    = 0.6,
        outliers = FALSE,
        width    = 0.5
      ) +
      geom_point(
        shape    = 1,
        size     = 1,
        position = position_jitter(width = 0.1)
      ) +
      labs(y = "x1000 Cells") +
      # scale_fill_manual(values  = c(Th1 = "firebrick", Th2 = "steelblue")) +
      # scale_color_manual(values = c(Th1 = "firebrick", Th2 = "steelblue")) +
      theme_classic(
      ) +
      theme(legend.position = "none", 
            axis.title.x = element_blank(),
            axis.title.y = element_text(size = 12),
            axis.text.x = element_text(size = 12),
            axis.text.y = element_text(size = 10),
            panel.background = element_rect(fill = "transparent", colour = NA),
            plot.background = element_rect(fill = "transparent", colour = NA)
            )
    
    inset_grob <- ggplotGrob(inset)
    
    # Inset position in parent plot data units; adjust to taste
    # Inset position in parent plot data units; adjust to taste
    # inset_xmin <- if (panel_letters[idx] == "D" | panel_letters[idx] == "F") xmax_val * 0.00 - 0.75 else xmax_val * 0.5
    # inset_xmax <- if (panel_letters[idx] == "D" | panel_letters[idx] == "F") xmax_val * 0.60 - 0.75 else xmax_val * 1.1
    inset_xmin <- 7
    inset_xmax <- 20
    # inset_xmin <- xmax_val * 0.38
    # inset_xmax <- xmax_val * 0.98
    # inset_ymin <- 25 * (500 / 200)
    # inset_ymax <- 210 * (500 / 200)
    inset_ymin <- 25 * (80 / 200)
    inset_ymax <- 210 * (80 / 200)
    
    p <- ggplot() +
      geom_histogram(
        data  = hist_sub,
        aes(x = worm.mass),
        binwidth = 1,
        fill  = "grey40",
        color = "white"
      ) +
      annotation_custom(
        grob = inset_grob,
        xmin = inset_xmin,
        xmax = inset_xmax,
        ymin = inset_ymin,
        ymax = inset_ymax
      ) +
      annotate(
        "text",
        x     = Inf,
        # y     = Inf,
        # # y = 230 * (500 / 200),
        # y = 230 * (100 / 200),
        y = 92,
        label = panel_label,
        hjust = 1.05,
        vjust = 1,
        size  = 4,
        color = "grey30"
      ) +
      # scale_y_continuous(
      #   name   = "Frequency",
      #   limits = c(0, 200)
      # ) +
      coord_cartesian(
        # xlim = c(-0.5, xmax_val),
        ylim = c(0,80),
        # ylim = c(0,200 * (500 / 200)),
        clip = "off"
      ) +
      scale_x_continuous(
        name   = "Worm mass (mg)",
        # limits = c(-0.5, xmax_val)
        limits = c(-0.5, 30)
      ) +
      labs(title = panel_title, 
           # x = "Worm mass (mg)",
           y = "Frequency"
           ) +
      theme_classic() +
      theme(
        legend.position = "none",
        plot.title      = element_text(size = 20),
        axis.text.x     = element_text(size = 12),
        axis.title.x    = element_text(size = 14),
        axis.title.y    = element_text(size = 14),
        axis.text.y     = element_text(size = 12),
        plot.margin     = margin(5, 5, 5, 5)
      )
    
    panel_list[[idx]] <- p
    
  }
}

n_rows <- length(x_values)
n_cols <- length(y_values)

panel_list_spaced <- list()
for (r in seq_len(n_rows)) {
  for (c in seq_len(n_cols)) {
    panel_list_spaced <- c(panel_list_spaced, list(panel_list[[(r - 1) * n_cols + c]]))
    if (c < n_cols) {
      panel_list_spaced <- c(panel_list_spaced, list(NULL))
    }
  }
}

cp <- cowplot::plot_grid(
  plotlist   = panel_list_spaced,
  ncol       = 3,
  # align      = "hv",
  # axis       = "tblr",
  rel_widths = c(1, 0.05, 1)  # adjust the negative value to taste
)

# cp

ggsave(cp,
       file = "figure-dose_response-c1_200c2_40s1s2_50S2_65mL120mA1k.png",
       width  = 5 * length(y_values),
       height = 3 * length(x_values),
       units  = "in")

# ggsave(cp, file = "figure-dose_response-parameters_as_in_1st_submission.png")

# test <- plot_data %>% group_by(tick, b1, init_worm_burden) %>% summarise(n.mice = sum(unique(mouseID)), worm.mass = mean(worm.mass))
# 
# plot(y =  test[test$b1 == 50 & test$init_worm_burden == 200,]$worm.mass, x = test[test$b1 == 50 & test$init_worm_burden == 200,]$tick)
