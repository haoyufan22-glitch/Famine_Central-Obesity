###############################################################################
# Title:
# Dot heatmap of standardized regression coefficients
#
# Description:
# Generate a dot heatmap showing standardized regression coefficients between
# famine indices and obesity-related phenotypes. Dot color represents the
# standardized beta coefficient, and significance levels are displayed as
# asterisks.
#
# Required input:
#   final_stats_y_standardized
#       index_type
#       outcome
#       Beta_y_std
#       Sig_Label
#
# Output:
# Figure_X.pdf (optional)
###############################################################################

library(ggplot2)

###############################################################################
# Step 1. Define display order and axis labels
###############################################################################

## Display order of obesity-related outcomes (x-axis)
outcome_order <- c(
  "wc",
  "WHR",
  "aoi",
  "trunk.total.",
  "android.total.",
  "legs.total.",
  "gynoid.total."
)

## Display labels for outcomes
outcome_labels <- c(
  "wc"             = "WC",
  "WHR"            = "WHR",
  "aoi"            = "AOI",
  "trunk.total."   = "TF%",
  "android.total." = "AF%",
  "legs.total."    = "LF%",
  "gynoid.total."  = "GF%"
)

## Display order of famine indices (y-axis)
index_order <- c(
  "Index_famine1",
  "Index_famine2",
  "Index_famine3",
  "Index_famine4",
  "Index_famine5"
)

## Display labels for famine indices
index_labels <- c(
  "Index_famine1" = "FMI-G1",
  "Index_famine2" = "FMI-G2",
  "Index_famine3" = "FMI-G3",
  "Index_famine4" = "FMI-G4",
  "Index_famine5" = "FMI-G5"
)

###############################################################################
# Step 2. Prepare plotting data
###############################################################################

## Apply predefined ordering
final_stats_y_standardized$outcome <- factor(
  final_stats_y_standardized$outcome,
  levels = outcome_order
)

final_stats_y_standardized$index_type <- factor(
  final_stats_y_standardized$index_type,
  levels = index_order
)

###############################################################################
# Step 3. Define color scale
###############################################################################

## Use a symmetric color scale centered at zero
max_abs_beta <- max(
  abs(final_stats_y_standardized$Beta_y_std),
  na.rm = TRUE
)

## Expand the color range slightly to reduce visual contrast
plot_limit <- max_abs_beta * 1.5

###############################################################################
# Step 4. Generate dot heatmap
###############################################################################

ggplot(
  final_stats_y_standardized,
  aes(x = outcome, y = index_type)
) +
  
  ## Filled circles representing standardized beta coefficients
  geom_point(
    aes(fill = Beta_y_std),
    shape = 21,
    color = "black",
    size = 25,
    stroke = 1
  ) +
  
  ## Overlay significance labels
  geom_text(
    aes(label = Sig_Label),
    vjust = 0.5,
    size = 6,
    fontface = "bold",
    color = "black"
  ) +
  
  ## Diverging color scale
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "#E41A1C",
    midpoint = 0,
    limits = c(-plot_limit, plot_limit),
    oob = scales::squish
  ) +
  
  ## Axis labels
  scale_x_discrete(
    labels = outcome_labels
  ) +
  
  scale_y_discrete(
    labels = index_labels,
    expand = c(0.10, 0.10)
  ) +
  
  ## Figure theme
  theme_minimal() +
  
  theme(
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    aspect.ratio = 1,
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 15,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 15,
      color = "black"
    ),
    
    axis.title = element_blank()
    
  ) +
  
  labs(
    fill = "Std Beta",
    x = "Clinical Outcomes",
    y = "Famine Indices"
  )