###############################################################################
# Title:
# KEGG pathway enrichment bubble plot
#
# Description:
# Generate a KEGG pathway enrichment bubble plot. Bubble color represents the
# enrichment ratio (Hits/Total), bubble size represents pathway significance
# (-log10(FDR)), and the x-axis indicates pathway impact.
#
# Required input:
# pathway_enrichment.csv
#   - X: pathway name
#   - Impact
#   - Hits
#   - Total
#   - FDR
#
# Output:
# Figure_KEGG_Bubble.pdf (optional)
###############################################################################

library(ggplot2)
library(scales)

###############################################################################
# Step 1. Load enrichment results
###############################################################################

data_kegg <- read.csv(
  "pathway_enrichment.csv",
  stringsAsFactors = FALSE
)

###############################################################################
# Step 2. Prepare plotting data
###############################################################################

## Define pathway display order
pathway_order <- c(
  "Pathway A",
  "Pathway B",
  "Pathway C",
  "Pathway D"
)

data_kegg$X <- factor(
  data_kegg$X,
  levels = rev(pathway_order)
)

## Calculate enrichment ratio
data_kegg$RichFactor <- data_kegg$Hits /
  data_kegg$Total

## Convert FDR for bubble size mapping
data_kegg$neg_log_fdr <- -log10(
  data_kegg$FDR
)

###############################################################################
# Step 3. Generate bubble plot
###############################################################################

ggplot(
  data_kegg,
  aes(
    x = Impact,
    y = X
  )
) +
  
  geom_point(
    aes(
      size = neg_log_fdr,
      color = RichFactor
    )
  ) +
  
  ## Color represents enrichment ratio
  scale_color_gradient(
    low = "#313695",
    high = "#D73027"
  ) +
  
  ## Bubble size represents statistical significance
  scale_size_continuous(
    
    range = c(4, 12),
    
    breaks = c(
      -log10(0.05),
      -log10(0.01),
      -log10(0.003)
    ),
    
    labels = c(
      "0.05",
      "0.01",
      "0.003"
    ),
    
    name = "FDR"
    
  ) +
  
  labs(
    
    x = "Impact",
    
    y = NULL,
    
    color = "Hits/Total"
    
  ) +
  
  theme_bw() +
  
  theme(
    
    axis.text.y = element_text(
      size = 12,
      face = "bold"
    ),
    
    axis.text.x = element_text(
      size = 12
    ),
    
    axis.title.x = element_text(
      size = 14,
      face = "bold"
    ),
    
    panel.grid.minor = element_blank(),
    
    legend.box = "vertical",
    
    legend.key.size = unit(
      1,
      "cm"
    ),
    
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 10
    )
    
  ) +
  
  guides(
    
    size = guide_legend(
      override.aes = list(
        color = "black"
      )
    )
    
  )

###############################################################################
# Optional: save figure
###############################################################################

# ggsave(
#   filename = "Figure_KEGG_Bubble.pdf",
#   width = 7,
#   height = 5,
#   dpi = 300
# )