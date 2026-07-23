###############################################################################
# Heatmap visualization of standardized regression coefficients
#
# Required input objects:
#   beta_mat_t      : matrix of standardized beta coefficients
#   sig_mat_t       : matrix of significance labels ("", "*", "**", "***")
#   anno_df         : binary pathway annotation matrix for metabolites
#   target_pathways : vector of pathway names
#   metab_label_map : named vector mapping metabolite IDs to display labels
#   outcome_labels  : named vector mapping outcome IDs to display labels
###############################################################################

library(ComplexHeatmap)
library(circlize)
library(grid)

###############################################################################
# Step 1. Define metabolite order
###############################################################################

## Specify the metabolite display order (left to right)
manual_metab_order <- c(
  "V263", "V435", "V346", "V366", "V365",
  "V558", "V434", "V663", "V377", "V271",
  "V228", "V680", "V310", "V255", "V678",
  "V673", "V185"
)

## Keep only metabolites present in the coefficient matrix
manual_metab_order <- intersect(
  manual_metab_order,
  colnames(beta_mat_t)
)

###############################################################################
# Step 2. Reorder matrices and annotation table
###############################################################################

beta_mat_t <- beta_mat_t[, manual_metab_order, drop = FALSE]
sig_mat_t  <- sig_mat_t[, manual_metab_order, drop = FALSE]
anno_df_ordered <- anno_df[manual_metab_order, , drop = FALSE]

###############################################################################
# Step 3. Define pathway annotation colors
###############################################################################

## Assign one color to each pathway
pathway_cols <- c(
  "#E41A1C",
  "#377EB8",
  "#4DAF4A",
  "#984EA3"
)

names(pathway_cols) <- target_pathways

## Create annotation color list
anno_col_list <- list()

for (pw in target_pathways) {
  anno_col_list[[pw]] <- setNames(
    c(pathway_cols[pw], "#F0F0F0"),
    c("1", "0")
  )
}

###############################################################################
# Step 4. Create top annotation
###############################################################################

top_ha <- HeatmapAnnotation(
  df = anno_df_ordered,
  col = anno_col_list,
  
  ## Height of each pathway annotation track
  simple_anno_size = unit(0.20, "cm"),
  
  ## Gap between annotation tracks
  gap = unit(0.5, "mm"),
  
  show_legend = TRUE,
  annotation_name_side = "left",
  
  ## White borders around annotation tiles
  gp = gpar(
    col = "white",
    lwd = 0.5
  )
)

###############################################################################
# Step 5. Define heatmap color scale
###############################################################################

max_abs <- max(abs(beta_mat_t), na.rm = TRUE)

## Expand the color range slightly to improve contrast
plot_limit <- max_abs * 1.6

col_fun <- colorRamp2(
  c(-plot_limit, 0, plot_limit),
  c("#313695", "white", "#A50026")
)

###############################################################################
# Step 6. Generate heatmap
###############################################################################

ht <- Heatmap(
  
  beta_mat_t,
  
  name = "Std Beta",
  
  col = col_fun,
  
  top_annotation = top_ha,
  
  ## Display labels
  column_labels = metab_label_map[colnames(beta_mat_t)],
  row_labels = outcome_labels[rownames(beta_mat_t)],
  
  ## Heatmap dimensions
  width = ncol(beta_mat_t) * unit(15, "mm"),
  height = nrow(beta_mat_t) * unit(8, "mm"),
  
  ## Preserve predefined ordering
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  
  ## Add significance labels
  cell_fun = function(j, i, x, y, width, height, fill) {
    
    grid.text(
      sig_mat_t[i, j],
      x,
      y,
      gp = gpar(
        fontsize = 12,
        fontface = "bold"
      )
    )
    
  },
  
  column_names_rot = 45,
  column_names_side = "bottom",
  
  ## Draw white borders around cells
  rect_gp = gpar(
    col = "white",
    lwd = 1
  ),
  
  border = TRUE
)

###############################################################################
# Step 7. Render heatmap
###############################################################################

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)