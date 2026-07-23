###############################################################################
# Title:
# Sankey diagram of bacteria–metabolite–pathway associations
#
# Description:
# Construct an interactive Sankey diagram illustrating the relationships
# between selected bacterial taxa, associated metabolites, and enriched
# metabolic pathways. Node labels can be renamed using a user-defined mapping,
# and bacterial taxa can be classified into up- and down-regulated groups.
#
# Required packages:
# dplyr
# networkD3
# htmlwidgets
# webshot2
# rsvg
#
# Arguments:
# df                    Association results between bacteria and metabolites
# pathway_df            Metabolite-to-pathway annotation table
# selected_bacteria     Vector of selected bacterial taxa
# selected_metabolites  Vector of selected metabolite IDs
# fdr_cutoff            FDR threshold
# name_mapping          Named vector or mapping table for node labels
# up_bacteria           Character vector of up-regulated bacteria
# down_bacteria         Character vector of down-regulated bacteria
# pathway_order         Display order of pathway nodes
#
# Returns:
# Interactive networkD3 Sankey object
###############################################################################

plot_sankey_bacteria_metabolite_pathway <- function(
    df,
    pathway_df,
    selected_bacteria = NULL,
    selected_metabolites = NULL,
    fdr_cutoff = 0.05,
    name_mapping = NULL,
    up_bacteria = NULL,
    down_bacteria = NULL,
    pathway_order = NULL,
    width = 1200,
    height = 800,
    font_size = 13,
    export_html = FALSE,
    export_png = FALSE,
    export_svg = FALSE,
    output_prefix = "sankey_bacteria_metabolite_pathway"
){
  
  ###############################################################################
  # Step 1. Filter significant associations
  ###############################################################################
  
  df_filtered <- df %>%
    filter(
      bug %in% selected_bacteria,
      HMDB.ID %in% selected_metabolites,
      FDR < fdr_cutoff
    )
  
  if (nrow(df_filtered) == 0) {
    stop("No records found for the selected taxa, metabolites, and FDR threshold.")
  }
  
  ###############################################################################
  # Step 2. Construct network links
  ###############################################################################
  
  links1 <- df_filtered %>%
    dplyr::select(
      source = bug,
      target = HMDB.ID,
      Rho = estimate
    ) %>%
    mutate(
      layer = "Bacteria_to_Metabolite",
      corr_dir = ifelse(Rho < 0, "Positive", "Negative"),
      value = 10 * abs(Rho)
    )
  
  links2 <- df_filtered %>%
    dplyr::select(HMDB.ID) %>%
    distinct() %>%
    left_join(pathway_df, by = c("HMDB.ID" = "HMDB")) %>%
    filter(!is.na(pathway.name)) %>%
    dplyr::select(
      source = HMDB.ID,
      target = pathway.name
    ) %>%
    mutate(
      layer = "Metabolite_to_Pathway",
      corr_dir = "Neutral",
      value = 0.2
    )
  
  links_all <- bind_rows(links1, links2)
  
  ###############################################################################
  # Step 3. Construct node table
  ###############################################################################
  
  nodes <- data.frame(
    name = unique(c(links_all$source, links_all$target))
  )
  
  nodes <- nodes %>%
    mutate(
      group = case_when(
        name %in% df_filtered$bug ~ "Bacteria",
        name %in% df_filtered$HMDB.ID ~ "Metabolite",
        name %in% pathway_df$pathway.name ~ "Pathway",
        TRUE ~ "Other"
      )
    )
  
  ###############################################################################
  # Step 4. Rename node labels
  ###############################################################################
  
  if (!is.null(name_mapping)) {
    
    if (is.vector(name_mapping)) {
      
      map_vec <- name_mapping
      
    } else if (
      is.data.frame(name_mapping) &&
      all(c("old", "new") %in% colnames(name_mapping))
    ) {
      
      map_vec <- setNames(
        name_mapping$new,
        name_mapping$old
      )
      
    } else {
      
      stop("name_mapping must be either a named vector or a data frame with columns 'old' and 'new'.")
      
    }
    
    nodes$name <- ifelse(
      nodes$name %in% names(map_vec),
      map_vec[nodes$name],
      nodes$name
    )
    
    links_all$source <- ifelse(
      links_all$source %in% names(map_vec),
      map_vec[links_all$source],
      links_all$source
    )
    
    links_all$target <- ifelse(
      links_all$target %in% names(map_vec),
      map_vec[links_all$target],
      links_all$target
    )
  }
  
  ###############################################################################
  # Step 5. Assign node categories
  ###############################################################################
  
  nodes <- nodes %>%
    mutate(
      bacteria_status = case_when(
        name %in% up_bacteria ~ "Bacteria_Up",
        name %in% down_bacteria ~ "Bacteria_Down",
        group == "Metabolite" ~ "Metabolite",
        group == "Pathway" ~ "Pathway",
        TRUE ~ "Other"
      )
    )
  
  ###############################################################################
  # Step 6. Sort nodes
  ###############################################################################
  
  nodes <- nodes %>%
    mutate(
      pathway_order_factor = ifelse(
        group == "Pathway" & !is.null(pathway_order),
        match(name, pathway_order),
        NA
      )
    ) %>%
    arrange(
      factor(group,
             levels = c("Bacteria", "Metabolite", "Pathway")),
      factor(
        bacteria_status,
        levels = c(
          "Bacteria_Up",
          "Bacteria_Down",
          "Metabolite",
          "Pathway",
          "Other"
        )
      ),
      pathway_order_factor,
      name
    ) %>%
    mutate(id = row_number() - 1)
  
  ###############################################################################
  # Step 7. Match node IDs
  ###############################################################################
  
  links_all <- links_all %>%
    left_join(
      nodes %>% dplyr::select(id, name),
      by = c("source" = "name")
    ) %>%
    rename(source_id = id) %>%
    left_join(
      nodes %>% dplyr::select(id, name),
      by = c("target" = "name")
    ) %>%
    rename(target_id = id)
  
  ###############################################################################
  # Step 8. Define node colors
  ###############################################################################
  
  colourScale <- JS(
    "d3.scaleOrdinal()
.domain(['Bacteria_Up','Bacteria_Down','Metabolite','Pathway','Other'])
.range(['#F4A582','#92C5DE','#B8E0C1','#F6E8C3','#CCCCCC'])"
  )
  
  ###############################################################################
  # Step 9. Generate Sankey diagram
  ###############################################################################
  
  sankey_plot <- sankeyNetwork(
    Links = links_all,
    Nodes = nodes,
    Source = "source_id",
    Target = "target_id",
    Value = "value",
    NodeID = "name",
    NodeGroup = "bacteria_status",
    LinkGroup = "corr_dir",
    fontSize = font_size,
    fontFamily = "Arial",
    nodePadding = 10,
    nodeWidth = 30,
    sinksRight = FALSE,
    colourScale = colourScale,
    width = width,
    height = height
  )
  
  ###############################################################################
  # Step 10. Export figures
  ###############################################################################
  
  if (export_html) {
    
    html_file <- paste0(output_prefix, ".html")
    
    saveNetwork(
      sankey_plot,
      file = html_file
    )
    
    message("HTML file saved: ", html_file)
  }
  
  if (export_png || export_svg) {
    
    html_temp <- paste0(output_prefix, "_temp.html")
    
    saveNetwork(
      sankey_plot,
      file = html_temp
    )
  }
  
  if (export_png) {
    
    webshot(
      html_temp,
      file = paste0(output_prefix, ".png"),
      vwidth = width,
      vheight = height,
      zoom = 2
    )
  }
  
  if (export_svg) {
    
    webshot(
      html_temp,
      file = paste0(output_prefix, ".pdf"),
      vwidth = width,
      vheight = height,
      zoom = 2
    )
  }
  
  return(sankey_plot)
  
}




###############################################################################
# Example usage
###############################################################################

## Define selected bacterial taxa
selected_bacteria <- c(
  "Bacteria_1",
  "Bacteria_2",
  "Bacteria_3"
)

## Define selected metabolites
selected_metabolites <- c(
  "HMDB0000001",
  "HMDB0000002",
  "HMDB0000003"
)

## Optional: rename node labels
name_mapping <- c(
  "Bacteria_1" = "Species A",
  "Bacteria_2" = "Species B",
  "Bacteria_3" = "Species C",
  "HMDB0000001" = "Metabolite A",
  "HMDB0000002" = "Metabolite B",
  "HMDB0000003" = "Metabolite C"
)

## Optional: classify bacterial taxa
up_bacteria <- c(
  "Species A"
)

down_bacteria <- c(
  "Species B",
  "Species C"
)

## Define pathway display order
pathway_order <- c(
  "Pathway 1",
  "Pathway 2",
  "Pathway 3",
  "Pathway 4"
)

###############################################################################
# Load input data
###############################################################################

association_results <- read.csv(
  "association_results.csv",
  stringsAsFactors = FALSE
)

pathway_annotation <- read.csv(
  "pathway_annotation.csv",
  stringsAsFactors = FALSE
)

## Ensure metabolite identifiers are character vectors
association_results$HMDB.ID <- as.character(
  association_results$HMDB.ID
)

pathway_annotation$HMDB <- as.character(
  pathway_annotation$HMDB
)

###############################################################################
# Generate Sankey diagram
###############################################################################

sankey_plot <- plot_sankey_bacteria_metabolite_pathway(
  
  df = association_results,
  
  pathway_df = pathway_annotation,
  
  selected_bacteria = selected_bacteria,
  
  selected_metabolites = selected_metabolites,
  
  fdr_cutoff = 0.05,
  
  name_mapping = name_mapping,
  
  up_bacteria = up_bacteria,
  
  down_bacteria = down_bacteria,
  
  pathway_order = pathway_order,
  
  width = 700,
  
  height = 900,
  
  font_size = 15,
  
  export_html = TRUE,
  
  export_png = FALSE,
  
  export_svg = FALSE,
  
  output_prefix = "Figure_Sankey"
  
)

## Display interactive Sankey diagram
sankey_plot