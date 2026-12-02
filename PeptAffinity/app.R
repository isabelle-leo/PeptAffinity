library(shiny)
library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(curl)
library(Biostrings)
library(Rcpi)
library(shinyjs)
library(classInt)
library(ggpubr)
library(circlize)
library(shinyWidgets)
library(shinycssloaders)
library(shinythemes)
library(bslib)
library(shinyBS)
library(showtext)
library(data.table)
library(viridis)
library(heatmaply)
library(purrr)
library(plotly)
library(RColorBrewer)
library(NGLVieweR)
library(colorspace)
#   _____ ______ _______ _    _ _____  
#  / ____|  ____|__   __| |  | |  __ \ 
# | (___ | |__     | |  | |  | | |__) |
#  \___ \|  __|    | |  | |  | |  ___/ 
#  ____) | |____   | |  | |__| | |     
# |_____/|______|  |_|   \____/|_|     
paper_link <- "https://doi.org/10.1038/s42004-025-01753-2"
if (file.exists("/home/project-vol/.Renviron")) {
  readRenviron("/home/project-vol/.Renviron")
}

showtext_auto()

plasma_data <- readRDS("data/plasma_data_FASTA_isoforms.RDS")
plasma_dt <- as.data.table(plasma_data)
setkey(plasma_dt, Gene.Name)


color_breaks <- seq(-1, 1, length.out = 100)
# correlation_palette_function <- function(x) {
#   x <- pmax(pmin(x, 1), -1)
#   if(x < 0) {
#     pink_pal <- colorRampPalette(c("#e60045","#ff1a5e", "#ff5c8d", "#ff80a6", "#ffb3c9", "#ffe6ed"))(100)
#     idx <- round((x - (-1)) / (0 - (-1)) * 99) + 1
#     return(pink_pal[idx])
#   } else if (0 <= x && x < .3) {
#     neut_pal <- colorRampPalette(c("#ffe6ed", "gray95", viridis(100, option = "mako")[100]))(100)
#     idx <- round((x - 0) / (0.3 - 0) * 99) + 1
#     return(neut_pal[idx])
#   }else {
#     idx <- round(100 - (x - .3) / (1 - .3) * 99) + 1
#     return(viridis(100, option = "mako")[idx])
#   }
# }

correlation_palette_function <- (function(){
  # Define anchors
  ax <- c(1, 0.7, 0.4, 0.3, 0, -0.3, -0.5, -0.7, -1)
  # ah <- c( "#0B0405FF","#e60045", "#ff80a6", "#ffb3c9","#ffe6ed",
  #         "#DEF5E5FF",  "#A0DFB9FF", "#38AAACFF","#357BA2FF")
  ah <- c( "#d53e4f","#f46d43", "#fdae61", "#fee08b","#ffffbf",
           "#e6f598",  "#abdda4", "#66c2a5","#3288bd")

  # Convert anchor hex codes to an RGB matrix (each row = one color in [0,1])
  rgb_mat <- t(col2rgb(ah)) / 255

  # Convert from sRGB to Lab
  lab_mat <- convertColor(rgb_mat, from = "sRGB", to = "Lab", scale.in = 1)

  # Create natural spline functions for Lab channels L, a, and b
  Lfun <- splinefun(ax, lab_mat[, 1], method = "natural")
  afun <- splinefun(ax, lab_mat[, 2], method = "natural")
  bfun <- splinefun(ax, lab_mat[, 3], method = "natural")

  # Return the palette function mapping a value x in [-1,1] to a hex color.
  function(x) {
    x_clamped <- pmax(pmin(x, 1), -1)
    L_val <- Lfun(x_clamped)
    a_val <- afun(x_clamped)
    b_val <- bfun(x_clamped)
    # Combine into a matrix where each row is a color in Lab space.
    lab_interpolated <- cbind(L_val, a_val, b_val)
    # Convert back to sRGB with clip = TRUE (by default, convertColor clips out-of-range values).
    rgb_interpolated <- convertColor(lab_interpolated, from = "Lab", to = "sRGB", scale.out = 1)
    # For vectorized input, convert each row to a hex code.
    apply(rgb_interpolated, 1, function(row) {
      rgb(row[1], row[2], row[3])
    })
  }
})()

correlation_palette <- sapply(color_breaks, correlation_palette_function)


color_scale_medians <- c("No correlation" = -.1,  
                         "Weak correlation" = 0.4, 
                         "Moderate correlation" = 0.6,
                         "Strong correlation" = 0.85)

categorical_colors <- c(
  "No correlation" = correlation_palette_function(color_scale_medians["No correlation"]),
  "Weak correlation" = correlation_palette_function(color_scale_medians["Weak correlation"]),
  "Moderate correlation" = correlation_palette_function(color_scale_medians["Moderate correlation"]),
  "Strong correlation" = correlation_palette_function(color_scale_medians["Strong correlation"])
)

# For summary scatter plots
mako_colors <- mako(5)

# For UI general theme settings (specific classes defined in the app UI)
my_theme <- bs_theme(
  version = 5,
  base_font = c("Open Sans", "sans-serif"),
  primary = "#FF876F",
  fg = '#221f63', 
  bg = "#fff",
  "font-size-base" = "0.9rem",
  heading_font = c("Chakra Petch", "sans-serif"),
  `enable-rounded` = TRUE,
  bootswatch = "flatly"
)

# Load the data
correlation_long_filt <- read.csv('data/peptide_cors_overlappingProteins_filt.csv') |>
  mutate(gene_symbol = Gene.Name.MS) |>
  dplyr::rename(correlation = Correlation)

#  ______ _    _ _   _  _____ _______ _____ ____  _   _  _____ 
# |  ____| |  | | \ | |/ ____|__   __|_   _/ __ \| \ | |/ ____|
# | |__  | |  | |  \| | |       | |    | || |  | |  \| | (___  
# |  __| | |  | | . ` | |       | |    | || |  | | . ` |\___ \ 
# | |    | |__| | |\  | |____   | |   _| || |__| | |\  |____) |
# |_|     \____/|_| \_|\_____|  |_|  |_____\____/|_| \_|_____/ 

get_color_vector <- function (colors,
                              vec,
                              gray = "#494e57") {
  
  n <- length(unique(vec))
  
  suppl_needed <- max(n - length(colors), 0)
  col_suppl <- c(colors[1:min(n, length(colors))], rep(gray, suppl_needed))
  
  # count appearances of each group
  vec_accum <- table(vec) %>% sort(decreasing = TRUE)
  
  names(col_suppl) <- names(vec_accum) %>% as.character()
  
  # add a gray missing value
  col_suppl <- c(col_suppl, c("0" = gray))
  
  return(col_suppl)
}

alphafold_pdb_filename <- function(isoform) paste0("AF-", isoform, "-F1-model_v6.pdb")

# Shiny runs with app.R's directory as its working directory.
default_pdb_dir <- if (dir.exists("/home/project-vol/pdb")) {
  "/home/project-vol/pdb"
} else if (dir.exists("pdb")) {
  "pdb"
} else {
  "../pdb"
}

get_alphafold_file <- function(isoform, pdb_dir = Sys.getenv("PEPTAFFINITY_PDB_DIR", default_pdb_dir)) {
  stopifnot(length(isoform) == 1L, grepl("^[A-Z0-9]+(-[0-9]+)?$", isoform))
  pdb <- file.path(pdb_dir, alphafold_pdb_filename(isoform))
  cif <- file.path(pdb_dir, "af3", paste0(isoform, ".cif"))
  if (!file_test("-f", cif)) return(pdb)
  if (!file_test("-f", pdb)) return(cif)
  header <- tryCatch(readLines(pdb, n = 1L, warn = FALSE), error = function(e) character())
  if (identical(header, paste("REMARK 900 PEPTAFFINITY ALPHAFOLD 3 MODEL", isoform))) {
    c(pdb, cif)
  } else {
    c(cif, pdb)
  }
}

# Called only after the browser has exhausted the exact-accession local files.
# Both EBI requests originate on the server, with no incoming client headers.
alphafold_db_response <- function(accession) {
  missing <- function() shiny::httpResponse(404L, "text/plain", "No matching AlphaFold DB model")
  fetch <- function(url) {
    httr2::request(url) |>
      httr2::req_user_agent("PeptAffinity (AlphaFold DB lookup)") |>
      httr2::req_timeout(15) |>
      httr2::req_error(is_error = function(resp) FALSE) |>
      httr2::req_perform_promise()
  }
  coordinates <- function(urls) {
    if (!length(urls)) return(missing())
    promises::then(fetch(urls[[1]]), function(resp) {
      if (httr2::resp_status(resp) == 404L) return(coordinates(urls[-1]))
      httr2::resp_check_status(resp)
      mime <- if (names(urls)[1] == "pdb") "chemical/x-pdb" else "chemical/x-mmcif"
      shiny::httpResponse(200L, mime, httr2::resp_body_raw(resp))
    })
  }
  lookup <- promises::then(fetch(paste0("https://alphafold.ebi.ac.uk/api/prediction/", accession)), function(resp) {
    if (httr2::resp_status(resp) == 404L) return(missing())
    httr2::resp_check_status(resp)
    for (entry in httr2::resp_body_json(resp, simplifyVector = FALSE)) {
      if (!identical(entry$uniprotAccession, accession) || isTRUE(entry$isComplex) ||
          !isTRUE(entry$sequenceStart == 1L) || !isTRUE(entry$sequenceEnd == nchar(entry$sequence))) next
      urls <- c(pdb = entry$pdbUrl, cif = entry$cifUrl)
      urls <- urls[grepl("^https://(www[.])?alphafold[.]ebi[.]ac[.]uk/files/", urls)]
      if (length(urls)) return(coordinates(urls))
    }
    missing()
  })
  promises::catch(lookup, function(e) shiny::httpResponse(503L, "text/plain", "AlphaFold DB unavailable"))
}



get_peptide_and_correlation_numeric <- function(fasta_list, peptide_seq_list, exclude = TRUE){
  peptide_indices <- list()
  for( i in 1:length(peptide_seq_list$peptides)){
    peptide_indices[[rownames(peptide_seq_list[i,])]] <- data.frame(regexpr(peptide_seq_list$peptides[i], fasta_list, fixed=TRUE),
                                                                    peptide_seq_list$peptide[i],
                                                                    peptide_seq_list$N[i],
                                                                    peptide_seq_list$target_correlation[i])
    names(peptide_indices[[rownames(peptide_seq_list[i,])]]) <- c("start_position", "peptide", "N", "target_correlation")
    
    if(exclude == TRUE){
      
      if(peptide_indices[[rownames(peptide_seq_list[i,])]][1] == nchar(fasta_list)){
        
        peptide_indices[[rownames(peptide_seq_list[i,])]] <- NULL
        
      }
      
    }
  }

  return(peptide_indices)
}

interpro_plot <- function(ioi, interpro_ioi_sele = NULL, interpro_file, working_dt, fasta_file = NULL, abundance_file = NULL, abundance_column = "quant",
                          correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function), 
                          interpro_colors = c("#FF5376", "#72AFD9", "#E3D26F", "#A288E3", "#1B5299", "#68D8D6", "#B78DA3")) {
  
  interpro_ioi <- readRDS(interpro_file)
  if(!is.null(interpro_ioi_sele)){
    interpro_ioi <- interpro_ioi[interpro_ioi$uniprot == interpro_ioi_sele & 
                                   !is.null(interpro_ioi$description) & 
                                   !is.na(interpro_ioi$description),]
  } else {
    interpro_ioi <- interpro_ioi[interpro_ioi$hgnc_symbol == ioi & 
                                   !is.null(interpro_ioi$description) & 
                                   !is.na(interpro_ioi$description),]
  }
  
  # Verify FASTA handling
  unique_fastas <- unique(working_dt$fasta)
  
  if (length(unique_fastas) > 1) {
    warning(paste("Multiple FASTA sequences found for gene", ioi, "- using first one"))
  }
  
  if (length(unique_fastas) == 0) {
    stop("No FASTA sequence found for the selected gene/isoform")
  }
  
  fasta_list <- unique_fastas[1]  # Single sequence, not a list
  
  # Extract and clean peptides from working_dt
  peptide_seq_list <- data.frame(
    peptides = clean_peptide_sequence(working_dt$Peptide.sequence),
    id = working_dt$Gene.Name,
    target_correlation = working_dt$Correlation,
    N = working_dt$N,
    stringsAsFactors = FALSE
  )
  peptide_seq_list <- peptide_seq_list[!duplicated(peptide_seq_list$peptides), ]
  
  peptide_indices <- tryCatch({get_peptide_and_correlation_numeric(fasta_list, peptide_seq_list)},
                              error = function(e){0})
  peptide_indices <- tryCatch({get_peptide_and_correlation_numeric(fasta_list, peptide_seq_list)},
                              error = function(e){0})
  
  interpro_options <- character(0)
  if (nrow(interpro_ioi) > 0) {
    interpro_options <- unique(interpro_ioi$description)
  }
  
  # Initialize meta_hmap with two columns: Amino acid residue, Olink target correlation
  meta_hmap <- matrix(nrow = nchar(fasta_list[[1]]), ncol = 2)
  colnames(meta_hmap) <- c("Amino acid residue", "Olink target correlation")
  meta_hmap[,'Amino acid residue'] <- as.numeric(1:nchar(fasta_list[[1]]))
  
  seq_col <- "peptides" 
  n_col   <- "N"
  samples_cols <- list()
  
  # Function to process peptides and handle overlaps
  process_peptides <- function(col, samples_vec) {
    overlap_peptides <- list()
    for (k in seq_along(peptide_indices)) {
      start <- as.numeric(peptide_indices[[k]][["start_position"]])
      end   <- start + nchar(peptide_indices[[k]][["peptide"]]) - 1
      if (is.na(start) || is.na(end) || start < 1 || end > nrow(meta_hmap) || start > end) next
      
      pep_seq <- peptide_indices[[k]][["peptide"]]
      idx_tbl <- match(pep_seq, peptide_seq_list[[seq_col]])
      N_k <- peptide_seq_list[[n_col]][idx_tbl]
      
      if (all(is.na(meta_hmap[start:end, col]))) {
        meta_hmap[start:end, col] <- peptide_indices[[k]][["target_correlation"]]
        samples_vec[start:end]    <- N_k
      } else {
        overlap_peptides[[length(overlap_peptides) + 1]] <- peptide_indices[[k]]
      }
    }
    list(overlap_peptides = overlap_peptides, meta_hmap = meta_hmap, samples_vec = samples_vec)
  }
  
  # Manage overlaps, starting with the correlation column (2)
  col <- 2
  repeat {
    sv <- rep(NA_real_, nrow(meta_hmap))
    res <- process_peptides(col, sv)
    meta_hmap <- res$meta_hmap
    samples_cols[[length(samples_cols)+1]] <- res$samples_vec
    
    if (length(res$overlap_peptides) == 0) break
    peptide_indices <- res$overlap_peptides
    col <- ncol(meta_hmap) + 1
    meta_hmap <- cbind(meta_hmap, NA)
    colnames(meta_hmap)[col] <- paste("Correlation", col - 2)
  }
  
  meta_hmap <- as.data.frame(meta_hmap, stringsAsFactors = FALSE)
  
  # Add domain columns
  if(nrow(interpro_ioi) > 0){for(domain in interpro_options) {
    meta_hmap[, domain] <- NA
  }
    
    # Assign domain annotations
    for(i in meta_hmap[,'Amino acid residue']) {
      aa_idx <- which(meta_hmap[,'Amino acid residue'] == i)
      for(j in seq_len(nrow(interpro_ioi))) {
        if(i >= interpro_ioi$start[j] & i <= interpro_ioi$end[j]) {
          dname <- interpro_ioi$description[j]
          meta_hmap[aa_idx, dname] <- dname
        }
      }
    }
  }

  # Convert this to numeric
  meta_hmap[,"Olink target correlation"] <- as.numeric(meta_hmap[,"Olink target correlation"])
  
  cor_data <- meta_hmap[,grepl("correlation", colnames(meta_hmap))|grepl("Correlation", colnames(meta_hmap)), drop=FALSE]
  # Convert cor_data into a numeric matrix for heatmaply
  cor_mat <- as.matrix(cor_data)
  rownames(cor_mat) <- meta_hmap[,"Amino acid residue"]
  
  # Determine domain feature category per residue
  if(nrow(interpro_ioi) > 0){domain_matrix <- meta_hmap[,interpro_options, drop=FALSE]
  domains_per_res <- apply(domain_matrix, 1, function(x) sum(!is.na(x)))
  } else{
    domains_per_res <- rep(0, nrow(meta_hmap))
    domain_matrix <- NULL}
  
  
  
  feature_category <- character(nrow(meta_hmap))
  for (r in seq_len(nrow(meta_hmap))) {
    n_doms <- domains_per_res[r]
    if(n_doms == 0 | is.null(domain_matrix)) {
      feature_category[r] <- "No Feature"
    } else if(n_doms == 1 && !is.null(domain_matrix)) {
      # Extract the single non-NA domain
      dom_name <- domain_matrix[r,][!is.na(domain_matrix[r,])]
      feature_category[r] <- dom_name
    } else {
      feature_category[r] <- "Multiple Features"
    }
  }
  
  feature_category <- factor(feature_category, levels = c("No Feature", sort(setdiff(unique(feature_category), c("No Feature","Multiple Features"))), "Multiple Features"))
  
  # # Assign colors to domains consistently
  # # Ensure we have enough colors
  # all_categories <- levels(feature_category)
  # n_cats <- length(all_categories)
  # if(length(interpro_colors) < n_cats) {
  #   interpro_colors <- colorRampPalette(interpro_colors)(n_cats)
  # }
  # cat_color_mapping <- setNames(interpro_colors[1:n_cats], all_categories)
  # 
  
  samples_mat <- do.call(cbind, samples_cols)
  mode(samples_mat) <- "numeric"
  colnames(samples_mat) <- colnames(cor_mat)
  rownames(samples_mat) <- rownames(cor_mat)
  # Prepare hover text
  # Hover: residue number, correlation, feature category
  hover_text <- matrix(nrow = nrow(cor_mat), ncol = ncol(cor_mat))
  colnames(hover_text) <- colnames(cor_mat)
  for (j in seq_len(ncol(cor_mat))) {
    hover_text[, j] <- paste0(
      "Residue: ", meta_hmap[,"Amino acid residue"],
      "<br>Correlation: ", round(cor_mat[, j], 3),
      "<br>Feature: ", feature_category,
      "<br>Samples in comparison: ", samples_mat[, j]
    )
  }
  
  # row_side_colors: we can provide a data frame with one column: feature_category
  # heatmaply will display these as side colors.
  row_side_colors_df <- data.frame(Feature = feature_category, stringsAsFactors = FALSE)
  rownames(row_side_colors_df) <- rownames(cor_mat)
  
  # Create a continuous color scale for correlation from -1 to 1
  # Use viridis or the publication palette
  # Already set scale -1 to 1:
  color_breaks <- seq(-1, 1, length.out = 100)
  correlation_palette <- colorRampPalette(correlation_palette)(100)
  if(nrow(interpro_ioi) > 0){
    #Substitute the domains for a "no feature" annotation instead of NA
    domain_matrix<- domain_matrix %>%
      #mutate(across(everything(), ~ ifelse(!is.na(.), "Feature", .))) %>%
      mutate(across(everything(), ~ ifelse(is.na(.), "", .))) 
    
    domain_matrix <- as.matrix(domain_matrix)
    storage.mode(domain_matrix) <- "character"
    
    # Optional: blank cells as NA so they won't get coloured
    domain_matrix[domain_matrix == ""] <- NA
    
    # One colour per domain **column**, in the SAME order they appear in the plot
    pal_domains <- rep_len(interpro_colors, ncol(domain_matrix))
    names(pal_domains) <- colnames(domain_matrix)
    
    # heatmaply expects a function that returns n colours – give back the first n
    col_side_palette_fixed <- function(n) pal_domains[seq_len(n)]
    
  }
  # Total plot height
  if(nrow(interpro_ioi) > 0){
    domain_height <- (ncol(domain_matrix) + 1) * 30
  } else(domain_height <- 30)
  peptide_height <- (ncol(cor_mat) + 1) * 40
  total_height <- domain_height + peptide_height
  # Proportional heights for subplots
  domain_height <- domain_height / total_height
  peptide_height <- peptide_height / total_height
  
  # Cap height at 600 px
  total_height <- min(total_height, 600)
  
  # Min height of 300
  total_height <- max(total_height, 400)
  
  if(nrow(interpro_ioi) > 0){heatmap <- heatmaply(
    t(data.matrix(cor_mat)),
    #main = paste("InterPro Domain & Correlation -", ioi),
    scale = "none",
    limits = c(-1,1),
    showticklabels = c(TRUE, FALSE),
    colors = correlation_palette,
    ColSideColors = domain_matrix, 
    colv = F,
    Rowv = F,
    plot_method ='plotly',
    col_side_palette = col_side_palette_fixed, # not working at the moment, works if you don't use "plotly" but then rest is broken
    hoverinfo = "text",
    subplot_heights = c(domain_height, peptide_height),
    height = total_height,
    custom_hovertext = t(hover_text), # for hover
    dendrogram = "none"
  ) %>%
    colorbar(
      title = "MS-Olink correlation", 
      titlefont = list(size = 10), 
      tickfont = list(size = 8),
      which = 2,
      x = 1,
      y = 0,
      len = 100,
      lenmode = 'pixels',
      yanchor = 'bottom',
      thickness = 15,
      yref = 'paper'
    )
  }else {heatmap <- heatmaply(
    t(data.matrix(cor_mat)),
    #main = paste("InterPro Domain & Correlation -", ioi),
    scale = "none",
    limits = c(-1,1),
    showticklabels = c(TRUE, FALSE),
    colors = correlation_palette,
    #ColSideColors = domain_matrix, 
    colv = F,
    Rowv = F,
    plot_method ='plotly',
    #col_side_palette = colorRampPalette(brewer.pal(9, 'PuBuGn')[2:8]), # not working at the moment, works if you don't use "plotly" but then rest is broken
    hoverinfo = "text",
    subplot_heights = c(peptide_height),
    height = total_height,
    custom_hovertext = t(hover_text), # for hover
    dendrogram = "none"
  ) 
  heatmap <-tryCatch({
    colorbar(
      p = heatmap,
      title = "MS-Olink correlation", 
      titlefont = list(size = 10), 
      tickfont = list(size = 8),
      which = 2,
      x = 1,
      y = 0,
      len = 100,
      lenmode = 'pixels',
      yanchor = 'bottom',
      thickness = 15,
      yref = 'paper'
    )
  }, error = function(e) heatmap)  # return heatmap unchanged if colorbar fails
  }
  # Remove colorbar and legend for domain plot
  if (nrow(interpro_ioi) > 0 && !is.null(heatmap$x$data) && length(heatmap$x$data) >= 1 && "showscale" %in% names(heatmap$x$data[[1]])) {
    heatmap$x$data[[1]]$showscale <- FALSE
  }
  
  
  # Tickvals for anything by length
    tickvals <-  as.integer(seq(1, nrow(cor_mat), length.out = 10))

  
  heatmap <- heatmap %>% 
    layout(
      xaxis = list(
        title = 'Amino Acid Position',
        titlefont = list(size = 10),
        tickfont = list(size = 8),
        tickvals = tickvals, #seq(100, nrow(cor_mat), by = 100),  # Set tick positions every 100
        ticktext = tickvals,  #seq(100, nrow(cor_mat), by = 100),   # Set corresponding labels
        tickangle = 0
      ),
      yaxis = list(
        titlefont = list(size = 10),
        tickfont = list(size = 8),
        side = 'right'
      ),
      yaxis2 = list(
        title = 'MS Peptides',
        titlefont = list(size = 10),
        tickfont = list(size = 8)
      )
    )
  
  if (nrow(interpro_ioi) == 0) { #handle edge case like SERPINA3 small isoform
    tr <- heatmap$x$data[[1]]                    # correlation trace
    
    ## 1) build a proper colourscale --------------------------
    pal_vec <- correlation_palette               # 100 hex strings
    pal_len <- length(pal_vec)
    tr$colorscale <- lapply(
      seq_len(pal_len),
      function(i) list((i - 1)/(pal_len - 1), pal_vec[i])
    )

    tr$autocolorscale <- FALSE
    tr$showscale      <- TRUE
    

    tr$zmin  <- -1
    tr$zmax  <-  1
    tr$zauto <- FALSE
    

    tr$coloraxis <- NULL
    
    tr$colorbar <- list(
      title     = list(text = "MS-Olink correlation", font = list(size = 10)),
      tickfont  = list(size = 8),
      x = 1, y = 0, yanchor = "bottom",
      len = 0.40, thickness = 15
    )
    
    heatmap$x$data[[1]] <- tr                    # write back the trace
  }
  
  return(heatmap)
  
}


jenks_density_plot <- function(ioi, working_dt, fasta_file = NULL) {
  library(ggplot2)
  library(dplyr)
  
  unique_fastas <- unique(working_dt$fasta)
  
  if (length(unique_fastas) > 1) {
    warning(paste("Multiple FASTA sequences found for gene", ioi, "- using first one"))
  }
  
  if (length(unique_fastas) == 0) {
    stop("No FASTA sequence found")
  }
  
  fasta_seq <- unique_fastas[1]
  
  # Extract and clean peptides from working_dt
  gene_peptides <- data.frame(
    peptides = clean_peptide_sequence(working_dt$Peptide.sequence),
    id = working_dt$Gene.Name,
    target_correlation = working_dt$Correlation,
    N = working_dt$N,
    stringsAsFactors = FALSE
  )
  gene_peptides <- gene_peptides[!duplicated(gene_peptides$peptides), ]
  
  jenks_df <- gene_peptides %>% 
    mutate(peptide_id = row_number()) %>% 
    mutate(jenks_class = cor_intervals(as.numeric(target_correlation)))
  
  # jenks_df now has a jenks_class column
  # Now, we need to map each peptide to its amino acid positions
  
  # For each peptide, we find its start position in the sequence
  # The start position is computed by removing the peptide and counting length
  # The first occurrence of the peptide in fasta_seq gives start position
  # But be aware of multiple occurrences. If multiple matches occur, handle accordingly!!!!! RECHECK THIS LOGIC
  
  # Assume the first occurrence is the correct one:
  create_position_data <- function(peptide, jenks_class, fasta_seq, used_positions) {
    # Find the start position of the peptide in fasta_seq
    # We can use gregexpr for this:
    match_pos <- gregexpr(peptide, fasta_seq, fixed = TRUE)[[1]]
    if (match_pos[1] == -1) {
      # Peptide not found, skip
      return(NULL)
    }
    
    # Find the first match that does not overlap with used_positions
    for (pos in match_pos) {
      start_pos <- pos
      end_pos <- start_pos + nchar(peptide) - 1
      if (!any(used_positions >= start_pos & used_positions <= end_pos)) {
        # Mark these positions as used
        used_positions[start_pos:end_pos] <- TRUE
        # Create a data frame of all positions covered by this peptide
        return(data.frame(position = start_pos:end_pos,
                          jenks_class = jenks_class,
                          stringsAsFactors = FALSE))
      }
    }
    # If all matches overlap, skip
    return(NULL)
  }
  
  # Initialize a vector to keep track of used positions
  used_positions <- rep(FALSE, nchar(fasta_seq))
  
  # Apply this to all peptides
  position_data_list <- lapply(seq_len(nrow(jenks_df)), function(i) {
    current_peptide <- jenks_df$peptides[i]
    current_class <- jenks_df$jenks_class[i]
    
    # Check if peptide is non-empty
    if (is.na(current_peptide) || current_peptide == "") return(NULL)
    create_position_data(current_peptide, current_class, fasta_seq, used_positions)
  })
  
  # Combine all
  position_data <- do.call(rbind, position_data_list)
  
  # If no data, return NULL or a simple message
  if (is.null(position_data) || nrow(position_data) == 0) {
    warning("No peptide position data available for plotting.")
    return(NULL)
  }
  
  # Now we have a data frame with columns: position, jenks_class
  # We can make a density plot by jenks_class
  p <- ggplot(position_data, aes(x = position, fill = jenks_class,
                                 text = paste("Class:", jenks_class))) +
    geom_density(alpha = 0.5, lwd = 0.3) +
    # scale_fill_manual(values = c("Negative correlation" = "#4E79A7", 
    #                              "No correlation" = "gray",
    #                              "Weak correlation" = "#F28E4C",  
    #                              "Moderate correlation" = "#E15759", 
    #                              "Strong correlation" = "#F28BBB")) +
    # scale_fill_manual(values = c("No correlation" = "grey",
    #                              "Weak correlation" = "#9ccfe7",  
    #                              "Moderate correlation" = "#629db8", 
    #                              "Strong correlation" = "#206e8c")) +
    scale_fill_manual(values = categorical_colors) +
    theme_minimal() +
    labs(
      title = paste("Peptide Density by Jenks Class -", ioi),
      x = "Amino Acid Position",
      y = "Density",
      fill = "Correlation Category"
    ) +
    theme(
      legend.title = element_blank()
    )
  
  return(p)
}



# Combined Plot Function
combined_interpro_density_plot <- function(ioi, interpro_file, interpro_ioi_sele = NULL,
                                           working_dt, fasta_file = NULL, 
                                           abundance_file = NULL, abundance_column = "quant",
                                           correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function), 
                                           interpro_colors = c("#FF5376", "#72AFD9", "#E3D26F", 
                                                               "#A288E3", "#1B5299", "#68D8D6", "#B78DA3")) {
  
  # Generate the Heatmaply Plot
  if(!is.null( interpro_ioi_sele)){heatmap_plot <- interpro_plot(
    ioi = ioi,
    interpro_file = interpro_file,
    interpro_ioi_sele = interpro_ioi_sele,
    working_dt = working_dt,
    abundance_file = abundance_file,
    abundance_column = abundance_column,
    correlation_palette = correlation_palette,
    interpro_colors = interpro_colors
  )
    }
  
  # Generate the Density Plot using ggplot2
  density_plot_gg <- jenks_density_plot(
    ioi = ioi,
    working_dt = working_dt
  )
  
  # Convert ggplot2 Density Plot to Plotly Object
  density_height <- 150
  if(!is.null(density_plot_gg)){
    density_plotly <- ggplotly(density_plot_gg, tooltip = "text", height = density_height) %>%
      layout(showlegend = TRUE,
             legend = list(
               itemwidth = 15,
               tracegroupgap = 1
             )
      )
    
  } else {
    # If density plot is NULL, proceed with heatmap only
    return(heatmap_plot)
  }
  
  # Remove x-axis title and tick labels from density plot to align with heatmap
  density_plotly <- layout(density_plotly, xaxis = list(title = "", showticklabels = FALSE))
  
  # Ensure the heatmap and density plot share the same x-axis range
  heatmap_xrange <- heatmap_plot$x$layout$xaxis$range
  density_plotly <- layout(density_plotly, xaxis = list(range = heatmap_xrange))
  
  # Total height of the heatmap based on the number of rows
  heatmap_height <- heatmap_plot$height
  
  # Total plot height should be 800 px
  total_height <- 800
  
  # Combine Heatmap and Density Plot using subplot
  combined_plot <- subplot(
    density_plotly,
    heatmap_plot,
    nrows = 2, 
    shareX = TRUE, 
    margin = 0,
    heights = c(density_height/total_height, heatmap_height/total_height)
  ) %>%
    layout(
      title = list(
        text = paste("MS Peptide Mapping & Correlation to Olink -", ioi),
        font = list(family="Open Sans", color="#4F0433", size=14)),
      xaxis = list(title = "Amino Acid Position",
                   titlefont = list(family="Open Sans", color="#4F0433", size=12),
                   tickfont  = list(family="Open Sans", color="#4F0433", size=12)),
      yaxis = list(showticklabels = FALSE,
                   titlefont = list(family="Open Sans", color="#4F0433", size=12),
                   tickfont  = list(family="Open Sans", color="#4F0433", size=12)),
      margin = list(t = 30, b = 25, l = 50, r = 0),
      legend = list(font = list(family="Open Sans", color="#4F0433", size = 8), title = list(family="Open Sans", color="#4F0433", font = list(family="Open Sans", color="#4F0433", size = 10))),
      annotations = list(
        list(
          x = -0.01, y = 0.5,
          showarrow = FALSE,
          text = 'Density',
          xref = 'paper', yref = 'y1 domain',
          xanchor = 'right', yanchor = 'middle',
          font = list(family="Open Sans", color="#4F0433",size = 11),
          textangle = -90
        ),
        list(
          x = -0.01, y = 0.5,
          showarrow = FALSE,
          text = 'Protein Features',
          xref = 'paper', yref = 'y3 domain',
          xanchor = 'right', yanchor = 'middle',
          font = list(family="Open Sans", color="#4F0433", size = 11),
          textangle = -90
        ),
        list(
          x = -0.01, y = 0.5,
          showarrow = FALSE,
          text = 'MS Peptides',
          xref = 'paper', yref = 'y2 domain',
          xanchor = 'right', yanchor = 'middle',
          font = list(family="Open Sans", color="#4F0433", size = 11),
          textangle = -90
        )
      )
    ) %>% layout(font = list(
      family = "Open Sans",
      color = "#4F0433"  
    ))
  
  return(combined_plot)
}

expand_semicolon_rows <- function(dt, columns_to_expand, sep = ";") {
  # dt:                data.table to expand
  # columns_to_expand: character vector of column names to split by `sep`
  # sep:               the delimiter to split on, default ";"
  
  # Make a list to hold expanded rows
  result_list <- vector("list", nrow(dt))
  
  # Iterate over each row
  for (i in seq_len(nrow(dt))) {
    # Extract the single row as a data.table
    row_data <- dt[i]
    
    # Split each specified column into a character vector
    splitted_cols <- lapply(columns_to_expand, function(col) {
      # Convert to character to avoid factor issues
      strsplit(as.character(row_data[[col]]), sep, fixed = TRUE)[[1]]
    })
    
    # How many times do we need to replicate this row?
    lengths_vec <- sapply(splitted_cols, length)
    n_dups <- max(lengths_vec)
    
    # Create a copy of the row repeated n_dups times
    expanded_dt <- row_data[rep(1, n_dups)]
    
    # Fill in each column with the single split values
    for (j in seq_along(columns_to_expand)) {
      colname <- columns_to_expand[j]
      split_vals <- splitted_cols[[j]]
      
      # If this particular column had fewer splits than n_dups, 
      # fill-forward the last entry
      if (length(split_vals) < n_dups) {
        split_vals <- c(split_vals, rep(tail(split_vals, 1), n_dups - length(split_vals)))
      }
      
      expanded_dt[[colname]] <- split_vals
    }
    
    # Store the expanded data.table for this row
    result_list[[i]] <- expanded_dt
  }
  
  # Combine everything into one expanded data.table
  return(data.table::rbindlist(result_list, use.names = TRUE, fill = TRUE))
}



cor_intervals <- function(x) {
  cut(x, breaks = c(-1, 0.3, 0.5, 0.7, 1),
      labels = c('No correlation','Weak correlation', 
                 'Moderate correlation', 'Strong correlation'),
      include.lowest = TRUE, right = FALSE)
}

# Helper: Compute median correlation per residue based on peptide indices
get_residue_correlation_median <- function(fasta_seq, peptide_indices) {
  n <- nchar(fasta_seq)
  # Create a list to hold correlations for each residue
  correlation_list <- vector("list", n)
  
  # For each peptide, add its target correlation to every residue it covers
  for (pep in peptide_indices) {
    start <- as.numeric(pep$start_position)
    pep_len <- nchar(pep$peptide)
    end <- start + pep_len - 1
    if (!is.na(start) && start > 0 && end <= n) {
      for (pos in start:end) {
        correlation_list[[pos]] <- c(correlation_list[[pos]], pep$target_correlation)
      }
    }
  }
  
  # Compute the median for each residue (if no values, return NA)
  median_corr <- sapply(correlation_list, function(x) {
    if (length(x) > 0) median(x, na.rm = TRUE) else NA_real_
  })
  
  return(median_corr)
}

# Helper: Map numeric correlation values to colors using a continuous palette
map_correlation_to_color <- function(corr_values, palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function), n_bins = 100) {
  # Create a vector of colors based on the provided palette
  palette_colors <- colorRampPalette(palette)(n_bins)
  # Define breaks assuming correlation values range from -1 to 1
  breaks <- seq(-1, 1, length.out = n_bins + 1)
  # Bin each correlation value; if NA, it remains NA
  bins <- cut(corr_values, breaks = breaks, include.lowest = TRUE)
  colors <- ifelse(is.na(bins), NA, palette_colors[as.numeric(bins)])
  return(colors)
}

# NGL uses the first matching residue selection for each atom of the ribbon.
residue_color_scheme <- function(residue_colors, unmapped) {
  runs <- rle(residue_colors)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  ranges <- ifelse(starts == ends, as.character(starts), paste(starts, ends, sep = "-"))
  by_color <- split(ranges, runs$values)  # Missing colors use the catch-all below.
  rules <- lapply(names(by_color), function(color) {
    c(color, paste(by_color[[color]], collapse = " or "))
  })
  c(rules, list(c(unmapped, "*")))
}

alphafold_plot <- function(ioi, genesymb, working_dt, model_files, database_url = NULL,
                           correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function)) {
  
  #Add stop condition for peptide filter failure
  if (is.null(working_dt) || nrow(working_dt) == 0) {
    stop("No peptide data matches filter conditions")
  }
  
  # Ensure fastas are valid from server processing
  unique_fastas <- unique(working_dt$fasta)
  
  if (length(unique_fastas) > 1) {
    warning(paste("Multiple FASTA sequences found for isoform", ioi, "- using first one"))
  }
  
  if (length(unique_fastas) == 0) {
    stop("No FASTA sequence found for the selected isoform")
  }
  
  fasta_seq <- unique_fastas[1]
  
  # Extract and clean peptides from working_dt
  peptide_seq_list <- data.frame(
    peptides = clean_peptide_sequence(working_dt$Peptide.sequence),
    id = working_dt$Gene.Name,
    target_correlation = working_dt$Correlation,
    N = working_dt$N,
    stringsAsFactors = FALSE
  )
  peptide_seq_list <- peptide_seq_list[!duplicated(peptide_seq_list$peptides), ]
  
  # Process peptides to get indices and correlation values
  peptide_indices <- tryCatch({
    get_peptide_and_correlation_numeric(fasta_seq, peptide_seq_list)
  }, error = function(e) { 0 })
  
  residue_corr <- if (is.list(peptide_indices)) {
    get_residue_correlation_median(fasta_seq, peptide_indices)
  } else {
    rep(NA_real_, nchar(fasta_seq))
  }
  residue_colors <- map_correlation_to_color(residue_corr, palette = correlation_palette)

  p <- NGLVieweR(model_files[[1]]$url, format = model_files[[1]]$format) %>%
    addRepresentation("cartoon", param = list(
      name = "Correlation ribbon", sele = "protein", color = residue_color_scheme(residue_colors, "#E6E8EB"),
      radiusScale = 1.1, aspectRatio = 4, smoothSheet = TRUE, quality = "high"
    )) %>%
    addRepresentation("surface", param = list(
      name = "Protein surface", sele = "protein", surfaceType = "sas", probeRadius = 1.4,
      color = residue_color_scheme(residue_colors, "#D9DDE2"), opacity = 0.10,
      opaqueBack = FALSE, disablePicking = TRUE, quality = "medium"
    )) %>%
    stageParameters(backgroundColor = "white", tooltip = FALSE) %>%
    zoomMove(center = "protein", zoom = "protein", z_offSet = -12) %>%
    setQuality("high") %>%
    setFocus(0) %>%
    setSpin(!is.list(peptide_indices))

  p$x$corrData <- residue_corr
  p$x$modelFiles <- model_files
  p$x$databaseUrl <- database_url
  p$x$sequence <- fasta_seq
  p$x$snapshot <- list(gene = genesymb, isoform = ioi, palette = unname(correlation_palette))
  return(p)
}

color_scale_plot <- function(correlation_palette, n_bins = 100) {
  # Create a data frame with evenly spaced values from -1 to 1
  df <- data.frame(x = seq(-1, 1, length.out = n_bins), y = 1)
  
  p <- ggplot(df, aes(x = x, y = y, fill = x)) +
    geom_tile() +
    scale_fill_gradientn(colors = colorRampPalette(correlation_palette)(n_bins),
                         limits = c(-1, 1)) +
    scale_x_continuous(breaks = seq(-1, 1, by = 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
    theme_minimal(base_family = "sans") +
    theme(
      text = element_text(color = "#4F0433", size = 16),
      axis.text = element_text(color = "#4F0433", size = 16),
      axis.title = element_text(color = "#4F0433", size = 16),
      plot.title = element_text(color = "#4F0433", size = 16),
      plot.subtitle = element_text(color = "#4F0433", size = 16),
      plot.caption = element_text(color = "#4F0433", size = 16),
      legend.text = element_text(color = "#4F0433", size = 16),
      legend.title = element_text(color = "#4F0433", size = 16),
      strip.text = element_text(color = "#4F0433", size = 16)  # for facets
    )+
    theme(axis.title.y = element_blank(),
          axis.text.y  = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y  = element_blank(),
          panel.grid   = element_blank(),
          legend.position = "none",
          plot.margin  = margin(t = 5.5, r = 18, b = 5.5, l = 18)) +
    labs(x = "Correlation", fill = NULL)
  
  return(p)
}

# Helper: Clean mods from the full peptide list on the fly
clean_peptide_sequence <- function(peptide_seq) {
  # Pattern: remove + followed by numbers and decimal point
  gsub("\\+[0-9]+\\.[0-9]+", "", peptide_seq)
}

#PTM related not needed
# count_ptms <- function(peptide_seq) {
#   # Count occurrences of PTM pattern (+XX.XX)
#   all_mods <- regmatches(peptide_seq, gregexpr("\\+[0-9]+\\.[0-9]+", peptide_seq))
#   
#   # TMT masses to exclude (allowing for rounding variations)
#   # TMT/TMTpro: ~229.16, ~304.21
#   tmt_masses <- c(229.16, 229.163, 304.21, 304.207)
#   
#   # Count non-TMT modifications
#   sapply(all_mods, function(mods) {
#     if (length(mods) == 0) return(0)
#     
#     # Extract numeric values from modifications
#     mod_values <- as.numeric(gsub("\\+", "", mods))
#     
#     # Count modifications that aren't TMT (within 0.01 Da tolerance)
#     sum(!sapply(mod_values, function(x) {
#       any(abs(x - tmt_masses) < 0.01)
#     }))
#   })
# }
# 
# count_phospho <- function(peptide_seq) {
#   # Extract all modifications
#   all_mods <- regmatches(peptide_seq, gregexpr("\\+[0-9]+\\.[0-9]+", peptide_seq))
#   
#   # Phosphorylation mass: ~79.966
#   phospho_mass <- 79.966
#   
#   # Count phosphorylations
#   sapply(all_mods, function(mods) {
#     if (length(mods) == 0) return(0)
#     
#     # Extract numeric values
#     mod_values <- as.numeric(gsub("\\+", "", mods))
#     
#     # Count mods that are phosphorylation (within 0.01 Da tolerance)
#     sum(abs(mod_values - phospho_mass) < 0.01)
#   })
# }

#Google analytics server function
ga_send <- function(client_id, name, params = list(), time = FALSE) {
  measurement_id <- Sys.getenv("GA_MEASUREMENT_ID")
  api_secret      <- Sys.getenv("GA_API_SECRET")
  
  if (!nzchar(measurement_id) || !nzchar(api_secret)) {
    return(invisible(NULL))
  }
  
  endpoint <- sprintf(
    "https://www.google-analytics.com/mp/collect?measurement_id=%s&api_secret=%s",
    measurement_id, api_secret
  )
  
  if(time == TRUE) {params$engagement_time_msec <- 100} #if google needs a time
  
  body <- jsonlite::toJSON(
    list(
      client_id = client_id,
      events    = list(list(name = name, params = params))
    ),
    auto_unbox = TRUE
  )
  
  # A failed analytics request must not disconnect the Shiny session.
  tryCatch(
    curl::curl_fetch_memory(
      url = endpoint,
      handle = curl::new_handle(
        customrequest = "POST",
        httpheader = c("Content-Type" = "application/json"),
        postfields = body,
        connecttimeout = 2,
        timeout = 3
      )
    ),
    curl_error = function(e) NULL
  )
  
  invisible(NULL)
}

track_input <- function(id,
                        input = NULL,
                        cid = session$token,
                        send_value   = TRUE,      # toggle between values and sum of events
                        event_name   = NULL,
                        param_name   = "value") {
  
  event_name <- if (is.null(event_name)) paste0("change_", id) else event_name
  
  observeEvent(input[[id]], {
    params <- if (send_value) {
      setNames(list(input[[id]]), param_name)
    } else {
      list(click = 1)
    }
    later::later(function() {
      ga_send(cid, event_name, params)
    }, delay = 0)
  }, ignoreInit = TRUE)
}


#  _______ _    _ _____  _____ 
# |__   __| |  | |_   _|/ ____|
#    | |  | |__| | | | | (___  
#    | |  |  __  | | |  \___ \ 
#    | |  | |  | |_| |_ ____) |
#  __|_|  |_|__|_|_____|_____/ 
# |_   _|/ ____|               
#   | | | (___                 
#   | |  \___ \                
#  _| |_ ____) |               
# |_____|_____/ _ ______       
# |__   __| |  | |  ____|      
#    | |  | |__| | |__         
#    | |  |  __  |  __|        
#    | |  | |  | | |____       
#    |_|  |_|__|_|______|      
#     /\   |  __ \|  __ \      
#    /  \  | |__) | |__) |     
#   / /\ \ |  ___/|  ___/      
#  / ____ \| |    | |          
# /_/    \_\_|    |_|          


ui <- fluidPage(
  theme = my_theme,
  useShinyjs(),
  tags$div(
    id = "initial-loading-overlay",
    tags$div(
      class = "loading-content",
      tags$div(class = "loading-title", "PeptAffinity"),
      tags$div(class = "loading-spinner"),
      tags$div(class = "loading-text", 
               "Loading data",
               tags$span(class = "loading-dots")
      )
    )
  ),
  tags$head(
    tags$link(rel = "stylesheet", href = "fonts/fonts.css"),
    tags$link(rel = "icon", type = "image/png", href = "icon.png"),
    tags$script(src = "structure-view.js", defer = NA),
    tags$style(HTML("#structure-card.model-unavailable .shiny-spinner-output-container,
                     #structure-card.model-unavailable #ngl-container,
                     #structure-card.model-unavailable #color_scale {
                       visibility: hidden; max-height: 1px; overflow: hidden;
                     }")),
    tags$script(HTML("
      $(function(){ $('[data-toggle=\"tooltip\"]').tooltip(); });
      // emit a Shiny input every time an info icon is clicked
      $(document).on('click', '.info-icon', function () {
        const section = $(this).attr('id') || 'unknown';
        Shiny.setInputValue('got_help', section, {priority: 'event'});
      });
    ")),
    tags$style(HTML("
      /* Main gradient background */
      body {
        background: linear-gradient(135deg, #f5f7fa 0%, #c3cfe2 100%);
        min-height: 100vh;
      }
      
      /* Glass morphism container */
      .container-fluid {
        background: rgba(255, 255, 255, 0.95);
        backdrop-filter: blur(10px);
        border-radius: 20px;
        margin: 20px;
        padding: 30px;
        box-shadow: 0 20px 60px rgba(0,0,0,0.1);
        overflow-x: hidden;
        max-width: 100%;
      }
      
      /* Typography */
      h1, h2, h3, h4 {
        font-family: 'Chakra Petch', sans-serif;
        background: #ff5c8d;
        -webkit-background-clip: text;
        -webkit-text-fill-color: transparent;
        background-clip: text;
        font-weight: 550;
      }
      
      /* Header */
      .app-header {
        text-align: center;
        padding: 10px 0;
        position: relative;
        overflow: hidden;
      }
      
      .app-title {
        font-size: 2.5rem;
        font-weight: 550;
        margin-bottom: 10px;
        z-index: 999;
        color: #ff5c8d !important;
      }
      
      @keyframes float {
        0%, 100% { transform: translateY(0px); }
        50% { transform: translateY(-10px); }
      }
      
      /* Card design for sections */
      .content-card {
        background: white;
        border-radius: 15px;
        padding: 25px;
        margin-bottom: 20px;
        box-shadow: 0 8px 32px rgba(0,0,0,0.08);
        border: 1px solid rgba(102,126,234,0.1);
      }
      
      .content-card:hover {
        box-shadow: 0 12px 48px rgba(102,126,234,0.15);
      }
      
      /* Sidebar styling */
      .sidebar-card {
  background: linear-gradient(135deg, rgba(255,255,255,0.9) 0%, rgba(250,250,255,0.9) 100%);
  border-radius: 15px;
  padding: 20px;
  margin-bottom: 15px;
  /* min-width: 20rem; <- REMOVE THIS LINE */
  position: relative;
  box-shadow: 0 4px 20px rgba(0,0,0,0.05);
  border: 1px solid rgba(102,126,234,0.2);
}
      
      .sidebar-card:hover {
        border-color: rgba(102,126,234,0.4);
        box-shadow: 0 6px 30px rgba(102,126,234,0.1);
      }
      
      /* Animated buttons */
      .btn-gradient {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        color: white !important;
        border: none;
        border-radius: 25px;
        padding: 10px 25px;
        font-weight: 600;
        transition: all 0.3s ease;
        position: relative;
        overflow: hidden;
      }
      
      .btn-gradient::before {
        content: '';
        position: absolute;
        top: 0;
        left: -100%;
        width: 100%;
        height: 100%;
        background: linear-gradient(90deg, transparent, rgba(255,255,255,0.3), transparent);
        transition: left 0.5s;
      }
      
      .btn-gradient:hover::before {
        left: 100%;
      }
      
      .btn-gradient:hover {
        transform: translateY(-2px);
        box-shadow: 0 8px 20px rgba(102,126,234,0.3);
      }
      
     .sidebar-section {
      margin-bottom: 15px;

    }
      
      /* Tab styling */
      .nav-tabs {
        border: none;
        background: rgba(255,255,255,0.8);
        border-radius: 15px;
        padding: 5px;
        box-shadow: 0 2px 10px rgba(0,0,0,0.05);
      }
      
      .nav-tabs .nav-link {
        border: none;
        color: #666;
        border-radius: 10px;
        padding: 12px 20px;
        margin: 0 5px;
        transition: all 0.3s ease;
        font-weight: 500;
      }
      
      .nav-tabs .nav-link:hover {
        background: rgba(102,126,234,0.1);
        color: #667eea;
        transform: translateY(-2px);
      }
      
      .nav-tabs .nav-link.active {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        color: white;
        box-shadow: 0 4px 15px rgba(102,126,234,0.3);
      }
      
      /* Dropdown buttons */
      .dropdown-btn-wrapper .btn {
        background: linear-gradient(135deg, #FF6B9D 0%, #C44569 100%);
        border: none;
        color: white;
        border-radius: 12px;
        padding: 10px 20px;
        font-weight: 600;
        transition: all 0.3s ease;
      }
      
      .dropdown-btn-wrapper .btn:hover {
        transform: translateY(-2px) scale(1.02);
        box-shadow: 0 6px 20px rgba(255,107,157,0.3);
      }
      
      /* Slider styling */
      .irs--shiny {
        height: 40px;
      }
      
      .irs--shiny .irs-bar {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        border: none;
        height: 6px;
        top: 25px;
      }
      
      .irs--shiny .irs-handle {
        width: 20px;
        height: 20px;
        border: 3px solid #667eea;
        background: white;
        box-shadow: 0 2px 8px rgba(102,126,234,0.3);
        transition: all 0.2s ease;
      }
      
      .irs--shiny .irs-handle:hover {
        transform: scale(1.2);
        box-shadow: 0 4px 12px rgba(102,126,234,0.5);
      }
      
      /* Input styling */
      .form-control, .selectize-input {
        border: 2px solid rgba(102,126,234,0.2);
        border-radius: 10px;
        transition: all 0.3s ease;
        background: rgba(255,255,255,0.9);
      }
      
      .form-control:focus, .selectize-input.focus {
        border-color: #667eea;
        box-shadow: 0 0 0 3px rgba(102,126,234,0.1);
        background: white;
      }
      
      /* Warning styling */
      /* Warning and alert styling */
.alert {
  border-radius: 10px;
  padding: 12px 20px;
  margin-bottom: 15px;
  animation: slideIn 0.3s ease-out;
}

.alert-warning {
  background: linear-gradient(135deg, #fff3cd 0%, #ffeaa7 100%);
  border: 1px solid #ffc107;
  color: #856404;
}

.alert-danger {
  background: linear-gradient(135deg, #f8d7da 0%, #f5c6cb 100%);
  border: 1px solid #f5c6cb;
  color: #721c24;
}

@keyframes slideIn {
  from {
    opacity: 0;
    transform: translateY(-10px);
  }
  to {
    opacity: 1;
    transform: translateY(0);
  }
}
      
      /* Radio buttons */
      .pretty-radio-buttons {
        display: flex;
        gap: 10px;
      }
      
      .pretty-radio-buttons .radio-inline {
        background: white;
        border: 2px solid rgba(102,126,234,0.2);
        border-radius: 20px;
        padding: 5px 15px;
        transition: all 0.3s ease;
        cursor: pointer;
      }
      
      .pretty-radio-buttons .radio-inline:hover {
        border-color: #667eea;
        background: rgba(102,126,234,0.05);
        transform: translateY(-2px);
      }
      
      .pretty-radio-buttons input[type='radio']:checked + .radio-inline {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        color: white;
        border-color: transparent;
      }
      
      /* Info icons */
      .info-icon {
        display: inline-block;
        width: 20px;
        height: 20px;
        background: linear-gradient(135deg, #A29BFE 0%, #6C5CE7 100%);
        color: white;
        border-radius: 50%;
        text-align: center;
        line-height: 20px;
        font-size: 12px;
        margin-left: 8px;
        cursor: help;
        transition: all 0.3s ease;
      }
      
      .info-icon:hover {
        transform: rotate(180deg) scale(1.2);
        box-shadow: 0 4px 12px rgba(162,155,254,0.4);
      }
      
      /* Warning messages/peptide filter */
      .btn-warning {
        background: linear-gradient(135deg, #FECA57 0%, #FF9FF3 100%);
        border: none;
        color: #333;
        border-radius: 10px;
        padding: 10px 20px;
        font-weight: 600;
        animation: pulse 2s;
      }
      
      .btn-primary {
        background: linear-gradient(135deg, #a9a6e3 0%, #a6e3ba 100%);
        border: none;
        color: #333;
        border-radius: 10px;
        padding: 10px 20px;
        font-weight: 600;
        animation: pulse 2s;
      }
      
      @keyframes pulse {
        0%, 100% { transform: scale(1); }
        50% { transform: scale(1.02); }
      }
      
      /* Plot containers */
      .plot-container {
        background: white;
        border-radius: 15px;
        padding: 20px;
        box-shadow: 0 4px 20px rgba(0,0,0,0.05);
        margin-bottom: 20px;
      }
      
      /* Loading spinner */
      .spinner-border {
        width: 3rem;
        height: 3rem;
        border-width: 0.3em;
        border-color: #667eea;
        border-right-color: transparent;
      }
      
      /* Feature toggle buttons */
      .domain-toggle {
        display: flex;
        justify-content: flex-start;
        align-items: center;
        margin-bottom: 20px;
        gap: 15px;
      }
      
      .domain-toggle .btn-group {
        display: flex;
        gap: 0;
        border-radius: 25px;
        overflow: hidden;
        box-shadow: 0 2px 10px rgba(0,0,0,0.1);
      }
      
      .domain-toggle .btn {
        background: white;
        color: #666;
        border: none;
        padding: 8px 20px;
        font-weight: 600;
        transition: all 0.3s ease;
        position: relative;
      }
      
      .domain-toggle .btn:first-child {
        border-radius: 25px 0 0 25px;
      }
      
      .domain-toggle .btn:last-child {
        border-radius: 0 25px 25px 0;
      }
      
      .domain-toggle .btn:hover {
        background: rgba(102,126,234,0.1);
        color: #667eea;
      }
      
      .domain-toggle .btn.active {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        color: white;
        box-shadow: inset 0 2px 4px rgba(0,0,0,0.1);
      }
      
      /* Footer styling */
      footer {
        background: rgba(255,255,255,0.9);
        border-radius: 15px;
        padding: 20px;
        margin: 20px;
        text-align: center;
        box-shadow: 0 4px 20px rgba(0,0,0,0.05);
      }
      
      footer a {
        color: #667eea;
        text-decoration: none;
        font-weight: 600;
        transition: all 0.3s ease;
        position: relative;
      }
      
      footer a::after {
        content: '';
        position: absolute;
        bottom: -2px;
        left: 0;
        width: 0;
        height: 2px;
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        transition: width 0.3s ease;
      }
      
      footer a:hover::after {
        width: 100%;
      }
      
      /* Smooth scroll behavior */
      html {
        scroll-behavior: smooth;
      }
      
      /* Custom scrollbar */
      ::-webkit-scrollbar {
        width: 10px;
      }
      
      ::-webkit-scrollbar-track {
        background: rgba(102,126,234,0.1);
        border-radius: 10px;
      }
      
      ::-webkit-scrollbar-thumb {
        background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
        border-radius: 10px;
      }
      
      ::-webkit-scrollbar-thumb:hover {
        background: linear-gradient(135deg, #764ba2 0%, #667eea 100%);
      }
      
      /* Mobile preset layout */
      @media (max-width: 768px) {
  .container-fluid {
    margin: 10px;
    padding: 15px;
  }
  
  .app-title {
    font-size: 1.8rem;
  }
  
  .sidebar-card {
    margin-bottom: 10px;
  }
  
  .dropdown-btn-wrapper {
    width: 100%;
  }
  
  .dropdown-btn-wrapper .btn {
    width: 100%;
    margin-bottom: 10px;
  }
  
  /* Stack columns on mobile */
  .col-md-4, .col-md-8 {
    padding: 0 10px;
  }
  
  /* Adjust tab panel for mobile */
  .nav-tabs {
    flex-wrap: wrap;
  }
  
  .nav-tabs .nav-link {
    font-size: 0.85rem;
    padding: 8px 12px;
  }
}

@media (max-width: 576px) {
  .app-title {
    font-size: 1.5rem;
  }
  
  .content-card {
    padding: 15px;
  }
}
    ")),
    tags$style(HTML("
    /* Initial loading overlay */
    #initial-loading-overlay {
      position: fixed;
      top: 0;
      left: 0;
      width: 100%;
      height: 100%;
      background: linear-gradient(135deg, #f5f7fa 0%, #c3cfe2 100%);
      display: flex;
      flex-direction: column;
      justify-content: center;
      align-items: center;
      z-index: 99999;
      transition: opacity 0.5s ease-out;
    }
    
    #initial-loading-overlay.fade-out {
      opacity: 0;
      pointer-events: none;
    }
    
    .loading-content {
      text-align: center;
      background: rgba(255, 255, 255, 0.95);
      backdrop-filter: blur(10px);
      padding: 40px 60px;
      border-radius: 20px;
      box-shadow: 0 20px 60px rgba(0,0,0,0.1);
    }
    
    .loading-title {
      font-family: 'Chakra Petch', sans-serif;
      font-size: 2.5rem;
      font-weight: 550;
      background: linear-gradient(135deg, #ff5c8d 0%, #ff876f 100%);
      -webkit-background-clip: text;
      -webkit-text-fill-color: transparent;
      background-clip: text;
      margin-bottom: 20px;
    }
    
    .loading-spinner {
      width: 50px;
      height: 50px;
      margin: 0 auto 20px;
      border: 4px solid rgba(102, 126, 234, 0.1);
      border-top: 4px solid #667eea;
      border-radius: 50%;
      animation: spin 1s linear infinite;
    }
    
    @keyframes spin {
      0% { transform: rotate(0deg); }
      100% { transform: rotate(360deg); }
    }
    
    .loading-text {
      font-family: 'Open Sans', sans-serif;
      color: #666;
      font-size: 0.95rem;
      margin-top: 10px;
    }
    
    .loading-dots::after {
      content: '';
      animation: dots 1.5s steps(4, end) infinite;
    }
    
    @keyframes dots {
      0%, 20% { content: ''; }
      40% { content: '.'; }
      60% { content: '..'; }
      80%, 100% { content: '...'; }
    }
  ")),
    
    # JavaScript to remove loading screen when Shiny is ready
    tags$script(HTML("
    $(document).on('shiny:sessioninitialized', function(event) {
      setTimeout(function() {
        $('#initial-loading-overlay').addClass('fade-out');
        setTimeout(function() {
          $('#initial-loading-overlay').remove();
        }, 500);
      }, 100);
    });
  "))
  ),
  
  # Animated header
  div(class = "app-header",
      h1(class = "app-title",
         tags$a(
           "PeptAffinity",
           href = paper_link,
           target = "_blank",
           style = "text-decoration: none; color: #ff5c8d;",
           onclick = "Shiny.setInputValue('went_paper','header',{priority:'event'});"
         )
      )
  ),
  
  fluidRow(
    # Sidebar
    column(12, class = "col-lg-3 col-md-4",
               div(class = "sidebar-card",
                   div(class = "sidebar-section",
                       dropdownButton(
                         inputId = "filters_dropdown_btn",
                         label = "Protein Filters",
                         icon = icon("sliders-h"),
                         status = "primary",
                         circle = FALSE,
                         inline = TRUE,
                         
                         #Loading overlay
                         div(
                           id = "protein-dropdown-overlay",
                           style = "
      position: absolute;
      top: 0; left: 0; right: 0; bottom: 0;
      background: rgba(255,255,255,0.9);
      display: none;
      align-items: center;
      justify-content: center;
      z-index: 999;
      border-radius: 8px;
    ",
                           div(class = "spinner-border text-primary", role = "status")
                         ),

                         sliderInput(
                           "corr_threshold", "Correlation threshold",
                           min = -1, max = 1, value = c(-1, 1), step = 0.01
                         ),
                         
                         prettyRadioButtons(
                           inputId = "corr_measure",
                           inline = TRUE,
                           label = NULL,
                           choices = c("Mean" = "mean", "Median" = "median", "Center" = "center"),
                           selected = "mean",
                           animation = "pulse"
                         ),
                         #Divide the section
                         hr(),
                         
                         # Spread measure
                         sliderInput(
                           "spread_threshold", "Correlation spread",
                           min = 0, max = 1, value = c(0, 1), step = 0.01
                         ),
                         
                         prettyRadioButtons(
                           inputId = "spread_measure",
                           inline = TRUE,
                           label = NULL,
                           choices = c("SD" = "sd", "IQR" = "iqr", "Range" = "range"),
                           selected = "sd",
                           animation = "pulse"
                         ),
                         
                         #Divide the section
                         hr(),
                         
                         numericInput(
                           inputId = "n_peptides",
                           label = "Number of peptides ≥", 
                           value = 1,
                           max = 500, 
                           min = 1, 
                           step = 1
                         ),
                         
                         #Divide the section
                         hr(),
                         
                         numericInput(
                           inputId = "n_isoforms",
                           label = "Number of isoforms ≥", 
                           value = 1, 
                           max = 4, 
                           min = 1, 
                           step = 1
                         ),
                         
                         #Divide the section
                         hr(),
                         
                         actionBttn(
                           inputId = "clear_filters",
                           label = "Clear All",
                           icon = icon("times"),
                           style = "gradient",
                           color = "warning",
                           size = "sm"
                         )
                       ),
                   uiOutput("select_result_ui"), #Select gene symbol ID before filter, same section so it's clear
                   uiOutput("ui_open_tab_button")

               )
                
           ),
           

           div(class = "sidebar-card",
               uiOutput("isoform_select_ui"),
               uiOutput("isoform_count_ui"),
               uiOutput("ui_open_tab_button2"),
               p("\n"),
               div(class = "sidebar-section",
                   div(
                     style = "position: relative;",
                     dropdownButton(
                       inputId = "peptide_filters_dropdown_btn",
                       label = "Peptide filters",
                       icon = icon("filter"),
                       status = "warning",
                       circle = FALSE,
                       inline = TRUE,
                       width = "150%",
                       
                       #Loading overlay
                       div(
                         id = "peptide-dropdown-overlay",
                         style = "
      position: absolute;
      top: 0; left: 0; right: 0; bottom: 0;
      background: rgba(255,255,255,0.9);
      display: none;
      align-items: center;
      justify-content: center;
      z-index: 999;
      border-radius: 8px;
    ",
                         div(class = "spinner-border text-primary", role = "status")
                       ),
                       
                       
                       
                       sliderInput(
                         "n_samples_detected", "Samples with peptide",
                         min = 16, max = 88, value = c(16, 88), step = 1
                       ),
                       #PTM related not needed
                       # sliderInput(
                       #   "n_ptms", "Number of PTMs",
                       #   min = 0, max = 5, value = c(0, 5), step = 1
                       # ),
                       # 
                       # sliderInput(
                       #   "n_phospho", "Phosphorylations",
                       #   min = 0, max = 5, value = c(0, 5), step = 1
                       # ),
                       # 
                       # # Add a toggle for phospho-only mode
                       # prettySwitch(
                       #   inputId = "phospho_only",
                       #   label = "Phospho-peptides only",
                       #   value = FALSE,
                       #   status = "success",
                       #   slim = TRUE
                       # ),
                       div(
                         style = "background-color: #fff3cd; border: 1px solid #ffc107; padding: 8px; margin-bottom: 10px; border-radius: 5px; font-size: 0.85rem;",
                         icon("info-circle", style = "color: #856404;"),
                         "These inputs only affect Structure and Sequence plots."
                       )
                     ),

                   )
               ),
           )
    ),
    
    # Main content
column(12, class = "col-lg-9 col-md-8",
           tabsetPanel(
             id = "main_tabs",
             
             tabPanel("Home",
                      div(class = "content-card",
                          h3("Welcome to PeptAffinity"),
                          p("Explore correlations between peptides quantified by MS and their corresponding Olink assays across protein sequences and structures using interactive visualizations.", 
                            style = "font-size: 1.1rem; line-height: 1.6;"),
                          
                          div(style = "display: grid; grid-template-columns: repeat(auto-fit, minmax(250px, 1fr)); gap: 20px; margin-top: 30px;",
                              div(class = "content-card", style = "padding: 20px;",
                                  icon("diagram-predecessor", style = "font-size: 2rem; color: #667eea; margin-bottom: 10px;"),
                                  h5("Sequence"),
                                  p("Heatmap visualizing MS-Olink correlations for peptides mapped along the protein sequence")
                              ),
                              div(class = "content-card", style = "padding: 20px;",
                                  icon("cube", style = "font-size: 2rem; color: #764ba2; margin-bottom: 10px;"),
                                  h5("Structure"),
                                  p("AlphaFold model of the protein structure, colored by median MS-Olink correlation")
                              ),
                              div(class = "content-card", style = "padding: 20px;",
                                  icon("arrow-up-right-dots", style = "font-size: 2rem; color: #FF6B9D; margin-bottom: 10px;"),
                                  h5("All proteins"),
                                  p("Global summary of the dataset with interactive visualizations")
                              )
                          )
                      )
             ),
             
             tabPanel("Sequence",
                      div(class = "content-card",
                          div(class = "domain-toggle",
                              radioGroupButtons(
                                inputId = "domain_source",
                                label = "Feature Source:",
                                choices = c("InterPro", "Prosite"),
                                selected = "InterPro",
                                justified = TRUE,
                                size = "sm"
                              ),
                              icon("info-circle", class = "info-icon", id = "detailed_info",
                                   title = "Here, we show the selected isoform with features from the InterPro or Prosite databases and the correlations of all mapped MS peptides to the corresponding Olink assay. Peptides covering the same position on the primary sequence are separated into multiple rows. The top shows kernel density of MS peptides in each category, the middle shows the domains, and the bottom shows the correlation values. The data shown in this plot can be adjusted using the dropdown filters for peptides.",
                                   `data-toggle` = "tooltip")
                          ),
                          
                          uiOutput("detailed_warn"),
                          
                          div(
                              withSpinner(plotlyOutput("detailed_plot", height = "800px"), type = 4, color = "#667eea")
                          )
                      )
             ),
            
             tabPanel("Structure",
                      div(id = "structure-card", class = "content-card",
                        fluidRow(
                        column(12,
                               tags$div(
                                 id = "mobile-structure-warning",
                                 class = "btn-warning d-block d-md-none", # Bootstrap classes: show on small, hide on medium+
                                 style = "margin-bottom: 15px;",
                                 icon("expand"),
                                 "3D visualization works best on larger screens."
                               ),

                               span("AlphaFold Structural Data", class = "plot-title"),
                               icon("info-circle", class = "info-icon", id = "alphafold_info",
                                    title = "The ribbon and faint surface show the median MS peptide–Olink correlation at each mapped residue. Unmapped regions are light gray. Hover over the ribbon for residue values. Peptide filters update both layers. The app checks local structures first, then AlphaFold DB.",
                                    `data-toggle` = "tooltip")
                        )
                      ),
                      fluidRow(
                        column(12,
                               div(style = "display: flex; justify-content: center;",
                                   uiOutput("alphafold_warn")
                               )
                        )
                      ),
                      fluidRow(
                        column(12,
                               prettySwitch(
                                 slim = FALSE,
                                 inputId  = "spin_switch",
                                 label    = "Spin",
                                 value    = FALSE,       # initial state
                                 inline = TRUE
                               ),
                               tags$button(
                                 id = "structure_snapshot", type = "button", disabled = NA,
                                 class = "btn btn-default btn-sm mb-2",
                                 icon("camera"), "Download PNG"
                               ),
                               div(id = "structure-model-status", role = "status", `aria-live` = "polite"),
                               withSpinner(
                                 div(
                                   id = "ngl-container",
                                   style = "position:relative;",

                                   # NGL widget
                                   NGLVieweROutput("NGL_plot", width="100%", height="600px"),

                                   # overlay spinner
                                   div(
                                     id    = "ngl-loading",
                                     style = "
      position:absolute;
      top:0; left:0;
      width:100%; height:100%;
      background:rgba(255,255,255,0.8);
      display:flex;
      align-items:center;
      justify-content:center;
      z-index:1000;
    ",
                                     # bootstrap spinner
                                     div(class="spinner-border text-primary", role="status"
                                     )
                                   )
                                 ), type = 4)
                        )
                      ),

                      br(),
                      fluidRow(
                        column(12,
                               div(style = "display: flex; justify-content: center;",
                                   plotOutput("color_scale", width = "30%", height = "60px")
                               )
                        )
                      )
                      )
             ),
             
             
             # Summary second/third
             tabPanel("All proteins",
                      div(class = "content-card",
                      fluidRow(
                        column(12,
                               span("Summary of Filtered Results", class = "plot-title"),
                               icon("info-circle", class = "info-icon", id = "summary_info",
                                    title = "These results present overall MS peptide-Olink assay correlations for each protein in the dataset. Use this tab to get an overview of the dataset and to inform filter selections for detailed explorations. The data shown in these plots is by gene ID, it is NOT adjusted using the dropdown filters for peptides.",
                                    `data-toggle` = "tooltip")
                        )
                      ),
                      # br(),
                      # fluidRow(
                      #   column(12, withSpinner(plotOutput("summary_plot", height = "300px"), type = 4))
                      # ),
                      
                      br(),
                      
                      fluidRow(
                        column(6, withSpinner(plotlyOutput("volcano_plot", height = "500px"), type = 4)),
                        column(6, withSpinner(plotlyOutput("volcano_plot2", height = "500px"), type = 4))
                      )
             )
           )
    )
    )
  ),
  tags$footer(
    style = "margin-top: 50px;",
    tags$a(
      href = paper_link,
      target = "_blank",
      onclick = "Shiny.setInputValue('went_paper','footer',{priority:'event'});",
      "Read the PeptAffinity paper"
    ),
    p("© 2025 built by Isabelle Leo, Noora Sissala, and Haris Babačić", 
      style = "margin-top: 10px; color: #666; font-size: 0.9rem;")
  )
)

# Define server logic
server <- function(input, output, session) {
  cid  <- session$token
  
  #Google analytics ping
  observe({
    url  <- paste0("https://", session$clientData$url_hostname,
                   session$clientData$url_pathname)
    
    ga_send(cid, "page_view",
            list(page_title = "PeptAffinity", page_location = url),
            time = TRUE)
  })
  
  ## 1. domain toggle (value matters) --------------------------------------
  track_input("domain_source",  input, cid,
              send_value = TRUE,
              event_name = "select_domain_source",
              param_name = "domain")
  
  ## 2. six filter controls (count only) -----------------------------------
  purrr::walk(
    c("corr_threshold", "corr_measure",
      "spread_threshold", "spread_measure",
      "n_peptides",      "n_isoforms",
      "n_samples_detected"#, "n_ptms" #PTM related not needed
      ),
    ~ track_input(.x, input, cid, send_value = FALSE))
  
  ## 3. help‑icon clicks ---------------------------------------------------
  track_input("got_help",  input, cid,
              send_value = TRUE,
              event_name = "got_help",
              param_name = "section")
  
  ## 4. ID & isoform selectors --------------------------------------------
  track_input("select_result",  input, cid, send_value = FALSE)
  track_input("isoform_select", input, cid, send_value = FALSE)
  
  ## 5. paper link clicks ----------------------------------------------
  track_input("went_paper",  input, cid,
              send_value = TRUE,
              event_name = "went_to_paper",
              param_name = "location")   # header / footer

  # GA4 requires a client_id. A single app-wide value makes this a server count.
  track_input("alphafold_png_saved", input, cid = "1.1", send_value = FALSE,
              event_name = "download_alphafold_plot")
  
  # Data processing
  gene_stats <- correlation_long_filt %>%
    group_by(gene_symbol) %>%
    summarise(
      median_corr = median(correlation, na.rm = TRUE),
      iqr_corr = IQR(correlation, na.rm = TRUE),
      mean_corr = mean(correlation, na.rm = TRUE),
      sd_corr = sd(correlation, na.rm = TRUE),
      center_corr = (max(correlation, na.rm = TRUE) + min(correlation, na.rm = TRUE))/2, 
      range_corr = max(correlation, na.rm = TRUE) - min(correlation, na.rm = TRUE), 
      n_peptides = n(),
      n_isoforms = length(unique(unlist(strsplit(paste(UniProt.MS, collapse = ";"), ";"))))
    )
  
  filtered_data <- reactive({
    
    # Ensure the correct inputs are available
    req(
      input$corr_measure,
      input$corr_threshold,
      input$spread_measure,
      input$spread_threshold,
      input$n_peptides,
      input$n_isoforms
    ) 
    
    corr_col <- if (input$corr_measure == "mean") "mean_corr" else if (input$corr_measure == "center") "center_corr" else "median_corr"
    spread_col <- if (input$spread_measure == "sd") "sd_corr" else if (input$spread_measure == "range") "range_corr" else "iqr_corr"
    
    # Filter genes based on user inputs
    filtered_genes <- gene_stats %>%
      filter(
        dplyr::between(.data[[corr_col]],   input$corr_threshold[1],   input$corr_threshold[2]),
        dplyr::between(.data[[spread_col]], input$spread_threshold[1], input$spread_threshold[2]),
        n_peptides >= input$n_peptides,
        n_isoforms >= input$n_isoforms
      ) %>%
      pull(gene_symbol)
    
    filtered <- correlation_long_filt %>%
      filter(gene_symbol %in% filtered_genes)
    
    # If no data after filtering, return NULL
    if (nrow(filtered) == 0) {
      return(NULL)
    }
    
    # Apply fixed correlation intervals instead of Jenks
    filtered <- filtered %>%
      mutate(jenks_class = cor_intervals(correlation))
    
    return(filtered)
  })
  
  observeEvent(input$clear_filters, {
    
    # Reset thresholds
    # Goal: Show everything
    # Does not change any radio buttons
    updateSliderInput(session, "corr_threshold", value = c(-1,1))
    updateSliderInput(session, "spread_threshold", value = c(0,1))
    updateNumericInput(session, "n_peptides", value = 1)
    updateNumericInput(session, "n_isoforms", value = 1)
    updateSliderInput(session, "n_samples_detected", value = c(16, 88))
    #PTM related not needed
    #updateSliderInput(session, "n_ptms", value = c(0, 10))
    #updateSliderInput(session, "n_phospho", value = c(0, 5))
    #updatePrettySwitch(session, "phospho_only", value = FALSE)

    
  })
  
  # Warnings that are reactive
  warning_state <- reactiveValues(
    structure_warning = NULL,
    sequence_warning = NULL,
    last_valid_selection = NULL,
    is_transitioning = FALSE
  )
  
  working_plasma_dt_debounced <- reactive({
    working_plasma_dt()
  }) %>% debounce(500)
  
  observeEvent(input$selected_result, {
    warning_state$is_transitioning <- TRUE
    delay(500, warning_state$is_transitioning <- FALSE)
  })
  
  # UI for selecting results
  output$select_result_ui <- renderUI({
    fd <- filtered_data()
    
    if (is.null(fd) || nrow(fd) == 0) {
      
      return(tags$div(
        class = "alert alert-danger",
        icon("filter"),
        "No proteins match the current filter criteria.",
        br(),
        actionButton("clear_filters_inline", "Clear Filters", 
                     class = "btn-sm btn-warning mt-2")
      ))
    }
    
    choices <- unique(fd$gene_symbol)
    
    # Smart selection: try to keep current selection if still valid
    current_selection <- isolate(input$selected_result)
    if (!is.null(current_selection) && current_selection %in% choices) {
      selected <- current_selection
    } else if (!is.null(warning_state$last_valid_selection) && 
               warning_state$last_valid_selection %in% choices) {
      selected <- warning_state$last_valid_selection
    } else {
      selected <- choices[1]
    }
    
    selectInput("selected_result", "Select ID:", 
                choices = choices, 
                selected = selected)
  })
  
  # Add an observer to handle the inline warning related clear filters button:
  observeEvent(input$clear_filters_inline, {
    # Trigger the main clear filters action
    updateSliderInput(session, "corr_threshold", value = c(-1,1))
    updateSliderInput(session, "spread_threshold", value = c(0,1))
    updateNumericInput(session, "n_peptides", value = 1)
    updateNumericInput(session, "n_isoforms", value = 1)
    updateSliderInput(session, "n_samples_detected", value = c(16, 88))
  })
  
  #Isoform -------
  output$isoform_count_ui <- renderUI({
    req(input$selected_result)
    #Subset to the selected gene
    sub_dt <- plasma_dt[Gene.Name == input$selected_result]
    if (nrow(sub_dt) == 0) return(NULL)
    
    #Collect unique isoforms (can split on ";" for multi matching)
    isoforms <- unique(unlist(strsplit(sub_dt$UniProt.MS, ";")))
    num_iso <- length(isoforms)
    
    # Show the info in a gray box (inline style example)
    div(
      style = "background-color: #f9f9f9; border: 1px solid #ccc; padding: 5px; margin-bottom: 10px;",
      paste0("For ", input$selected_result, ", there are ", num_iso, " isoforms detected.")
    )
  })
  
  output$ui_open_tab_button <- renderUI({
    shiny::a(
      h4(icon("th"),
         paste0("Read about: ", input$selected_result, " (GeneCards)"),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=",
                    input$selected_result, "&keywords=", input$selected_result)
    )
  })
  
  output$isoform_select_ui <- renderUI({
    req(input$selected_result)
    sub_dt <- plasma_dt[Gene.Name == input$selected_result]
    if (nrow(sub_dt) == 0) return(NULL)
    
    isoforms <- unique(unlist(strsplit(sub_dt$UniProt.MS, ";")))
    # Safely select first isoform if available
    if (length(isoforms) > 0) {default_selected <- isoforms[1] 
      output$ui_open_tab_button2 <- renderUI({
        shiny::a(
          h4(icon("th"),
             paste0("Read about: ", input$selected_isoforms, " (UniProt)"),
             class = "btn btn-default action-button",
             style = "fontweight:600"),
          target = "_blank",
          href = paste0("https://www.uniprot.org/uniprotkb?query=",
                        input$selected_isoforms)
        )
      })
      }else {default_selected <- NULL
        return(tags$div("No results match the current filters.", class="text-danger"))
      }
    
    selectInput("selected_isoforms", 
                "Select Isoform(s):", 
                choices = isoforms, 
                selected = default_selected, 
                multiple = FALSE)
  })
  
  working_plasma_dt <- reactive({
    req(input$selected_result)  # Must have a gene
    dt <- plasma_dt[Gene.Name == input$selected_result] # subset
    #PTM related not needed
    #dt[, PTM_count := count_ptms(Peptide.sequence)] # count PTMs
    #dt[, Phospho_count := count_phospho(Peptide.sequence)] #count phospho PTMs
    # If isoforms are chosen, subset further
    if (!is.null(input$selected_isoforms) && length(input$selected_isoforms) > 0) {
      
      cols_to_expand <- c("UniProt.MS", 
                          "fasta")
      
      
      dt <- expand_semicolon_rows(dt, columns_to_expand = cols_to_expand)
      
      # Commented out - grep strategy to include them without any collapsing
      # pattern <- paste(input$selected_isoforms, collapse="|")
      # dt <- dt[grepl(pattern, UniProt.MS)]
      dt <- dt[UniProt.MS %in% input$selected_isoforms]
    }
    
    # Sample filter
    if ("N" %in% names(dt) && !is.null(input$n_samples_detected)) {
      dt <- dt[N >= input$n_samples_detected[1] &
                 N <= input$n_samples_detected[2]]
    }
    
    #PTM related not needed
    # PTM filter
    # if (!is.null(input$n_ptms)) {
    #   dt <- dt[PTM_count >= input$n_ptms[1] & 
    #              PTM_count <= input$n_ptms[2]]
    # }
    # # + phospho too!
    # if (!is.null(input$n_phospho)) {
    #   dt <- dt[Phospho_count >= input$n_phospho[1] & 
    #              Phospho_count <= input$n_phospho[2]]
    # }
    # # Phospho-only mode
    # if (!is.null(input$phospho_only) && input$phospho_only) {
    #   dt <- dt[Phospho_count > 0]
    # }
    
    # Return a data.table
    dt
  })
  
  
  filtered_peptide_list <- reactive({
    req(input$selected_result)
    req(working_plasma_dt())
    
    dt <- working_plasma_dt()
    if (nrow(dt) == 0) return(NULL)
    
    # Create a peptide list structure from the filtered data
    # Clean the peptides on-the-fly
    peptide_df <- data.frame(
      peptides = clean_peptide_sequence(dt$Peptide.sequence),
      id = dt$Gene.Name,
      target_correlation = dt$Correlation,
      N = dt$N,
      stringsAsFactors = FALSE
    )
    
    # Remove duplicates if any (important since cleaning might create duplicates)
    peptide_df <- peptide_df[!duplicated(peptide_df$peptides), ]
    
    return(peptide_df)
  })
  
  #Plots -----
  
  output$volcano_plot <- renderPlotly({
    fd <-  gene_stats %>% filter(!is.na(sd_corr), gene_symbol %in% filtered_data()$gene_symbol)
    req(fd)
    
    p <- ggplot(fd, aes(
      x = mean_corr,
      y = sd_corr,
      size = n_peptides,
      text = paste("Gene:", gene_symbol,
                   "<br>Mean Corr:", round(mean_corr, 2),
                   "<br>SD:", round(sd_corr, 2),
                   "<br>Peptides:", n_peptides)
    )) +
      geom_point(alpha = 0.8, fill = "#77D9C7", shape = 21, stroke = 0.2, color = 'grey40') +
      labs(x = "Mean correlation", y = "SD", title = "Mean vs. SD") +
      theme_classic2() +
      theme(plot.title = element_text(face = "bold"),
            legend.title = element_blank())
    
    ggplotly(p, tooltip = "text")
    
  })
  
  output$volcano_plot2 <- renderPlotly({
    fd <-  gene_stats %>% filter(!is.na(range_corr), gene_symbol %in% filtered_data()$gene_symbol)
    req(fd)
    
    p <- ggplot(fd, aes(
      x = center_corr,
      y = range_corr,
      size = n_peptides,
      text = paste("Gene:", gene_symbol,
                   "<br>Corr center:", round(center_corr, 2),
                   "<br>Corr range:", round(range_corr, 2),
                   "<br>Peptides:", n_peptides)
    )) +
      geom_point(alpha = 0.8, fill = "#77D9C7", shape = 21, stroke = 0.2, color = 'grey40') +
      labs(x = "Correlation center", y = "Correlation range", title = "Center vs. Range") +
      theme_classic2() +
      theme(plot.title = element_text(face = "bold"),
            legend.title = element_blank())
    
    ggplotly(p, tooltip = "text")
    
  })
  
  
  
  # Register only exact-accession files. Even an absent PDB has a local URL so
  # the viewer can report a missing file without disturbing the other tabs.
  structure_files <- reactive({
    id <- req(input$selected_isoforms)
    paths <- get_alphafold_file(id)
    local <- lapply(paths, function(path) {
      format <- tools::file_ext(path)
      mime <- if (format == "cif") "chemical/x-mmcif" else "chemical/x-pdb"
      url <- session$registerDataObj(basename(path), path, function(path, request) {
        if (!file_test("-f", path)) return(shiny::httpResponse(404L, "text/plain", "Model unavailable"))
        shiny::httpResponse(200L, mime, readBin(path, "raw", n = file.size(path)))
      })
      list(url = as.character(url), format = format)
    })
    database <- session$registerDataObj(paste0("alphafolddb-", id), id,
      function(id, request) alphafold_db_response(id))
    list(local = local, database = as.character(database))
  })

  ngl_plot_obj <- reactive({
    req(input$selected_result)
    req(input$selected_isoforms)
    dt <- working_plasma_dt_debounced()
    req(nrow(dt) > 0, all(dt$UniProt.MS == input$selected_isoforms),
        all(dt$Gene.Name == input$selected_result), cancelOutput = TRUE)
    
    result <- try(
      alphafold_plot(
        ioi = input$selected_isoforms, 
        genesymb = input$selected_result, 
        working_dt = dt,
        model_files = structure_files()$local,
        database_url = structure_files()$database,
        correlation_palette = correlation_palette
      ),
      silent = FALSE
    )
    if (inherits(result, "try-error")) return(NULL)
    result
    
  })
  
  # Render the NGL plot output
  # user_agent <- isolate(session$request$HTTP_USER_AGENT)
  # if (grepl("DuckDuckGo", user_agent, ignore.case=TRUE)) {
  #   
  #   output$NGL_plot <- renderText({"⚠️ Sorry, 3D view isn’t supported in DuckDuck. Please open this app in another browser"})
  #   
  # } else {
  output$NGL_plot <- renderNGLVieweR({
    req(input$selected_result, cancelOutput = TRUE)
    req(input$selected_isoforms, cancelOutput = TRUE)
    
    # Check if selection is still valid
    fd <- filtered_data()
    req(fd, cancelOutput = TRUE)
    req(input$selected_result %in% unique(fd$gene_symbol), cancelOutput = TRUE)
    
    # Check working data
    dt <- working_plasma_dt()
    req(dt, cancelOutput = TRUE)
    req(nrow(dt) > 0, cancelOutput = TRUE)
    
    # Get the plot object
    plot_obj <- ngl_plot_obj()
    
    # Only show message if we have valid selection but no structure
    if (is.null(plot_obj)) {
      validate(
        need(FALSE, message = paste("No AlphaFold structure available for", 
                                    input$selected_isoforms))
      )
    }
    
    
    htmlwidgets::onRender(
      x = ngl_plot_obj(),
      jsCode = "function(el, x) {
  var stage = this.getStage();
  if (!stage) {
    console.error('No NGL Stage found');
    return;
  }
  // NGLVieweR replaces the selection list with a registered color scheme ID.
  const ribbon = x.structures[0].addRepresentation.values[0];
  PeptAffinityStructure.bind(stage, x.snapshot, ribbon);

  // Mobile check
  $(document).ready(function() {
    function checkScreenSize() {
      var isSmallScreen = window.innerWidth < 768;
      Shiny.setInputValue('is_small_screen', isSmallScreen);
      if (isSmallScreen) {
        $('#mobile-structure-warning').show();
      } else {
        $('#mobile-structure-warning').hide();
      }
    }
    checkScreenSize();
    $(window).resize(checkScreenSize);
  });

  // Get UI elements
  var spinner = el.parentNode.querySelector('#ngl-loading');
  var peptideOverlay = document.getElementById('peptide-dropdown-overlay');
  var peptideBtn = document.querySelector('[data-id=\"peptide_filters_dropdown_btn\"]');
  var proteinOverlay = document.getElementById('protein-dropdown-overlay');
  var proteinBtn = document.querySelector('[data-id=\"filters_dropdown_btn\"]');

  // Show loading UI
  if (spinner) spinner.style.display = 'flex';
  if (peptideOverlay) peptideOverlay.style.display = 'flex';
  if (peptideBtn) {
    peptideBtn.style.opacity = '0.5';
    peptideBtn.style.pointerEvents = 'none';
  }
  if (proteinOverlay) proteinOverlay.style.display = 'flex';
  if (proteinBtn) {
    proteinBtn.style.opacity = '0.5';
    proteinBtn.style.pointerEvents = 'none';
  }

  // CRITICAL: Clean up ALL old intervals on this element
  if (el.loadingInterval) {
    clearInterval(el.loadingInterval);
    el.loadingInterval = null;
  }
  
  // Also clear any orphaned intervals stored globally
  if (window.nglLoadingInterval) {
    clearInterval(window.nglLoadingInterval);
    window.nglLoadingInterval = null;
  }

  // Create completion handler function
  function hideLoadingUI() {
    if (spinner) spinner.style.display = 'none';
    if (peptideOverlay) peptideOverlay.style.display = 'none';
    if (peptideBtn) {
      peptideBtn.style.opacity = '1';
      peptideBtn.style.pointerEvents = 'auto';
    }
    if (proteinOverlay) proteinOverlay.style.display = 'none';
    if (proteinBtn) {
      proteinBtn.style.opacity = '1';
      proteinBtn.style.pointerEvents = 'auto';
    }
  }

// Single interval to check completion
var checkCount = 0;
var maxChecks = 100;

el.loadingInterval = setInterval(function() {
  checkCount++;
  
  // Timeout
  if (checkCount > maxChecks) {
    console.warn('NGL loading timeout after', checkCount * 100, 'ms');
    hideLoadingUI();
    clearInterval(el.loadingInterval);
    el.loadingInterval = null;
    return;
  }
  
  // Check if stage still exists
  if (!stage || !stage.tasks) {
    console.warn('Stage lost - cleaning up');
    hideLoadingUI();
    clearInterval(el.loadingInterval);
    el.loadingInterval = null;
    return;
  }
  
  // Old surface jobs can outlive a protein switch. Check the two visible layers.
  if (PeptAffinityStructure.layersReady(stage)) {
    if (typeof el.tasksZeroCount === 'undefined') {
      el.tasksZeroCount = 1;
    } else {
      el.tasksZeroCount++;
    }
    
    // Only hide after 2 consecutive zero-task checks (200ms buffer)
    if (el.tasksZeroCount >= 2) {
      hideLoadingUI();
      clearInterval(el.loadingInterval);
      el.loadingInterval = null;
      delete el.tasksZeroCount;
    }
  } else {
    // Reset counter if tasks are non-zero
    el.tasksZeroCount = 0;
  }
}, 100);
  
  // Store globally as backup
  window.nglLoadingInterval = el.loadingInterval;

  // Custom tooltip setup
  stage.setParameters({tooltip: false});

  if (!stage.viewer.container.myTooltip) {
    let tip = document.createElement('div');
    Object.assign(tip.style, {
      display: 'none',
      position: 'absolute',
      zIndex: 9999,
      pointerEvents: 'none',
      backgroundColor: 'rgba(0,0,0,0.6)',
      color: 'lightgrey',
      padding: '0.5em',
      fontFamily: 'sans-serif'
    });
    stage.viewer.container.appendChild(tip);
    stage.viewer.container.myTooltip = tip;
  }
  
  let tip = stage.viewer.container.myTooltip;
  let corrData = x.corrData || [];

  tip.style.display = 'none';
  if (el.showResidueTooltip) stage.signals.hovered.remove(el.showResidueTooltip);
  el.showResidueTooltip = function (pickingProxy) {
    if (!pickingProxy || !pickingProxy.atom) {
      tip.style.display = 'none';
      return;
    }
    let atom = pickingProxy.atom;
    let cp = pickingProxy.canvasPosition;
    let residueIndex = atom.resno - 1;
    let corrVal = corrData[residueIndex];
    let label = atom.qualifiedName();
    if (typeof corrVal === 'number' && isFinite(corrVal)) {
      label += ', Median correlation: ' + corrVal.toFixed(3);
    }
    tip.textContent = label;
    tip.style.display = 'block';
    const container = stage.viewer.container;
    if (getComputedStyle(container).position === 'static') {
      container.style.position = 'relative';
    }
    const y = container.clientHeight - cp.y;
    tip.style.left = (cp.x + 8) + 'px';
    tip.style.top = (y + 8) + 'px';
  };
  stage.signals.hovered.add(el.showResidueTooltip);
}"
    )
  })
  #    } #end else 
  
  
  observeEvent(input$spin_switch, {
    if (input$spin_switch) {
      NGLVieweR_proxy("NGL_plot") %>% updateSpin(TRUE)
    } else {
      NGLVieweR_proxy("NGL_plot") %>% updateSpin(FALSE)
    }
  })
  
  
  output$alphafold_warn <- renderUI({
    # First check for a valid selection
    req(input$selected_result, cancelOutput = TRUE)
    
    # Check if the current selection is still in filtered data
    fd <- filtered_data()
    if (!is.null(fd) && !(input$selected_result %in% unique(fd$gene_symbol))) {
      # Selection is no longer valid, but don't show warning immediately
      # as the UI will update soon
      return(NULL)
    }
    
    # Use the debounced version to avoid transition warnings
    dt <- working_plasma_dt_debounced()
    
    # Only show warning if we have a stable state with no data
    if (is.null(dt) || nrow(dt) == 0) {
      # Check if this is due to peptide filters or protein filters
      unfiltered_dt <- plasma_dt[Gene.Name == input$selected_result]
      
      if (nrow(unfiltered_dt) == 0) {
        # This shouldn't happen if selection is valid
        return(NULL)
      } else {
        # Data exists but filtered out by peptide filters
        return(div(
          class = "alert alert-warning",
          icon("exclamation-triangle"),
          "No peptides match the current filter conditions. Please adjust your peptide filter settings."
        ))
      }
    }
    
    # If data exists, store this as last valid state
    warning_state$last_valid_selection <- input$selected_result
    return(NULL)
  })
  
  output$detailed_warn <- renderUI({
    req(input$selected_result, cancelOutput = TRUE)
    
    # Check if the current selection is still in filtered data
    fd <- filtered_data()
    if (!is.null(fd) && !(input$selected_result %in% unique(fd$gene_symbol))) {
      return(NULL)  # Selection will update soon
    }
    
    # Use the debounced version
    dt <- working_plasma_dt_debounced()
    
    if (is.null(dt) || nrow(dt) == 0) {
      unfiltered_dt <- plasma_dt[Gene.Name == input$selected_result]
      
      if (nrow(unfiltered_dt) > 0) {
        return(div(
          class = "alert alert-warning",
          icon("exclamation-triangle"),
          "No peptides match the current filter conditions. Please adjust your peptide filter settings."
        ))
      }
    }
    
    return(NULL)
  })
  
  # Render the color scale only if the NGL plot is produced.
  output$color_scale <- renderPlot({
    if (is.null(ngl_plot_obj())) return(NULL)
    color_scale_plot(correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function),
                     n_bins = 100)
  })
  
  
  output$detailed_plot <- renderPlotly({
    req(input$selected_result, cancelOutput = TRUE)
    req(input$domain_source, cancelOutput = TRUE)
    req(input$selected_isoforms, cancelOutput = TRUE)
    
    # Check if selection is still valid
    fd <- filtered_data()
    req(fd, cancelOutput = TRUE)
    req(input$selected_result %in% unique(fd$gene_symbol), cancelOutput = TRUE)
    
    # Check working data
    dt <- working_plasma_dt()
    req(dt, cancelOutput = TRUE)
    req(nrow(dt) > 0, cancelOutput = TRUE)
    # # Use a reactive expression for selected_plasma_data
    # selected_plasma <- plasma_dt[.(input$selected_result)]
    # 
    # interpro_plot(
    #   ioi = input$selected_result,
    #   interpro_file = "data/interpro_domains.RDS",
    #   uniprot_ids = selected_plasma,  # Pass the correct subset
    #   peptide_seq_list_file = "data/peptide_seq_list.RDS",
    #   correlation_palette = correlation_palette,
    #   interpro_colors = c("#CCDDAA", "#EEEEBB", "#FFCCCC", "#DDDDDD", "#BBCCEE", "#CCEEFF")
    #)
    
    # Call the combined plot function
    
    domain_file <- if (input$domain_source == "InterPro") {
      "data/interpro_domains.RDS"
    } else {
      "data/prosite_motifs.RDS"
    }
    
    combined_interpro_density_plot(
      ioi = input$selected_result,
      interpro_file = domain_file,
      interpro_ioi_sele = input$selected_isoforms,
      working_dt = working_plasma_dt(),  # Pass the filtered data directly
      abundance_file = NULL, 
      abundance_column = "quant",
      correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function),
      interpro_colors = c("#a7a6ba")
    ) |> 
      config(
        # add download button
        toImageButtonOptions = list(
          format = "svg",
          filename = paste0('heatmap_', input$selected_result),
          width = 1200,
          height = 650
        )
      )
  })
  
}

#Settings for long structure plots
options(
  shiny.heartbeatInterval = 5,    # ping every 5 seconds
  shiny.heartbeatTimeout  = 300   # wait up to 5 minutes
)

shinyApp(ui = ui, server = server)
