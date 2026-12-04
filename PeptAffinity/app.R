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

# Load each bundled annotation source on its first use in this R worker.
delayedAssign("interpro_domains", readRDS("data/interpro_domains.RDS"))
delayedAssign("prosite_motifs", readRDS("data/prosite_motifs.RDS"))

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

isoform_sequence <- function(gene, accession) {
  pairs <- unique(plasma_dt[.(gene), .(UniProt.MS, fasta), nomatch = 0L])
  if (!nrow(pairs)) return(NULL)
  pairs <- expand_semicolon_rows(pairs, c("UniProt.MS", "fasta"))
  pairs[UniProt.MS == accession, fasta[1L]]
}

is_af3_pdb <- function(path, isoform) {
  header <- tryCatch(readLines(path, n = 1L, warn = FALSE), error = function(e) character())
  identical(header, paste("REMARK 900 PEPTAFFINITY ALPHAFOLD 3 MODEL", isoform))
}

get_alphafold_file <- function(isoform, pdb_dir = Sys.getenv("PEPTAFFINITY_PDB_DIR", default_pdb_dir)) {
  stopifnot(length(isoform) == 1L, grepl("^[A-Z0-9]+(-[0-9]+)?$", isoform))
  pdb <- file.path(pdb_dir, alphafold_pdb_filename(isoform))
  cif <- file.path(pdb_dir, "af3", paste0(isoform, ".cif"))
  if (!file_test("-f", cif)) return(pdb)
  if (!file_test("-f", pdb)) return(cif)
  if (is_af3_pdb(pdb, isoform)) {
    c(pdb, cif)
  } else {
    c(cif, pdb)
  }
}

structure_request <- function(url, referring_page = NULL, json = NULL, text_body = NULL) {
  request <- httr2::request(url) |>
    httr2::req_user_agent("PeptAffinity (structure lookup)") |>
    httr2::req_timeout(20) |>
    httr2::req_error(is_error = function(resp) FALSE)
  if (!is.null(referring_page)) request <- httr2::req_headers(request, Referer = referring_page)
  if (!is.null(json)) request <- httr2::req_body_json(request, json)
  if (!is.null(text_body)) request <- httr2::req_body_raw(request, text_body, type = "text/plain")
  httr2::req_perform_promise(request)
}

alphafold_db_urls <- function(accession, sequence = NULL) {
  promises::then(structure_request(paste0("https://alphafold.ebi.ac.uk/api/prediction/", accession)), function(resp) {
    if (httr2::resp_status(resp) == 404L) return(character())
    httr2::resp_check_status(resp)
    for (entry in httr2::resp_body_json(resp, simplifyVector = FALSE)) {
      if (!identical(entry$uniprotAccession, accession) || isTRUE(entry$isComplex) ||
          (!is.null(sequence) && !identical(entry$sequence, sequence)) ||
          !isTRUE(entry$sequenceStart == 1L) || !isTRUE(entry$sequenceEnd == nchar(entry$sequence))) next
      urls <- c(pdb = entry$pdbUrl, cif = entry$cifUrl)
      urls <- urls[grepl("^https://(www[.])?alphafold[.]ebi[.]ac[.]uk/files/", urls)]
      if (length(urls)) return(urls)
    }
    character()
  })
}

alphafold_db_response <- function(accession, sequence = NULL, models = alphafold_db_urls(accession, sequence)) {
  coordinates <- function(urls) {
    if (!length(urls)) return(shiny::httpResponse(404L, "text/plain", "No matching AlphaFold DB model"))
    promises::then(structure_request(urls[[1]]), function(resp) {
      if (httr2::resp_status(resp) == 404L) return(coordinates(urls[-1]))
      httr2::resp_check_status(resp)
      mime <- if (names(urls)[1] == "pdb") "chemical/x-pdb" else "chemical/x-mmcif"
      shiny::httpResponse(200L, mime, httr2::resp_body_raw(resp))
    })
  }
  lookup <- promises::then(models, coordinates)
  promises::catch(lookup, function(e) shiny::httpResponse(503L, "text/plain", "AlphaFold DB unavailable"))
}

pdb_molecule_groups <- c("Proteins" = "Proteins", "Nucleic acids" = "Nucleic acids",
                         "Glycans" = "Glycan components", "Other molecules" = "Other molecules")
pdb_molecule_limit <- 40L
# Common crystallization solvents. RCSB flags studied ligands and deposited links separately.
pdb_solvents <- c("GOL", "DMS", "MPD", "MOH", "EOH", "IPA", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "2PE")

pdb_matching_entries <- function(members, selected) {
  names(members)[vapply(members, function(keys) all(selected %in% keys), logical(1))]
}

pdb_option_response <- function(index, request) {
  query <- shiny::parseQueryString(request$QUERY_STRING)
  selected <- tryCatch(jsonlite::fromJSON(query$selected %||% "[]"), error = function(e) character())
  selected <- intersect(as.character(selected), index$choices$value)
  choices <- index$choices
  members <- index$members
  if (length(selected)) {
    members <- members[pdb_matching_entries(members, selected)]
    available <- setdiff(unique(unlist(members, use.names = FALSE)), selected)
    choices <- choices[choices$value %in% available, , drop = FALSE]
  }
  groups <- unname(pdb_molecule_groups[pdb_molecule_groups %in% choices$group])
  type <- query$type %||% ""
  browsing_type <- type %in% groups
  if (browsing_type) choices <- choices[choices$group == type, , drop = FALSE]
  term <- trimws(tolower(query$q %||% ""))
  group <- match(term, tolower(names(pdb_molecule_groups)))
  if (!is.na(group)) {
    choices <- choices[choices$group == pdb_molecule_groups[group], , drop = FALSE]
  } else if (nzchar(term)) {
    for (word in strsplit(term, "[[:space:]]+")[[1L]])
      choices <- choices[grepl(word, choices$search, fixed = TRUE), , drop = FALSE]
  } else if (!browsing_type && nrow(choices) > pdb_molecule_limit) {
    # Share the opening menu across types and sample their most frequent molecules.
    counts <- tabulate(match(unlist(members, use.names = FALSE), choices$value), nbins = nrow(choices))
    common <- order(-counts, method = "radix")
    within_group <- ave(seq_along(common), choices$group[common], FUN = seq_along)
    keep <- head(common[order(within_group, method = "radix")], pdb_molecule_limit)
    choices <- choices[sort(keep), , drop = FALSE]
  }
  choices <- head(choices[c("value", "label", "group", "detail")], pdb_molecule_limit)
  result <- list(groups = groups, options = choices)
  shiny::httpResponse(200L, "application/json", jsonlite::toJSON(result, dataframe = "rows"),
                      headers = list("Cache-Control" = "no-store"))
}

pdb_molecule_keys <- function(entry, target, choices, components, hidden_solvents) {
  keys <- character()
  add <- function(key, label, group, detail = "", aliases = "") {
    if (!length(label) || is.na(label) || !nzchar(label)) return()
    keys <<- c(keys, key)
    if (is.null(choices[[key]])) choices[[key]] <- list(value = key, label = label, group = group,
      detail = detail, search = tolower(paste(unique(c(label, detail, aliases, group,
        names(pdb_molecule_groups)[match(group, pdb_molecule_groups)])), collapse = " ")))
  }
  for (entity in entry$polymer_entities) {
    ids <- entity$rcsb_polymer_entity_container_identifiers
    same <- identical(ids$entity_id, target)
    if (same && length(unique(unlist(ids$auth_asym_ids))) <= 1L) next
    name <- entity$rcsb_polymer_entity$pdbx_description
    kind <- entity$entity_poly$rcsb_entity_polymer_type %||% ""
    group <- if (kind == "Protein") "Proteins" else if (grepl("DNA|RNA|nucleic", kind, ignore.case = TRUE)) "Nucleic acids" else "Other molecules"
    if (!length(entity$uniprots)) add(paste0("polymer:", toupper(name)), name, group)
    for (protein in entity$uniprots) {
      annotation <- protein$rcsb_uniprot_protein
      symbols <- unlist(lapply(annotation$gene, function(g) vapply(g$name, "[[", character(1), "value")), use.names = FALSE)
      label <- annotation$name$value %||% name
      if (same) label <- paste(label, "(another copy)")
      detail <- paste(c(head(symbols, 1L), protein$rcsb_id), collapse = " · ")
      add(paste0("protein:", protein$rcsb_id), label, group, detail, c(symbols, name))
    }
  }
  for (comp in components) {
    id <- comp$rcsb_id
    if (is.null(id) || id %in% c("HOH", "H2O", "DOD", "D3O", "WAT", hidden_solvents)) next
    sugar <- grepl("saccharide", comp$chem_comp$type %||% "", ignore.case = TRUE)
    label <- comp$drugbank$drugbank_info$name %||% comp$chem_comp$name
    if (sugar) {
      # Expand common SNFG symbols, retaining the CCD code for the exact sugar.
      symbols <- Filter(function(s) identical(s$type, "SNFG Carbohydrate Symbol"), comp$rcsb_chem_comp_synonyms)
      sugar_names <- c(Man = "Mannose", Glc = "Glucose", GlcNAc = "N-acetylglucosamine", Fuc = "Fucose",
                 Gal = "Galactose", GalNAc = "N-acetylgalactosamine", Xyl = "Xylose", Neu5Ac = "N-acetylneuraminic acid")
      if (length(symbols) && symbols[[1L]]$name %in% names(sugar_names)) label <- unname(sugar_names[symbols[[1L]]$name])
    }
    if (length(label) && grepl("^[A-Z ]{4,}$", label)) label <- tools::toTitleCase(tolower(label))
    aliases <- c(comp$chem_comp$name, vapply(comp$rcsb_chem_comp_synonyms, "[[", character(1), "name"))
    add(paste0("ccd:", id), label, if (sugar) "Glycan components" else "Other molecules", id, aliases)
  }
  unique(keys)
}

pdb_aligned_positions <- function(segments, isoform) {
  positions <- integer()
  for (s in segments) {
    pdb <- strsplit(s$pdb_sequence, "", fixed = TRUE)[[1L]]
    unp <- strsplit(s$unp_sequence, "", fixed = TRUE)[[1L]]
    if (length(pdb) != length(unp) || sum(pdb != "-") != s$pdb_end - s$pdb_start + 1L ||
        sum(unp != "-") != s$unp_end - s$unp_start + 1L) next
    take <- pdb != "-" & pdb == unp
    p <- (s$pdb_start - 1L + cumsum(pdb != "-"))[take]
    u <- (s$unp_start - 1L + cumsum(unp != "-"))[take]
    matches <- !is.na(isoform[u]) & isoform[u] == unp[take]
    positions[p[matches]] <- u[matches]
  }
  positions
}

pdb_preferred_chains <- function(accession) {
  lookup <- promises::then(structure_request(paste0("https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/", accession)), function(resp) {
    if (httr2::resp_status(resp) == 404L) return(list())
    httr2::resp_check_status(resp)
    rows <- httr2::resp_body_json(resp, simplifyVector = FALSE)[[accession]]
    ids <- toupper(vapply(rows, "[[", character(1), "pdb_id"))
    split(vapply(rows, "[[", character(1), "chain_id"), ids)
  })
  promises::catch(lookup, function(e) NULL)
}

pdb_best_chain <- function(candidates, entry, isoform, preferred) {
  observed <- list()
  for (m in entry$molecules) for (ch in m$chains) {
    if (ch$struct_asym_id %in% names(candidates)) observed[[ch$struct_asym_id]] <- ch$observed
  }
  best <- NULL
  for (asym in sort(names(candidates), method = "radix")) {
    chain <- candidates[[asym]]
    positions <- pdb_aligned_positions(chain$segments, isoform)
    mapped <- positions
    if (!is.null(entry)) {
      indices <- unlist(lapply(observed[[asym]], function(r) seq.int(r$start$residue_number, r$end$residue_number)),
                        use.names = FALSE)
      mapped <- positions[indices]
    }
    count <- length(unique(mapped[!is.na(mapped)]))
    chain$preferred <- chain$chain %in% preferred[[chain$pdb]]
    if (!count || (!is.null(best) && (best$preferred > chain$preferred ||
        (best$preferred == chain$preferred && best$coverage >= count)))) next
    chain$segments <- NULL
    chain$positions <- positions
    chain$coverage <- count
    chain$observed <- !is.null(entry)
    best <- chain
  }
  best
}

rank_pdb_entries <- function(candidates, sequence, accession) {
  if (!length(candidates)) return(list())
  ids <- names(candidates)
  isoform <- strsplit(sequence, "", fixed = TRUE)[[1L]]
  preferred <- pdb_preferred_chains(accession)
  query <- "query($ids:[String!]!){entries(entry_ids:$ids){
    rcsb_id rcsb_entry_info{resolution_combined} rcsb_accession_info{initial_release_date}
    polymer_entities{entity_poly{rcsb_entity_polymer_type} rcsb_polymer_entity{pdbx_description}
      rcsb_polymer_entity_container_identifiers{entity_id auth_asym_ids}
      uniprots{rcsb_id rcsb_uniprot_protein{name{value} gene{name{value}}}}}
    nonpolymer_entities{nonpolymer_comp{...Molecule} rcsb_nonpolymer_entity_annotation{type}
      nonpolymer_entity_instances{rcsb_nonpolymer_struct_conn{connect_type}}}
    branched_entities{chem_comp_monomers{...Molecule}}
  }}
  fragment Molecule on CoreChemComp{rcsb_id chem_comp{name type} rcsb_chem_comp_synonyms{name type} drugbank{drugbank_info{name}}}"
  batches <- unname(split(ids, (seq_along(ids) - 1L) %/% 100L))
  metadata_json <- function(response) {
    if (is.null(response)) return(list())
    tryCatch({
      httr2::resp_check_status(response)
      httr2::resp_check_content_type(response, valid_types = "application/json", valid_suffix = "json")
      # Decode once without storing a second reference to the parsed catalog on the response.
      jsonlite::fromJSON(httr2::resp_body_string(response, encoding = "UTF-8"), simplifyVector = FALSE)
    }, error = function(e) list())
  }
  select_chains <- function(batch, coverage, preferred) {
    chains <- lapply(batch, function(id) pdb_best_chain(candidates[[id]], coverage[[tolower(id)]], isoform, preferred))
    Filter(Negate(is.null), setNames(chains, batch))
  }
  fetch_batch <- function(batch) {
    body <- list(query = query, variables = list(ids = as.list(batch)))
    lookup <- structure_request("https://data.rcsb.org/graphql", json = body)
    coverage <- structure_request("https://www.ebi.ac.uk/pdbe/api/pdb/entry/polymer_coverage/",
                                  text_body = paste(tolower(batch), collapse = ","))
    responses <- promises::promise_all(entries = promises::catch(lookup, function(e) NULL),
      coverage = promises::catch(coverage, function(e) NULL), preferred = preferred)
    # Keep pending responses as bytes. Decode each pair when ready and retain only the ranking and filter data.
    promises::then(responses, function(data) {
      models <- select_chains(batch, metadata_json(data$coverage), data$preferred)
      summarize_batch(models, metadata_json(data$entries)$data$entries)
    })
  }
  summarize_batch <- function(models, entries) {
    ids <- names(models)
    choices <- new.env(parent = emptyenv())
    resolution <- setNames(rep(Inf, length(ids)), ids)
    released <- setNames(rep(NA_real_, length(ids)), ids)
    for (entry in entries) {
      id <- entry$rcsb_id
      if (is.null(id) || !id %in% ids) next
      values <- unlist(entry$rcsb_entry_info$resolution_combined, use.names = FALSE)
      values <- values[is.finite(values) & values > 0]
      if (length(values)) resolution[id] <- min(values)
      date <- entry$rcsb_accession_info$initial_release_date
      if (length(date)) released[id] <- as.numeric(as.Date(substr(date, 1L, 10L)))
      solvents <- hidden <- character()
      for (entity in entry$nonpolymer_entities) {
        comp <- entity$nonpolymer_comp$rcsb_id
        if (!length(comp) || !comp %in% pdb_solvents) next
        roles <- vapply(entity$rcsb_nonpolymer_entity_annotation, "[[", character(1), "type")
        if ("SUBJECT_OF_INVESTIGATION" %in% roles) next
        solvents <- c(solvents, comp)
        linked <- any(vapply(entity$nonpolymer_entity_instances, function(instance) {
          types <- vapply(instance$rcsb_nonpolymer_struct_conn, "[[", character(1), "connect_type")
          any(types %in% c("covalent bond", "metal coordination"))
        }, logical(1)))
        if (!linked) hidden <- c(hidden, comp)
      }
      models[[id]]$solvents <- solvents
      components <- c(lapply(entry$nonpolymer_entities, "[[", "nonpolymer_comp"),
                      unlist(lapply(entry$branched_entities, "[[", "chem_comp_monomers"), recursive = FALSE))
      sugars <- Filter(function(comp) grepl("saccharide", comp$chem_comp$type %||% "", ignore.case = TRUE), components)
      models[[id]]$sugars <- unique(vapply(sugars, "[[", character(1), "rcsb_id"))
      if (length(candidates) > 1L) models[[id]]$molecules <- pdb_molecule_keys(entry, models[[id]]$entity, choices, components, hidden)
    }
    list(models = models, resolution = resolution, released = released, choices = rbindlist(as.list(choices)))
  }

  requests <- lapply(batches, fetch_batch)
  promises::then(promises::promise_all(.list = requests), function(results) {
    models <- do.call(c, lapply(results, "[[", "models"))
    if (!length(models)) return(list())
    if (length(models) == 1L) {
      models[[1L]]$molecules <- NULL
      return(models)
    }
    ids <- names(models)
    resolution <- unlist(lapply(results, "[[", "resolution"), use.names = FALSE)
    released <- unlist(lapply(results, "[[", "released"), use.names = FALSE)
    observed <- vapply(models, "[[", logical(1), "observed")
    coverage <- vapply(models, "[[", integer(1), "coverage")
    preferred <- vapply(models, "[[", logical(1), "preferred")
    ranked <- models[order(!preferred, !observed, -coverage, resolution, -released, ids, na.last = TRUE, method = "radix")]
    options <- rbindlist(lapply(results, "[[", "choices"))
    if (nrow(options)) {
      # Keep the first label for a molecule even when later batches finish sooner.
      options <- unique(options, by = "value")
      options <- options[order(match(group, pdb_molecule_groups), tolower(label), value)]
      attr(ranked, "molecules") <- as.data.frame(options)
    }
    ranked
  })
}

experimental_pdb_entries <- function(accession) {
  url <- paste0("https://www.ebi.ac.uk/pdbe/graph-api/uniprot/", accession)
  lookup <- promises::then(structure_request(url), function(resp) {
    httr2::resp_check_status(resp)
    entries <- httr2::resp_body_json(resp, simplifyVector = FALSE)[[accession]]$mappings
    models <- list()
    for (entry in entries) {
      if (!grepl("^([0-9][[:alnum:]]{3}|pdb_[[:alnum:]]{8})$", entry$entry_id)) next
      id <- toupper(entry$entry_id)
      groups <- split(entry$segments, vapply(entry$segments, function(s) s$struct_asym_id, character(1)))
      for (segments in groups) {
        asym <- segments[[1L]]$struct_asym_id
        models[[id]][[asym]] <- list(pdb = id, entity = as.character(entry$entity_id), segments = segments,
                                     chain = segments[[1L]]$chain_id, asym = asym)
      }
    }
    models
  })
  promises::catch(lookup, function(e) list())
}

# Only the selected entry needs a residue listing. Translate its sequence indices
# to the deposited author chain, residue number and insertion code.
experimental_pdb_response <- function(model) {
  id <- tolower(model$pdb)
  url <- paste0("https://www.ebi.ac.uk/pdbe/api/pdb/entry/residue_listing/", id)
  missing <- function() shiny::httpResponse(404L, "text/plain", "No mapped experimental structure")
  lookup <- promises::then(structure_request(url), function(listing) {
    if (httr2::resp_status(listing) == 404L) return(missing())
    httr2::resp_check_status(listing)
    molecules <- httr2::resp_body_json(listing, simplifyVector = FALSE)[[id]]$molecules
    observed <- list()
    for (mol in molecules) for (ch in mol$chains) {
      if (!identical(ch$struct_asym_id, model$asym) || !identical(ch$chain_id, model$chain)) next
      for (r in ch$residues) {
        pos <- model$positions[r$residue_number]
        if (!length(pos) || is.na(pos) || !isTRUE(r$observed_ratio > 0) || is.null(r$author_residue_number)) next
        key <- paste0(r$author_residue_number, "^", r$author_insertion_code %||% "")
        observed[[key]] <- pos
      }
    }
    if (!length(observed)) return(missing())
    result <- list(pdb = model$pdb, chain = model$chain, positions = observed, preferred = model$preferred,
                   solvents = as.list(model$solvents %||% pdb_solvents), sugars = as.list(model$sugars))
    shiny::httpResponse(200L, "application/json", jsonlite::toJSON(result, auto_unbox = TRUE))
  })
  promises::catch(lookup, function(e) shiny::httpResponse(503L, "text/plain", "PDBe unavailable"))
}

experimental_chain_ids <- function(response) {
  if (response$status != 200L) return(response)
  model <- jsonlite::fromJSON(response$content, simplifyVector = FALSE)
  id <- tolower(model$pdb)
  url <- paste0("https://www.ebi.ac.uk/pdbe/api/mappings/isoforms/", id)
  lookup <- promises::then(structure_request(url), function(resp) {
    if (httr2::resp_status(resp) != 200L) return(response)
    entries <- httr2::resp_body_json(resp, simplifyVector = FALSE)[[id]]$UniProt
    ids <- list()
    for (accession in names(entries)) for (segment in entries[[accession]]$mappings) {
      chain <- segment$chain_id
      if (length(chain) && nzchar(chain)) ids[[chain]] <- union(ids[[chain]], accession)
    }
    model$chainAccessions <- lapply(ids, paste, collapse = ", ")
    shiny::httpResponse(200L, "application/json", jsonlite::toJSON(model, auto_unbox = TRUE))
  })
  promises::catch(lookup, function(e) response)
}

hpa_gene_records <- function(query) {
  url <- paste0("https://www.proteinatlas.org/api/search_download.php?search=",
                utils::URLencode(query, reserved = TRUE), "&format=json&columns=g,eg,gd,up&compress=no")
  promises::then(structure_request(url), function(resp) {
    httr2::resp_check_status(resp)
    httr2::resp_body_json(resp, simplifyVector = FALSE)
  })
}

hpa_target_matches <- function(protein, sequence) {
  id <- sub("[.][0-9]+$", "", protein)
  url <- paste0("https://rest.ensembl.org/sequence/id/", id, "?type=protein&content-type=application/json")
  lookup <- promises::then(structure_request(url), function(resp) {
    if (httr2::resp_status(resp) == 200L) {
      entry <- httr2::resp_body_json(resp)
      return(identical(paste0(entry$id, ".", entry$version), protein) && identical(entry$seq, sequence))
    }
    if (!httr2::resp_status(resp) %in% c(400L, 404L)) return(FALSE)
    # HPA also uses retired Ensembl translations, e.g. NUDT5.
    archive <- paste0("https://rest.ensembl.org/archive/id/", id, "?content-type=application/json")
    promises::then(structure_request(archive), function(resp) {
      if (httr2::resp_status(resp) != 200L) return(FALSE)
      entry <- httr2::resp_body_json(resp)
      identical(paste0(entry$id, ".", entry$version), protein) && identical(entry$peptide, sequence)
    })
  })
  promises::catch(lookup, function(e) FALSE)
}

hpa_models_for <- function(isoform, gene, sequence) {
  accession <- sub("-[0-9]+$", "", isoform)
  records <- promises::then(hpa_gene_records(accession), function(entries) {
    by_accession <- Filter(function(e) accession %in% unlist(e$Uniprot), entries)
    if (length(by_accession)) return(by_accession)
    promises::then(hpa_gene_records(gene), function(entries) Filter(function(e) identical(e$Gene, gene), entries))
  })
  lookup <- promises::then(records, function(matches) {
    if (!length(matches)) return(list())
    entry <- matches[[1L]]
    if (!grepl("^ENSG[0-9]+$", entry$Ensembl)) return(list())
    page <- paste0("https://www.proteinatlas.org/", entry$Ensembl, "-", utils::URLencode(entry$Gene), "/interaction")
    promises::then(structure_request(page), function(resp) {
      if (httr2::resp_status(resp) != 200L) return(list())
      html <- httr2::resp_body_string(resp)
      # HPA publishes the viewer's model records as JSON embedded in its interaction page.
      pattern <- "(?s)structureData\\s*=\\s*Object[.]assign\\(structureData,\\s*(\\{.*?\\})\\s*\\)\\s*;"
      blocks <- regmatches(html, gregexpr(pattern, html, perl = TRUE))[[1]]
      candidates <- list()
      for (block in blocks) {
        records <- jsonlite::fromJSON(sub(pattern, "\\1", block, perl = TRUE), simplifyVector = FALSE)
        for (model in names(records)) {
          r <- records[[model]]
          if (!grepl("^ensp[0-9]+[.][0-9]+(_ensp[0-9]+[.][0-9]+)+-v[0-9]+$", model) ||
              !startsWith(r$method %||% "", "AFv3.") || !identical(r$file, paste0("/interactionstructures/", model, ".cif.gz"))) next
          versions <- toupper(strsplit(sub("-v[0-9]+$", "", model), "_", fixed = TRUE)[[1]])
          for (chain in names(r$chains)) {
            target <- r$chains[[chain]]
            if (!identical(target$geneName, entry$Gene) || !isTRUE(as.integer(target$structureLength) == nchar(sequence))) next
            protein <- versions[sub("[.][0-9]+$", "", versions) == target$ENSP]
            partners <- r$chains[setdiff(names(r$chains), chain)]
            if (!length(protein) || !length(partners)) next
            partners <- lapply(partners, function(p) list(gene = p$geneName, id = p$ENSP))
            candidates[[length(candidates) + 1L]] <- list(model = model, chain = chain, protein = protein[[1]],
              partners = partners, partner = paste(vapply(partners, "[[", character(1), "gene"), collapse = " + "),
              iptm = as.numeric(r$iptm %||% 0), page = httr2::resp_url(resp),
              file = paste0("https://www.proteinatlas.org", r$file))
          }
        }
      }
      if (!length(candidates)) return(list())
      proteins <- vapply(candidates, "[[", character(1), "protein")
      unique_ids <- unique(proteins)
      checks <- setNames(lapply(unique_ids, hpa_target_matches, sequence = sequence), unique_ids)
      promises::then(promises::promise_all(.list = checks), function(valid) {
        found <- candidates[unlist(valid)[proteins]]
        model_ids <- vapply(found, "[[", character(1), "model")
        found <- setNames(found[!duplicated(model_ids)], unique(model_ids))
        found[order(-vapply(found, "[[", numeric(1), "iptm"), names(found))]
      })
    })
  })
  promises::catch(lookup, function(e) list())
}

hpa_model_response <- function(model) {
  lookup <- promises::then(structure_request(model$file, referring_page = model$page), function(resp) {
    if (httr2::resp_status(resp) == 404L) return(shiny::httpResponse(404L))
    httr2::resp_check_status(resp)
    bytes <- httr2::resp_body_raw(resp)
    gzip <- identical(head(bytes, 2L), as.raw(c(31, 139)))
    shiny::httpResponse(200L, "chemical/x-mmcif", bytes, headers = if (gzip) list("Content-Encoding" = "gzip") else list())
  })
  promises::catch(lookup, function(e) shiny::httpResponse(503L, "text/plain", "HPA structure unavailable"))
}

hpa_partner_names <- function(partners) {
  genes <- unique(vapply(partners, "[[", character(1), "gene"))
  lookups <- lapply(genes, function(gene) {
    request <- promises::then(hpa_gene_records(gene), function(rows) {
      exact <- Filter(function(row) identical(row$Gene, gene), rows)
      if (length(exact)) exact[[1L]][["Gene description"]] %||% gene else gene
    })
    promises::catch(request, function(e) gene)
  })
  promises::then(promises::promise_all(.list = setNames(lookups, genes)), function(names) {
    shiny::httpResponse(200L, "application/json", jsonlite::toJSON(names, auto_unbox = TRUE))
  })
}


uniprot_feature_groups <- list(
  "Modifications and bonds" = c("Modified residue", "Glycosylation", "Lipidation", "Disulfide bond", "Cross-link"),
  "Processing" = c("Signal", "Transit peptide", "Propeptide", "Chain", "Peptide", "Initiator methionine"),
  "Functional sites" = c("Active site", "Binding site", "Site", "DNA binding"),
  "Domains and regions" = c("Domain", "Region", "Repeat", "Motif", "Coiled coil", "Zinc finger", "Compositional bias"),
  "Membrane topology" = c("Transmembrane", "Topological domain", "Intramembrane"),
  "Secondary structure" = c("Helix", "Beta strand", "Turn"),
  "Sequence variants" = "Natural variant"
)
sequence_group_actions <- setNames(c("modifications", "processing", "functional_sites", "domains_regions",
  "membrane_topology", "secondary_structure", "sequence_variants"), names(uniprot_feature_groups))

exact_feature_bounds <- function(location, length_limit) {
  if (!identical(location$start$modifier, "EXACT") || !identical(location$end$modifier, "EXACT")) return(NULL)
  bounds <- as.integer(c(location$start$value, location$end$value))
  if (length(bounds) == 2L && !anyNA(bounds) && bounds[1] >= 1L && bounds[1] <= bounds[2] &&
      bounds[2] <= length_limit) bounds else NULL
}

uniprot_isoform_positions <- function(entry, accession, sequence) {
  canonical <- entry$sequence$value
  if (identical(canonical, sequence)) return(seq_len(nchar(sequence)))
  isoforms <- unlist(lapply(entry$comments, "[[", "isoforms"), recursive = FALSE)
  product <- Find(function(x) accession %in% x$isoformIds, isoforms)
  ids <- unlist(product$sequenceIds, use.names = FALSE)
  if (!length(ids)) return(NULL)
  pieces <- strsplit(canonical, "", fixed = TRUE)[[1L]]
  changed <- logical(length(pieces))
  for (id in ids) {
    edit <- Find(function(f) identical(f$featureId, id) && identical(f$type, "Alternative sequence"), entry$features)
    bounds <- exact_feature_bounds(edit$location, length(pieces))
    replacement <- unlist(edit$alternativeSequence$alternativeSequences, use.names = FALSE)
    if (is.null(bounds) || length(replacement) > 1L) return(NULL)
    span <- seq.int(bounds[1], bounds[2])
    if (any(changed[span])) return(NULL)
    changed[span] <- TRUE
    pieces[span] <- ""
    if (length(replacement)) pieces[bounds[1]] <- replacement
  }
  # The curated edits must reproduce the app's entire FASTA before transferring a single position.
  if (!identical(paste0(pieces, collapse = ""), sequence)) return(NULL)
  position <- cumsum(nchar(pieces))
  position[changed] <- NA_integer_
  position
}

uniprot_sequence_features <- function(accession, sequence) {
  base <- sub("-[0-9]+$", "", accession)
  fields <- paste0("accession,sequence,cc_alternative_products,ft_var_seq,ft_mod_res,ft_carbohyd,ft_lipid,ft_disulfid,ft_crosslnk,",
    "ft_init_met,ft_signal,ft_transit,ft_propep,ft_chain,ft_peptide,ft_act_site,ft_binding,ft_site,ft_dna_bind,",
    "ft_domain,ft_region,ft_repeat,ft_motif,ft_coiled,ft_zn_fing,ft_compbias,ft_transmem,ft_topo_dom,ft_intramem,ft_helix,ft_strand,ft_turn,ft_variant")
  url <- paste0("https://rest.uniprot.org/uniprotkb/", base, ".json?fields=", fields)
  promises::then(structure_request(url), function(response) {
    httr2::resp_check_status(response)
    entry <- httr2::resp_body_json(response, simplifyVector = FALSE)
    stopifnot(identical(entry$primaryAccession, base))
    position <- uniprot_isoform_positions(entry, accession, sequence)
    if (is.null(position)) return(list(note = paste("UniProt coordinates could not be verified for", accession)))
    types <- unlist(uniprot_feature_groups, use.names = FALSE)
    categories <- rep(names(uniprot_feature_groups), lengths(uniprot_feature_groups))
    rows <- lapply(entry$features, function(feature) {
      category <- match(feature$type, types)
      if (is.na(category)) return(NULL)
      location <- feature$location
      if (!is.null(location$sequence) && !location$sequence %in% c(base, accession)) return(NULL)
      native <- identical(location$sequence, accession) && !identical(accession, base)
      bounds <- exact_feature_bounds(location, if (native) nchar(sequence) else length(position))
      if (is.null(bounds)) return(NULL)
      bond <- feature$type %in% c("Disulfide bond", "Cross-link")
      endpoints <- if (native) bounds else position[bounds]
      if (anyNA(endpoints)) return(NULL)
      if (!native && !bond && (diff(bounds) != diff(endpoints) || anyNA(position[seq.int(bounds[1], bounds[2])]))) return(NULL)
      detail <- c(feature$description, feature$ligand$name)
      if (identical(feature$type, "Natural variant")) {
        alt <- feature$alternativeSequence
        if (length(alt$alternativeSequences)) detail <- c(paste0(alt$originalSequence, " → ", paste(alt$alternativeSequences, collapse = "/")), detail)
      }
      detail <- paste(unique(detail[nzchar(detail)]), collapse = " · ")
      extent <- paste(unique(endpoints), collapse = "–")
      text <- paste(c(feature$type, extent, detail[nzchar(detail)]), collapse = " · ")
      # A bond annotates its endpoints. Residues between them are not bond sites.
      data.frame(group = categories[category], description = feature$type, location_label = extent,
        feature_name = if (nzchar(detail)) detail else feature$type,
        start = if (bond) unique(endpoints) else endpoints[1],
        end = if (bond) unique(endpoints) else endpoints[2], detail = text)
    })
    features <- unique(data.table::rbindlist(rows))
    if (nrow(features)) features$feature_number <- match(features$detail, unique(features$detail))
    note <- if (!nrow(features)) paste("No UniProt features map to", accession) else if (!identical(entry$sequence$value, sequence))
      paste("Mapped to the shared sequence of", accession) else ""
    list(features = features, note = note)
  })
}

get_peptide_and_correlation_numeric <- function(fasta_list, peptide_seq_list, exclude = TRUE){
  peptide_indices <- list()
  for( i in 1:length(peptide_seq_list$peptides)){
    peptide_indices[[rownames(peptide_seq_list[i,])]] <- data.frame(regexpr(peptide_seq_list$peptides[i], fasta_list, fixed=TRUE),
                                                                    peptide_seq_list$peptides[i],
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


sequence_feature_catalog <- function(features, source, accession) {
  choices <- data.frame(value = character(), label = character(), detail = character(), group = character(), search = character())
  if (!nrow(features)) return(list(features = features, choices = choices))
  if (identical(source, "UniProt")) {
    number <- features$feature_number
    name <- features$feature_name
    secondary <- paste(features$description, features$location_label, sep = " · ")
  } else {
    ref <- features$scanprosite %||% rep("", nrow(features))
    key <- paste(features$description, ref, sep = "|")
    number <- match(key, unique(key))
    name <- as.character(features$description)
    extent <- ifelse(features$start == features$end, features$start, paste0(features$start, "–", features$end))
    secondary <- ifelse(nzchar(ref), paste(ref, extent, sep = " · "), as.character(extent))
  }
  features$choice <- paste(source, accession, number, sep = "/")
  rows <- split(seq_len(nrow(features)), factor(number, levels = unique(number)))
  choices <- do.call(rbind, lapply(unname(rows), function(i) {
    details <- unique(secondary[i])
    brief <- paste(head(details, 2L), collapse = ", ")
    if (length(details) > 2L) brief <- paste0(brief, " (+", length(details) - 2L, " more)")
    search <- paste(details, collapse = " ")
    data.frame(value = features$choice[i[1L]], label = name[i[1L]], detail = brief,
      group = if (identical(source, "UniProt")) unname(sequence_group_actions[features$group[i[1L]]]) else "",
      search = tolower(paste(name[i[1L]], search, gsub("–", "-", search, fixed = TRUE))))
  }))
  list(features = features, choices = choices)
}

sequence_feature_options <- function(index, request, selected) {
  query <- shiny::parseQueryString(request$QUERY_STRING)
  choices <- index$choices
  if (!identical(query$context, index$context)) return(shiny::httpResponse(409L, "text/plain", "Feature source changed"))
  group <- query$group %||% ""
  if (nzchar(group)) choices <- choices[choices$group == group, , drop = FALSE]
  if (identical(query$all, "group") && group %in% sequence_group_actions) {
    rows <- choices
  } else {
    choices <- choices[!choices$value %in% selected, , drop = FALSE]
    words <- strsplit(tolower(trimws(query$q %||% "")), "[[:space:]]+")[[1L]]
    for (word in words) choices <- choices[grepl(word, choices$search, fixed = TRUE), , drop = FALSE]
    rows <- head(choices, 40L)
  }
  rows <- rows[c("value", "label", "detail", "group")]
  shiny::httpResponse(200L, "application/json", jsonlite::toJSON(rows, dataframe = "rows"))
}

sequence_measurements <- function(working_dt, fasta_list) {
  peptides <- unique(data.frame(sequence = clean_peptide_sequence(working_dt$Peptide.sequence),
    label = working_dt$Peptide.label, correlation = working_dt$Correlation,
    samples = working_dt$N, stringsAsFactors = FALSE))
  # Keep the original sequence representatives first when packing overlapping measurements.
  peptides <- peptides[order(duplicated(peptides$sequence)), , drop = FALSE]
  sequences <- unique(peptides$sequence)
  starts <- vapply(sequences, function(s) as.integer(regexpr(s, fasta_list, fixed = TRUE)), integer(1))
  peptides$start <- unname(starts[peptides$sequence])
  peptides$end <- peptides$start + nchar(peptides$sequence) - 1L
  peptides[peptides$start > 0L & peptides$end <= nchar(fasta_list), , drop = FALSE]
}

interpro_plot <- function(ioi, interpro_ioi_sele = NULL, interpro_file, working_dt, fasta_file = NULL, abundance_file = NULL, abundance_column = "quant",
                          correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function), 
                          interpro_colors = c("#FF5376", "#72AFD9", "#E3D26F", "#A288E3", "#1B5299", "#68D8D6", "#B78DA3"), features = NULL, mapped = NULL) {
  
  interpro_ioi <- if (is.null(features)) readRDS(interpro_file) else features
  if (is.null(features) && !is.null(interpro_ioi_sele)) {
    interpro_ioi <- interpro_ioi[interpro_ioi$uniprot == interpro_ioi_sele & 
                                   !is.null(interpro_ioi$description) & 
                                   !is.na(interpro_ioi$description),]
  } else if (is.null(features)) {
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
  
  length_aa <- nchar(fasta_list)
  peptides <- mapped %||% sequence_measurements(working_dt, fasta_list)
  lanes <- list(rep.int(NA_integer_, length_aa))
  for (i in seq_len(nrow(peptides))) {
    span <- seq.int(peptides$start[i], peptides$end[i])
    lane <- 1L
    while (lane <= length(lanes) && any(!is.na(lanes[[lane]][span]))) lane <- lane + 1L
    if (lane > length(lanes)) lanes[[lane]] <- rep.int(NA_integer_, length_aa)
    lanes[[lane]][span] <- i
  }
  peptide_at <- do.call(cbind, lanes)
  cor_mat <- matrix(peptides$correlation[peptide_at], nrow = length_aa,
    dimnames = list(seq_len(length_aa), c("Olink target correlation", if (length(lanes) > 1L) paste("Correlation", seq_len(length(lanes)-1L)))))
  interpro_options <- unique(as.character(interpro_ioi$description))
  domain_matrix <- matrix(NA_character_, nrow = length_aa, ncol = length(interpro_options),
    dimnames = list(seq_len(length_aa), interpro_options))
  from_uniprot <- "group" %in% names(interpro_ioi)
  source_name <- if (from_uniprot) "UniProt" else if ("scanprosite" %in% names(interpro_ioi)) "Prosite" else "InterPro"
  residues <- strsplit(fasta_list, "", fixed = TRUE)[[1L]]
  residue_title <- paste0("<b>Residue · ", residues, seq_along(residues), "</b>")
  track_hover <- domain_matrix
  for (i in seq_len(nrow(interpro_ioi))) {
    start <- max(1L, interpro_ioi$start[i])
    end <- min(length_aa, interpro_ioi$end[i])
    if (is.na(start) || is.na(end) || end < start) next
    span <- seq.int(start, end)
    track <- as.character(interpro_ioi$description[i])
    domain_matrix[span, track] <- track
    short_name <- if (nchar(track) > 64L) paste0(substr(track, 1L, 61L), "…") else track
    detail <- if (from_uniprot) interpro_ioi$detail[i] else paste(c(short_name, interpro_ioi$scanprosite[i], paste(unique(c(start, end)), collapse = "–")), collapse = " · ")
    if (nchar(detail) > 96L) detail <- paste0(substr(detail, 1L, 93L), "…")
    detail <- htmltools::htmlEscape(detail)
    prior <- track_hover[span, track]
    track_hover[span, track] <- ifelse(is.na(prior) | prior == detail, detail, paste0(htmltools::htmlEscape(short_name), " · multiple annotations"))
  }
  count <- rowSums(!is.na(domain_matrix))
  feature_hover <- ifelse(count > 1L, "Multiple features", "No feature")
  for (track in interpro_options) {
    covered <- which(!is.na(track_hover[, track]))
    single <- covered[count[covered] == 1L]
    feature_hover[single] <- track_hover[single, track]
    track_hover[covered, track] <- paste0(residue_title[covered], "<br>", source_name, " · ", track_hover[covered, track])
  }
  peptide_text <- vapply(seq_len(nrow(peptides)), function(i) {
    paste0("<b>", htmltools::htmlEscape(peptides$label[i]), "</b> · ", peptides$sequence[i],
      "<br>Peptide coverage · ", peptides$start[i], "–", peptides$end[i], " of ", interpro_ioi_sele,
      "<br>MS–Olink correlation · ", sprintf("%.3f", peptides$correlation[i]), " · ", peptides$samples[i], " samples")
  }, character(1))
  hover_text <- matrix("", nrow = length_aa, ncol = length(lanes))
  for (j in seq_along(lanes)) {
    span <- which(!is.na(peptide_at[, j]))
    hover_text[span, j] <- paste0(residue_title[span],
      if (!from_uniprot || nrow(interpro_ioi)) paste0("<br>", source_name, " · ", feature_hover[span]),
      "<br>", peptide_text[peptide_at[span, j]])
  }
  correlation_palette <- colorRampPalette(correlation_palette)(100)
  if (nrow(interpro_ioi) > 0) {
    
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
  
  peptide_trace <- length(heatmap$x$data)
  heatmap$x$data[[peptide_trace]]$meta <- "ms_peptide"
  heatmap$x$data[[peptide_trace]]$hoverongaps <- FALSE
  heatmap$x$data[[peptide_trace]]$hovertemplate <- "%{text}<extra></extra>"
  if (nrow(interpro_ioi)) {
    heatmap$x$data[[1L]]$text <- t(track_hover)
    heatmap$x$data[[1L]]$hovertemplate <- "%{text}<extra></extra>"
    heatmap$x$data[[1L]]$hoverongaps <- FALSE
  }
  return(heatmap)
  
}


jenks_density_plot <- function(ioi, working_dt, fasta_file = NULL, mapped = NULL) {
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
  
  peptides <- mapped %||% sequence_measurements(working_dt, fasta_seq)
  if (!nrow(peptides)) return(NULL)
  widths <- peptides$end - peptides$start + 1L
  position_data <- data.frame(position = sequence(widths, from = peptides$start),
    jenks_class = rep(cor_intervals(peptides$correlation), widths))
  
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
sequence_crosshair <- function(plot) {
  axes <- grep("^[xy]axis[0-9]*$", names(plot$x$layout), value = TRUE)
  style <- list(showspikes = TRUE, spikemode = "across", spikesnap = "hovered data", spikedash = "dot",
                spikecolor = "rgba(90, 94, 100, 0.45)", spikethickness = 1L)
  do.call(plotly::layout, c(list(p = plot, hovermode = "closest"), setNames(rep(list(style), length(axes)), axes)))
}

build_sequence_widget <- function(widget) {
  widget <- plotly::plotly_build(widget)
  # The finished traces contain the colors, per-residue hover and export data.
  widget$x$attrs <- NULL
  widget
}

combined_interpro_density_plot <- function(ioi, interpro_file, interpro_ioi_sele = NULL,
                                           working_dt, fasta_file = NULL, 
                                           abundance_file = NULL, abundance_column = "quant",
                                           correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function), 
                                           interpro_colors = c("#FF5376", "#72AFD9", "#E3D26F", 
                                                               "#A288E3", "#1B5299", "#68D8D6", "#B78DA3"), features = NULL) {
  
  mapped <- sequence_measurements(working_dt, working_dt$fasta[1L])
  # Generate the Heatmaply Plot
  if(!is.null( interpro_ioi_sele)){heatmap_plot <- interpro_plot(
    ioi = ioi,
    interpro_file = interpro_file,
    interpro_ioi_sele = interpro_ioi_sele,
    working_dt = working_dt,
    abundance_file = abundance_file,
    abundance_column = abundance_column,
    correlation_palette = correlation_palette,
    interpro_colors = interpro_colors, features = features, mapped = mapped
  )
    }
  
  # Generate the Density Plot using ggplot2
  density_plot_gg <- jenks_density_plot(ioi = ioi, working_dt = working_dt, mapped = mapped)
  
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
    return(sequence_crosshair(heatmap_plot))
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
  
  sequence_crosshair(combined_plot)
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

surface_color_map <- function(residue_colors) {
  colors <- unique(residue_colors[!is.na(residue_colors)])
  if (!length(colors)) return(character())
  lab <- grDevices::convertColor(t(col2rgb(colors)), "sRGB", "Lab", scale.in = 255)
  lab[, 2:3] <- lab[, 2:3] * 1.15
  rgb_values <- grDevices::convertColor(lab, "Lab", "sRGB")
  setNames(rgb(rgb_values[, 1], rgb_values[, 2], rgb_values[, 3]), colors)
}

alphafold_plot <- function(ioi, genesymb, working_dt, model_files, database_url = NULL,
                           correlation_palette = sapply(seq(-1, 1, length.out = 100), correlation_palette_function),
                           source_mode = "auto", experimental = NULL, hpa = NULL) {
  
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
  surface_colors <- surface_color_map(residue_colors)

  p <- NGLVieweR(model_files[[1]]$url, format = model_files[[1]]$format) %>%
    addRepresentation("cartoon", param = list(
      name = "Correlation ribbon", sele = "protein", color = residue_color_scheme(residue_colors, "#E6E8EB"),
      radiusScale = 1.1, aspectRatio = 4, smoothSheet = TRUE, quality = "high"
    )) %>%
    addRepresentation("surface", param = list(
      name = "Protein surface", sele = "protein", surfaceType = "sas", probeRadius = 1.4,
      color = residue_color_scheme(unname(surface_colors[residue_colors]), "#D9DDE2"), opacity = 0.13,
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
  p$x$experimentalUrl <- experimental$url
  p$x$structureMessage <- experimental$message
  p$x$hpa <- hpa
  p$x$residueColors <- unname(residue_colors)
  p$x$surfaceColors <- as.list(surface_colors)
  p$x$sequence <- fasta_seq
  p$x$snapshot <- list(gene = genesymb, isoform = ioi, mode = source_mode, hpaModel = hpa$model, pdb = experimental$pdb,
                       chooseDetail = isTRUE(experimental$selectable) || isTRUE(hpa$selectable),
                       palette = unname(correlation_palette))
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


picker_placeholder <- span(class = "picker-placeholder", `aria-hidden` = "true")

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
    tags$link(rel = "stylesheet", href = "https://fonts.googleapis.com/css2?family=Chakra+Petch:ital,wght@0,300;0,400;0,500;0,600;0,700;1,300;1,400;1,500;1,600;1,700&family=Open+Sans:ital,wght@0,300..800;1,300..800&display=swap"),
    tags$link(rel = "icon", type = "image/png", href = "icon.png"),
    tags$script(src = "structure-view.js", defer = NA),
    tags$style(HTML(".structure-controls {position:relative; z-index:2; container-type:inline-size; display:flex; align-items:flex-start; flex-wrap:wrap; gap:.55rem 1rem; margin:.4rem 0 .6rem}
      .structure-toolbar, .structure-detail-fields, .structure-detail-placeholder {display:flex; flex-wrap:wrap; align-items:flex-start; gap:.55rem 1rem}
      .structure-toolbar {align-items:flex-end}
      .structure-controls .form-group, .structure-controls .shiny-input-container {margin:0; max-width:100%}
      .structure-controls .selectize-control {margin-bottom:0}
      .structure-controls > * {max-width:100%; min-width:0}
      .structure-controls button {white-space:nowrap}
      .structure-actions {display:flex; flex-wrap:wrap; align-items:center; gap:1rem; margin-bottom:.25rem}
      .structure-actions .pretty {margin:0}
      .structure-actions .shiny-input-container-inline {margin-right:0 !important}
      #structure-details[hidden], #structure-details[aria-busy='true'] #structure_detail_ui,
      #structure-details:not([aria-busy='true']) .structure-detail-placeholder {display:none}
      #structure-details, #sequence-annotations {--picker-field-height:2.375rem}
      .picker-placeholder {display:grid; align-content:start; gap:.5rem; max-width:100%}
      .picker-placeholder::before {content:''; width:8ch; height:1.5em; background:linear-gradient(#eeeef3,#eeeef3) left center / 100% .65em no-repeat}
      .picker-placeholder::after {content:''; height:var(--picker-field-height); border-radius:.375rem; background:#f3f3f6}
      .structure-detail-placeholder > span {width:19ch}
      #structure-details .selectize-input {min-height:var(--picker-field-height)}
      #structure-details[data-source='hpa'] .structure-detail-placeholder > span + span {display:none}
      #structure-details[data-source='experimental']:is([aria-busy='true'], :has(.pdb-molecule-field)) {width:min(100%, 30rem)}
      .structure-detail-fields:has(.pdb-molecule-field), :where(#structure-details[data-source='experimental']) .structure-detail-placeholder {
        display:grid; grid-template-columns:minmax(0, 1fr) 8rem; align-items:start}
      .structure-detail-fields:has(.pdb-molecule-field) > .shiny-input-container,
      #structure-details[data-source='experimental'] .structure-detail-placeholder > span {width:100% !important}
      .feature-picker {min-width:0; --molecule-motion:.22s; --molecule-accent:#4d53a0; --molecule-tint:#eeeffa}
      .picker-heading {display:flex; align-items:center; justify-content:space-between; min-height:1.5em; margin-bottom:.5rem}
      .picker-heading label {margin:0}
      .picker-clear {border:0; border-radius:.35rem; background:transparent; padding:0 .35rem; color:var(--molecule-accent); font-size:.85em}
      .picker-clear[hidden] {display:none}
      .feature-picker .selectize-control.multi .selectize-input {display:flex; flex-wrap:wrap; align-items:center; gap:.25rem; padding:.3rem .75rem;
        transition:border-color var(--molecule-motion) ease, box-shadow var(--molecule-motion) ease}
      .feature-picker .selectize-input > input {flex:1 1 7ch; min-width:7ch; max-width:100%}
      .feature-picker .selectize-control.multi.plugin-remove_button .selectize-input .item {
        position:relative; max-width:100%; margin:0; padding:.1rem 2.1rem .1rem .5rem !important; white-space:normal; overflow-wrap:anywhere;
        border:1px solid #d8daf0; border-radius:.45rem; background:var(--molecule-tint); color:#35395f; line-height:1.35}
      .feature-picker .selectize-control.plugin-remove_button .item .remove {position:absolute; inset:0 0 0 auto; width:1.8rem; height:100%;
        display:grid; place-items:center; padding:0; margin:0; border-left:1px solid #c9cce6; border-radius:0 .4rem .4rem 0; color:var(--molecule-accent)}
      .feature-picker .selectize-control.multi .selectize-input .item.active,
      .feature-picker .selectize-control .item .remove:hover {background:#dce0f6}
      .feature-picker .selectize-dropdown {margin-top:.2rem; overflow:hidden; border:1px solid #d5d8ed; border-radius:10px; box-shadow:0 6px 18px rgba(65,70,110,.14)}
      .feature-picker .selectize-dropdown-content {max-height:min(16rem, 38vh); overscroll-behavior:contain}
      .feature-picker .selectize-dropdown-content [data-selectable], .feature-picker .selectize-dropdown .optgroup-header {padding:.35rem .75rem}
      .feature-picker .selectize-dropdown .optgroup-header {color:#52556a; background:#f7f7fb; font-size:.8rem; font-weight:600}
      .picker-collapse {position:relative; display:block; width:100%; height:1.125rem; padding:0; border:0; border-bottom:1px solid #dedfed;
        background:#f5f5fa; color:#737896; cursor:pointer}
      .picker-collapse::before, .picker-collapse::after {content:''; position:absolute; left:50%; top:50%; width:.44rem; height:.44rem;
        border:solid currentColor; border-width:1.5px 0 0 1.5px; transform:translate(-50%,-50%) rotate(45deg)}
      .picker-collapse::after {margin-top:4px}
      @media (max-width:767px), (pointer:coarse) {
        .picker-collapse {height:2rem; background:#e9ebf7; border-bottom-color:#cfd3e8; color:var(--molecule-accent)}
        .picker-collapse::before, .picker-collapse::after {width:.56rem; height:.56rem; border-width:2px 0 0 2px}
        .picker-collapse::after {margin-top:5px}
      }
      .picker-groups {display:grid; grid-template-columns:repeat(2,minmax(0,1fr)); gap:.25rem; padding:.4rem; border-bottom:1px solid #e4e5ef}
      .picker-groups:empty, .picker-groups[hidden] {display:none}
      .picker-groups button {font:inherit; font-size:.85em; font-weight:600; text-align:left; white-space:normal; color:var(--molecule-accent); background:#f6f6fb; border:0; border-radius:.4rem; padding:.3rem .45rem}
      .picker-group-heading {grid-column:1 / -1; display:flex; align-items:center; justify-content:space-between; padding-inline-start:.45rem; color:#52556a; font-size:.85em}
      .picker-group-heading button {font-size:inherit; background:transparent}
      .picker-group-heading button:disabled {color:#696c78; opacity:.75}
      .picker-group-choice {display:grid; grid-template-columns:minmax(0,1fr) auto; min-width:0}
      .picker-group-choice > [data-group] {border-radius:.4rem 0 0 .4rem}
      .picker-group-choice .picker-group-toggle {display:grid; place-items:center; width:1.8rem; padding:0; border-inline-start:1px solid #dce0f1; border-radius:0 .4rem .4rem 0}
      .picker-group-toggle[aria-busy='true'] {opacity:.55}
      .picker-toggle-icon {display:grid; place-items:center}
      .picker-toggle-icon::before, .picker-toggle-icon::after {content:''; grid-area:1/1; width:.7rem; height:1.5px; border-radius:2px; background:currentColor}
      .picker-toggle-icon::after {transform:rotate(90deg)}
      .picker-group-toggle[aria-pressed='true'] .picker-toggle-icon::after {transform:rotate(180deg)}
      @media (prefers-reduced-motion:no-preference) {.picker-toggle-icon::after {transition:transform .18s ease}}
      @media (max-width:767px), (pointer:coarse) {.picker-group-choice .picker-group-toggle {width:2rem; min-height:2rem}}
      .feature-picker :is([data-selectable], .remove, .picker-clear) {transition:background-color var(--molecule-motion) ease, color var(--molecule-motion) ease}
      .feature-picker .selectize-dropdown [data-selectable].active, .picker-clear:is(:hover,:focus-visible) {background:var(--molecule-tint); color:#343b80}
      .feature-picker .picker-groups button[aria-pressed='true'] {background:#e2e5fa; color:#343974; box-shadow:inset 0 0 0 1px #8c93ce}
      .feature-picker .selectize-dropdown-content[aria-busy='true'] {opacity:.55; pointer-events:none}
      .feature-picker :is(button,a):focus-visible {outline:2px solid #667eea; outline-offset:-2px}
      .feature-picker .molecule-name {display:block}
      .feature-picker .molecule-detail {display:block; color:#55596b; font-size:.85em}
      .pdb-molecule-status:empty {display:none}
      @media (prefers-reduced-motion:no-preference) {
        .feature-picker .selectize-dropdown {animation:pdb-menu-open .16s ease-out}
        @keyframes pdb-menu-open {from {opacity:0; transform:translateY(-3px)} to {opacity:1; transform:translateY(0)}}
        .feature-picker .molecule-name {transition:transform var(--molecule-motion) ease}
        .feature-picker .active .molecule-name {transform:translateX(2px)}
      }
      @media (prefers-reduced-motion:reduce) {.feature-picker {--molecule-motion:0s}}
      @container (min-width:24rem) and (max-width:31rem) {
        .structure-toolbar {width:100%; flex-wrap:nowrap}
        .structure-toolbar > .shiny-input-container {flex:1; min-width:0}
        .structure-actions {flex:none}
      }
      @container (max-width:23.99rem) {
        .structure-detail-fields:has(.pdb-molecule-field), #structure-details[data-source='experimental'] .structure-detail-placeholder {grid-template-columns:minmax(0,1fr)}
      }
      @media (max-width:480px) {
        .structure-toolbar, .structure-toolbar > .shiny-input-container, #structure-details,
        .structure-detail-fields .shiny-input-container, .pdb-molecule-field, .structure-detail-placeholder > span {width:100% !important}
      }
      .structure-source-tooltip .tooltip-inner {max-width:min(23rem, calc(100vw - 1.5rem)); padding:.65rem .85rem; text-align:left}
      .structure-source-tooltip p {margin:0 0 .45rem}
      .structure-source-tooltip p:last-child {margin-bottom:0}
      .structure-source-tooltip .prediction-options {list-style:none; margin:.15rem 0 .45rem; padding-inline-start:.75rem}
      .structure-source-tooltip .prediction-options li + li {margin-top:.35rem}
      .structure-source-tooltip .source-monomer {color:#a9a6e3}
      .structure-source-tooltip .source-experimental {color:#feca57}
      .structure-source-tooltip .source-complex {color:#a6e3ba}
      .structure-figure {margin:0}
      #alphafold_warn:has(.alert) {position:absolute; inset:0; z-index:2; display:grid; place-items:center; padding:1rem; background:white}
      #structure-card:has(#alphafold_warn .alert) #structure-key {visibility:hidden}
      #structure-key {margin:.25rem auto 0; text-align:center; color:#303841; font-size:.94em}
      #structure-key[aria-hidden='true'] {visibility:hidden}
      #structure-key [hidden] {display:none}
      #structure-key .structure-scale {width:min(22rem, 100%); margin:.35rem auto 0; padding:0 1rem}
      .structure-scale-bar {height:.8rem}
      .structure-scale-ticks {display:flex; justify-content:space-between; line-height:1.65; color:#4F0433; font-variant-numeric:tabular-nums}
      .structure-scale-ticks span {display:flex; justify-content:center; width:0; white-space:nowrap}
      #structure-key ul {display:flex; flex-wrap:wrap; justify-content:center; gap:.25rem 1.15rem; margin:.3rem 0 0; padding:0; list-style:none}
      #structure-key li {display:flex; align-items:baseline; gap:.4rem; max-width:100%; text-align:left}
      .structure-swatch {display:inline-block; flex:0 0 1.2rem; align-self:flex-start; height:.32rem; margin-top:.55em; border-radius:.16rem}
      .structure-swatch.unmapped {background:#e6e8eb; border:1px solid #a8aeb6}
      .structure-swatch.partner {height:.65rem; margin-top:.35em; border-radius:50%; background:white; border:1px solid #a8aeb6}
      .structure-swatch.ligand {position:relative; height:3px; background:white; border:1px solid #a8aeb6}
      .structure-swatch.ligand::before, .structure-swatch.ligand::after {content:''; position:absolute; top:-3px; width:6px; height:6px; background:white; border:1px solid #a8aeb6; border-radius:50%}
      .structure-swatch.ligand::after {right:0}
      button#alphafold_info {padding:0; border:0}
      #structure-model-credit {position:relative; z-index:1; min-height:1.4em; margin-top:.3rem; font-size:.88em; color:#545760}
      .structure-credit-group {position:relative; display:inline-block; max-width:min(100%, 80ch); vertical-align:top}
      .structure-credit-row {display:flex; align-items:baseline; min-width:0; gap:.5rem}
      .structure-credit-row a {min-width:0; overflow:hidden; text-overflow:ellipsis; white-space:nowrap}
      .structure-credit-more {flex:none; font:inherit; border:0; padding:0; color:inherit; background:transparent; text-decoration:underline; cursor:pointer}
      .structure-chain-details {position:absolute; inset:100% 0 auto; z-index:1; max-height:min(18rem, 45vh); overflow:auto; overscroll-behavior:contain; padding:.65rem .85rem; background:white; border:1px solid #d9ddec; border-radius:.5rem; box-shadow:0 .25rem .75rem #24275326; overflow-wrap:anywhere}
      .structure-chain-details ul {margin:.3rem 0 0; padding-inline-start:1.15rem}
      .structure-chain-details li + li {margin-top:.2rem}
      .structure-viewport {position:relative; isolation:isolate; min-height:600px}
      #ngl-container {position:relative; z-index:0}
      #structure-model-status {position:absolute; inset:0; z-index:1; display:none; place-content:center; justify-items:center; gap:.7rem; padding:1rem; background:white; text-align:center}
      #structure-card.model-loading #structure-model-status, #structure-card.model-unavailable #structure-model-status {display:grid}
      #ngl-loading {display:none}
      #structure-card.model-loading #ngl-loading {display:block; width:1.5rem; height:1.5rem; border:2px solid #dde1e4; border-top-color:#55626e; border-radius:50%; animation:structure-spin .8s linear infinite}
      @keyframes structure-spin {to {transform:rotate(360deg)}}
      @media (prefers-reduced-motion:reduce) {#structure-card.model-loading #ngl-loading {animation:none}}")),
    tags$script(HTML("
      $(function(){ $('[data-toggle=\"tooltip\"]').tooltip(); });
      $(document).on('click', '#alphafold_info', function () { this.focus(); });
      $(function() {
        const panel = document.getElementById('sequence-annotations');
        const picker = document.getElementById('sequence_picker_ui');
        function updateLoading() {
          const source = document.querySelector('#domain_source input:checked')?.value;
          const isoform = document.getElementById('selected_isoforms')?.value;
          const ready = picker.firstElementChild?.dataset;
          const busy = !!isoform && (ready?.sequenceSource !== source || ready?.sequenceIsoform !== isoform);
          panel.setAttribute('aria-busy', String(busy));
          if (busy) document.getElementById('sequence-loading-note').textContent = 'Loading ' + source + ' annotations…';
        }
        new MutationObserver(updateLoading).observe(picker, {childList:true});
        $(document).on('change', '#domain_source input, #selected_isoforms', updateLoading);
        $(document).on('shiny:inputchanged', function(event) {
          if (['domain_source', 'selected_isoforms'].includes(event.name)) updateLoading();
        });
        updateLoading();
      });
      $(document).on('picker:collapse', '#sequence_features', function() {
        Shiny.setInputValue('sequence_filter_action', 'feature_collapse', {priority:'event'});
      });
      $(document).on('change', '#sequence_features', function() {
        const control = this.selectize;
        document.getElementById('sequence-features-clear').hidden = !control?.items.length;
        if (control?.isFocused && !control.applyingFeatureGroup) Shiny.setInputValue('sequence_filter_action', 'feature_selection', {priority:'event'});
      });
      $(document).on('click', '#sequence-features-clear', function() {
        document.getElementById('sequence_features').selectize.clear();
        Shiny.setInputValue('sequence_filter_action', 'feature_clear', {priority:'event'});
      });
      $(document).on('keydown', function (event) {
        if (event.key === 'Escape') $('#alphafold_info[aria-describedby]').tooltip('hide');
      });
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
        background: linear-gradient(135deg, #a9a6e3 0%, #a6e3ba var(--mint-stop, 100%));
        border: none;
        color: #333;
        border-radius: 10px;
        padding: 10px 20px;
        font-weight: 600;
        animation: pulse 2s;
      }
      #clear_filters { --mint-stop: 45%; }
      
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
        display:grid; justify-items:start; align-items:start; row-gap:.65rem; margin-bottom:1rem;
      }
      .sequence-source-row {display:flex; align-items:flex-end; gap:.8rem; max-width:100%}
      .sequence-source-row > .info-icon {margin:0 0 .4rem}
      .domain-toggle .shiny-input-container, .domain-toggle .selectize-control {margin-bottom:0; max-width:100%}
      
      .domain-toggle .btn-group {
        display: flex;
        gap: 0;
        border-radius: 25px;
        overflow: hidden;
        box-shadow: 0 2px 10px rgba(0,0,0,0.1);
      }
      #sequence-annotations {position:relative; width:min(100%, 26rem); min-width:0}
      #sequence-annotations[aria-busy='true'] #sequence_picker_ui {position:absolute; inset:0; visibility:hidden; pointer-events:none}
      #sequence-annotations:not([aria-busy='true']) .sequence-placeholders {display:none}
      .sequence-placeholders small, .sequence-source-note {display:block; margin-top:.2rem}
      .sequence-placeholders small, .picker-no-options {color:#626679}
      .picker-no-options {padding:.4rem .75rem}
      .picker-no-options:empty {display:none}
      .sequence-feature-field {width:min(100%, 26rem); min-width:0}
      .sequence-feature-field .selectize-input {min-height:var(--picker-field-height); max-height:min(9rem, 27vh); overflow-y:auto; overscroll-behavior:contain; align-content:start}
      .sequence-feature-field .selectize-control .item {overflow:hidden; text-overflow:ellipsis}
      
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
                         
                         actionButton(
                           inputId = "clear_filters",
                           label = "Clear all",
                           icon = icon("times"),
                           class = "btn-primary"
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
                       
                       
                       
                       sliderInput(
                         "n_samples_detected", "Samples with peptide",
                         min = 16, max = 88, value = c(16, 88), step = 1
                       ),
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
                                  p("Predicted and experimental protein structures colored by median MS–Olink correlation")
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
                              div(class = "sequence-source-row", radioGroupButtons(
                                inputId = "domain_source",
                                label = "Feature Source:",
                                choices = c("UniProt", "InterPro", "Prosite"),
                                selected = "UniProt",
                                justified = TRUE,
                                size = "sm"
                              ),
                              icon("info-circle", class = "info-icon", id = "detailed_info",
                                   title = "The crosshair marks one residue and one row. Hover over a peptide for its coverage, MS–Olink correlation and sample count. In Features, choose a UniProt group to browse or type a name or range. Use + to add the entire group and − to remove its features.",
                                   `data-toggle` = "tooltip")),
                              div(id = "sequence-annotations", `aria-busy` = "true",
                                div(class = "sequence-placeholders",
                                  picker_placeholder,
                                  tags$small(id = "sequence-loading-note", role = "status", "Loading UniProt annotations…")),
                                uiOutput("sequence_picker_ui"))
                          ),
                          
                          uiOutput("detailed_warn"),
                          
                          div(
                              withSpinner(plotlyOutput("detailed_plot", height = "800px"), type = 4, color = "#667eea")
                          )
                      )
             ),
            
             tabPanel("Structure",
                      div(id = "structure-card", class = "content-card model-loading",
                        fluidRow(
                        column(12,
                               tags$div(
                                 id = "mobile-structure-warning",
                                 class = "btn-warning d-block d-md-none", # Bootstrap classes: show on small, hide on medium+
                                 style = "margin-bottom: 15px;",
                                 icon("expand"),
                                 "3D visualization works best on larger screens."
                               ),

                               span("Protein structure", class = "plot-title"),
                               tags$button(type = "button", class = "info-icon", id = "alphafold_info",
                                 `aria-label` = "About structure sources and residue colors",
                                 `data-toggle` = "tooltip", `data-bs-html` = "true", `data-bs-placement` = "bottom",
                                 `data-bs-custom-class` = "structure-source-tooltip",
                                 title = as.character(tagList(
                                   p("Ribbon colors show the median MS–Olink correlation of peptides covering each residue. Hover over the ribbon to see the value."),
                                   tags$strong("Predictions"),
                                   tags$ul(class = "prediction-options",
                                     tags$li(tags$strong(class = "source-monomer", "Monomer models"), br(),
                                       tags$strong("Automatic"), " uses ", tags$strong("AlphaFold3"), " when available and falls back to ",
                                       tags$strong("AlphaFold2 (EBI)"), "."),
                                     tags$li(tags$strong(class = "source-complex", "Predicted complex (HPA)"), br(),
                                       "The Human Protein Atlas uses AlphaFold3 to predict the structure of the selected protein in complex with its interaction partner.")
                                   ),
                                   p(tags$strong(class = "source-experimental", "Experimental PDB"), br(),
                                     "Structures assigned to your isoform appear first. Other entries can show correlations where their sequence matches yours. Within each group, entries with more mapped residues rank higher. Higher resolution and newer release dates break ties."),
                                   p("In ", tags$strong("Also present"), ", search by name or ID for another molecule, such as a partner protein or the sugar mannose. The ", tags$strong("PDB ID"), " list keeps only entries containing every molecule you select. Choose ", tags$strong("Show all"), " to browse all molecule types again.")
                                 )), icon("info-circle")
                               )
                        )
                      ),
                      fluidRow(
                        column(12,
                             div(class = "structure-controls",
                               div(class = "structure-toolbar",
                                 selectInput("structure_source", "Structure source", choices = c("Automatic" = "auto"),
                                             selected = "auto", width = "30ch"),
                                 div(class = "structure-actions",
                                   prettySwitch(inputId = "spin_switch", label = "Spin", value = FALSE,
                                                slim = FALSE, inline = TRUE),
                                   tags$button(id = "structure_snapshot", type = "button", disabled = NA,
                                               class = "btn btn-default btn-sm", icon("camera"), "Download PNG"))),
                               div(id = "structure-details", hidden = NA,
                                 div(class = "structure-detail-placeholder", picker_placeholder, picker_placeholder),
                                 uiOutput("structure_detail_ui"))),
                               tags$figure(class = "structure-figure",
                               div(class = "structure-viewport",
                                 uiOutput("alphafold_warn"),
                                 div(id = "structure-model-status", role = "status", `aria-live` = "polite",
                                   span(id = "ngl-loading", `aria-hidden` = "true"),
                                   span(id = "structure-status-text", "Loading structure…")),
                                 div(id = "ngl-container", `aria-busy` = "true",
                                   NGLVieweROutput("NGL_plot", width = "100%", height = "600px"))),
                                 tags$figcaption(id = "structure-key", `aria-hidden` = "true",
                                   tags$strong(id = "structure-key-target"),
                                   div(id = "color_scale", class = "structure-scale", role = "img",
                                     `aria-label` = "Correlation from -1 (blue) through 0 (pale yellow) to +1 (red).",
                                     div(class = "structure-scale-bar",
                                       style = paste0("background-image:linear-gradient(to right,", paste(correlation_palette, collapse = ","), ")")),
                                     div(class = "structure-scale-ticks", lapply(seq(-1, 1, by = 0.5), function(value) span(as.character(value))))),
                                   tags$ul(
                                     tags$li(span(class = "structure-swatch unmapped", `aria-hidden` = "true"),
                                       span("Gray ribbon segments have no mapped value.")),
                                     tags$li(id = "structure-key-partners", hidden = NA,
                                       span(class = "structure-swatch partner", `aria-hidden` = "true"), span(id = "structure-key-partner-text")),
                                     tags$li(id = "structure-key-ligands", hidden = NA,
                                       span(class = "structure-swatch ligand", `aria-hidden` = "true"),
                                       span(id = "structure-key-ligand-text", "White sticks show glycans and ligands. Spheres show ions."))
                                   ),
                                   div(id = "structure-model-credit", role = "status")
                                 )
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

  observeEvent(input$sequence_peptide_hover, {
    req(isTRUE(input$sequence_peptide_hover), identical(input$main_tabs, "Sequence"))
    later::later(function() ga_send("1.1", "sequence_peptide_hover", list(count = 1L)))
  }, once = TRUE, ignoreInit = TRUE)
  observeEvent(input$sequence_filter_action, {
    action <- input$sequence_filter_action
    allowed <- c("all_features", unname(sequence_group_actions), "feature_selection", "feature_clear", "feature_collapse",
                 "feature_group_add", "feature_group_remove")
    if (is.character(action) && length(action) == 1L && action %in% allowed) {
      later::later(function() ga_send("1.1", "sequence_plot_interaction", list(action = action)))
    }
  }, ignoreInit = TRUE)
  # GA4 requires a client_id. A single app-wide value makes this a server count.
  track_input("alphafold_png_saved", input, cid = "1.1", send_value = FALSE,
              event_name = "download_alphafold_plot")
  observeEvent(input$structure_plot_action, {
    e <- input$structure_plot_action
    controls <- list(source = "select", spin = c("on", "off"),
      pdb_entry = "select", hpa_partner = "select", also_present = c("add", "remove", "clear", "collapse"),
      browse_type = c("proteins", "nucleic_acids", "glycans", "other_molecules", "show_all"), chain_list = c("open", "close"))
    sources <- c(auto = "automatic", local = "alphafold3", afdb = "alphafold2_ebi",
                 experimental = "experimental_pdb", hpa = "hpa_complex")
    if (!is.list(e) || !all(vapply(e[c("control", "action", "source")], function(x) is.character(x) && length(x) == 1L,
                                   logical(1)))) return()
    if (!e$control %in% names(controls) || !e$source %in% names(sources) || !e$action %in% controls[[e$control]]) return()
    params <- list(control = e$control, action = e$action, structure_source = unname(sources[e$source]))
    later::later(function() ga_send("1.1", "structure_plot_interaction", params))
  }, ignoreInit = TRUE)
  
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
  gene_isoforms <- reactive({
    gene <- req(input$selected_result)
    ids <- plasma_dt[.(gene), unique(UniProt.MS), nomatch = 0L]
    unique(unlist(strsplit(ids, ";", fixed = TRUE), use.names = FALSE))
  })
  output$isoform_count_ui <- renderUI({
    num_iso <- length(gene_isoforms())
    if (!num_iso) return(NULL)
    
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
    isoforms <- gene_isoforms()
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
  
  
  
  # Keep only public metadata for recently visited isoforms in this session.
  structure_catalog <- new.env(parent = emptyenv())
  # NGLVieweR needs a file URL to initialize even when Automatic will use EBI.
  structure_files <- reactive({
    id <- req(input$selected_isoforms)
    # Use the same accession/FASTA pairs as the peptide plots, before sample filtering.
    sequence <- req(isoform_sequence(req(input$selected_result), id))
    paths <- get_alphafold_file(id)
    local <- lapply(paths, function(path) {
      format <- tools::file_ext(path)
      mime <- if (format == "cif") "chemical/x-mmcif" else "chemical/x-pdb"
      url <- session$registerDataObj(basename(path), path, function(path, request) {
        if (!file_test("-f", path)) return(shiny::httpResponse(404L, "text/plain", "Model unavailable"))
        shiny::httpResponse(200L, mime, readBin(path, "raw", n = file.size(path)))
      })
      present <- file_test("-f", path) && file.access(path, 4L) == 0L && file.size(path) > 0
      list(url = as.character(url), format = format, available = present,
           af3 = present && (format == "cif" || is_af3_pdb(path, id)))
    })
    # Share the in-flight metadata with the menu and the viewer. Coordinates are
    # requested only for the chosen source.
    catalog <- structure_catalog[[id]]
    if (is.null(catalog) || difftime(Sys.time(), catalog$checked, units = "mins") >= 5) {
      catalog <- list(checked = Sys.time(), models = alphafold_db_urls(id, sequence), entries = experimental_pdb_entries(id),
                      interactions = hpa_models_for(id, input$selected_result, sequence))
      structure_catalog[[id]] <- catalog
    }
    database <- session$registerDataObj(paste0("alphafolddb-", id), id,
      function(id, request) alphafold_db_response(id, sequence, catalog$models))
    availability <- promises::promise_all(
      afdb = promises::then(catalog$models, function(urls) length(urls) > 0L, onRejected = function(e) FALSE),
      experimental = catalog$entries,
      hpa = catalog$interactions
    )
    list(local = local, database = as.character(database), availability = availability)
  })

  source_menu <- reactiveVal(NULL)
  menu_request <- 0L
  observeEvent(list(input$main_tabs, input$selected_isoforms), {
    req(identical(input$main_tabs, "Structure"))
    id <- req(input$selected_isoforms)
    menu_request <<- menu_request + 1L
    request <- menu_request
    menu <- source_menu()
    if (identical(menu$isoform, id)) {
      session$sendCustomMessage("structureSources", menu[c("isoform", "choices", "details")])
      return()
    }
    session$sendCustomMessage("structureSources", list(isoform = id))
    files <- structure_files()
    local <- any(vapply(files$local, function(file) file$af3, logical(1)))
    promises::then(files$availability, function(remote) {
      if (session$isClosed() || request != menu_request || !identical(isolate(input$selected_isoforms), id)) return()
      choices <- c(auto = "Automatic", local = "AlphaFold3", afdb = "AlphaFold2 (EBI)",
                   experimental = "Experimental PDB", hpa = "Predicted complex (HPA)")
      menu <- list(isoform = id, choices = as.list(choices[c(TRUE, local, remote$afdb, length(remote$experimental) > 0L, length(remote$hpa) > 0L)]),
                   details = list(experimental = length(remote$experimental) > 1L, hpa = length(remote$hpa) > 1L),
                   experimental = remote$experimental, hpa = remote$hpa)
      source_menu(menu)
      session$sendCustomMessage("structureSources", menu[c("isoform", "choices", "details")])
    })
    invisible(NULL)
  })
  ranked_pdb <- reactiveVal(NULL)
  observe({
    req(identical(input$main_tabs, "Structure"), identical(input$structure_source, "experimental"))
    id <- req(input$selected_isoforms)
    menu <- source_menu()
    req(identical(menu$isoform, id), length(menu$experimental) > 0L)
    catalog <- structure_catalog[[id]]
    if (is.null(catalog$ranked)) {
      catalog$ranked <- rank_pdb_entries(menu$experimental, isoform_sequence(req(input$selected_result), id), id)
      structure_catalog[[id]] <- catalog
    }
    promises::then(catalog$ranked, function(models) {
      if (session$isClosed() || !identical(isolate(input$selected_isoforms), id) ||
          !identical(structure_catalog[[id]]$ranked, catalog$ranked)) return()
      ranked_pdb(list(isoform = id, models = models))
      if (!length(models)) {
        menu$choices$experimental <- NULL
        menu$experimental <- NULL
        menu$details$experimental <- FALSE
        source_menu(menu)
        session$sendCustomMessage("structureSources", menu[c("isoform", "choices", "details")])
      }
    })
    # Finish this observer so the session can handle another selection during the lookup.
    invisible(NULL)
  })
  structure_entries <- reactive({
    mode <- input$structure_source
    if (!isTRUE(mode %in% c("hpa", "experimental"))) return(NULL)
    menu <- source_menu()
    if (!identical(menu$isoform, input$selected_isoforms)) return(NULL)
    if (identical(mode, "hpa")) return(menu$hpa)
    result <- ranked_pdb()
    if (!identical(result$isoform, menu$isoform)) return(NULL)
    result$models
  })
  last_pdb_isoform <- NULL
  output$structure_detail_ui <- renderUI({
    mode <- input$structure_source
    if (!isTRUE(mode %in% c("hpa", "experimental"))) return(NULL)
    models <- structure_entries()
    req(!is.null(models), cancelOutput = TRUE)
    id <- input$selected_isoforms
    fields <- div(class = "structure-detail-fields", `data-structure-source` = mode, `data-structure-isoform` = id)
    if (length(models) < 2L) return(fields)
    if (identical(mode, "experimental")) {
      previous <- if (identical(last_pdb_isoform, id)) isolate(input$experimental_pdb)
      last_pdb_isoform <<- id
      selected <- if (length(previous) && previous %in% names(models)) previous else names(models)[1L]
      pdb <- selectInput("experimental_pdb", "PDB ID", choices = names(models), selected = selected, width = "16ch")
      choices <- attr(models, "molecules", exact = TRUE)
      if (is.null(choices) || !nrow(choices)) return(tagAppendChild(fields, pdb))
      index <- list(choices = choices, members = lapply(models, "[[", "molecules"))
      options_url <- session$registerDataObj("pdb-molecule-options", index, pdb_option_response)
      filter <- div(class = "pdb-molecule-field feature-picker", `data-options-url` = as.character(options_url),
        div(class = "pdb-molecule-heading picker-heading",
          tags$label(`for` = "pdb_molecules-selectized", "Also present"),
          tags$button(id = "pdb-molecules-clear", class = "picker-clear", type = "button", hidden = NA,
                      `aria-label` = "Clear all selected molecules", "Clear all")),
        selectizeInput("pdb_molecules", NULL, choices = NULL, multiple = TRUE, width = "100%",
          options = list(placeholder = "Type a protein or molecule…", plugins = list("remove_button", "picker_collapse"),
            maxOptions = pdb_molecule_limit, loadThrottle = 120, searchField = list("search"),
            onFocus = I("function() {this.onSearchChange(this.getTextboxValue());}"),
            load = I("function(q, done) {PeptAffinityStructure.loadMolecules(this, q, done);}"),
            onDropdownOpen = I("function() {if (!this.hasOptions) this.close();}"),
            optgroupField = "group", lockOptgroupOrder = TRUE,
            optgroups = unname(Map(function(g, browse) list(value = g, label = g, browse = browse),
                                   pdb_molecule_groups, names(pdb_molecule_groups))),
            render = I("{
              option: function(o, escape) {return '<div><span class=\"molecule-name\">'+escape(o.label)+'</span><small class=\"molecule-detail\">'+escape(o.detail)+'</small></div>';},
              item: function(o, escape) {return '<div class=\"item\" title=\"'+escape(o.detail)+'\">'+escape(o.label)+'</div>';}
            }"))),
        tags$small(class = "pdb-molecule-status", role = "status"))
      return(tagAppendChildren(fields, filter, pdb))
    }
    choices <- setNames(names(models), make.unique(vapply(models, "[[", character(1), "partner"), sep = " · "))
    tagAppendChild(fields, selectInput("hpa_partner", "Interaction partner", choices = choices,
                   selected = names(models)[1L], width = "19ch"))
  })
  outputOptions(output, "structure_detail_ui", suspendWhenHidden = FALSE)
  observeEvent(input$pdb_molecules, {
    req(identical(input$structure_source, "experimental"))
    models <- req(structure_entries())
    choices <- attr(models, "molecules", exact = TRUE)
    if (is.null(choices)) return()
    selected <- intersect(input$pdb_molecules, choices$value)
    ids <- pdb_matching_entries(lapply(models, "[[", "molecules"), selected)
    session$sendCustomMessage("pdbMatches", list(isoform = input$selected_isoforms,
      selected = as.list(selected), ids = as.list(ids)))
  }, ignoreNULL = FALSE)
  experimental_structure <- reactive({
    if (!identical(input$structure_source, "experimental")) return(NULL)
    models <- structure_entries()
    req(!is.null(models), cancelOutput = TRUE)
    if (!length(models)) return(list(message = paste0("No experimental structure has matching residues for ", input$selected_isoforms, ".")))
    row <- if (length(models) == 1L) models[[1L]] else req(models[[input$experimental_pdb %||% ""]], cancelOutput = TRUE)
    name <- paste0("pdbe-", input$selected_isoforms, "-", row$pdb)
    url <- session$registerDataObj(name, row, function(model, request) {
      promises::then(experimental_pdb_response(model), experimental_chain_ids)
    })
    list(url = as.character(url), pdb = row$pdb, selectable = length(models) > 1L)
  })
  hpa_structure <- reactive({
    if (!identical(input$structure_source, "hpa")) return(NULL)
    models <- structure_entries()
    if (!length(models)) return(NULL)
    row <- models[[input$hpa_partner %||% ""]] %||% models[[1L]]
    url <- session$registerDataObj(paste0(row$model, ".cif.gz"), row, function(row, request) hpa_model_response(row))
    labels <- session$registerDataObj(paste0(row$model, "-", row$chain, "-names"), row$partners,
                                     function(partners, request) hpa_partner_names(partners))
    list(url = as.character(url), labelsUrl = as.character(labels), model = row$model, chain = row$chain,
         partners = row$partners, partner = row$partner, page = row$page, selectable = length(models) > 1L)
  })

  ngl_plot_obj <- reactive({
    req(input$selected_result)
    req(input$selected_isoforms)
    menu <- req(source_menu(), cancelOutput = TRUE)
    req(identical(menu$isoform, input$selected_isoforms), input$structure_source %in% names(menu$choices),
        cancelOutput = TRUE)
    dt <- working_plasma_dt_debounced()
    req(nrow(dt) > 0, all(dt$UniProt.MS == input$selected_isoforms),
        all(dt$Gene.Name == input$selected_result), cancelOutput = TRUE)

    experimental <- experimental_structure()
    result <- try(
      alphafold_plot(
        ioi = input$selected_isoforms, 
        genesymb = input$selected_result, 
        working_dt = dt,
        model_files = structure_files()$local,
        database_url = structure_files()$database,
        experimental = experimental,
        source_mode = req(input$structure_source),
        hpa = hpa_structure(),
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
    
    
    plot_obj$x$snapshot$selectionVersion <- input$structure_selection_version %||% 0L
    htmlwidgets::onRender(
      x = plot_obj,
      jsCode = "function(el, x) {
  var stage = this.getStage();
  if (!stage) {
    console.error('No NGL Stage found');
    return;
  }
  // NGLVieweR replaces the selection list with a registered color scheme ID.
  const ribbon = x.structures[0].addRepresentation.values[0];
  if (!PeptAffinityStructure.bind(stage, x.snapshot, ribbon)) return;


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
    if (!pickingProxy || !pickingProxy.atom || !PeptAffinityStructure.canHover(stage, ribbon) ||
        (pickingProxy.component && pickingProxy.component !== stage.compList[0])) {
      tip.style.display = 'none';
      return;
    }
    let atom = pickingProxy.atom;
    let cp = pickingProxy.canvasPosition;
    let position = x.positionMap ? x.positionMap[atom.residueIndex] : atom.resno;
    let residueIndex = position - 1;
    let corrVal = corrData[residueIndex];
    let label = atom.qualifiedName();
    if (x.snapshot.source === 'experimental' && position) label += ', UniProt ' + position;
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
  
  
  
  uniprot_record <- reactiveVal(NULL)
  uniprot_request_number <- 0L
  observeEvent(list(input$main_tabs, input$domain_source, input$selected_isoforms), {
    req(identical(input$main_tabs, "Sequence"), identical(input$domain_source, "UniProt"))
    id <- req(input$selected_isoforms)
    previous <- uniprot_record()
    if (identical(previous$id, id) && !identical(previous$status, "error")) return()
    sequence <- req(isoform_sequence(req(input$selected_result), id))
    uniprot_request_number <<- uniprot_request_number + 1L
    number <- uniprot_request_number
    uniprot_record(list(id = id, status = "loading", note = "Loading UniProt features…"))
    finish <- function(result, status) {
      if (session$isClosed() || number != uniprot_request_number) return()
      groups <- sequence_group_actions[names(sequence_group_actions) %in% result$features$group]
      last <- isolate(input$uniprot_group)
      if (is.list(last)) last <- last$value
      preferred <- if (isTRUE(last %in% c(groups, "all_features"))) last else if (length(groups)) unname(groups[1L]) else "all_features"
      uniprot_record(c(result, list(id = id, status = status, groups = groups, preferred = preferred)))
    }
    promises::then(uniprot_sequence_features(id, sequence), function(value) finish(value, "ready"),
      onRejected = function(error) finish(list(note = "UniProt is unavailable. The measured peptides are shown."), "error"))
    invisible(NULL)
  })
  selected_uniprot <- reactive({
    record <- uniprot_record()
    if (identical(record$id, input$selected_isoforms)) record else list(status = "loading", note = "Loading UniProt features…")
  })
  active_feature_group <- reactive({
    record <- selected_uniprot()
    group <- input$uniprot_group
    if (is.list(group) && identical(group$isoform, record$id) && isTRUE(group$value %in% c(record$groups, "all_features"))) group$value
    else record$preferred %||% "all_features"
  })

  sequence_catalog <- reactive({
    id <- req(input$selected_isoforms)
    source <- req(input$domain_source)
    if (identical(source, "UniProt")) {
      record <- selected_uniprot()
      features <- record$features %||% data.frame(group = character(), description = character())
    } else {
      rows <- req(switch(source, InterPro = interpro_domains, Prosite = prosite_motifs))
      features <- unique(rows[rows$uniprot %in% id & !is.na(rows$description) & nzchar(rows$description), , drop = FALSE])
    }
    sequence_feature_catalog(features, source, id)
  })
  output$sequence_picker_ui <- renderUI({
    source <- req(input$domain_source)
    id <- req(input$selected_isoforms)
    uniprot <- identical(source, "UniProt")
    record <- if (uniprot) selected_uniprot()
    if (identical(record$status, "loading")) return(NULL)
    catalog <- sequence_catalog()
    group <- if (uniprot) isolate(active_feature_group()) else "all_features"
    groups <- record$groups
    context <- paste(source, id, sep = "/")
    url <- session$registerDataObj("sequence-feature-options", list(context = context, choices = catalog$choices),
      function(index, request) sequence_feature_options(index, request, isolate(input$sequence_features)))
    div(`data-sequence-source` = source, `data-sequence-isoform` = id,
      if (nrow(catalog$choices)) div(id = "sequence-feature-field", class = "sequence-feature-field feature-picker",
        `data-options-url` = as.character(url), `data-context` = context, `data-group` = group,
        div(class = "picker-heading",
          tags$label(`for` = "sequence_features-selectized", "Features"),
          tags$button(id = "sequence-features-clear", class = "picker-clear", type = "button", hidden = NA,
                      `aria-label` = "Clear selected features", "Clear all")),
        if (length(groups)) div(class = "picker-groups", role = "group", `aria-label` = "Feature group", hidden = NA,
          div(class = "picker-group-heading", "Feature group",
            tags$button(type = "button", tabindex = "-1", `data-group` = "all_features", "Show all")),
          lapply(names(groups), function(label) div(class = "picker-group-choice",
            tags$button(type = "button", tabindex = "-1", `data-group` = groups[[label]], `data-selectable` = "", label),
            tags$button(type = "button", class = "picker-group-toggle", tabindex = "-1", `data-selectable` = "",
              `data-toggle-group` = groups[[label]], `data-count` = sum(catalog$choices$group == groups[[label]]),
              `data-label` = label, `aria-label` = paste("Add all features in", label),
              span(class = "picker-toggle-icon", `aria-hidden` = "true"))))),
        selectizeInput("sequence_features", NULL, choices = NULL, multiple = TRUE, width = "100%",
          options = list(placeholder = "All features · type a name or range…",
            plugins = list("remove_button", "picker_collapse", "sequence_feature_menu"),
            maxOptions = 40L, loadThrottle = 120, searchField = list("search"),
            render = I("{
              option: function(o, escape) {return '<div><span class=\"molecule-name\">'+escape(o.label)+'</span><small class=\"molecule-detail\">'+escape(o.detail)+'</small></div>';},
              item: function(o, escape) {return '<div class=\"item\" title=\"'+escape(o.label+' · '+o.detail)+'\">'+escape(o.label)+'</div>';}
            }")))),
      if (uniprot) tags$small(class = "sequence-source-note", role = "status",
        if (nzchar(record$note)) paste0(record$note, " · "),
        tags$a(href = paste0("https://www.uniprot.org/uniprotkb/", sub("-[0-9]+$", "", id), "/entry"),
               target = "_blank", rel = "noopener", "UniProt entry")))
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
    req(nrow(dt) > 0)
    catalog <- sequence_catalog()
    features <- catalog$features
    selected <- intersect(input$sequence_features, catalog$choices$value)
    if (length(selected)) {
      features <- features[features$choice %in% selected, , drop = FALSE]
    } else if (identical(input$domain_source, "UniProt") && nrow(features)) {
      group <- active_feature_group()
      if (!identical(group, "all_features")) {
        label <- names(sequence_group_actions)[match(group, sequence_group_actions)]
        features <- features[features$group == label, , drop = FALSE]
      }
    }
    
    widget <- combined_interpro_density_plot(
      ioi = input$selected_result,
      interpro_file = NULL,
      interpro_ioi_sele = input$selected_isoforms,
      working_dt = dt, features = features,
      abundance_file = NULL, 
      abundance_column = "quant",
      correlation_palette = correlation_palette,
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
      ) |>
      htmlwidgets::onRender("function(el) {
        if (el.peptideHoverHandler) el.removeListener('plotly_hover', el.peptideHoverHandler);
        if (el.peptideHoverCounted) return;
        el.peptideHoverHandler = function(event) {
          if (!event.points.some(p => p.data.meta === 'ms_peptide' && Number.isFinite(p.z))) return;
          el.peptideHoverCounted = true;
          el.removeListener('plotly_hover', el.peptideHoverHandler);
          Shiny.setInputValue('sequence_peptide_hover', true, {priority:'event'});
        };
        el.on('plotly_hover', el.peptideHoverHandler);
      }")
    widget$preRenderHook <- build_sequence_widget
    widget
  })
  
}

#Settings for long structure plots
options(
  shiny.heartbeatInterval = 5,    # ping every 5 seconds
  shiny.heartbeatTimeout  = 300   # wait up to 5 minutes
)

shinyApp(ui = ui, server = server)
