#!/usr/bin/env Rscript
# =============================================================================
# gene_alignment.R
#
# Generates an annotated multiple-sequence alignment figure for a single gene
# across all strains. Extracted region: 200 bp upstream + full gene body.
#
# Annotations:
#   - SNP positions   : variable bases in red text
#   - Start codon     : black border box around ATG (strand-aware)
#   - Methylation     : coloured borders per strain (6mA = red, 5mC = purple)
#   - Promoter motifs : optional filled boxes (user-supplied sequences)
#   - Missing strains : gap-only rows
#   - PI colour strip : narrow coloured bar left of alignment
#   - Serovar strip   : second narrow bar further left
#   - Relative x-axis : 0 = ATG start, negative = upstream
# =============================================================================

# ---- EDIT THIS SECTION -------------------------------------------------------

GENE_NAME     <- "hilC"

CDS_FILE      <- "all_cds.csv"
METADATA_FILE <- "sample_serovar_metadata.csv"   # columns: Sample, Serovar, PI
METHYL_DIR    <- "."
METHYL_PATTERN <- "_methylated_sites\\.microbemod\\.tsv$"
FASTA_DIR     <- "."
FASTA_PATTERN <- "\\.medaka\\.fasta$|\\.fasta$|\\.fa$|\\.fna$"

UPSTREAM_BP   <- 200L

OUTPUT_FASTA_RAW <- paste0(GENE_NAME, "_sequences.fasta")
OUTPUT_FASTA_ALN <- paste0(GENE_NAME, "_aligned.fasta")
OUTPUT_PLOT      <- paste0(GENE_NAME, "_alignment.pdf")

# Optional promoter motifs -- set to "" to disable
MOTIF_MINUS10 <- "agttttaat"
MOTIF_MINUS35 <- "tttaaa"

# PI group colours
PI_COLOURS <- c("HPI" = "#E57373", "LPI" = "#64B5F6")

# Serovar colours -- add/remove entries to match your serovars
SEROVAR_COLOURS <- c(
  "S. Infantis"    = "#A5D6A7",
  "S. Virchow"     = "#FFCC80",
  "S. Enteritidis" = "#CE93D8",
  "S. Typhimurium" = "#80DEEA"
)

# ---- END OF EDITABLE SECTION -------------------------------------------------

# =============================================================================
# 0. Libraries
# =============================================================================
bioc_pkgs <- c("Biostrings", "DECIPHER")
cran_pkgs <- c("dplyr", "readr", "stringr", "ggplot2", "tidyr", "purrr", "ggnewscale")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) BiocManager::install(pkg)
  library(pkg, character.only = TRUE)
}
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, repos = "https://cloud.r-project.org")
  library(pkg, character.only = TRUE)
}

# =============================================================================
# 1. Load CDS table and extract target gene coordinates
# =============================================================================
message("Loading CDS table ...")
cds <- read_csv(CDS_FILE, show_col_types = FALSE)
colnames(cds) <- tolower(trimws(colnames(cds)))

gene_coords <- cds %>%
  filter(gene == GENE_NAME) %>%
  group_by(sample_id) %>%
  slice_min(start, n = 1, with_ties = FALSE) %>%
  ungroup()

message(sprintf("  '%s' found in %d / %d samples.",
                GENE_NAME,
                n_distinct(gene_coords$sample_id),
                n_distinct(cds$sample_id)))

# =============================================================================
# 2. Load metadata
# =============================================================================
message("Loading metadata ...")
meta <- read_csv(METADATA_FILE, show_col_types = FALSE)
colnames(meta) <- tolower(trimws(colnames(meta)))
sample_col <- grep("^sample", colnames(meta), value = TRUE)[1]
colnames(meta)[colnames(meta) == sample_col] <- "sample_id"

all_samples <- meta$sample_id

# =============================================================================
# 3. Load methylation sites per sample
# =============================================================================
message("Loading methylation files ...")
methyl_files <- list.files(METHYL_DIR, pattern = METHYL_PATTERN,
                           full.names = TRUE, recursive = FALSE)
message(sprintf("  Found %d methylation file(s) matching pattern.", length(methyl_files)))
if (length(methyl_files) == 0)
  warning("No methylation files found -- check METHYL_DIR and METHYL_PATTERN.")

extract_sid <- function(fp)
  basename(fp) %>% str_remove(METHYL_PATTERN) %>% str_remove("\\.tsv$")

methyl_positions <- list()

for (fpath in methyl_files) {
  sid <- extract_sid(fpath)
  gc  <- gene_coords %>% filter(sample_id == sid)
  if (nrow(gc) == 0) next

  if (gc$strand == "+") {
    win_start <- gc$start - UPSTREAM_BP
    win_end   <- gc$end
  } else {
    win_start <- gc$start
    win_end   <- gc$end + UPSTREAM_BP
  }

  meth <- tryCatch(read_tsv(fpath, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(meth)) next
  colnames(meth) <- tolower(colnames(meth))
  if (colnames(meth)[1] %in% c("...1", "")) colnames(meth)[1] <- "row_index"

  methyl_positions[[sid]] <- meth %>%
    filter(position >= win_start, position <= win_end) %>%
    mutate(mod_type = case_when(
      str_detect(modification, regex("6mA", ignore_case = TRUE)) ~ "6mA",
      str_detect(modification, regex("5mC", ignore_case = TRUE)) ~ "5mC",
      TRUE ~ "other"
    )) %>%
    select(position, mod_type)
}
message(sprintf("  Methylation loaded for %d samples.", length(methyl_positions)))

# =============================================================================
# 4. Extract sequences from FASTA files (upstream + full gene)
# =============================================================================
message("Extracting sequences ...")
fasta_files <- list.files(FASTA_DIR, pattern = FASTA_PATTERN,
                          full.names = TRUE, recursive = FALSE)

match_fasta <- function(sid) {
  hits <- fasta_files[str_detect(basename(fasta_files), fixed(sid))]
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

message(sprintf("  Found %d FASTA file(s) in FASTA_DIR.", length(fasta_files)))
if (length(fasta_files) == 0) stop("No FASTA files found. Check FASTA_DIR and FASTA_PATTERN.")

test_matches <- sapply(gene_coords$sample_id, function(sid) !is.na(match_fasta(sid)))
message(sprintf("  FASTA match: %d / %d sample IDs matched to a file.",
                sum(test_matches), length(test_matches)))
if (any(!test_matches)) {
  message("  Unmatched sample IDs:")
  for (sid in gene_coords$sample_id[!test_matches]) message(sprintf("    %s", sid))
  message("  Example FASTA filenames:")
  for (f in head(basename(fasta_files), 5)) message(sprintf("    %s", f))
}

extracted_seqs  <- list()
extraction_meta <- list()

for (sid in gene_coords$sample_id) {
  gc    <- gene_coords %>% filter(sample_id == sid)
  fpath <- match_fasta(sid)

  if (is.na(fpath) || !file.exists(fpath)) {
    message(sprintf("  [SKIP] %s - no FASTA found.", sid)); next
  }

  genome <- tryCatch(readDNAStringSet(fpath), error = function(e) NULL)
  if (is.null(genome)) {
    message(sprintf("  [SKIP] %s - FASTA unreadable.", sid)); next
  }

  if (gc$strand == "+") {
    win_start <- max(1L, gc$start - UPSTREAM_BP)
    win_end   <- gc$end
    actual_up <- gc$start - win_start
  } else {
    win_start <- gc$start
    win_end   <- gc$end + UPSTREAM_BP
    actual_up <- UPSTREAM_BP
  }

  contig     <- genome[which.max(width(genome))]
  contig_len <- as.integer(width(contig)[1])

  win_start <- max(1L,         as.integer(win_start))
  win_end   <- min(contig_len, as.integer(win_end))

  if (win_start >= win_end) {
    message(sprintf("  [SKIP] %s - window invalid (%d-%d, contig %d bp).",
                    sid, win_start, win_end, contig_len)); next
  }

  if (gc$strand == "+") actual_up <- gc$start - win_start

  raw_seq <- subseq(contig[[1]], start = win_start, end = win_end)

  # Reverse complement minus-strand genes so they read 5'->3'.
  # After revcomp of [win_start, win_end]:
  #   genomic position win_end  -> offset 0
  #   genomic position gc$end   -> offset (win_end - gc$end)  = ATG start
  #   the upstream region lands at the BEGINNING of the revcomp sequence
  if (gc$strand == "-") {
    raw_seq  <- reverseComplement(raw_seq)
    gene_off <- as.integer(win_end - gc$end)
  } else {
    gene_off <- as.integer(actual_up)
  }

  extracted_seqs[[sid]]  <- raw_seq
  extraction_meta[[sid]] <- list(
    win_start = win_start,
    win_end   = win_end,
    strand    = gc$strand,
    gene_off  = gene_off
  )
  message(sprintf("  [OK] %s - %d bp extracted.", sid, length(raw_seq)))
}

if (length(extracted_seqs) == 0) stop("No sequences extracted. Check FASTA_DIR.")

label_tbl <- meta %>%
  mutate(label = paste0(sample_id, " | ", serovar, " | ", pi))
seq_set   <- DNAStringSet(extracted_seqs)
new_names <- label_tbl$label[match(names(seq_set), label_tbl$sample_id)]
new_names[is.na(new_names)] <- names(seq_set)[is.na(new_names)]
names(seq_set) <- new_names

writeXStringSet(seq_set, OUTPUT_FASTA_RAW)
message(sprintf("Raw sequences -> %s", OUTPUT_FASTA_RAW))

# =============================================================================
# 5. Multiple sequence alignment (DECIPHER)
# =============================================================================
message("Aligning sequences ...")
aligned_set <- AlignSeqs(seq_set, verbose = FALSE)
writeXStringSet(aligned_set, OUTPUT_FASTA_ALN)
message(sprintf("Aligned sequences -> %s", OUTPUT_FASTA_ALN))

aln_strings <- as.character(aligned_set)
aln_names   <- names(aligned_set)
aln_length  <- unique(nchar(aln_strings))

# =============================================================================
# 6. Add missing strains as gap-only rows
# =============================================================================
missing_sids <- setdiff(all_samples, names(extracted_seqs))
if (length(missing_sids) > 0) {
  message(sprintf("  Adding %d missing strain(s) as gap rows.", length(missing_sids)))
  gap_row <- paste(rep("-", aln_length), collapse = "")
  for (sid in missing_sids) {
    lbl <- label_tbl$label[label_tbl$sample_id == sid]
    if (length(lbl) == 0) lbl <- sid
    aln_strings <- c(aln_strings, gap_row)
    aln_names   <- c(aln_names,   lbl)
  }
}
n_sequences <- length(aln_strings)

# =============================================================================
# 7. Y-axis ordering: PI first then serovar
# =============================================================================
row_order_tbl <- tibble(label = aln_names) %>%
  mutate(
    sid     = str_extract(label, "^[^|]+") %>% trimws(),
    serovar = str_extract(label, "(?<=\\| )[^|]+(?= \\|)") %>% trimws(),
    pi      = str_extract(label, "[^|]+$") %>% trimws()
  ) %>%
  arrange(pi, serovar, sid)

ordered_idx <- match(row_order_tbl$label, aln_names)
aln_strings <- aln_strings[ordered_idx]
aln_names   <- aln_names[ordered_idx]

# =============================================================================
# 8. SNP detection
# =============================================================================
message("Detecting SNP columns ...")
col_chars  <- do.call(rbind, strsplit(aln_strings, ""))
is_snp_col <- apply(col_chars, 2, function(bases) {
  real <- bases[bases != "-"]
  if (length(real) < 2) return(FALSE)
  length(unique(toupper(real))) > 1
})
message(sprintf("  %d / %d columns are variable (SNPs).", sum(is_snp_col), aln_length))

# =============================================================================
# 9. Map start codon to alignment columns (per strain)
# =============================================================================
message("Mapping start codon positions ...")

map_offset_to_aln_cols <- function(aln_seq, offsets_0based) {
  chars    <- strsplit(aln_seq, "")[[1]]
  orig_pos <- -1L
  result   <- integer(0)
  for (ci in seq_along(chars)) {
    if (chars[ci] != "-") {
      orig_pos <- orig_pos + 1L
      if (orig_pos %in% offsets_0based) result <- c(result, ci)
    }
  }
  result
}

start_codon_annot <- purrr::map_dfr(seq_along(aln_strings), function(i) {
  sid_raw <- str_extract(aln_names[i], "^[^|]+") %>% trimws()
  em      <- extraction_meta[[sid_raw]]
  if (is.null(em)) return(NULL)
  codon_offsets <- em$gene_off + 0L:2L
  aln_cols      <- map_offset_to_aln_cols(aln_strings[i], codon_offsets)
  if (length(aln_cols) == 0) return(NULL)
  tibble(row_idx = i, aln_col = aln_cols)
})

# =============================================================================
# 10. Map methylation positions to alignment columns (per strain)
# =============================================================================
message("Mapping methylation positions ...")

map_methyl_to_aln <- function(aln_seq, win_start, win_end, strand, methyl_df) {
  if (is.null(methyl_df) || nrow(methyl_df) == 0) return(NULL)

  methyl_df <- methyl_df %>%
    mutate(offset = if (strand == "+") as.integer(position - win_start)
                    else               as.integer(win_end   - position))

  chars    <- strsplit(aln_seq, "")[[1]]
  orig_pos <- -1L
  results  <- list()
  for (ci in seq_along(chars)) {
    if (chars[ci] != "-") {
      orig_pos <- orig_pos + 1L
      hit <- methyl_df %>% filter(offset == orig_pos)
      if (nrow(hit) > 0)
        results[[length(results) + 1]] <- tibble(aln_col = ci, mod_type = hit$mod_type[1])
    }
  }
  if (length(results) == 0) return(NULL)
  bind_rows(results)
}

methyl_annot <- purrr::map_dfr(seq_along(aln_strings), function(i) {
  sid_raw <- str_extract(aln_names[i], "^[^|]+") %>% trimws()
  em      <- extraction_meta[[sid_raw]]
  mdf     <- methyl_positions[[sid_raw]]
  if (is.null(em) || is.null(mdf) || nrow(mdf) == 0) return(NULL)
  map_methyl_to_aln(aln_strings[i], em$win_start, em$win_end, em$strand, mdf) %>%
    mutate(row_idx = i)
})
message(sprintf("  %d methylation annotations.", nrow(methyl_annot)))

# =============================================================================
# 11. Map optional promoter motifs to alignment columns (per strain)
# =============================================================================
find_motif_cols <- function(aln_seq, motif) {
  if (is.null(motif) || motif == "") return(integer(0))
  chars        <- strsplit(aln_seq, "")[[1]]
  ungapped_idx <- which(chars != "-")
  ungapped_seq <- paste(chars[ungapped_idx], collapse = "")
  hits         <- gregexpr(motif, ungapped_seq, ignore.case = TRUE)[[1]]
  if (hits[1] == -1) return(integer(0))
  motif_len <- nchar(motif)
  aln_cols  <- integer(0)
  for (hs in as.integer(hits)) {
    span     <- ungapped_idx[hs:(hs + motif_len - 1)]
    aln_cols <- c(aln_cols, seq(min(span), max(span)))
  }
  unique(aln_cols)
}

box_annot <- purrr::map_dfr(seq_along(aln_strings), function(i) {
  m10 <- find_motif_cols(aln_strings[i], MOTIF_MINUS10)
  m30 <- find_motif_cols(aln_strings[i], MOTIF_MINUS35)
  bind_rows(
    if (length(m10) > 0) tibble(row_idx = i, aln_col = m10, box = "-10 box"),
    if (length(m30) > 0) tibble(row_idx = i, aln_col = m30, box = "-35 box")
  )
})

# =============================================================================
# 12. Build tile data frame and coordinate helpers
# =============================================================================
message("Building tile data frame ...")

y_for <- function(i) n_sequences - i + 1

seq_tiles <- purrr::map_dfr(seq_along(aln_strings), function(i) {
  chars <- strsplit(aln_strings[i], "")[[1]]
  tibble(
    row_idx = i,
    y_aln   = y_for(i),
    x_aln   = seq_along(chars),
    base    = toupper(chars),
    is_gap  = chars == "-",
    is_snp  = is_snp_col[seq_along(chars)]
  )
})

add_coords <- function(df) {
  df %>% mutate(
    y_aln = y_for(row_idx),
    xmin  = aln_col - 0.5,
    xmax  = aln_col + 0.5,
    ymin  = y_for(row_idx) - 0.5,
    ymax  = y_for(row_idx) + 0.5
  )
}
if (nrow(box_annot)         > 0) box_annot         <- add_coords(box_annot)
if (nrow(methyl_annot)      > 0) methyl_annot      <- add_coords(methyl_annot)
if (nrow(start_codon_annot) > 0) start_codon_annot <- add_coords(start_codon_annot)

# y_labels: show only sample ID (strip serovar and PI from label)
y_labels <- tibble(
  label    = aln_names,
  row_idx  = seq_along(aln_names),
  y_aln    = y_for(seq_along(aln_names)),
  sid_only = str_extract(aln_names, "^[^|]+") %>% trimws()
)

# =============================================================================
# 13. Strip data for PI and serovar colour bars
# =============================================================================
strip_tbl <- tibble(
  label   = aln_names,
  row_idx = seq_along(aln_names),
  y_aln   = y_for(seq_along(aln_names))
) %>%
  mutate(
    pi      = str_extract(label, "[^|]+$") %>% trimws(),
    serovar = str_extract(label, "(?<=\\| )[^|]+(?= \\|)") %>% trimws()
  )

# Relative x-axis: 0 = first base of ATG (median column across all strains)
if (nrow(start_codon_annot) > 0) {
  tss_aln_col <- start_codon_annot %>%
    group_by(row_idx) %>%
    slice_min(aln_col, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    pull(aln_col) %>%
    median() %>%
    as.integer()
} else {
  tss_aln_col <- UPSTREAM_BP + 1L
}
aln_to_rel <- function(col) col - tss_aln_col

# =============================================================================
# 14. Colour / style constants
# =============================================================================
BOX_COLOURS        <- c("-10 box" = "#FDD835", "-35 box" = "#66BB6A")
BOX_ALPHA          <- 0.4
METH_COLOURS       <- c("6mA" = "#E53935", "5mC" = "#AB47BC", "other" = "#FF8F00")
METH_LW            <- 0.9
START_CODON_COLOUR <- "black"
START_CODON_LW     <- 1.1
STRIP_WIDTH        <- 1.0   # width of each colour strip in alignment-column units
STRIP_GAP          <- 0.3   # gap between strips and between strip and alignment

# =============================================================================
# 15. Annotation legend helper
# =============================================================================
make_annotation_legend <- function(cs) {
  entries <- list()
  if (!is.null(MOTIF_MINUS10) && MOTIF_MINUS10 != "")
    entries[[length(entries)+1]] <- tibble(
      lbl = paste0("-10 box (", MOTIF_MINUS10, ")"), col = BOX_COLOURS["-10 box"])
  if (!is.null(MOTIF_MINUS35) && MOTIF_MINUS35 != "")
    entries[[length(entries)+1]] <- tibble(
      lbl = paste0("-35 box (", MOTIF_MINUS35, ")"), col = BOX_COLOURS["-35 box"])
  entries[[length(entries)+1]] <- tibble(lbl = "6mA methylation",   col = METH_COLOURS["6mA"])
  entries[[length(entries)+1]] <- tibble(lbl = "5mC methylation",   col = METH_COLOURS["5mC"])
  entries[[length(entries)+1]] <- tibble(lbl = "Start codon (ATG)", col = START_CODON_COLOUR)
  entries[[length(entries)+1]] <- tibble(lbl = "SNP (red text)",    col = "#D32F2F")

  tbl <- bind_rows(entries) %>% mutate(x = cs - 5, y = -Inf)
  n_box_motifs <- sum(c(MOTIF_MINUS10, MOTIF_MINUS35) != "")
  alphas <- c(rep(BOX_ALPHA, n_box_motifs), rep(1, nrow(tbl) - n_box_motifs))

  list(
    geom_point(data = tbl, aes(x = x, y = y, colour = lbl),
               inherit.aes = FALSE, size = 0, show.legend = TRUE),
    scale_colour_manual(
      name   = "Annotation",
      values = setNames(tbl$col, tbl$lbl),
      guide  = guide_legend(
        order        = 1,
        override.aes = list(shape = 22, size = 5,
                            fill  = tbl$col, colour = tbl$col,
                            alpha = alphas)
      )
    )
  )
}

# =============================================================================
# 16. Build per-panel plots
# =============================================================================
message("Building plots ...")
WINDOW_SIZE <- 80
n_panels    <- ceiling(aln_length / WINDOW_SIZE)

plots <- lapply(seq_len(n_panels), function(panel) {
  cs <- (panel - 1) * WINDOW_SIZE + 1
  ce <- min(panel * WINDOW_SIZE, aln_length)

  tiles_sub <- seq_tiles         %>% filter(x_aln  >= cs, x_aln  <= ce)
  box_sub   <- if (nrow(box_annot)         > 0) box_annot         %>% filter(aln_col >= cs, aln_col <= ce) else tibble()
  meth_sub  <- if (nrow(methyl_annot)      > 0) methyl_annot      %>% filter(aln_col >= cs, aln_col <= ce) else tibble()
  start_sub <- if (nrow(start_codon_annot) > 0) start_codon_annot %>% filter(aln_col >= cs, aln_col <= ce) else tibble()

  # Strip x positions (to the left of the first alignment column)
  pi_strip_x      <- cs - STRIP_GAP - STRIP_WIDTH / 2
  serovar_strip_x <- cs - STRIP_GAP - STRIP_WIDTH - STRIP_GAP - STRIP_WIDTH / 2

  ggplot() +

    # --- Main sequence tiles --------------------------------------------------
    geom_tile(
      data        = tiles_sub,
      aes(x = x_aln, y = y_aln, fill = ifelse(is_gap, "gap", "base")),
      colour      = "#CCCCCC", linewidth = 0.1,
      height      = 0.9, width = 0.9,
      show.legend = FALSE
    ) +
    scale_fill_manual(
      values = c("base" = "white", "gap" = "#F0F0F0"),
      guide  = "none"
    ) +

    # --- Base letters: conserved (dark) and SNP (red) ------------------------
    geom_text(
      data   = tiles_sub %>% filter(!is_gap, !is_snp),
      aes(x = x_aln, y = y_aln, label = base),
      size   = 2.2, colour = "#222222", fontface = "bold", family = "mono"
    ) +
    geom_text(
      data   = tiles_sub %>% filter(!is_gap, is_snp),
      aes(x = x_aln, y = y_aln, label = base),
      size   = 2.2, colour = "#D32F2F", fontface = "bold", family = "mono"
    ) +

    # --- Promoter box highlights ----------------------------------------------
    {
      if (nrow(box_sub) > 0)
        lapply(unique(box_sub$box), function(bx)
          geom_rect(
            data = box_sub %>% filter(box == bx),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE,
            fill = BOX_COLOURS[bx], colour = BOX_COLOURS[bx],
            alpha = BOX_ALPHA, linewidth = 0.3
          ))
    } +

    # --- Methylation borders --------------------------------------------------
    {
      if (nrow(meth_sub) > 0)
        lapply(unique(meth_sub$mod_type), function(mt)
          geom_rect(
            data = meth_sub %>% filter(mod_type == mt),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE,
            fill = NA, colour = METH_COLOURS[mt], linewidth = METH_LW
          ))
    } +

    # --- Start codon box ------------------------------------------------------
    {
      if (nrow(start_sub) > 0)
        geom_rect(
          data = start_sub,
          aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
          inherit.aes = FALSE,
          fill = NA, colour = START_CODON_COLOUR, linewidth = START_CODON_LW
        )
    } +

    # --- PI colour strip (ggnewscale resets fill so this gets its own scale) -
    new_scale_fill() +
    geom_tile(
      data        = strip_tbl,
      aes(x = pi_strip_x, y = y_aln, fill = pi),
      inherit.aes = FALSE,
      width = STRIP_WIDTH, height = 0.88
    ) +
    scale_fill_manual(
      name   = "PI group",
      values = PI_COLOURS,
      guide  = guide_legend(order = 2,
                            override.aes = list(shape = 22, size = 5))
    ) +

    # --- Serovar colour strip -------------------------------------------------
    new_scale_fill() +
    geom_tile(
      data        = strip_tbl,
      aes(x = serovar_strip_x, y = y_aln, fill = serovar),
      inherit.aes = FALSE,
      width = STRIP_WIDTH, height = 0.88
    ) +
    scale_fill_manual(
      name   = "Serovar",
      values = SEROVAR_COLOURS,
      guide  = guide_legend(order = 3,
                            override.aes = list(shape = 22, size = 5))
    ) +

    # --- Annotation legend (colour scale) ------------------------------------
    make_annotation_legend(cs) +

    # --- Axes -----------------------------------------------------------------
    scale_y_continuous(
      breaks = y_labels$y_aln,
      labels = y_labels$sid_only,   # sample ID only, no serovar/PI text
      expand = c(0.01, 0.01)
    ) +
    scale_x_continuous(
      breaks = seq(cs, ce, by = 10),
      labels = function(col) aln_to_rel(col),
      expand = c(0.005, 0.005)
    ) +

    labs(
      title = sprintf(
        "%s alignment  |  columns %d to %d of %d  |  %d bp upstream + full gene",
        GENE_NAME, cs, ce, aln_length, UPSTREAM_BP),
      x       = "Position relative to ATG (bp)",
      y       = NULL,
      caption = sprintf(
        "SNP bases in red  |  ATG boxed in black  |  %d variable columns  |  x = 0 is ATG start",
        sum(is_snp_col))
    ) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.y     = element_text(size = 7, family = "mono"),
      axis.text.x     = element_text(size = 7),
      panel.grid      = element_blank(),
      plot.title      = element_text(size = 9, face = "bold"),
      plot.caption    = element_text(size = 7, hjust = 0),
      legend.position = "right",
      legend.text     = element_text(size = 7),
      legend.title    = element_text(size = 8, face = "bold"),
      plot.margin     = margin(5, 15, 10, 5)
    )
})

# =============================================================================
# 17. Write PDF
# =============================================================================
pdf(OUTPUT_PLOT,
    width  = 20,
    height = max(6, n_sequences * 0.28 + 3))
invisible(lapply(plots, print))
dev.off()

message(sprintf(
  "\nDone.  %d pages -> %s\n  %d strains total (%d with sequence, %d gap-only)",
  n_panels, OUTPUT_PLOT, n_sequences,
  length(extracted_seqs), length(missing_sids)
))
