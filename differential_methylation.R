#!/usr/bin/env Rscript
# =============================================================================
# differential_methylation.R
#
# Two complementary analyses:
#
#   DMG (differentially methylated genes):
#     For each core orthogroup (present in 85%+ of strains), compare
#     methylation count and density in the CDS body only between HPI and LPI
#     using Wilcoxon rank-sum + BH correction. An optional subgroup
#     consistency filter checks that the effect is consistent across all
#     subgroups within each phenotype (e.g. serovars, sequence types).
#
#   DMP (differentially methylated positions):
#     For each core orthogroup, align sequences (200bp upstream + full gene).
#     Map methylation to alignment columns. Test columns where >=63% of HPI
#     OR >=63% of LPI strains are methylated (within +-2 columns) using
#     Fisher's exact test + BH correction. DMPs are only called in the
#     200bp upstream region.
#
# Outputs:
#   - DMG_results.csv
#   - DMG_permutation_fdr.csv
#   - DMP_results.csv
#   - checkpoints/ directory for resumable batch processing
# =============================================================================

# ---- EDIT THIS SECTION -------------------------------------------------------

METADATA_FILE  <- "sample_metadata.csv"
PANAROO_FILE   <- "panaroo_results/gene_presence_absence.csv"
PROKKA_DIR     <- "/path/to/prokka_output"
PROKKA_PATTERN <- "\\.gff$"
FASTA_DIR      <- "/path/to/assemblies"
FASTA_PATTERN  <- "\\.medaka\\.fasta$"
METHYL_DIR     <- "."
METHYL_PATTERN <- "\\.methylated_sites\\.microbemod\\.tsv$"

UPSTREAM_BP        <- 200L
CORE_THRESHOLD     <- 0.85
DMP_METHYL_THRESH  <- 0.63
DMP_SHIFT_WINDOW   <- 1L
DMP_SIG_Q          <- 0.05
BATCH_SIZE         <- 100L
CHECKPOINT_DIR     <- "checkpoints"
# Phenotype group labels -- must match values in your metadata group column
PHENOTYPE_A <- "Phenotype_A"   # e.g. "pathogenic", "treated", "virulent"
PHENOTYPE_B <- "Phenotype_B"   # e.g. "commensal", "control", "avirulent"

# Optional: subgroup column for consistency check (e.g. "serovar", "sequence_type")
# Set to NULL to skip the subgroup consistency check
SUBGROUP_COL <- "subgroup"     # column name in metadata, or NULL

OUTPUT_DMG <- "DMG_results.csv"
OUTPUT_DMP <- "DMP_results.csv"

# ---- END OF EDITABLE SECTION -------------------------------------------------

# =============================================================================
# 0. Libraries
# =============================================================================
bioc_pkgs <- c("Biostrings", "DECIPHER", "IRanges")
cran_pkgs <- c("dplyr", "readr", "stringr", "ggplot2", "tidyr", "purrr")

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
dir.create(CHECKPOINT_DIR, showWarnings = FALSE)

# =============================================================================
# 1. Load metadata
# =============================================================================
message("Loading metadata ...")
meta <- read_csv(METADATA_FILE, show_col_types = FALSE)
colnames(meta) <- tolower(trimws(colnames(meta)))
sample_col <- grep("^sample", colnames(meta), value = TRUE)[1]
colnames(meta)[colnames(meta) == sample_col] <- "sample_id"

# Detect phenotype column (looks for "phenotype", "group", "pi", "condition")
phenotype_col <- grep("phenotype|group|^pi$|condition", colnames(meta),
                      ignore.case = TRUE, value = TRUE)[1]
if (is.na(phenotype_col)) stop("Could not detect phenotype column in metadata. ",
                               "Expected a column named phenotype, group, pi, or condition.")
colnames(meta)[colnames(meta) == phenotype_col] <- "phenotype"

# Detect optional subgroup column
if (!is.null(SUBGROUP_COL)) {
  if (!SUBGROUP_COL %in% colnames(meta)) {
    warning(sprintf("SUBGROUP_COL '%s' not found in metadata. Skipping consistency check.",
                    SUBGROUP_COL))
    SUBGROUP_COL <- NULL
  } else {
    colnames(meta)[colnames(meta) == SUBGROUP_COL] <- "subgroup"
  }
} else {
  meta$subgroup <- NA_character_
}

all_sample_ids <- meta$sample_id
n_total        <- nrow(meta)
message(sprintf("  %d strains: %d %s, %d %s",
                n_total,
                sum(meta$phenotype == PHENOTYPE_A), PHENOTYPE_A,
                sum(meta$phenotype == PHENOTYPE_B), PHENOTYPE_B))

# =============================================================================
# 2. Load Panaroo and identify core orthogroups
# =============================================================================
message("Loading Panaroo results ...")
pres_abs <- read_csv(PANAROO_FILE, show_col_types = FALSE)

strain_cols  <- 4:ncol(pres_abs)
strain_names <- colnames(pres_abs)[strain_cols]

ortho_long <- pres_abs %>%
  select(1, 3, all_of(strain_cols)) %>%
  setNames(c("orthogroup", "annotation", strain_names)) %>%
  pivot_longer(cols      = all_of(strain_names),
               names_to  = "prokka_sample",
               values_to = "locus_tag") %>%
  filter(!is.na(locus_tag), locus_tag != "") %>%
  mutate(locus_tag = str_split(locus_tag, "[;\t]")) %>%
  unnest(locus_tag) %>%
  mutate(locus_tag = trimws(locus_tag)) %>%
  filter(locus_tag != "")

core_orthogroups <- ortho_long %>%
  distinct(orthogroup, prokka_sample) %>%
  count(orthogroup, name = "n_strains_present") %>%
  filter(n_strains_present >= ceiling(CORE_THRESHOLD * length(strain_names))) %>%
  pull(orthogroup)

ortho_long_core <- ortho_long %>% filter(orthogroup %in% core_orthogroups)

message(sprintf("  %d total orthogroups, %d pass %.0f%% core threshold.",
                nrow(pres_abs), length(core_orthogroups), CORE_THRESHOLD * 100))

# =============================================================================
# 3. Load Prokka GFF files -> CDS intervals
# =============================================================================
message("Loading Prokka GFF files ...")

gff_files <- list.files(PROKKA_DIR, pattern = PROKKA_PATTERN,
                        full.names = TRUE, recursive = TRUE)

gff_sid_map <- tibble(fpath = gff_files) %>%
  mutate(
    base      = basename(fpath) %>% str_remove("\\.gff$"),
    sample_id = map_chr(base, function(b) {
      hit <- all_sample_ids[str_detect(b, fixed(all_sample_ids)) |
                            str_detect(all_sample_ids, fixed(b))]
      if (length(hit) == 0) NA_character_ else hit[1]
    })
  ) %>%
  filter(!is.na(sample_id))

parse_locus_tag <- function(attrs)
  str_match(attrs, "locus_tag=([^;]+)")[, 2]

all_intervals <- purrr::map_dfr(seq_len(nrow(gff_sid_map)), function(i) {
  fpath <- gff_sid_map$fpath[i]
  sid   <- gff_sid_map$sample_id[i]

  lines <- readLines(fpath, warn = FALSE)
  fasta_line <- which(lines == "##FASTA")[1]
  if (!is.na(fasta_line)) lines <- lines[seq_len(fasta_line - 1)]
  lines <- lines[!str_starts(lines, "#")]
  if (length(lines) == 0) return(NULL)

  gff <- tryCatch(
    read.table(text        = paste(lines, collapse = "\n"),
               sep         = "\t",
               quote       = "",
               comment.char = "",
               col.names   = c("contig","source","feature","start","end",
                               "score","strand","frame","attributes"),
               stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(gff)) return(NULL)

  gff %>%
    filter(feature == "CDS") %>%
    mutate(
      sample_id = sid,
      locus_tag = parse_locus_tag(attributes),
      length_bp = end - start + 1L
    ) %>%
    filter(!is.na(locus_tag)) %>%
    select(sample_id, contig, start, end, strand, length_bp, locus_tag)
})

all_intervals <- all_intervals %>%
  left_join(ortho_long_core %>% select(locus_tag, orthogroup, annotation),
            by = "locus_tag", relationship = "many-to-many") %>%
  filter(!is.na(orthogroup))

message(sprintf("  %d CDS intervals across %d strains.",
                nrow(all_intervals), n_distinct(all_intervals$sample_id)))

# =============================================================================
# 4. Load methylation files
#    - Assign to CDS intervals  -> for DMG
#    - Assign to upstream windows -> for DMP
#    Both use IRanges::findOverlaps for speed
# =============================================================================
message("Loading and assigning methylation sites ...")

fasta_files <- list.files(FASTA_DIR, pattern = FASTA_PATTERN,
                          full.names = TRUE, recursive = FALSE)
match_fasta <- function(sid) {
  hits <- fasta_files[str_detect(basename(fasta_files), fixed(sid))]
  if (length(hits) == 0) NA_character_ else hits[1]
}

methyl_files <- list.files(METHYL_DIR, pattern = METHYL_PATTERN,
                           full.names = TRUE, recursive = FALSE)
extract_sid  <- function(fp)
  basename(fp) %>% str_remove(METHYL_PATTERN) %>% str_remove("\\.tsv$")

# Upstream windows for DMP
upstream_windows <- all_intervals %>%
  mutate(
    up_start = if_else(strand == "+",
                       pmax(1L, as.integer(start) - UPSTREAM_BP),
                       as.integer(end) + 1L),
    up_end   = if_else(strand == "+",
                       as.integer(start) - 1L,
                       as.integer(end) + as.integer(UPSTREAM_BP))
  ) %>%
  filter(up_end >= up_start) %>%
  select(sample_id, contig, up_start, up_end,
         orthogroup, annotation, strand, start, end)

# CDS windows for DMG
cds_windows <- all_intervals %>%
  select(sample_id, contig, start, end,
         orthogroup, annotation, strand, length_bp)

all_cds_methyl      <- list()
all_upstream_methyl <- list()

for (fpath in methyl_files) {
  sid <- extract_sid(fpath)
  sw  <- upstream_windows %>% filter(sample_id == sid)
  cw  <- cds_windows      %>% filter(sample_id == sid)
  if (nrow(sw) == 0 && nrow(cw) == 0) next

  meth <- tryCatch(read_tsv(fpath, show_col_types = FALSE),
                   error = function(e) NULL)
  if (is.null(meth)) next
  colnames(meth) <- tolower(colnames(meth))

  meth <- meth %>%
    mutate(
      contig   = as.character(contig),
      position = as.integer(position),
      mod_type = case_when(
        str_detect(modification, regex("6mA", ignore_case = TRUE)) ~ "6mA",
        str_detect(modification, regex("5mC", ignore_case = TRUE)) ~ "5mC",
        TRUE ~ "other"
      )
    ) %>%
    select(contig, position, mod_type)

  assign_by_iranges <- function(windows_df, start_col, end_col) {
    purrr::map_dfr(unique(windows_df$contig), function(ctg) {
      wdf      <- windows_df %>% filter(contig == ctg)
      mdf      <- meth       %>% filter(contig == ctg)
      if (nrow(wdf) == 0 || nrow(mdf) == 0) return(NULL)

      win_ir  <- IRanges(start = wdf[[start_col]], end = wdf[[end_col]])
      meth_ir <- IRanges(start = mdf$position,     end = mdf$position)
      hits    <- findOverlaps(meth_ir, win_ir)
      if (length(hits) == 0) return(NULL)

      tibble(
        sample_id  = sid,
        orthogroup = wdf$orthogroup[subjectHits(hits)],
        annotation = wdf$annotation[subjectHits(hits)],
        strand     = wdf$strand[subjectHits(hits)],
        gene_start = wdf$start[subjectHits(hits)],
        gene_end   = wdf$end[subjectHits(hits)],
        position   = mdf$position[queryHits(hits)],
        mod_type   = mdf$mod_type[queryHits(hits)]
      )
    })
  }

  all_cds_methyl[[sid]]      <- assign_by_iranges(cw, "start", "end")
  all_upstream_methyl[[sid]] <- assign_by_iranges(sw, "up_start", "up_end")

  message(sprintf("  [OK] %s - CDS: %d sites, upstream: %d sites.",
                  sid,
                  nrow(all_cds_methyl[[sid]]),
                  nrow(all_upstream_methyl[[sid]])))
}

cds_methyl_df      <- bind_rows(all_cds_methyl)      %>%
  left_join(meta %>% select(sample_id, phenotype, subgroup), by = "sample_id")
upstream_methyl_df <- bind_rows(all_upstream_methyl) %>%
  left_join(meta %>% select(sample_id, phenotype, subgroup), by = "sample_id")

message(sprintf("  Total CDS sites: %d | upstream sites: %d",
                nrow(cds_methyl_df), nrow(upstream_methyl_df)))

# =============================================================================
# 5. DMG analysis: CDS methylation count and density, Wilcoxon + BH,
#    subgroup consistency filter
# =============================================================================
message("Running DMG analysis ...")

# Per-strain per-orthogroup CDS methylation count
cds_counts <- cds_methyl_df %>%
  group_by(sample_id, orthogroup) %>%
  summarise(count = n(), .groups = "drop")

# Full grid with zeros
full_grid_dmg <- expand_grid(
  sample_id  = all_sample_ids,
  orthogroup = core_orthogroups
) %>%
  left_join(cds_counts, by = c("sample_id", "orthogroup")) %>%
  mutate(count = replace_na(count, 0L)) %>%
  left_join(meta %>% select(sample_id, phenotype, subgroup), by = "sample_id")

# CDS length per orthogroup (mean across strains)
cds_lengths <- all_intervals %>%
  filter(orthogroup %in% core_orthogroups) %>%
  group_by(orthogroup) %>%
  summarise(mean_cds_length = mean(length_bp), .groups = "drop")

full_grid_dmg <- full_grid_dmg %>%
  left_join(cds_lengths, by = "orthogroup") %>%
  mutate(density = count / mean_cds_length)

# Join annotation
full_grid_dmg <- full_grid_dmg %>%
  left_join(
    ortho_long_core %>% distinct(orthogroup, annotation),
    by = "orthogroup"
  ) %>%
  group_by(orthogroup) %>%
  fill(annotation, .direction = "downup") %>%
  ungroup()

# Helper: subgroup consistency check
# Returns TRUE if every Phenotype_A subgroup mean > every Phenotype_B subgroup
# mean (or vice versa). Works with any number of subgroups.
# If SUBGROUP_COL is NULL, returns consistent = TRUE and direction from overall means.
check_subgroup_consistency <- function(df) {
  if (is.null(SUBGROUP_COL)) {
    overall_a <- mean(df$count[df$phenotype == PHENOTYPE_A], na.rm = TRUE)
    overall_b <- mean(df$count[df$phenotype == PHENOTYPE_B], na.rm = TRUE)
    direction <- if (overall_a > overall_b) paste(PHENOTYPE_A, ">", PHENOTYPE_B)
                 else if (overall_b > overall_a) paste(PHENOTYPE_B, ">", PHENOTYPE_A)
                 else "equal"
    return(list(consistent = TRUE, direction = direction))
  }

  subgroups_a <- unique(df$subgroup[df$phenotype == PHENOTYPE_A])
  subgroups_b <- unique(df$subgroup[df$phenotype == PHENOTYPE_B])

  means_a <- sapply(subgroups_a, function(sg)
    mean(df$count[df$subgroup == sg], na.rm = TRUE))
  means_b <- sapply(subgroups_b, function(sg)
    mean(df$count[df$subgroup == sg], na.rm = TRUE))

  means_a <- means_a[!is.nan(means_a)]
  means_b <- means_b[!is.nan(means_b)]

  if (length(means_a) == 0 || length(means_b) == 0)
    return(list(consistent = FALSE, direction = NA_character_))

  a_gt_b <- all(outer(means_a, means_b, ">"))
  b_gt_a <- all(outer(means_b, means_a, ">"))

  list(
    consistent = a_gt_b || b_gt_a,
    direction  = if (a_gt_b) paste(PHENOTYPE_A, ">", PHENOTYPE_B) else
                 if (b_gt_a) paste(PHENOTYPE_B, ">", PHENOTYPE_A) else "inconsistent"
  )
}

# Run Wilcoxon per orthogroup
run_wilcoxon <- function(grid_df) {
  grid_df %>%
    group_by(orthogroup, annotation) %>%
    summarise(
      n_phenotype_A        = sum(phenotype == PHENOTYPE_A, na.rm = TRUE),
      n_phenotype_B        = sum(phenotype == PHENOTYPE_B, na.rm = TRUE),
      mean_count_A         = mean(count[phenotype == PHENOTYPE_A],     na.rm = TRUE),
      mean_count_B         = mean(count[phenotype == PHENOTYPE_B],     na.rm = TRUE),
      median_count_A       = median(count[phenotype == PHENOTYPE_A],   na.rm = TRUE),
      median_count_B       = median(count[phenotype == PHENOTYPE_B],   na.rm = TRUE),
      mean_density_A       = mean(density[phenotype == PHENOTYPE_A],   na.rm = TRUE),
      mean_density_B       = mean(density[phenotype == PHENOTYPE_B],   na.rm = TRUE),
      # Per-subgroup means (one column per subgroup, labelled by subgroup value)
      !!!if (!is.null(SUBGROUP_COL)) {
        all_sgs <- unique(meta$subgroup)
        setNames(
          lapply(all_sgs, function(sg)
            mean(count[subgroup == sg], na.rm = TRUE)),
          paste0("mean_count_", gsub(" ", "_", all_sgs))
        )
      } else list(),
      p_count   = tryCatch(
        wilcox.test(count[phenotype == PHENOTYPE_A], count[phenotype == PHENOTYPE_B],
                    exact = FALSE)$p.value,
        error = function(e) NA_real_),
      p_density = tryCatch(
        wilcox.test(density[phenotype == PHENOTYPE_A], density[phenotype == PHENOTYPE_B],
                    exact = FALSE)$p.value,
        error = function(e) NA_real_),
      # Serovar consistency
      subgroup_consistent = check_subgroup_consistency(cur_data())$consistent,
      subgroup_direction  = check_subgroup_consistency(cur_data())$direction,
      .groups = "drop"
    ) %>%
    mutate(
      q_count        = p.adjust(p_count,   method = "BH"),
      q_density      = p.adjust(p_density, method = "BH"),
      log2fc_count   = log2((mean_count_A   + 1e-6) / (mean_count_B   + 1e-6)),
      log2fc_density = log2((mean_density_A + 1e-9) / (mean_density_B + 1e-9))
    )
}

dmg_results <- run_wilcoxon(full_grid_dmg) %>%
  arrange(p_count)

# subgroup columns are already named dynamically above

n_sig_raw <- sum(dmg_results$q_count < 0.05, na.rm = TRUE)
n_sig_consistent <- sum(dmg_results$q_count < 0.05 &
                        dmg_results$subgroup_consistent, na.rm = TRUE)
message(sprintf("  DMG: %d significant (q<0.05), %d pass subgroup consistency.",
                n_sig_raw, n_sig_consistent))

write_csv(dmg_results, OUTPUT_DMG)
message(sprintf("DMG results -> %s", OUTPUT_DMG))


# =============================================================================
# 7. DMP analysis: per-gene alignments, batched with checkpointing
# =============================================================================
message("Starting DMP analysis (batched) ...")

# Helper: map 0-based ungapped offsets to alignment columns
map_positions_to_cols <- function(aln_seq, positions) {
  chars    <- strsplit(aln_seq, "")[[1]]
  is_base  <- chars != "-"
  ungapped <- cumsum(is_base) - 1L
  result   <- integer(length(positions))
  for (j in seq_along(positions)) {
    cols      <- which(is_base & ungapped == positions[j])
    result[j] <- if (length(cols) > 0) cols[1] else NA_integer_
  }
  result
}

genomic_to_offset <- function(position, win_start, win_end, strand) {
  if (strand == "+") as.integer(position - win_start)
  else               as.integer(win_end   - position)
}

process_orthogroup <- function(og) {
  og_intervals <- all_intervals %>% filter(orthogroup == og)
  if (nrow(og_intervals) == 0) return(NULL)

  # Extract sequences (200bp upstream + full gene)
  seqs     <- list()
  seq_meta <- list()

  for (i in seq_len(nrow(og_intervals))) {
    sid   <- og_intervals$sample_id[i]
    fpath <- match_fasta(sid)
    if (is.na(fpath) || !file.exists(fpath)) next

    gc     <- og_intervals[i, ]
    genome <- tryCatch(readDNAStringSet(fpath), error = function(e) NULL)
    if (is.null(genome)) next

    contig     <- genome[which.max(width(genome))]
    contig_len <- as.integer(width(contig)[1])

    if (gc$strand == "+") {
      win_start <- max(1L, as.integer(gc$start) - UPSTREAM_BP)
      win_end   <- min(contig_len, as.integer(gc$end))
      gene_off  <- as.integer(gc$start) - win_start
    } else {
      win_start <- max(1L, as.integer(gc$start))
      win_end   <- min(contig_len, as.integer(gc$end) + UPSTREAM_BP)
      gene_off  <- as.integer(win_end - gc$end)
    }

    if (win_start >= win_end) next

    raw_seq <- subseq(contig[[1]], start = win_start, end = win_end)
    if (gc$strand == "-") raw_seq <- reverseComplement(raw_seq)

    seqs[[sid]]     <- raw_seq
    seq_meta[[sid]] <- list(win_start = win_start,
                            win_end   = win_end,
                            strand    = gc$strand,
                            gene_off  = gene_off)
  }

  if (length(seqs) < 3) return(NULL)

  # Align
  seq_set     <- DNAStringSet(seqs)
  aligned_set <- tryCatch(AlignSeqs(seq_set, verbose = FALSE),
                          error = function(e) NULL)
  if (is.null(aligned_set)) return(NULL)

  aln_strings <- as.character(aligned_set)
  aln_names   <- names(aligned_set)

  # Find ATG column (median across strains)
  atg_cols <- purrr::map_int(aln_names, function(sid) {
    em <- seq_meta[[sid]]
    if (is.null(em)) return(NA_integer_)
    cols <- map_positions_to_cols(aln_strings[sid], em$gene_off + 0L:2L)
    if (all(is.na(cols))) NA_integer_ else min(cols, na.rm = TRUE)
  })
  atg_col <- as.integer(median(atg_cols, na.rm = TRUE))
  if (is.na(atg_col) || atg_col <= 1L) return(NULL)

  upstream_cols <- seq_len(atg_col - 1L)
  if (length(upstream_cols) == 0) return(NULL)

  # Map upstream methylation to alignment columns per strain
  col_methyl_raw <- purrr::map_dfr(aln_names, function(sid) {
    em  <- seq_meta[[sid]]
    mdf <- upstream_methyl_df %>%
      filter(sample_id == sid, orthogroup == og)
    if (is.null(em) || nrow(mdf) == 0) return(NULL)

    offsets  <- genomic_to_offset(mdf$position,
                                  em$win_start, em$win_end, em$strand)
    aln_cols <- map_positions_to_cols(aln_strings[sid], offsets)

    tibble(
      sample_id = sid,
      aln_col   = aln_cols,
      mod_type  = mdf$mod_type
    ) %>% filter(!is.na(aln_col), aln_col %in% upstream_cols)
  })

  if (is.null(col_methyl_raw) || nrow(col_methyl_raw) == 0) return(NULL)
  if (!"sample_id" %in% colnames(col_methyl_raw)) return(NULL)

  col_methyl <- col_methyl_raw %>%
    left_join(meta %>% select(sample_id, phenotype), by = "sample_id")

  if (nrow(col_methyl) == 0) return(NULL)

  # Fisher test per column per mod_type
  run_fisher <- function(mod_filter) {
    mdf_sub <- if (!is.null(mod_filter))
      col_methyl %>% filter(mod_type == mod_filter)
    else
      col_methyl

    hpi_og <- intersect(meta$sample_id[meta$phenotype == PHENOTYPE_A],
                        og_intervals$sample_id)
    lpi_og <- intersect(meta$sample_id[meta$phenotype == PHENOTYPE_B],
                        og_intervals$sample_id)

    purrr::map_dfr(upstream_cols, function(col) {
      window_cols    <- seq(col - DMP_SHIFT_WINDOW,
                           col + DMP_SHIFT_WINDOW)
      methylated_sids <- mdf_sub %>%
        filter(aln_col %in% window_cols) %>%
        pull(sample_id) %>% unique()

      n_hpi_meth   <- sum(hpi_og %in% methylated_sids)
      n_lpi_meth   <- sum(lpi_og %in% methylated_sids)
      frac_hpi     <- n_hpi_meth / max(length(hpi_og), 1)
      frac_lpi     <- n_lpi_meth / max(length(lpi_og), 1)

      if (frac_hpi < DMP_METHYL_THRESH & frac_lpi < DMP_METHYL_THRESH)
        return(NULL)

      n_hpi_unmeth <- length(hpi_og) - n_hpi_meth
      n_lpi_unmeth <- length(lpi_og) - n_lpi_meth
      mat <- matrix(c(n_hpi_meth, n_lpi_meth,
                      n_hpi_unmeth, n_lpi_unmeth), nrow = 2)
      p <- tryCatch(fisher.test(mat)$p.value, error = function(e) NA_real_)

      tibble(
        orthogroup  = og,
        aln_col     = col,
        pos_rel_atg = col - atg_col,
        frac_A      = frac_hpi,
        frac_B      = frac_lpi,
        n_A_meth    = n_hpi_meth,
        n_B_meth    = n_lpi_meth,
        n_A_total   = length(hpi_og),
        n_B_total   = length(lpi_og),
        direction   = case_when(frac_hpi > frac_lpi ~ paste(PHENOTYPE_A, "> ", PHENOTYPE_B),
                                frac_lpi > frac_hpi ~ paste(PHENOTYPE_B, "> ", PHENOTYPE_A),
                                TRUE                ~ "equal"),
        p_value     = p,
        mod_type    = if (is.null(mod_filter)) "combined" else mod_filter
      )
    })
  }

  bind_rows(
    run_fisher("6mA"),
    run_fisher("5mC")
  )
}

# =============================================================================
# 8. Batched DMP processing with checkpointing
# =============================================================================
og_list         <- core_orthogroups
n_batches       <- ceiling(length(og_list) / BATCH_SIZE)
all_dmp_results <- list()

for (b in seq_len(n_batches)) {
  cp_file <- file.path(CHECKPOINT_DIR, sprintf("batch_%04d.rds", b))

  if (file.exists(cp_file)) {
    message(sprintf("  Batch %d/%d: loading from checkpoint.", b, n_batches))
    all_dmp_results[[b]] <- readRDS(cp_file)
    next
  }

  og_batch <- og_list[((b - 1) * BATCH_SIZE + 1):min(b * BATCH_SIZE,
                                                       length(og_list))]
  message(sprintf("  Batch %d/%d: processing %d orthogroups ...",
                  b, n_batches, length(og_batch)))

  batch_results <- purrr::map_dfr(og_batch, function(og) {
    tryCatch(process_orthogroup(og), error = function(e) {
      message(sprintf("    [ERROR] %s: %s", og, conditionMessage(e)))
      NULL
    })
  })

  saveRDS(batch_results, cp_file)
  all_dmp_results[[b]] <- batch_results
  message(sprintf("    -> %d candidate columns.",
                  if (is.null(batch_results)) 0 else nrow(batch_results)))
}

dmp_raw <- bind_rows(all_dmp_results)
message(sprintf("  Total candidate DMP columns: %d", nrow(dmp_raw)))

# =============================================================================
# 9. BH correction and adjacency flagging for DMPs
# =============================================================================
if (nrow(dmp_raw) == 0) {
  message("No DMP candidates found. Writing empty results.")
  tibble() %>% write_csv(OUTPUT_DMP)
} else {
  # BH correction across all tested columns per mod_type
  dmp_corrected <- dmp_raw %>%
    group_by(mod_type) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    filter(q_value < DMP_SIG_Q) %>%
    arrange(mod_type, orthogroup, aln_col)

  # Deduplicate: within each orthogroup+mod_type, assign adjacent significant
  # columns (within 3 cols of each other) to the same cluster, then keep only
  # the most significant column per cluster. This collapses the near-duplicate
  # hits that arise from the +-1 sliding window into a single representative.
  dedup_dmp <- function(df) {
    if (nrow(df) == 0) return(df)
    if (nrow(df) == 1) return(df)   # single row: nothing to deduplicate
    df <- df %>% arrange(aln_col)
    cluster    <- integer(nrow(df))
    cluster[1] <- 1L
    for (i in seq(2, nrow(df))) {
      prev <- df$aln_col[i - 1]
      curr <- df$aln_col[i]
      if (!is.na(prev) && !is.na(curr) &&
          curr - prev <= (DMP_SHIFT_WINDOW * 2 + 1)) {
        cluster[i] <- cluster[i - 1]
      } else {
        cluster[i] <- cluster[i - 1] + 1L
      }
    }
    df %>%
      mutate(cluster = cluster) %>%
      group_by(cluster) %>%
      slice_min(p_value, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      select(-cluster)
  }

  dmp_results <- dmp_corrected %>%
    group_by(mod_type, orthogroup) %>%
    group_modify(~ dedup_dmp(.x)) %>%
    ungroup() %>%
    left_join(
      pres_abs %>%
        select(1, 3) %>%
        setNames(c("orthogroup", "annotation")),
      by = "orthogroup"
    ) %>%
    select(mod_type, orthogroup, annotation, aln_col, pos_rel_atg,
           frac_A, frac_B, n_A_meth, n_B_meth,
           n_A_total, n_B_total, direction,
           p_value, q_value) %>%
    arrange(mod_type, q_value)

  write_csv(dmp_results, OUTPUT_DMP)
  message(sprintf("DMP results -> %s  (%d significant DMPs)",
                  OUTPUT_DMP, nrow(dmp_results)))

  for (mt in c("6mA", "5mC")) {
    sub <- dmp_results %>% filter(mod_type == mt)
    message(sprintf("  %s: %d DMPs across %d orthogroups",
                    mt, nrow(sub), n_distinct(sub$orthogroup)))
  }
}

message("\nDone.")
