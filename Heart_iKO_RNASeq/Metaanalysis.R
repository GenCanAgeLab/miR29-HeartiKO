# Source R scripts ------

source("R/init.R") # Load libraries and multicore parameters
source("R/mmus_annotation.R")
source("R/DE_Bulk_analysis.R")
source("R/DE_CMspec_analysis.R")

# Import data  ---------------------

## Load RDS files  ---------------------

res_Bulk_MA <- readRDS(file = "Data/dds_shrinked_Bulk.rds") |>
  filter(gene_name != "Esr1") |>
  filter(gene_type == "protein_coding" & is.na(tag))

res_CMspec_MA <- readRDS(file = "Data/dds_shrinked_CMspec.rds") |>
  filter(gene_name != "Esr1") |>
  filter(gene_type == "protein_coding" & is.na(tag))

res_Bulk <- readRDS(file = "Data/Results_Bulk.rds")
res_CMspec <- readRDS(file = "Data/Results_CMspec.rds")

vsd_Bulk <- readRDS(file = "Data/vsd_Bulk.rds")
vsd_CMspec <- readRDS(file = "Data/vsd_CMspec.rds")

# Stats

totalGenes <- length(res_CMspec$gene_id)
res_CMspec |>
  filter(padj < 0.05) |>
  group_by(sign(log2FoldChange)) |>
  summarize(
    n = n(),
    perc = n / totalGenes * 100
  )

# MA plot  ---------------------

plotMA <- function(shrinkedRes) {
  shrinkedRes <- shrinkedRes |>
    mutate(signif = if_else(padj < 0.05, TRUE, FALSE, missing = FALSE))

  ggplot(
    shrinkedRes,
    aes(
      x = log2(baseMean),
      y = log2FoldChange,
      color = signif,
      label = gene_name
    )
  ) +
    geom_point(shape = 16) +
    geom_label_repel(
      data = shrinkedRes |>
        filter(padj < 0.05) |>
        slice_min(padj, n = 10) |>
        ungroup(),
      max.overlaps = Inf
    ) +
    scale_color_manual(values = c("grey", "black")) +
    labs(x = " log2 mean expression", y = "log2FC") +
    theme_bw()
}

pdf(file = "Out/MA_plots_print.pdf", width = 5, height = 3)

lapply(list(res_Bulk_MA, res_CMspec_MA), plotMA)

dev.off()

# GSEA  ---------------------------

## Load GMTs  ---------------------

mouseHallmarks <- gmtPathways(
  "/data/genomes/MsigDB/mh.all.v2023.2.Mm.symbols.gmt"
)
mouseWP <- gmtPathways(
  "/data/genomes/MsigDB/m2.cp.wikipathways.v2024.1.Mm.symbols.gmt"
)

## Rank  ---------------------

Rank_Bulk <- res_Bulk |>
  filter(gene_name != "Esr1") |> #Delete Estrogen receptor, as it is an artifact
  drop_na(pvalue, log2FoldChange, gene_name) |> #  CollapsePathways fails if NA gene names are present
  arrange(desc(stat)) |>
  distinct(gene_name, .keep_all = T) |>
  pull(stat, name = gene_name)

Rank_CMspec <- res_CMspec |>
  filter(gene_name != "Esr1") |> #Delete Estrogen receptor, as it is an artifact
  drop_na(pvalue, log2FoldChange, gene_name) |> #  CollapsePathways fails if NA gene names are present
  arrange(desc(stat)) |>
  distinct(gene_name, .keep_all = T) |>
  pull(stat, name = gene_name)

set.seed(42) # Fix seed!

GSEA_H_Bulk <- fgsea(mouseHallmarks, Rank_Bulk, nproc = 1) |>
  filter(padj < 0.05) |>
  mutate(pathway = str_remove(pathway, "HALLMARK_")) |>
  mutate(pathway = str_replace_all(pathway, "_", " "))

GSEA_H_CMspec <- fgsea(mouseHallmarks, Rank_CMspec, nproc = 1) |>
  filter(padj < 0.05) |>
  mutate(pathway = str_remove(pathway, "HALLMARK_")) |>
  mutate(pathway = str_replace_all(pathway, "_", " "))

GSEA_WP_Bulk <- fgsea(mouseWP, Rank_Bulk, nproc = 1) |>
  filter(padj < 0.05) |>
  mutate(pathway = str_remove(pathway, "WP_")) |>
  filter(str_detect(
    pathway,
    "HYPERTROPHY|ELECTRON|RIBOSOMAL|OXIDATIVE_PHOSPHORYLATION"
  )) |>
  mutate(pathway = str_replace_all(pathway, "_", " "))

GSEA_WP_CMspec <- fgsea(mouseWP, Rank_CMspec, nproc = 1) |>
  filter(padj < 0.05) |>
  mutate(pathway = str_remove(pathway, "WP_")) |>
  filter(str_detect(
    pathway,
    "HYPERTROPHY|ELECTRON|RIBOSOMAL|OXIDATIVE_PHOSPHORYLATION"
  )) |>
  mutate(pathway = str_replace_all(pathway, "_", " "))

GSEA_H <- bind_rows(
  list(
    "Bulk" = GSEA_H_Bulk,
    "CM specific" = GSEA_H_CMspec
  ),
  .id = "Model"
)

GSEA_WP <- bind_rows(
  list(
    "Bulk" = GSEA_WP_Bulk,
    "CM specific" = GSEA_WP_CMspec
  ),
  .id = "Model"
)

GSEA <- bind_rows(
  list(
    "MSigDB" = GSEA_H,
    "WP" = GSEA_WP
  ),
  .id = "Database"
) |>
  # Only first 30 leading edge genes
  mutate(
    leadingEdge = map_chr(leadingEdge, ~ paste(head(.x, 30), collapse = ", "))
  )

write_tsv(GSEA, "Out/GSEA_df.tsv")

ggplot(
  GSEA,
  aes(
    x = NES,
    y = fct_reorder(pathway, NES),
    size = -log10(padj)
  )
) +
  geom_point() +
  labs(
    x = "Normalized enrichment score",
    y = "Pathways",
    fill = "Statistical\n significance"
  ) +
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey") +
  theme_classic() +
  xlim(-3.5, 2) +
  facet_grid(
    rows = vars(Database),
    cols = vars(Model),
    scales = "free_y",
    space = "free_y"
  )

ggsave(filename = "Out/GSEA_print.pdf", width = 7, height = 6)


########################################################################################

# Merge results file

## Merge res  ---------------------

resAll <- res_Bulk |>
  left_join(
    res_CMspec |>
      select(-miRDB_miRNA),
    suffix = c("_Bulk", "_CMspec"),
    by = join_by(
      gene_id,
      gene_name,
      gene_type,
      tag,
      TargetScan_nseed,
      miRDB_score,
      microT_miRNA,
      microT_score,
      isTarget
    )
  )

write_delim(resAll, file = "Out/results.tsv", delim = "\t")

# Individual files

write_tsv(res_Bulk, file = "Out/results_Bulk.tsv")
write_tsv(res_CMspec, file = "Out/results_CMspec.tsv")

# miR-29 target list ----

UP_targets <- resAll |>
  filter(isTarget) |>
  filter(padj_CMspec < 0.05 | padj_Bulk < 0.05) |>
  filter(log2FoldChange_CMspec > 0.5 | log2FoldChange_Bulk > 0.5)

write_tsv(UP_targets, "Out/miR_29_targets.tsv")
