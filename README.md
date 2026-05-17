# GO Enrichment Analysis — NRF1 Target Genes

Given a list of genes with NRF1 binding sites in their promoters (from the Gene2Protein pipeline), this project asks: are those genes doing anything in particular, biologically? Gene Ontology (GO) enrichment analysis answers that question statistically.

## The Idea

If you randomly picked 4,000 genes from the genome, you'd expect them to cover all kinds of biological functions roughly in proportion to how common those functions are. But if NRF1 preferentially binds to genes involved in, say, cell cycle regulation, those GO terms will show up much more than expected by chance — and that enrichment is statistically detectable.

## What the Code Does

`go_enrichment.R` does the following:

1. Loads the gene list from `nrf1_genes.txt` (produced by the Gene2Protein pipeline)
2. Maps gene symbols to Entrez IDs using the `org.Hs.eg.db` annotation database
3. Runs GO enrichment for Biological Process terms using `clusterProfiler::enrichGO()` with a Benjamini-Hochberg adjusted p-value cutoff of 0.05
4. Saves the full results table as `go_results.csv`
5. Generates three visualizations:
   - **Dot plot** — top 20 enriched GO terms plotted by gene ratio and adjusted p-value
   - **Bar plot** — same terms shown as bars colored by significance
   - **cnetplot** — a gene-concept network showing which specific genes drive which GO terms

## How to Run

Run this from inside the `~/gene2protein/` directory in WSL (where `nrf1_genes.txt` lives), using the system R (not the conda R):

```bash
conda deactivate   # use system R, not conda's
cd ~/gene2protein
Rscript /mnt/c/Users/Abhi/Downloads/CBB_Assignments/GO_Enrichment/go_enrichment.R
```

## Results

The analysis finds ~300 enriched GO terms. The top hits cluster around:
- Chromosome segregation and nuclear division
- DNA double-strand break repair
- RNA splicing
- Cell cycle regulation

This makes biological sense — NRF1 is known to regulate genes involved in DNA replication and cell cycle progression, in addition to its well-known role in mitochondrial biogenesis.

## Files

```
GO_Enrichment/
├── go_enrichment.R    # Main R script — run this
├── nrf1_genes.txt     # Input: gene list from Gene2Protein (copy from ~/gene2protein/)
├── go_results.csv     # Output: full enrichment results table
├── go_dotplot.png     # Output: dot plot visualization
├── go_barplot.png     # Output: bar plot visualization
└── go_cnetplot.png    # Output: gene-concept network
```
