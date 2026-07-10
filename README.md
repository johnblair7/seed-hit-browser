# seed-finder-tss

Streamlit app and local precompute pipeline for PAM-proximal CRISPRi seed
matches in hg38 TSS windows.

## Search definition

- Reference genome: hg38
- Window: transcript TSS +/- 2500 bp
- PAM: SpCas9 NGG
- Guide length: 20 bp
- Seed: last k bases of the guide, immediately preceding the PAM
- Seed lengths: 8 through 20
- Matching: exact seed matches only

## Local setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Build the final hg38 TSS-window reference

This project is set up for GENCODE human Release 50 on GRCh38/GRCh38.p14.
Download and unpack the matching FASTA/GTF with:

```bash
./download_hg38_refs.sh
```

Then create the expanded TSS-window FASTA:

```bash
python prepare_tss_windows.py \
  --genome-fa refs/GRCh38.primary_assembly.genome.fa \
  --gtf refs/gencode.v50.annotation.gtf \
  --window-bp 2500 \
  --output-fa refs/promoter_trim_5000_pad23.fa.gz \
  --output-tss refs/tss_table.tsv
```

Then build the SQLite seed index:

```bash
python build_seed_index.py \
  --promoter-fa refs/promoter_trim_5000_pad23.fa.gz \
  --tss-table refs/tss_table.tsv \
  --output refs/seed_index.hg38.tss2500.sqlite \
  --tss-window-bp 2500
```

## Run the app

```bash
streamlit run seed_finder_app.py
```

The app will use `refs/seed_index.hg38.tss2500.sqlite` when present. For local
smoke testing, it can also use `refs/seed_index.hg38.current.sqlite`, which is
not the final expanded TSS +/- 2500 bp reference.

## Browse Seed Hits

Use the transcript-TSS 12-20 seed-hit browser to search by target gene, guide ID,
guide sequence, or hit/promoter gene:

```bash
streamlit run seed_hit_browser_app.py
```

The browser reads:

```text
outputs/guestlist_seed_hits.hg38_transcript_tss2500.longest_seed12_20.csv.gz
```

It returns guide IDs, guide sequences, longest seed lengths, seed sequences,
promoter genes, TSS distances, protospacer/PAM coordinates, UCSC links, and DE
columns when the DE table is present.

### Hosting

The Render config launches the seed-hit browser:

```bash
streamlit run seed_hit_browser_app.py --server.address 0.0.0.0 --server.port $PORT
```

Make sure the hosted repo includes:

```text
outputs/guestlist_seed_hits.hg38_transcript_tss2500.longest_seed12_20.csv.gz
```

That gzipped hit table is currently much smaller than the raw nested seed table.
Include the DE TSV in `outputs/` as well if you want the browser to show DE
columns.

## Batch count a guide list

For expression overlays, use the coordinate-level 12-20 seed hit table. It scans
merged transcript-TSS windows directly from hg38, avoids duplicate counting from
overlapping per-transcript windows, and records the nearest promoter gene for
each hit.

Build the transcript TSS table:

```bash
python build_tss_table.py \
  --gtf refs/gencode.v50.annotation.gtf \
  --feature transcript \
  --output refs/tss_table.transcript_tss.tsv
```

Build the transcript-aware coordinate table:

```bash
python batch_seed_hits_from_genome.py \
  --guides /Users/john/Desktop/TargetFinder/GuestList.csv \
  --genome-fa refs/GRCh38.primary_assembly.genome.fa \
  --tss-table refs/tss_table.transcript_tss.tsv \
  --output outputs/guestlist_seed_hits.hg38_transcript_tss2500.seed12_20.csv.gz \
  --tss-window-bp 2500 \
  --min-seed 12 \
  --max-seed 20
```

Collapse nested seed rows to the longest seed per guide/site/promoter-gene hit:

```bash
python collapse_seed_hits_longest.py
```

The 12-20 summary table can be derived from that hit table:

```text
outputs/guestlist_seed_counts.hg38_transcript_tss2500.seed12_20.csv
```

The older gene-level `guestlist_seed_counts.hg38_tss2500.csv` and
`guestlist_seed_hits.hg38_tss2500.seed12_20.csv.gz` files are superseded by this
transcript-TSS workflow.

## Per-guide seed-target DE in Seurat

Use `scripts/run_guide_seed_de.R` to calculate guide-vs-non-targeting DE only
for genes with seed matches of length 12-20.

Create an object index CSV with one row per guide:

```csv
guide_ID,object_path
AAAS_1,/path/to/seurat_object_01.rds
A1BG_2,/path/to/seurat_object_01.rds
```

Then run:

```bash
Rscript scripts/run_guide_seed_de.R \
  --seed_hits outputs/guestlist_seed_hits.hg38_transcript_tss2500.seed12_20.csv.gz \
  --object_index /path/to/seurat_object_index.csv \
  --output outputs/guide_seed_de.hg38_transcript_tss2500.seed12_20.tsv.gz \
  --guide_col guide_ID \
  --object_col object_path \
  --meta_guide_col guide_ID \
  --nt_label NT \
  --assay RNA \
  --slot data \
  --min_cells 10
```

On the server you described, first inspect the index:

```bash
bins_dir="/brahms/blairj/VIP_seq/FlexV2_ultima/bins_merged"
index_file="${bins_dir}/perturbation_bins_index.csv"

Rscript scripts/inspect_seurat_index.R "${index_file}"
```

Your current index has `gene` and `bin` columns. Preview the inferred object
paths before running DE:

```bash
Rscript scripts/preview_gene_bin_index.R "${index_file}" "${bins_dir}" ".rds"
```

If the printed object paths do not exist, change the suffix argument to match
the Seurat object filenames.

Then run DE:

```bash
Rscript scripts/run_guide_seed_de.R \
  --seed_hits outputs/guestlist_seed_hits.hg38_transcript_tss2500.seed12_20.csv.gz \
  --object_index "${index_file}" \
  --bins_dir "${bins_dir}" \
  --output outputs/guide_seed_de.hg38_transcript_tss2500.seed12_20.tsv.gz \
  --index_mode gene_bin \
  --gene_col gene \
  --bin_col bin \
  --object_suffix .rds \
  --meta_guide_col guide_ID \
  --guide_name_style g_style \
  --nt_label NT \
  --assay RNA \
  --slot data \
  --min_cells 10
```

The Seurat metadata column named by `--meta_guide_col` must contain both the
guide IDs and the non-targeting label. Use `--guide_name_style g_style` when the
seed-hit table uses `GENE_1` but the Seurat metadata uses `GENEg1`. Genes absent
from the Flex expression matrix are kept in the output with
`de_status = gene_not_in_expression_matrix`.

For the FlexV2 server data, prefer the bin-parallel scripts:

```bash
# Upload these to /brahms/blairj/VIP_seq/FlexV2_ultima:
#   run_guide_seed_de_flexv2_one_bin.R
#   run_flexv2_de_all_bins.sh
#   merge_flexv2_de_bins.R

cd /brahms/blairj/VIP_seq/FlexV2_ultima

# test one bin
Rscript run_guide_seed_de_flexv2_one_bin.R bin1

# run all bins with four concurrent R jobs
MAX_JOBS=4 bash run_flexv2_de_all_bins.sh

# merge per-bin outputs into one TSV
Rscript merge_flexv2_de_bins.R
```

For a large guide list, the targeted FASTA scan is still useful for quick smoke
tests. It counts only seed sequences present in the input guides and avoids
creating a huge coordinate-level index.

Current bundled lite reference smoke test:

```bash
python batch_seed_counts_from_fasta.py \
  --guides /Users/john/Desktop/TargetFinder/GuestList.csv \
  --promoter-fa refs/promoter_trim_2000_pad23.fa.gz \
  --tss-table refs/tss_table.tsv \
  --output outputs/guestlist_seed_counts.current_lite_reference.csv \
  --tss-window-bp 1000
```

Final hg38 TSS +/- 2500 bp run, after creating `promoter_trim_5000_pad23.fa.gz`:

```bash
python batch_seed_counts_from_fasta.py \
  --guides /Users/john/Desktop/TargetFinder/GuestList.csv \
  --promoter-fa refs/promoter_trim_5000_pad23.fa.gz \
  --tss-table refs/tss_table.tsv \
  --output outputs/guestlist_seed_counts.hg38_tss2500.csv \
  --tss-window-bp 2500
```
