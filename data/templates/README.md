# Configuration Templates

This folder contains TSV templates for the configuration files required by the RNAChromatin pipeline.

## How to Use

1. Copy the relevant template files to your working directory
2. Edit the files with your data
3. Save as Excel (.xlsx) or keep as TSV (.tsv)

## Template Files

| Template | Save As | Description |
|----------|---------|-------------|
| `config_template.tsv` | `input/config.xlsx` | Species-specific paths (genomes, indices, blacklists) |
| `gsm_table_template.tsv` | `input/sample_table.xlsx` | Sample metadata from GEO |
| `probes_template.tsv` | `input/probes.xlsx` | Probe sequences for each study |
| `published_peaks_template.tsv` | `input/published_peaks_input.xlsx` | For analyzing published peak files |

## Notes

- The pipeline can read both `.xlsx` (Excel) and `.tsv` files
- TSV files use tab characters as delimiters
- Lines starting with `#` are comments and will be ignored
- Replace example paths with your actual file paths
- `NA` should be used for missing/not applicable values

## Column Descriptions

See the comments at the top of each template file for detailed column descriptions.

## Workflow

1. **First time setup**: Create `config.xlsx` with paths to your reference files
2. **For each study**:
   - Run `data_preparation.R` to download SRA metadata
   - Curate the output to create `sample_table.xlsx`
   - Add probe sequences to `probes.xlsx`
3. **For published peaks**: Create `published_peaks_input.xlsx` if analyzing external peak files
