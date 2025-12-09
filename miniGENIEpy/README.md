# miniGENIE

miniGENIE is a Python package for generating annotated minigene construct tables and Excel reports from input FASTA, fusion, expression, and BLAST data.

## Installation

### 1. Clone the repository

```bash
git clone https://github.com/icbi-lab/minigenie.git
cd miniGENIE/miniGENIEpy/
```


### 3. Install miniGENIE locally

While inside the **miniGENIE** directory, run:

```bash
pip install .
```

This installs the package in your current Python environment.

## Usage

### Command-line Interface (CLI)

miniGENIE provides a command-line tool `minigenie` with two main subcommands:

---

## `minigenie` (base command)

```
minigenie [-h] {minigenes,minigenes_from_fasta} ...
```

Pipeline for generating nucleotide sequences for minigenes.

### Subcommands:

* **`minigenes`** – Generate nucleotide sequences for minigenes from Mutations and Fusions using pVACseq sliding window and backtranslation.
* **`minigenes_from_fasta`** – Generate nucleotide sequences for minigenes from a single protein FASTA file.

---

## `minigenes` subcommand usage

```
minigenie minigenes \
  --SampleSheet SAMPLESHEET \
  --output_dir OUTPUT_DIR \
  [--flank FLANK] \
  [--workdir WORKDIR] \
  [--blast_peptide_length BLAST_PEPTIDE_LENGTH] \
  [--insert_length INSERT_LENGTH] \
  [--step_size STEP_SIZE] \
  --ref_prot REF_PROT \
  [--motiv_filter MOTIV_FILTER] \
  [--optimize_codon] \
  [--barcodes BARCODES] \
  [--input_tsv INPUT_TSV]
```

### Arguments:

* `--SampleSheet, -S` — CSV with columns: `sample_id`, `vcf` (optional: `phased_vcf`, `input_TSV`)
* `--output_dir, -O` — Output directory
* `--flank, -F` — Length of 3' overhang in provided AA FASTA (default depends on input)
* `--workdir, -w` — Directory for intermediate files (default: created inside output)
* `--blast_peptide_length, -Bl` — Range of peptide chunk lengths to BLAST (default: `8-11`)
* `--insert_length, -I` — AA length of minigene (default: `31`)
* `--step_size, -s` — Sliding window step size (default: `5`)
* `--ref_prot, -rp` — Comma-separated list of reference BLAST databases
* `--motiv_filter, -MF` — CSV with column `Sequence` listing unwanted nucleotide motifs
* `--optimize_codon, -oc` — Apply codon optimization
* `--barcodes, -BC` — File with one barcode per line
* `--input_tsv` — pVACseq TSV file for filtering input VCF

---

## `minigenes_from_fasta` subcommand usage

```
minigenie minigenes_from_fasta \
  --fasta FASTA \
  --output_dir OUTPUT_DIR \
  [--flank FLANK] \
  [--step_size STEP_SIZE] \
  [--insert_length INSERT_LENGTH] \
  [--barcodes BARCODES] \
  [--workdir WORKDIR] \
  [--sample_id SAMPLE_ID] \
  [--optimize_codon] \
  [--motiv_filter MOTIV_FILTER]
```

### Arguments:

* `--fasta, -faa` — Input protein FASTA file
* `--output_dir, -O` — Output directory
* `--flank, -F` — Flanking sequence length (default: `15`)
* `--step_size, -s` — Sliding window step size (default: `1`)
* `--insert_length, -I` — Length of minigene AA sequence (default: `31`)
* `--barcodes, -BC` — File with barcode sequences
* `--workdir, -w` — Directory for intermediate files (default: created inside output)
* `--sample_id, -ID` — Sample identifier
* `--optimize_codon, -oc` — Apply codon optimization
* `--motiv_filter, -MF` — CSV listing motifs to avoid

(Describe usage here.)

## License

Copyright 2025 Institute of Bioinformatics, Medical University of Innsbruck

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the “Software”), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
