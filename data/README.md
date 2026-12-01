# SpliceGraph data sources and model inputs

The signed public release uses published human observations, versioned reference transcripts and a GRCh38 sequence panel. Source rows retain publication and assay provenance. Published per-variant comparator scores stay in the rebuild workspace. The signed benchmark contains aggregate comparisons.

| Source | Purpose and reference |
|---|---|
| MFASS | Published assay eligibility and signed inclusion change. The primary release code reconstructs 27,733 author-eligible records, including 1,050 large-effect calls. 27,728 match the selected reference annotation. [GEO GSE120695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120695) |
| Wai | Adult blood targeted RNA, development and calibration. The published workbook is an attributed source. [Genetics in Medicine](https://doi.org/10.1038/s41436-020-0766-9) |
| Drost | Coordinates verified from Table S2 and outcomes and specimens joined from Table S1. Keep reporter-only and cord-blood assays outside the adult blood primary endpoint. [HGG Advances](https://doi.org/10.1016/j.xhgg.2025.100521) |
| Canson | Paired human patient RNA versus reporter observations. The normalized release preserves both results where the variant can be mapped. [Genome Medicine](https://doi.org/10.1186/s13073-026-01746-3) |
| Smith–Kitzman | External reporter challenge across held-out genes. The primary comparison uses exonic variants outside essential splice dinucleotides and scores from the authors. BRCA1 SGE RNA and mixed-assay clinical MLH1 are reported separately. [Genome Biology](https://doi.org/10.1186/s13059-023-03144-z) |
| Vex-seq | Signed inclusion changes for K562 and HepG2. Adamson et al. apply a CC0 waiver to article data unless otherwise stated. [Genome Biology](https://doi.org/10.1186/s13059-018-1437-x) |
| GENCODE and MANE | Nuclear GRCh38 transcript and junction annotation. [GENCODE 50](https://www.gencodegenes.org/human/release_50.html) · [MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) |
| GTEx SpliceMap | Tissue-specific reference PSI and median splice-site read counts for exact annotated junctions. Values are drawn from the MIT-licensed SpliceMaps accompanying Wagner et al. [Zenodo 6408906](https://doi.org/10.5281/zenodo.6408906) · [Publication](https://doi.org/10.1038/s41588-023-01373-3) |

Source snapshots, normalised annotations and metrics derive from independent formats with different versioning. Keep the source lock and release manifest together. If an upstream source changes bytes, the fetch command fails and leaves the last verified input in place. Rebuild with the archived copy or consciously review and version a new snapshot. The UCSC RefSeq Curated mirror may update its public file.

## Optional inputs

Predictor TSV header

```text
provider  version  variant  tissue  assay  score  source  terms  junction_left  junction_right  strand  event_type
```

Use tab separators, GRCh38 keys `CHROM:POS:REF:ALT`, pinned provider version, licensed source URL and a documented score mapping into [0, 1]. Tissue and assay may be `all` only for context-independent outputs. The junction columns are optional. They refer to flanking exon boundaries on the plus genomic coordinate axis. Store exact output provenance and native scores upstream when transformations are applied. Data adaptation and evaluated compatibility depend on a licensed provider export, especially for [AlphaGenome 2](https://www.alphagenomedocs.com/faqs.html) and [SpliceAI2](https://github.com/Illumina/SpliceAI2).

### Local provider inference

Install SpliceAI and its runtime in a separate licensed environment. Supply that environment's executable, a pinned GRCh38 FASTA, and the version and terms used for the run. The command validates each input against the signed reference release and passes standard variant columns to the executable. Its output preserves site coordinates and gain/loss scores. A single-site delta leaves the paired junction unset. See [Illumina's SpliceAI terms and CLI documentation](https://github.com/Illumina/SpliceAI).

```bash
splicegraph score-spliceai --vcf data/public_examples.vcf --output work/spliceai.tsv \
  --exec /path/to/spliceai --fasta /path/to/GRCh38.fa --fasta-sha256 <verified-sha256> \
  --provider-version 1.3.1 --terms "Academic research under the operator's SpliceAI terms"
```

Supply the TSV to `splicegraph benchmark --predictor-scores work/spliceai.tsv` and to `splicegraph release --predictor-scores work/spliceai.tsv` when the distribution terms permit it. Keep the model output, FASTA checksum and installed model version with the run manifest.

Coverage TSV header

```text
chrom  left  right  strand  tissue  samples  covered  min_reads  source
```

Use tab separators and the same one-based GRCh38 flanking exon boundaries. Count cohort samples with at least the declared reads for each annotated junction. Verify the source and the tissue before using a summary to route bulk RNA work. Reference PSI and median site read counts from SpliceMap remain separate, since they lack the per-sample fraction needed by the decision rule.

The public research release includes source summaries and selected measurements with attribution. Individual FASTA, VCF and supplementary workbooks remain upstream. The archive contains no pretrained external model weights, sample genotypes or private signing key.
