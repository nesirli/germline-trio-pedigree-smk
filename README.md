# Rare-Disease Trio Analysis: Joint Genotyping, Phasing & De Novo Prioritization

*Proband–father–mother workflow with `GATK4` joint genotyping, `somalier` relatedness/sex QC, `WhatsHap` pedigree phasing, `slivar` inheritance-aware filtering (de novo, recessive, compound-het, X-linked), `Manta` SVs and `Ensembl VEP` annotation.*

---

## Overview

Sequencing the parents alongside an affected child turns millions of variants into a short list: inheritance patterns rule out most candidates, and de novo variants are a leading cause of severe developmental disorders. This repository builds a lockfile-reproducible **Snakemake + Pixi** trio workflow around the **GIAB Ashkenazi trio (HG002 son, HG003 father, HG004 mother)**:

1. **Per-sample Processing:** `fastp` → `BWA-MEM` → `MarkDuplicates` → `BQSR` → `mosdepth`.
2. **Joint Genotyping:** `HaplotypeCaller -ERC GVCF` per sample → `GenomicsDBImport` → `GenotypeGVCFs` → filtering.
3. **Pedigree QC:** `somalier` relatedness and sex checks against the `.ped` file to catch sample swaps.
4. **Phasing:** `WhatsHap` pedigree-aware phasing (`--ped`) to resolve compound heterozygotes.
5. **Inheritance Filtering:** `slivar` with gnomAD AF and quality expressions for de novo, autosomal recessive, compound-het and X-linked candidates.
6. **SVs & Annotation:** `Manta` per sample; `Ensembl VEP` (ClinVar, gnomAD, SpliceAI) on candidate variants.
7. **Analytical Validation:** `hap.py` per sample vs. GIAB v4.2.1, plus Mendelian-inconsistency rate.

---

## Pipeline Architecture

```text
FASTQ (HG002 + HG003 + HG004) + trio.ped
  │
  ▼
[fastp ─► BWA-MEM ─► MarkDuplicates ─► BQSR]  ×3 ──► [mosdepth + MultiQC]
  │                                     │
  ▼                                     ▼
[HaplotypeCaller GVCF] ×3          [somalier relate] ──► sex / relatedness QC
  │
  ▼
[GenomicsDBImport ─► GenotypeGVCFs ─► filter]
  │
  ▼
[WhatsHap --ped phasing] ──► [slivar: de novo · AR · comp-het · X-linked]
  │                                     │
  ▼                                     ▼
[hap.py vs GIAB v4.2.1]           [VEP annotation] + [Manta SVs]
                                        │
                                        ▼
                         [Quarto Rare-Disease Candidate Report]
```

---

## Analytical Validation (GIAB Ashkenazi Trio)

*Benchmark metrics will be populated upon completion of Phase 3 validation.*

| Sample | Variant Class | Truth Set | Precision | Recall | F1-Score | Tool |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **HG002** | SNV / Indel | GIAB v4.2.1 | *TBD* | *TBD* | *TBD* | `hap.py` |
| **HG003** | SNV / Indel | GIAB v4.2.1 | *TBD* | *TBD* | *TBD* | `hap.py` |
| **HG004** | SNV / Indel | GIAB v4.2.1 | *TBD* | *TBD* | *TBD* | `hap.py` |
| **Trio** | Mendelian errors | — | *TBD* (% inconsistent sites) | | | `bcftools +mendelian2` |
| **Trio** | Candidate de novo SNVs | — | *TBD* (count; expect tens per genome after filtering) | | | `slivar` |

---

## Project Roadmap & TODOs

### Phase 0: Pixi Environment & Task Setup
- [x] `pixi.toml` + `pixi.lock` with `default` (Snakemake, BWA, GATK4, somalier, WhatsHap, slivar), `legacy-py2` (`manta`, `hap.py`), `annotation` (`ensembl-vep`) and `report` environments. Check `pixi.toml` for linux-64-only environments.
- [ ] Call tools from non-default environments via `pixi run -e <env> <tool>` inside rules.

### Phase 1: Dataset & Reference Setup
- [ ] `GRCh38` reference + indices; GATK known-sites for BQSR.
- [ ] GIAB HG002/HG003/HG004 Illumina FASTQs (GIAB FTP / AWS Open Data); write `config/trio.ped`.
  - [ ] *Test profile:* downsample to `chr20` for all three samples.
- [ ] GIAB v4.2.1 benchmark VCF + BED for each sample.
- [ ] `somalier` sites file; `slivar` gnomAD zip (`gnomad.hg38.genomes.v3.fix.zip`); VEP offline cache.

### Phase 2: Core Snakemake Pipeline
- [ ] **`align_qc.smk`** (per sample) and **`gvcf.smk`** (`HaplotypeCaller -ERC GVCF`).
- [ ] **`joint.smk`:** `GenomicsDBImport` → `GenotypeGVCFs` → hard filters → `bcftools norm`.
- [ ] **`pedigree_qc.smk`:** `somalier extract` → `somalier relate --ped`; fail fast on a sex or relatedness mismatch.
- [ ] **`phase.smk`:** `whatshap phase --ped` with all three BAMs; `whatshap stats`.
- [ ] **`inheritance.smk`:** `slivar expr --family-expr` for `denovo`, `x_denovo`, `recessive`, `x_recessive`; `slivar compound-hets`.
- [ ] **`sv.smk`:** Manta per sample; flag SVs absent in both parents.
- [ ] **`annotate.smk`:** VEP on the slivar candidates.

### Phase 3: Validation & Reporting
- [ ] **`benchmark.smk`:** `hap.py` per sample; Mendelian error rate (`bcftools +mendelian2`).
- [ ] **Quarto report:** pedigree QC, phasing stats, candidate tables per inheritance mode, IGV-style trio snapshots for top de novo calls.

---

## Repository Structure

```text
germline-trio-pedigree-smk/
├── pixi.toml / pixi.lock
├── config/  (config.yaml, config_test.yaml, trio.ped)
├── workflow/
│   ├── Snakefile
│   ├── rules/   (align_qc, gvcf, joint, pedigree_qc, phase, inheritance, sv, annotate, benchmark, report)
│   └── scripts/
└── README.md
```

---

## Quick Start (Target Interface)

```bash
git clone https://github.com/nesirli/germline-trio-pedigree-smk.git
cd germline-trio-pedigree-smk
pixi install --all
pixi run dry-run
pixi run test
```

---

## Disclaimer
Built for bioinformatics learning, portfolio demonstration and research benchmarking with public GIAB data. Not validated for clinical diagnostic use.
