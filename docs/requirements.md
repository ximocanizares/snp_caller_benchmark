# External requirements

What a machine needs besides this repository and a study, where each piece
comes from, where it runs, and how it is pinned.

## Programs and images

| Requirement | Source | Runs on | Pin |
| --- | --- | --- | --- |
| podman | host package | host | none |
| Python 3.13.12 | host (the study's `.venv`); the image's base, `python:3.13.12-slim` | both | `requires-python = "==3.13.12"`; the base image by digest |
| uv | host; in the image, `pip install uv` | both | host: unpinned; image: 0.13.7, by wheel hash |
| git | host; image apt | both | host: none; image: its Debian package |
| Development image `localhost/snp-pipeline:py3.13.12` | this repository's `Containerfile` ([container.md](container.md)) | -- | base images by digest, Debian packages from a dated snapshot at exact versions ([what is pinned](container.md#what-is-pinned)); labelled with the toolkit commit it was built from and the pop_var_caller commit it compiled |
| bcftools, samtools, tabix | image apt; host `PATH` | both | the image's Debian packages (1.21); the host's own (1.24 on the reference machine) |
| freebayes | image apt | container | Debian package 1.3.9-1 (its `--version` says v1.3.8) |
| minimap2 | image apt | container | 2.27 (Debian package) |
| GATK | image, from the GATK GitHub release | container | 4.6.2.0 (`GATK_VERSION`), SHA-256 checked |
| GLnexus | image, `glnexus_cli` from the GLnexus GitHub release | container | 1.4.1 (`GLNEXUS_VERSION`), SHA-256 checked |
| OpenJDK | image apt | container | 21 (for GATK; Debian package) |
| Rust toolchain | image, rustup | container | 1.98.0 with rustfmt and clippy (`RUST_TOOLCHAIN`), what pop_var_caller's `rust-toolchain.toml` names; join_per_sample no longer compiles with it |
| hap.py and RTG vcfeval | `docker.io/jmcdani20/hap.py:v0.3.12` | host podman | coverage benchmark: tag only (`--happy-image`); population benchmark: by digest, with its `rtg version` (RTG Tools 3.10.1), in the run config's `comparison.happy.image` ([population.md](population.md#per-sample-comparison-with-happy)) |
| DeepVariant | `docker.io/google/deepvariant:1.10.0` | host podman | tag; pull it first: `podman pull docker.io/google/deepvariant:1.10.0` |
| HipSTR | `quay.io/biocontainers/hipstr:0.7--hcf09f9e_1` | host podman | digest, in the HipSTR run config ([ssr_hipstr.md](ssr_hipstr.md)) |
| `pvc` (pop_var_caller, join_per_sample) | the image, compiled from `PVC_COMMIT` ([container.md](container.md#pop_var_caller)) | container, run by `run_join_per_sample.sh` | the commit, in `/usr/local/share/snp-caller-benchmark/pvc-commit` and the image label `snp-caller-benchmark.pvc-commit`, which a run checks agree and records; needs an x86-64-v3 CPU |
| A pop_var_caller checkout, `container.join_repo` | the `join_per_sample_vcfs` repository | container | used only by the indel-error trace and the HipSTR locus panel, which run its own build |
| GNU time | image apt (`time`) | container | 1.9 (Debian package); measures each caller's peak resident memory ([population.md](population.md#run-the-callers)) |
| Repeat catalog | `pvc repeat-catalog` ([callers.md](callers.md#the-repeat-catalog)) | container | bound to its exact reference; not portable |
| wget | host | host | `download_ftp_files.sh` and `download_1000_genomes_ibs` (the image has none) |
| md5sum | host | host | `download_ftp_files.sh` |

Host bcftools and container bcftools both normalize, so their versions can
differ between runs. In a GIAB run through the caller interface, DeepVariant's
normalization runs on the host and the other callers' in the container; a
population runner normalizes every caller's output on the host, and also
validates, concatenates and indexes there. A GIAB run's bcftools version is in
its `normalized.vcf.gz` header (`##bcftools_normVersion`); the population
normalization writes no version into the VCF (`--no-version`), and it is
recorded in the manifests: the renormalization's `normalization` block and the
bundle.

## Which stages run where

- **Host**, from the study root: everything that starts a caller or a
  container -- `run_caller.sh` and the caller wrappers, the coverage robustness
  and repeatability runners, the population runners, hap.py
  (`run_coverage_benchmarks.py`, `run_pop_happy_comparison.py`), HipSTR
  (`hipstr_matrix`, `run_hipstr`), the HipSTR loci build, the INDEL error
  trace -- and the dashboard launchers.
  The population runners and DeepVariant's managed runs also validate,
  concatenate, normalize and index with the host's samtools, bcftools and
  tabix, which must be on its `PATH`.
- **Container** (`podman exec snp-pipeline-dev ...`): the callers themselves,
  alignment subsampling and extraction (samtools), and the table builders that
  call bcftools, as the reference study runs them.

## Where the datasets come from

The toolkit downloads none of these by default; a study fetches what it uses
and declares where it put each file in its machine configuration.

### GIAB (Ashkenazim trio, GRCh38)

| Data | Location |
| --- | --- |
| Small-variant benchmark v4.2.1 (VCF, confident BED, `_noinconsistent` BED), per sample | `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/<sample dir>/NISTv4.2.1/GRCh38/`, where `<sample dir>` is `HG002_NA24385_son`, `HG003_NA24149_father` or `HG004_NA24143_mother` |
| Illumina 300x alignments | `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam` (likewise `HG003_NA24149_father/NIST_HiSeq_HG003_Homogeneity-12389378/` and `HG004_NA24143_mother/NIST_HiSeq_HG004_Homogeneity-14572558/`) |
| Genome stratifications | `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/` (one directory per version) |
| HG002 Tandem-Repeat benchmark v1.0.1 | `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/TandemRepeats_v1.0/GRCh38/` (`HG002_GRCh38_TandemRepeats_v1.0.1.vcf.gz`, `..._Tier1.bed.gz`) |
| GRCh38 analysis set (no alt, with hs38d1 decoys) | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz` |

### 1000 Genomes (high coverage, GRCh38)

| Data | Location |
| --- | --- |
| Population metadata and sequence indexes (`20130606_g1k_3202_samples_ped_population.txt`, `1000G_2504_high_coverage.sequence.index`, `1000G_698_related_high_coverage.sequence.index`) | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/` |
| Per-sample CRAMs | the URLs and MD5s listed in those sequence indexes; [downloads.md](downloads.md) fetches one population's |
| Reference the CRAMs are encoded against | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa` |
| Per-chromosome small-variant callsets (the population reference callset) | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_<chrom>.recalibrated_variants.vcf.gz` |
| Structural variants and CNVs (phase 3, lifted to GRCh38) | `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/integrated_sv_map/supporting/GRCh38_positions/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.vcf.gz` |

Every location above answered when this page was written. Pin what you
download: a region file's checksum and extent go in the study's
`config/intervals.manifest.yaml`, and the download helpers verify MD5s where
the source publishes them.
