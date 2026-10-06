# Downloads

Where the public datasets live is listed in
[requirements.md](requirements.md#where-the-datasets-come-from). Two helpers
fetch them. Neither has a default location: where files go is the study's to
say, and the machine configuration then names them.

## One population's 1000 Genomes CRAMs

`snp_pipeline.download_1000_genomes_ibs` downloads every high-coverage CRAM of
one population (`--population`), verifies each against the MD5 its sequence
index publishes, and indexes it with `samtools`. Run it on the host, from the study
root: it needs `wget` and `samtools`, and the development image has no `wget`.

```bash
uv run python -m snp_pipeline.download_1000_genomes_ibs \
  --metadata-dir <metadata directory> \
  --output-dir <CRAM directory> \
  --population <population> \
  --threads 8
```

- `--metadata-dir` holds the three files the 1000 Genomes high-coverage
  collection publishes beside its data:
  `20130606_g1k_3202_samples_ped_population.txt`,
  `1000G_2504_high_coverage.sequence.index` and
  `1000G_698_related_high_coverage.sequence.index`. The sample list comes from
  the first (the samples whose `Population` is `--population`, e.g. `IBS`),
  the URLs and MD5s from the other two.
- `--output-dir` receives `<file>.cram`, its `.crai` and a `.md5` sidecar per
  sample. The helper cannot run in the development container, which has no
  `wget`.
- A CRAM already present with the expected MD5 is not downloaded again; its
  CRAI is rebuilt if it is missing or older than the CRAM, and always after a
  download. A download goes to `<file>.cram.part` (resumed with `wget -c`) and
  is renamed only once its MD5 matches. `--retries` (default 3) is how many
  times one sample's download and indexing is attempted, `--timeout`
  (seconds, default 60) is `wget`'s, and `--threads` is passed to
  `samtools index`.
- A sample that fails does not stop the others; the command exits 1 naming
  how many failed.
- `--dry-run` lists each CRAM it would fetch -- sample, MD5, URL and
  destination -- and stops without downloading, indexing or writing anything.

`--metadata-dir`, `--output-dir` and `--population` are required; none has a
default.

## A list of files: `download_ftp_files.sh`

`scripts/download_ftp_files.sh` downloads a list of FTP or HTTP files, retrying
each and checking its MD5 when one is given.

```bash
../snp_caller_benchmark/scripts/download_ftp_files.sh <list file> <download directory>
```

The list has one file per line: the URL, then, optionally, a **tab** and the
file's MD5. Blank lines and lines starting with `#` are skipped. The format
(the shipped [`scripts/downloads.example.txt`](../scripts/downloads.example.txt)
has its example lines commented out):

```text
# With an MD5:
ftp://ftp.example.org/path/file1.tar.gz	d41d8cd98f00b204e9800998ecf8427e
# Without one, the URL alone:
ftp://ftp.example.org/path/file2.vcf.gz
```

The separator must be a tab, not spaces.

For each line it:

1. skips the file when `<directory>/<file name>` is already there and its MD5
   matches the listed one (the file name is the URL's last component, without
   a query string). Without an MD5 nothing says a file already there is
   complete, so it is downloaded again and replaced;
2. downloads with `wget -q --timeout=300` into a temporary file beside the
   destination, `<directory>/<file name>.tmp.<random>`;
3. rejects an empty download;
4. with an MD5, compares it with `md5sum` of the download and rejects a
   mismatch; without one, accepts any non-empty file;
5. renames the accepted file to `<directory>/<file name>`, or deletes the
   temporary file and retries, up to 3 attempts, 5 seconds apart.

After the loop it checks every listed file that did not already fail --
present, and matching its MD5 when one is given and was not checked during
this run -- and prints a summary of files downloaded, files already present
and errors, listing each failure once with its URL and cause. It exits 0 when
every file is present and verified, 1 otherwise. It creates the download
directory if it does not exist.

`DOWNLOAD_MAX_RETRIES` (default 3), `DOWNLOAD_TIMEOUT` (seconds, default 300)
and `DOWNLOAD_RETRY_DELAY` (seconds, default 5) override the attempts, `wget`'s
timeout and the pause between attempts.

It needs `bash` 4 or later, `wget` and `md5sum`, so run it on the host.

If an MD5 never matches, the server may be serving a different file than the
listed checksum describes, or the checksum is wrong. If downloads time out,
large files may need a longer `DOWNLOAD_TIMEOUT`.
