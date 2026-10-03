# `bcftools norm -a` attributes a genotype from a record to a later, unrelated record

`bcftools norm --atomize` writes different genotypes for the same record
depending on what preceded it in the stream. A sample that carries only an
insertion is reported as carrying a deletion it has nothing to do with, once an
unrelated record — on a different contig — is processed before it.

Reproduced on **bcftools 1.21** and **1.24**, under both `--atom-overlaps '*'`
and `--atom-overlaps .`.

## Why this lives in this repository

The IBS population pipeline normalizes with `bcftools norm -a` before it splits
multiallelic records, so that a haplotype caller's block substitutions are not
scored as misses against a reference that writes them as separate SNPs. That
makes this defect one this project has to defend against. The defence is
`snp_pipeline.pop_atomize`, which runs the atomize pass as a sequence of
bcftools processes that each end after a record able to leave the state behind
(see "Cause" below), and `pop_reference_tables.py`'s ploidy guard, which stays
as detection. The reproducer is kept so the cause can be re-checked against a
future bcftools rather than taken on trust, and so it can be sent upstream
unchanged.

## Files

Everything here is synthetic: two contigs of 26 and 51 bases, three samples.
No external reference and no real data are needed.

- `ref.fa`, `ref.fa.fai` — the two contigs
- `one_record.vcf` — the `ctg11` record alone
- `two_records.vcf` — a `ctg8` record, then the identical `ctg11` record

## Reproducing

```sh
for f in one_record two_records; do
  echo "== $f =="
  bcftools norm -f ref.fa -a --atom-overlaps '*' $f.vcf \
    | bcftools norm -f ref.fa -m -any \
    | awk -F'\t' '$1=="ctg11" && $4=="CGT" && $5=="C" {print $2, $4">"$5, "S3="$12}'
done
```

Output:

```
== one_record ==
5 CGT>C S3=0/0
5 CGT>C S3=0/0
== two_records ==
5 CGT>C S3=0/1
5 CGT>C S3=0/0
```

The first row is the one that changes. The second `norm -m -any` only splits;
the difference is already present in the `-a` output.

The two `CGT>C` rows are a second, separate observation from the same record,
and they are not the subject of this report: ALT1 and ALT2 are both two bases
shorter than the reference, so both atomize to that deletion, `-a` emits their
atoms at different offsets, and the left-alignment in the split pass slides both
onto the same anchor, where nothing re-merges them. One allele therefore ends up
as two records carrying complementary halves of its carriers. That behaviour is
the same with one record or two, so it is independent of the defect above.

## Why `0/0` is the right answer

The `ctg11` record is a `(GT)n` repeat with five ALTs. **S3 is `0/5`**, and ALT5
is `C(GT)20A` — two bases *longer* than the reference, an insertion. S3 has one
reference haplotype and one insertion haplotype, so it cannot carry the two-base
deletion `CGT>C`, which comes from ALT1 and ALT2.

Processed alone, bcftools agrees: S3 is `0/0` on that row and `0/1` on the
insertion row `C>CGT`, which is correct. Processed after the `ctg8` record, S3
becomes a carrier of the deletion as well — and of the eight-base deletion — so
one alternate haplotype appears to carry three different alleles at one
coordinate.

The two records share no coordinate, no allele and no contig.

## How it was found

In a 20-sample cohort callset the effect is not rare: 20 coordinates for one
caller and 13 for another became internally impossible, reaching a total ALT
dosage of 10 for a diploid sample at one coordinate. Normalizing one record at a
time gives the correct answer; per chromosome is not enough.

The invariant that detects it without recognising the bug: summing a sample's
ALT dosage across the alleles published at one coordinate must not exceed that
sample's ploidy. That count is zero before atomization and non-zero after it.

## Cause

`abuf.c`, identical in this respect from 1.21 (where `plen` arrived with the
fix for #2239, commit bc50873c95) to 1.24 and the development branch as of
2026-10. `_abuf_split` resets `buf->natoms` for every record but reuses the
`buf->atoms` array, and `_atomize_allele` fills a slot's `ref`, `alt`, `beg`,
`end` and `ial` without resetting `plen`. Only the branch for "the next base is
an indel combined with SNV" writes it, and only ever to 1; `hts_expand0` zeroes a
slot when the array grows, and `qsort` moves atoms between slots without
clearing it. So after any record that takes that branch, a later record that
reuses the slot inherits `plen = 1`, and `_atoms_overlap` returns 1
("non-overlapping") for two conflicting atoms at one offset, which
`_split_table_overlap` turns into "this ALT carries that atom".

Resetting the field in the two other branches removes the difference:

```diff
             atom->beg = atom->end = i;
             atom->ial = ial;
+            atom->plen = 0;
 
             if ( rlen!=alen && (i+1>=rlen || i+1>=alen) )   // the next base is an indel combined with SNV, e.g. C>GGG?
@@
             atom->beg = atom->end = i;
             atom->ial = ial;
+            atom->plen = 0;
         }
```

Built against 1.24 and run over the study's five pilot callsets (34,876
records), a single stream through the patched binary is byte-identical to one
stock process per record; the stock stream differs on 544, 42 and 2 atomized
rows of three of them.

## A second observation, inside one record

The same exception in `_atoms_overlap` (`a->plen >= b->ref.l`, `a->plen >=
b->alt.l`) is meant for a substitution beside the indel of its own ALT, but it
also fires for an atom of *another* ALT at the same offset whose REF or ALT is
one base long -- another insertion, or a substitution -- and `_split_table_overlap`
then marks that ALT as carrying the indel. This needs no preceding record and
isolating records cannot change it. In the study's FreeBayes pilot,
`CA>AAA,AAAA,CAAA,AAC` writes a sample homozygous for `AAA` as carrying `C>CAA`
as well.

