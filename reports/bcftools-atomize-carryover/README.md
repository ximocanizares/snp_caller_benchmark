# `bcftools norm --atomize`: two genotype defects, drafted as upstream issues

Two drafts for the bcftools issue tracker, each with a reproducer in this
directory, followed by the case as this project found it. Nothing here has been
filed; the drafts are written to be filed as they stand.

Both defects come from the same field, `atom_t.plen` in `abuf.c`, added by
commit [bc50873c95](https://github.com/samtools/bcftools/commit/bc50873c95)
("Fix a bug in `--atomize`", 2024-08-05, the fix for #2239) and first released
in 1.21. Checked on 2026-10-03 against releases 1.20, 1.21 and 1.24 and the
development branch, whose `abuf.c` is identical to 1.24's.

---

## Draft 1 -- `norm --atomize` writes a record's genotypes from the record before it

**Versions:** 1.21 to 1.24 and `develop` (2026-10-03). Not 1.20.

**Reproducer:** `carryover/`. Two unrelated records on different contigs: a
substitution followed by a deletion (`CA>G`), then a triallelic SNP.

```sh
bcftools norm -a carryover/one_record.vcf  | grep -v '^#'
bcftools norm -a carryover/two_records.vcf | grep -v '^#' | awk '$1==2'
```

Expected -- the SNP atomized alone, which is also what 1.20 writes for both
files and what 1.24 writes with the patch below:

```
2  20  .  A  G,*  .  .  .  GT  0/1  0/2  1/2
2  20  .  A  T,*  .  .  .  GT  0/2  0/1  2/1
```

Actual, 1.21 and 1.24, when `CA>G` comes first:

```
2  20  .  A  G,*  .  .  .  GT  0/1  0/1  1/1
2  20  .  A  T,*  .  .  .  GT  0/1  0/1  1/1
```

S2, a `0/2`, is written as carrying G; S1 as carrying T. S3, a `1/2`, comes out
homozygous for both: four ALT alleles over one base. The records share no
contig, position or allele. `--atom-overlaps .` does the same.

**Cause.** `_abuf_split` resets `buf->natoms` for each record but reuses the
`buf->atoms` array, and `_atomize_allele` fills a slot's `ref`, `alt`, `beg`,
`end` and `ial` without resetting `plen`. Only the branch for "the next base is
an indel combined with SNV" writes `plen`, and only ever to 1; `hts_expand0`
zeroes a slot only when the array grows, and `qsort` moves atoms between slots
with their `plen`. So once any record has taken that branch, a later record
that reuses the slot inherits `plen = 1`, `_atoms_overlap` returns 1
("non-overlapping") for two different atoms at one offset, and
`_split_table_overlap` records the other ALT as carrying the atom.

**Fix:** reset the field where the slot is filled,
`carryover/abuf-reset-plen.patch` (two lines; applies to 1.24 and `develop`).
With it, a stream of 34,876 records from five population callsets atomizes
byte-identically to one bcftools process per record.

---

## Draft 2 -- `norm --atomize` gives an ALT the insertion of another ALT at the same position

**Versions:** 1.21 to 1.24 and `develop` (2026-10-03). 1.20 writes something
else wrong here (#2239). Needs no preceding record.

**Reproducer:** `within_record/one_record.vcf`, one record. ALT1 `AAA` is
`C>A` plus an insertion of one `A`; ALT2 `AAAA` is `C>A` plus an insertion of
`AA`. S1 is homozygous for ALT1, S2 for ALT2.

```sh
bcftools norm -a within_record/one_record.vcf | grep -v '^#'
```

Expected: each sample carries the substitution and its own insertion, and not
the other ALT's insertion -- a star, under the default `--atom-overlaps '*'`:

```
1  10  .  C  A,*    .  .  .  GT  1/1  1/1
1  10  .  C  CA,*   .  .  .  GT  1/1  2/2
1  10  .  C  CAA,*  .  .  .  GT  2/2  1/1
```

Actual, 1.21 and 1.24:

```
1  10  .  C  A,*    .  .  .  GT  1/1  1/1
1  10  .  C  CA,*   .  .  .  GT  1/1  1/1
1  10  .  C  CAA,*  .  .  .  GT  1/1  1/1
```

Both samples carry both insertions: two different insertions at one point on
both haplotypes. (1.20 writes `2/2` on all three rows instead -- #2239.)

**Cause.** The exception bc50873c95 added to `_atoms_overlap`,

```c
if ( a->plen && a->plen >= b->ref.l ) return 1;
if ( b->plen && b->plen >= a->ref.l ) return 1;
...
if ( a->plen && a->plen >= b->alt.l ) return 1;
if ( b->plen && b->plen >= a->alt.l ) return 1;
```

is meant for atoms of the *same* ALT -- the substitution next to its own indel,
`CC>C` beside `C>T` -- but it is reached for atoms of *other* ALTs at the same
offset too, and anything with a one-base REF or ALT satisfies it: another
insertion, a deletion, a substitution. `_split_table_overlap` then writes 1
("carries this atom") for that ALT, where two different indels at one point
conflict. In a 20-sample population callset this writes a sample that is
`1/5` -- one haplotype with ALT1's 8-base deletion, one with ALT5's 2-base
insertion -- as homozygous for the deletion. No patch is drafted: which value
each such pair should get, 0 or the star, is for the maintainers to decide.

---

## How this project found them, and why the files are kept here

The IBS population benchmark in `snp_pipeline` atomizes callsets with
`bcftools norm -a` before splitting them. In a 20-sample callset the first
defect made 20 coordinates of one caller and 13 of another internally
impossible, one sample reaching a total ALT dosage of 10 at one position, and
moved hundreds of genotypes that stayed possible. The pipeline now atomizes
each record as it would be alone (`snp_pipeline.pop_atomize`), and its ploidy
guard (`pop_reference_tables.py`) quarantines impossible arithmetic whatever
produced it -- which is what still catches the second defect where its result
is impossible, and cannot where it is not.

`as_found/` is the first defect as it was found: the study's FreeBayes record
at chr11:123865154, shortened to synthetic contigs, behind an unrelated record,
with `-f ref.fa` because the pipeline realigns before it atomizes:

```sh
cd as_found
for f in one_record two_records; do
  bcftools norm -f ref.fa -a $f.vcf | bcftools norm -f ref.fa -m -any \
    | awk -F'\t' '$1=="ctg11" && $4=="CGT" && $5=="C" {print $2, $4">"$5, "S3="$12}'
done
```

S3 is `0/5`, a reference haplotype and a two-base insertion; alone it is `0/0`
on the first `CGT>C` row, and behind the `ctg8` record it is `0/1`.
