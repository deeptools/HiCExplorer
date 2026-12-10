# hicHaplotypeContacts

Haplotype resolved Hi-C contacts, one cool file per haplotype. New in HiCExplorer 4.1.

```text
usage: hicHaplotypeContacts --bam BAM --phasedVcf PHASEDVCF --outFilePrefix OUTFILEPREFIX
                            --regions REGIONS [REGIONS ...]
                            [--resolution RESOLUTION] [--link REGION REGION]
                            [--minBaseQuality MINBASEQUALITY] [--minCoolPairs MINCOOLPAIRS]
                            [--chunkSize CHUNKSIZE] [--threads THREADS]
                            [--help] [--version]
```

With the haplotype of an event known ([hicStructuralVariantHaplotype](hicStructuralVariantHaplotype.md)), the contacts of the mutant and of the normal allele can be compared directly. The method is that of the haplotype contact script of the Hi-C discarded reads work; `hicHaplotypeContacts` gives the same tables and the same matrices.

## Method

Every read pair with both mates in the given `--regions` (mapping quality of at least 20; not unmapped, secondary, supplementary or duplicate; both mates mapped) is labelled by the phased SNV alleles it carries. The votes of both mates are counted per phase block, a phase set of one chromosome (phase-set numbers of different chromosomes are different blocks). A block gives `chrom:PS:h` where `h` is the haplotype with more votes. A pair with a decided block is labelled `chrom:PS:h`; a pair that decides two blocks (for example the two chromosomes of a translocation) is labelled `chromA:PSa:h|chromB:PSb:h`, in the order of chromosome name and phase set. Pairs without a decided block are labelled `NA`. Each pair is counted in the bin of its two mates (bin size `--resolution`), with the mate that sorts first by chromosome name and position as the first one.

For each pair of regions given with `--link` (repeatable), the pairs with one mate in the first and the other mate in the second region are counted per label.

## Output

- `PREFIX.pixels.tsv`: `label`, `chrom1`, `bin1`, `chrom2`, `bin2`, `count`, sorted.
- `PREFIX.links.tsv`: `link`, `label`, `pairs`, `label_total` for each link and each label with at least one pair.
- `PREFIX.<label>.cool`: one cool file for each label with at least `--minCoolPairs` pairs, except `NA`. In the file name `:` becomes `_` and `|` becomes `__`. The bins cover the whole chromosomes of the regions from position 0, the last bin of a chromosome ends at its length. Counts are integers.

The standard output lists the eight largest labels.

## Parallelism

The regions are cut into pieces of `--chunkSize` bases that are read by `--threads` threads and merged in order. The tables and the cool files are byte-identical for every thread count and piece size.
