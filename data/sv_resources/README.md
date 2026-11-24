# SV resources

Resource files of the structural variant tools (docs/sv_resources_spec.md, section 3).
`manifest.tsv` lists every file with source, accession, licence and sha256 checksum;
the unit test `sv resources: the shipped resource folder ...` verifies the checksums and
that every file of the folder (except this README) has one manifest line.

## Content

Sequences (build independent, gzip FASTA, header `>name class=... source=... [use=...]`):

| name | file | records |
|---|---|---|
| viruses | sequences/viruses.fa.gz | HIV-1 HXB2, HIV-1 NL4-3 (use=1-9709), HPV16, HPV18, HBV, EBV, HTLV-1, MLV Moloney, AAV2, SARS-CoV-2 |
| vectors | sequences/vectors.fa.gz | bsr (MH541819.1), pMSCV LTR to LTR (LT726944.1) |
| cassettes_tags | sequences/cassettes_tags.fa.gz | mCherry (AY678264.1), FKBP12 F36V (derived from NM_000801.5) |
| transposons (human, mouse) | sequences/transposons_{human,mouse}.fa.gz | Dfam 3.8 curated consensus sequences, 11 and 19 families; the L1 entries are the 3' end segments as curated |

Regions (BED, gzip, `<build>/`): `fusion_breakpoints` and `small_variant_hotspots` (hg19, hg38;
role interest; MANE Select transcripts on UCSC refGene coordinates), and the role problem:
`problem_blacklist_v2` (hg19, hg38, mm10), `problem_gaps` (UCSC gap table, all four builds),
`problem_satellites` (rmsk repClass=Satellite, hg19, hg38, mm10, mm39) and `problem_segdups`
(genomicSuperDups, hg19, hg38, mm10). Use them together with
`--resources hg38:problem_blacklist_v2,problem_gaps,problem_satellites,problem_segdups`.

## Processing

The files come from /mnt/processed/wolffjoa/flt3itd_hic/sv_resources_staging (its README.md
and provenance.tsv describe the download and the derivation of each file). The only
processing here: records and files were taken byte for byte (sequence lines and BED rows unchanged), the FASTA records were split by
class into the files above, and every file was compressed with `gzip -9 -n` (no name or time
stamp, so the checksums are reproducible). Only FASTA header words were adapted to the
loader, which accepts `use=START-END` in record coordinates only: `use=full` was dropped (the
whole record is used), and the coordinates of an element in its source record (for example
`use=CDS:1105-1527`) became `region=CDS:1105-1527`, a field the loader ignores; the free text
`mutated:...` of FKBP12 F36V became `mutation=F36V(c.106-108,TTT>GTG)`. `use=1-9709` of HIV-1
NL4-3 is kept (provirus within the 14825 bp plasmid record). The loader reads gzip FASTA and BED, comment lines
of the BED files are skipped. No interval was merged, dropped or changed; the added size is
11.2 MB, below the limit of 50 MB, so no file was slimmed (the largest file is
mm10/problem_segdups.bed.gz with 8.5 MB; if slimming is needed later, merging the
intervals loses only the name and score columns because the loader merges intervals anyway).

## Excluded

| item | reason |
|---|---|
| SpCas9 (MK048158.1) | to do: the record is annotated with the wrong genetic code (transl_table=3, six internal TGA codons); re-derive the CDS under the standard code before it is added |
| EGFP, NPTII (U55762.1), EMCV IRES (U89673.1) | Clontech/Takara plasmid records; vendor terms not checked, no clear licence |
| pac, WPRE (PZ267690.1) | depositor licence not stated |
| pLKO.1 | no GenBank record found, Addgene licence not checked |
| lentiCRISPRv2 (MP527395.1) | patent sequence record without annotation, identity and licence not confirmed |
| censat_chm13v2.0_v2.1 (chm13) | licence not verified; the chm13 folder is therefore absent |
| segdup mm39 | UCSC has no genomicSuperDups table for mm39 |

Licences: NCBI records follow the NCBI data policy; Dfam is CC0 1.0; UCSC tables are free for
public and commercial use (https://genome.ucsc.edu/license/; the per assembly README.txt
of the UCSC download folders may name author restrictions, not checked per table); the
ENCODE blacklist v2 is GPL-3.0 (Boyle-Lab/Blacklist repository).
