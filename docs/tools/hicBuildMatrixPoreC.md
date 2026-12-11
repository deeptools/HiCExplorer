# hicBuildMatrixPoreC

Builds a contact matrix from Pore-C, HiPore-C or long-read ligation molecules and keeps the molecules in the same cool file. New in HiCExplorer 4.1.

```text
usage: hicBuildMatrixPoreC (--bam BAM | --poreCTable TABLE [TABLE ...] | --hic MATE1 MATE2)
                           --outFileName FILENAME --resolutions RESOLUTION [RESOLUTION ...]
                           [--chromosomeSizes FILE] [--chromosomes CHR [CHR ...]]
                           [--decomposition {all,adjacent,weighted}]
                           [--correctionMethod {none,ICE}] [--iterNum ITERNUM]
                           [--filterThreshold LOWER UPPER]
                           [--keepReadNames] [--triplets MINCOUNT]
                           [--tripletsMinResolution BP] [--tripletsMaxFragments N]
                           [--outPairs FILE] [--QCfolder FOLDER] [--genomeAssembly ASSEMBLY]
                           [--reference REFERENCE]
                           [--enzyme {arima,arima4,mboi,dpnii,nlaiii,hindiii,none}]
                           [--readMotif] [--minMapq MINMAPQ] [--minLength MINLENGTH]
                           [--minEvent MINEVENT] [--maxGap MAXGAP]
                           [--siteTolerance SITETOLERANCE] [--maxMolecules MAXMOLECULES]
                           [--batchSize BATCHSIZE] [--tmpDir DIRECTORY] [--memoryGB GB]
                           [--threads THREADS] [--help] [--version]
```

A Pore-C molecule joins several genomic fragments, and a pairwise matrix keeps only pairs of them. `hicBuildMatrixPoreC` writes the pairwise matrix as a normal cool or mcool file, so that cooler, HiGlass and every HiCExplorer tool read it, and stores the molecules behind the pairs in the same file, so that the multi-way information is not lost.

The molecules are the walks of [hicMoleculeWalks](hicMoleculeWalks.md): the same input readers, the same segment filters (`--minMapq`, `--minLength`, `--minEvent`), the same ligation test and the same edge types. A molecule with a single fragment carries no contact and is counted but not stored.

## Decompositions of a molecule

A molecule with n fragments is decomposed into fragment pairs in three ways. A fragment belongs to the bin of its midpoint.

| Decomposition | Pairs of an n-fragment molecule | Meaning |
|---|---|---|
| `all` | n (n - 1) / 2 | Every pair of fragments of the molecule. |
| `adjacent` | n - 1 | Consecutive fragments of the walk, whatever the edge between them. |
| `weighted` | n (n - 1) / 2, each with weight 1 / (n - 1) | Every pair, scaled so that a molecule adds n / 2 contacts. |

The pixel table of the cool holds all three: `count` is the decomposition chosen with `--decomposition`, and `count_all`, `count_adjacent`, `count_weighted` are always written. `n_molecules` is the number of distinct molecules that contribute to the pixel (a molecule that joins two bins several times counts once).

The default is `adjacent`. Two fragments that are neighbours in the walk were joined by one ligation, so the pair is a direct observation of proximity. The other pairs of a molecule follow from a complex of several fragments that is held together, and their number grows with the square of the fragments: in the K562 HiPore-C data of Zhong et al. a molecule with ten fragments adds 45 pairs against 9 adjacent ones, and molecules with ten or more fragments are about a fifth of the molecules. Against K562 in situ Hi-C (ENCODE ENCSR676BEP) at 25 kb the contact probability of the adjacent decomposition is closest in shape: the ratio of P(s) to Hi-C is 1.0 at 25 kb, 1.5 at 175 kb and 1.8 at 1 Mb, against 0.65, 1.5 and 2.3 for all pairs, which add far-range pairs of large complexes. The per-distance Pearson correlation of the balanced matrices (chr1 to chr22, mean over chromosomes, higher is better) is highest for adjacent pairs below 500 kb (0.58 and 0.80, against 0.47 and 0.74 for all pairs) and highest for weighted pairs from 500 kb on (0.76 at 0.5 to 2 Mb, against 0.72 for adjacent and 0.74 for all pairs). The default is the decomposition that agrees best with Hi-C at the short range where the pairs are most reliable; choose `weighted` or `all` for the long range.

A pixel that is supported only by non-adjacent pairs has `count` 0 in an `adjacent` file. It stays in the table, because its `count_all` and `count_weighted` are not zero, so the three decompositions can be read from one file. Tools that count the stored pixels (`hicInfo` shows "Non-zero elements") count it.

## Output

`--outFileName` ends in `.cool` for one resolution and in `.mcool` for several. Every resolution is counted from the molecules, so the resolutions need not be multiples of each other.

**Pairwise part.** The standard cooler groups `chroms`, `bins`, `pixels` and `indexes` (cooler 0.10 layout, symmetric upper storage). Besides `bin1_id`, `bin2_id` and `count` the pixel table has the columns `count_all`, `count_adjacent`, `count_weighted` (float32) and `n_molecules`. With `--correctionMethod ICE` the bin table has the column `weight` (multiplicative, as every cooler weight); bins without contacts and bins outside `--filterThreshold` get weight 0. The matrix layer reads the column `count` only; to use another decomposition in a HiCExplorer tool, build the file with `--decomposition`, or read the columns with cooler (`c.matrix(field="count_all")`).

**Multi-way extension.** The group `molecules` of a `.cool`, or `resolutions/RESOLUTION/molecules` of an `.mcool`, holds the molecules in CSR layout. Every dataset is chunked and compressed with the HDF5 shuffle and gzip filters.

| Dataset | Type | Content |
|---|---|---|
| `molecules/offset` | int64, n_molecules + 1 | Offset of the first fragment of every molecule in the fragment datasets. |
| `molecules/n_fragments` | int32 | Fragments of the molecule. |
| `molecules/mapq_min` | uint8 | Smallest mapping quality of its fragments. |
| `molecules/read_name` | variable string | Only with `--keepReadNames`. |
| `molecules/fragments/bin_id` | int32 | Bin of the fragment at this resolution, in walk order. |
| `molecules/fragments/chrom_id` | int32 | Index into `chroms` of the cool. |
| `molecules/fragments/start`, `end` | int32 | 0-based start and end (exclusive) on the chromosome. |
| `molecules/fragments/strand` | uint8 | ASCII `+` or `-`. |
| `molecules/fragments/edge_type` | uint8 | ASCII symbol of the edge to the next fragment of the walk: `~` ligation, `=` genomic, `\|` mate gap, `.` read gap, `^` fold-back (the codes of hicMoleculeWalks); 0 for the last fragment. |
| `molecules/bin_index/offset` | int64, n_bins + 1 | The molecules that touch bin b are `molecule_id[offset[b]:offset[b + 1]]`. |
| `molecules/bin_index/molecule_id` | int32 | Ascending molecule numbers; a molecule is listed once per bin it touches. |
| `molecules/triplets/bin1_id`, `bin2_id`, `bin3_id`, `count` | int32 | Only with `--triplets`: distinct bin triples with bin1 <= bin2 <= bin3, sorted, with the number of molecules that contain the triple. |
| `molecules/triplets/bin1_offset` | int64, n_bins + 1 | Offsets of the triples by their first bin. |

The group has the attributes `format` (`hicexplorer-multiway`), `format-version` (1), `resolution`, `n_molecules`, `n_fragments`, `n_bins`, `decomposition` (of `count`), `enzyme`, `filters` (the thresholds used), `positions_resolution` and `edge_codes`.

The molecules, their numbers and their fragments are the same at every resolution of a file. The positions (`offset`, `n_fragments`, `mapq_min`, `read_name` and the fragment datasets except `bin_id`) are stored once, in the group of the finest resolution; the groups of the other resolutions hold HDF5 hard links to the same datasets, so each group is complete by itself and costs no extra space. Only `bin_id` and `bin_index` differ between resolutions. Triplets are written for the resolutions of at least `--tripletsMinResolution`; the number of triples grows with the cube of the fragments, so molecules with more than `--tripletsMaxFragments` fragments give none.

**Pairs file.** `--outPairs` writes every pair of fragments as a [4DN pairs](https://github.com/4dn-dcic/pairix/blob/master/pairs_format_specification.md) file with the extra column `walk_distance`, the number of steps between the two fragments in the walk (1 for adjacent fragments). The pair type is `UU`. The positions are 1-based midpoints. The file is sorted by chromosome 1, chromosome 2, position 1 and position 2, with the chromosomes in the order of the matrix, and each pair is oriented so that the first position is the smaller one. The pairs are held in memory until they are written.

**QC.** `--QCfolder` receives `QC.log`: the molecules read and used, the fragments per molecule (1, 2, 3, 4, 5 to 9, 10 and more), the contacts of every decomposition split into cis and trans, and the adjacent pairs by edge type. The same table is printed on standard output.

## Reading the molecules

The C++ read API of the extension is `hicx::multiway::MoleculeStore` (`hicx/multiway.hpp`). It opens one resolution of a file (`file.cool`, or `file.mcool::/resolutions/10000`) and offers

- `molecules_at_bin(bin)`: the molecules that touch a bin,
- `molecules_at_bins(bin_i, bin_j)`: the molecules that touch both bins (the intersection of the two lists of the reverse index),
- `fragments(molecule)`: the fragments of a molecule in walk order, with bin, chromosome, start, end, strand and edge type,
- `read_name(molecule)`, `mapq_min(molecule)`, `triplets_at_bin(bin1)`.

Every query reads only the part of the datasets it needs. From Python the datasets are ordinary HDF5 datasets, for example

```python
import h5py
f = h5py.File("sample.mcool")
g = f["resolutions/25000/molecules"]
offset = g["offset"][:]
bins_of_molecule_7 = g["fragments/bin_id"][offset[7]:offset[8]]
molecules_of_bin_5 = g["bin_index/molecule_id"][g["bin_index/offset"][5]:g["bin_index/offset"][6]]
```

## Input and chromosomes

The input is the one of hicMoleculeWalks: `--bam` (every primary record is a molecule), `--poreCTable` (HiPore-C fragment tables) or `--hic MATE1 MATE2`. The chromosome lengths come from `--chromosomeSizes`, the BAM header, or the column `chrom_length` of the first 500,000 molecules of a table. Fragments on a chromosome that is not in the matrix are dropped and counted in the QC; their two neighbours in the walk become adjacent (the edge between them is a read gap). `--chromosomes` restricts the matrix to some chromosomes and sets their order; without it the chromosomes of a table are in natural order (chr1, chr2, ..., chrX, chrY, chrM, others) and those of a BAM file in header order.

## Balancing

`--correctionMethod ICE` balances `count` of every resolution with the iterative correction of [hicCorrectMatrix](hicCorrectMatrix.md) after the file is written: the bins without contacts and the bins whose coverage has a modified z-score outside `--filterThreshold` (default -1.5 5) are removed, ICE runs on the rest, and the reciprocals of the factors are stored as the bin column `weight`. The weights equal those of `hicCorrectMatrix correct --correctionMethod ICE --filterThreshold -1.5 5` on the same matrix. A file with weights can be used by tools that need a balanced matrix, such as [hicMatrixStructuralVariants](hicMatrixStructuralVariants.md). The Knight-Ruiz method is not offered; `hicBuildMatrix` does not balance either.

## Memory, time and threads

The reading of the input, the walks and the decomposition of the molecules run on `--threads` threads. The pixels of every resolution are summed in sorted runs that are merged in memory; when the runs of a resolution exceed a share of `--memoryGB` they are written to `--tmpDir` and merged again at the end, so that the finest resolution of a large dataset does not need the memory of all its pixels. The molecules are written by a thread of their own while the input is read. The output does not depend on `--threads`: batches of molecules (`--batchSize`) are cut from the input in file order and merged in order. The pixel and molecule datasets are identical for any number of threads and any amount of spilling; `count_weighted` is a sum of floating point numbers per batch and differs in the last digits when `--batchSize` changes.

The output file is written with random access; write it to a local disk, not to a network share (a long run on a CIFS share failed with a bad file descriptor).

## Required arguments

| Flag | Meaning |
|---|---|
| `--bam BAM`, `--poreCTable TABLE [TABLE ...]` or `--hic MATE1 MATE2` | The input, exactly one. |
| `--outFileName FILENAME, -o FILENAME` | Output file: `.cool` for one resolution, `.mcool` for several. |
| `--resolutions RESOLUTION [RESOLUTION ...]`, `--binSize`, `-bs` | Bin sizes in bp. |

## Optional arguments

| Flag | Meaning |
|---|---|
| `--chromosomeSizes FILE, -cs FILE` | Two column file with the chromosome names and lengths. |
| `--chromosomes CHR [CHR ...]` | Chromosomes of the matrix, in this order. |
| `--decomposition {all,adjacent,weighted}` | Decomposition stored as `count`. (Default: adjacent). |
| `--correctionMethod {none,ICE}` | Balance `count` and store the bin column `weight`. (Default: none). |
| `--iterNum ITERNUM` | Maximum number of ICE iterations. (Default: 500). |
| `--filterThreshold LOWER UPPER` | z-score limits of the bin coverage for ICE. (Default: -1.5 5). |
| `--keepReadNames` | Store the read name of every molecule. |
| `--triplets MINCOUNT` | Write the distinct bin triples seen in at least MINCOUNT molecules. Needs memory in proportion to the distinct triples. (Default: off). |
| `--tripletsMinResolution BP` | Smallest resolution with triplets. (Default: 25000). |
| `--tripletsMaxFragments N` | Molecules with more fragments give no triplets. (Default: 50). |
| `--outPairs FILE` | 4DN pairs file with `walk_distance`; `.gz` is compressed. |
| `--QCfolder FOLDER` | Folder for `QC.log`. |
| `--genomeAssembly ASSEMBLY, -ga ASSEMBLY` | The genome the reads were mapped to. |
| `--reference REFERENCE, -r REFERENCE` | Indexed reference FASTA for the restriction site tests. |
| `--enzyme` | `arima`, `arima4`, `mboi`, `dpnii`, `nlaiii`, `hindiii` or `none`. (Default: arima). |
| `--readMotif` | Also call ligations from the motif in the read (BAM input). |
| `--minMapq MINMAPQ` | Minimum mapping quality of a fragment. (Default: 20). |
| `--minLength MINLENGTH` | Minimum aligned length on the read of a fragment. (Default: 20). |
| `--minEvent MINEVENT` | Fragments closer than this in the reference are merged. (Default: 50). |
| `--maxGap MAXGAP` | Largest gap or overlap on the read of one edge. (Default: 30). |
| `--siteTolerance SITETOLERANCE` | Distance of a fragment end to a restriction site for a ligation. (Default: 20). |
| `--maxMolecules MAXMOLECULES` | Stop after this many molecules; 0 reads all. (Default: 0). |
| `--batchSize BATCHSIZE` | Molecules per task. (Default: 10000). |
| `--tmpDir DIRECTORY` | Folder for the sorting files. (Default: the folder of the output file). |
| `--memoryGB GB` | Memory the pixel sorting may hold before it writes to disk. (Default: 8). |
| `--threads THREADS, -t THREADS` | Number of threads. (Default: 4). |

## Examples

```bash
# HiPore-C fragment tables, four resolutions in one mcool, balanced
hicBuildMatrixPoreC --poreCTable run1.csv.gz run2.csv.gz -o sample.mcool \
    --resolutions 10000 25000 100000 1000000 --correctionMethod ICE \
    --genomeAssembly hg38 --QCfolder qc --threads 16 --tmpDir /scratch

# nanopore Pore-C reads, one resolution, all pairs as the count, with a pairs file
hicBuildMatrixPoreC --bam porec.bam -r hg38.fa --enzyme nlaiii --readMotif \
    -o sample.cool --resolutions 25000 --decomposition all --outPairs sample.pairs.gz
```

### Usage examples with the test table

The repository has a small synthetic HiPore-C table, `cpp/tests/fixtures/porec_matrix/synthetic_porec.csv`, with its chromosome sizes. This command builds an mcool file at two resolutions and a sorted pairs file.

```bash
hicBuildMatrixPoreC --poreCTable synthetic_porec.csv -cs synthetic_porec.sizes \
    --resolutions 20000 50000 -o sample.mcool --threads 2 --outPairs sample.pairs.gz
hicInfo -m sample.mcool::/resolutions/20000
```

The output ends with the number of pixels at each resolution (15 at 20 kb, 4 at 50 kb for this table). The default decomposition counts adjacent pairs of fragments of a molecule. Use `--decomposition all` to count all pairs. The molecules stay in the file, so the multi-way contacts can be read later. The option `--correctionMethod ICE` balances the matrices. It fails on this toy table, because most bins have too few counts.
