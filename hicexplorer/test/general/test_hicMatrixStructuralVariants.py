from hicexplorer import hicMatrixStructuralVariants


def test_parse_arguments():
    parser = hicMatrixStructuralVariants.parse_arguments()
    args = parser.parse_args(['--matrix', 'a.mcool', '--outFileName', 'sv.tsv', '--resolutions', '10000', '100000'])
    assert args.matrix == ['a.mcool']
    assert args.outFileName == 'sv.tsv'
    assert args.resolutions == [10000, 100000]
    assert args.minSupport == 1
    assert args.junctionFormat == 'hicexplorer'
    assert args.minCisDistance == 2000000
    assert args.minObsExp == 2.0
    assert args.minRatio == 1.5
    assert args.scoreFDR == 0.05
    assert args.detectFDR == 0.01
    assert args.proposalZ == 3.0
    assert args.cnvMinZ == 8.0
    assert args.noDetect is False
    assert args.cnv is False
    assert args.threads == 4
    assert args.regionsMode == 'restrict'
    assert args.problemMode == 'add'
    assert args.regionMinSupport == 0
    assert not args.dropProblemRegions


def test_parse_arguments_resources():
    parser = hicMatrixStructuralVariants.parse_arguments()
    args = parser.parse_args(['--matrix', 'a.mcool', '--outFileName', 'sv.tsv', '--regionsFile', 'a.bed', 'b.bed',
                              '--resources', 'hg38:fusion_breakpoints,problem_regions', '--problemFile', 'p.bed',
                              '--regionsMode', 'relax', '--regionMinSupport', '2', '--problemMode', 'replace',
                              '--dropProblemRegions'])
    assert args.regionsFile == ['a.bed', 'b.bed']
    assert args.resources == ['hg38:fusion_breakpoints,problem_regions']
    assert args.problemFile == ['p.bed']
    assert args.regionsMode == 'relax'
    assert args.regionMinSupport == 2
    assert args.problemMode == 'replace'
    assert args.dropProblemRegions
