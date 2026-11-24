from hicexplorer import hicMatrixSV


def test_parse_arguments():
    parser = hicMatrixSV.parse_arguments()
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
