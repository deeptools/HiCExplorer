from hicexplorer import hicMatrixSV


def test_parse_arguments():
    parser = hicMatrixSV.parse_arguments()
    args = parser.parse_args(['--matrix', 'a.mcool', '--outFileName', 'sv.tsv', '--resolutions', '10000', '100000'])
    assert args.matrix == ['a.mcool']
    assert args.outFileName == 'sv.tsv'
    assert args.resolutions == [10000, 100000]
    assert args.minSupport == 1
    assert args.minZ == 5.0
