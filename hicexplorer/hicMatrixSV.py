"""hicMatrixSV: runs the C++ executable hicMatrixSV (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicMatrixSV, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicMatrixSV')


def main(args=None):
    """Run the C++ implementation of hicMatrixSV with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicMatrixSV')(args)
