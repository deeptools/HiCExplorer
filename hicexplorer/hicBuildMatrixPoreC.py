"""hicBuildMatrixPoreC: runs the C++ executable hicBuildMatrixPoreC (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicBuildMatrixPoreC, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicBuildMatrixPoreC')


def main(args=None):
    """Run the C++ implementation of hicBuildMatrixPoreC with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicBuildMatrixPoreC')(args)
