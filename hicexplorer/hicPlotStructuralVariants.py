"""hicPlotStructuralVariants: runs the C++ executable hicPlotStructuralVariants (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicPlotStructuralVariants, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicPlotStructuralVariants')


def main(args=None):
    """Run the C++ implementation of hicPlotStructuralVariants with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicPlotStructuralVariants')(args)
