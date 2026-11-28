"""hicChainStructuralVariants: runs the C++ executable hicChainStructuralVariants (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicChainStructuralVariants, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicChainStructuralVariants')


def main(args=None):
    """Run the C++ implementation of hicChainStructuralVariants with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicChainStructuralVariants')(args)
