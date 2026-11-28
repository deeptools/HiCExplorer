"""hicMatrixStructuralVariants: runs the C++ executable hicMatrixStructuralVariants (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicMatrixStructuralVariants, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicMatrixStructuralVariants')


def main(args=None):
    """Run the C++ implementation of hicMatrixStructuralVariants with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicMatrixStructuralVariants')(args)
