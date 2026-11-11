"""hicSVHaplotype: runs the C++ executable hicSVHaplotype (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicSVHaplotype, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicSVHaplotype')


def main(args=None):
    """Run the C++ implementation of hicSVHaplotype with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicSVHaplotype')(args)
