"""hicFindJunctions: runs the C++ executable hicFindJunctions (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicFindJunctions, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicFindJunctions')


def main(args=None):
    """Run the C++ implementation of hicFindJunctions with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicFindJunctions')(args)
