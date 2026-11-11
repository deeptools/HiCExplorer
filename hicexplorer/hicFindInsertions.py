"""hicFindInsertions: runs the C++ executable hicFindInsertions (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicFindInsertions, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicFindInsertions')


def main(args=None):
    """Run the C++ implementation of hicFindInsertions with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicFindInsertions')(args)
