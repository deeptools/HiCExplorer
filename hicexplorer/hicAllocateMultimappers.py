"""hicAllocateMultimappers: runs the C++ executable hicAllocateMultimappers (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicAllocateMultimappers, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicAllocateMultimappers')


def main(args=None):
    """Run the C++ implementation of hicAllocateMultimappers with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicAllocateMultimappers')(args)
