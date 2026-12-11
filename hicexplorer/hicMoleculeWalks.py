"""hicMoleculeWalks: runs the C++ executable hicMoleculeWalks (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicMoleculeWalks, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicMoleculeWalks')


def main(args=None):
    """Run the C++ implementation of hicMoleculeWalks with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicMoleculeWalks')(args)
