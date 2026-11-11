"""hicHaplotypeContacts: runs the C++ executable hicHaplotypeContacts (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicHaplotypeContacts, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicHaplotypeContacts')


def main(args=None):
    """Run the C++ implementation of hicHaplotypeContacts with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicHaplotypeContacts')(args)
