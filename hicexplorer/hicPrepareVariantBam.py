"""hicPrepareVariantBam: runs the C++ executable hicPrepareVariantBam (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicPrepareVariantBam, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicPrepareVariantBam')


def main(args=None):
    """Run the C++ implementation of hicPrepareVariantBam with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicPrepareVariantBam')(args)
