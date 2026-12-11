"""hicStructuralVariantHaplotype: runs the C++ executable hicStructuralVariantHaplotype (no Python implementation exists)."""


def parse_arguments(args=None):
    """The argparse parser of hicStructuralVariantHaplotype, built from the C++ executable's --help-json."""
    from hicexplorer._cpp import build_parser
    return build_parser('hicStructuralVariantHaplotype')


def main(args=None):
    """Run the C++ implementation of hicStructuralVariantHaplotype with `args` (default sys.argv[1:])."""
    from hicexplorer._cpp import entry_point
    return entry_point('hicStructuralVariantHaplotype')(args)
