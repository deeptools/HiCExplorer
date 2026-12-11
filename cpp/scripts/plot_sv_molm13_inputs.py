"""Inputs of a hicPlotStructuralVariants real data check (not part of the package, not run in CI).

Converts the junction calls of ~/src/hic-discarded-reads (call_junctions.py
format) into a table in the format of hicMatrixStructuralVariants (layer read_only, matrix
columns NA) until hicMatrixStructuralVariants output exists, and writes the small variant
table with the MOLM-13 FLT3-ITD.

    plot_sv_molm13_inputs.py CALLS.tsv OUT_SV.tsv OUT_SMALL.tsv [MIN_SUPPORT] [MAX_PARTNERS]
"""
import sys


def main(calls, out_sv, out_small, min_support=10, max_partners=3):
    header = ("id\tchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsize\tsupport_dedup\tpartners1\t"
              "partners2\tlayer\tposition_precision\toe_pred_100000\toe_adj_max_100000\toe_opp_100000\t"
              "z_100000\trho_100000\tstatus_100000\tnearest_read_junction\n")
    n = 0
    with open(calls) as handle, open(out_sv, "w") as out:
        out.write("# converted from " + calls + " (layer read_only, matrix columns NA)\n")
        out.write(header)
        columns = None
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if columns is None:
                columns = fields
                continue
            row = dict(zip(columns, fields))
            if int(row["support_dedup"]) < min_support:
                continue
            if int(row["partners1"]) > max_partners or int(row["partners2"]) > max_partners:
                continue
            n += 1
            same = row["chrom1"] == row["chrom2"]
            size = str(abs(int(row["pos2"]) - int(row["pos1"]))) if same else "NA"
            out.write("\t".join([
                "MOLM13_j%04d" % n, row["chrom1"], row["pos1"], row["side1"], row["chrom2"], row["pos2"],
                row["side2"], row["type"], size, row["support_dedup"], row["partners1"], row["partners2"],
                "read_only", "bp"] + ["NA"] * 6 + ["NA"]) + "\n")
    with open(out_small, "w") as out:
        out.write("chrom\tpos\ttype\tlength\tsupport\taf\n")
        out.write("chr13\t28608260\tDUP\t21\t56\t0.397\n")
    print(n, "junctions")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], *[int(a) for a in sys.argv[4:6]])
