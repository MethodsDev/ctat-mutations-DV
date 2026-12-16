import gzip
import re


# open gzipped or regular text vcf files
def open_file_for_reading(filename):
    if re.search("\.gz$", filename):
        return gzip.open(filename, 'rt', encoding="utf-8",
            errors='ignore')  # t needed for python3 to look like regular text
    else:
        return open(filename, 'rt', encoding="utf-8", errors='ignore')  # regular text file


# Append a "KEY=value" (or bare flag) entry to a VCF INFO column.
#
# The INFO column of a record with no annotations is the missing-value token
# ".", which is only valid on its own.  Appending to it textually yields
# ".;Entropy=1.449", where htslib reads the leading "." as an INFO key, adds a
# header record with ID="." and then rejects that name:
#
#     [W::vcf_parse_info] INFO '.' is not defined in the header
#     [W::bcf_hrec_check] Invalid tag name: "."
#
# which is fatal to a later `bcftools annotate`.  Treat "." as empty instead.
#
# NOTE: this module exists twice, as src/ctat_util.py and PyLib/ctat_util.py.
# annotate_entropy_n_homopolymers.py puts PyLib first on sys.path; the other
# importers get the copy beside the script.  Keep the two in sync.
def add_info_entry(info, entry):
    if info is None or info == "" or info == ".":
        return entry
    return info + ";" + entry
