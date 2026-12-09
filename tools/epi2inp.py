# This script will convert sequences from a FASTA file into
# fixed-dimensional embeddings. This will be used to speed
# up model execution.
import os
import sys
import argparse
projroot   = os.path.join(os.path.dirname(__file__), '..')
prereq_dir = os.path.join(projroot, 'prereq')
run_utils_dir = os.path.join(projroot, 'run-utils')
sys.path.append(projroot)

parser = argparse.ArgumentParser(
    prog="Sequence processing (for model execution)",
    description="Convert amino acids into embeddings"
)

parser.add_argument("scan_file")

parser.add_argument(
    "-o",
    "--output-dir",
    type=str,
    action="store",
    default=None,
    help="Output directory",
)

parser.add_argument(
    "-f",
    "--output_filename",
    type=str,
    action="store",
    default=None,
    help="Output file name (without directory)",
)


parser.add_argument(
    "-l",
    "--length",
    type=int,
    action="store",
    default=1000,
    help="Maximum protein length"
)


args = parser.parse_args()


scan_file = args.scan_file
odir = args.output_dir if args.output_dir is not None else os.path.dirname(scan_file)

if not os.path.exists(odir):
    os.makedirs(odir, exist_ok = True)


if args.output_filename is None:
    fext  = scan_file[-3:]
    fbase = os.path.splitext(os.path.basename(scan_file))[0]
    if fext == '.gz':
        fbase = os.path.splitext(fbase)[0]
    fname = f"{fbase}.hlascan.pkl"
else:
    fname = args.output_filename

from promiselib.Utils import savePickle, episcan_read


MAX_SIZE  = args.length
KMER_SIZE = 9
epi_dct   = episcan_read(scan_file, MAX_SIZE, KMER_SIZE)

outf = os.path.join(odir, fname)
savePickle(epi_dct, outf)
