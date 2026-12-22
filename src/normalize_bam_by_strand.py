#!/usr/bin/env python3

import sys, os, re
import subprocess
import argparse
import logging
import pysam
import random
sys.path.insert(0, os.path.sep.join([os.path.dirname(os.path.realpath(__file__)), "../PyLib"]))
from Pipeliner import Pipeliner, Command

logging.basicConfig(level=logging.INFO, 
                    format='%(asctime)s : %(levelname)s : %(message)s',
                    datefmt='%H:%M:%S')
logger = logging.getLogger(__name__)




def main():

    parser = argparse.ArgumentParser(description="normalize bam coverage, by default separately on each strand", formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument("--input_bam", type=str, required=True, help="input bam filename")
    parser.add_argument("--output_bam", type=str, required=True, help="output for normalied bam file")
    parser.add_argument("--normalize_max_cov_level", type=int, default=1000, help="normalize to max read coverage level before assembly (default: 1000)")
    parser.add_argument("--read_start_bin_size", type=int, default=100, help="group alignments by start positions every --read_start_bin_size number of bases along the genome")
    parser.add_argument("--stream_bin_after", type=int, default=1000000, help="a start bin with more reads than this is sampled by streaming (reservoir sampling) instead of being held in memory (default: 1000000)")
    parser.add_argument("--random_seed", type=int, default=42, help="random seed for reproducible sampling (default: 42)")
    parser.add_argument("--use_bamsifter", action="store_true", help="use plugins/bamsifter for per-strand normalization instead of the in-tree pysam implementation")
    parser.add_argument("--no_strand_split", action="store_true", help="cap coverage over both strands together instead of separately on each strand")

    args = parser.parse_args()

    input_bam_filename = args.input_bam
    output_bam_filename = args.output_bam
    normalize_max_cov_level = args.normalize_max_cov_level
    read_start_bin_size = args.read_start_bin_size
    random_seed = args.random_seed
    use_bamsifter = args.use_bamsifter

    random.seed(random_seed)
    logger.info(f"Using random seed: {random_seed}")

    scriptdir = os.path.abspath(os.path.dirname(__file__))
    bamsifter_prog = os.path.join(scriptdir, "../plugins/bamsifter/bamsifter")

    if args.no_strand_split:
        if use_bamsifter:
            sift_bam_with_bamsifter(input_bam_filename, output_bam_filename, normalize_max_cov_level, bamsifter_prog)
        else:
            sift_bam(input_bam_filename, output_bam_filename, normalize_max_cov_level, read_start_bin_size, args.stream_bin_after)
        subprocess.check_call(["samtools", "index", output_bam_filename])
        logger.info("Done.  See normalized bam: {}".format(output_bam_filename))
        sys.exit(0)

    pipeliner = Pipeliner("__chckpts")
    
    # first separate input bam into strand-specific files
    SS_output_prefix = os.path.basename(input_bam_filename) + ".SS"

    cmd = " ".join([os.path.join(scriptdir, "separate_bam_by_strand.py"),
                    "--bam {}".format(input_bam_filename),
                    "--output_prefix {}".format(SS_output_prefix)])
    
    
    pipeliner.add_commands([Command(cmd, "sep_by_strand.ok")])
    pipeliner.run()

    SS_bam_files = [SS_output_prefix + x for x in (".+.bam", ".-.bam") ]

    SS_norm_bam_files = list()
    
    for SS_bam_file in SS_bam_files:

        norm_bam_filename = f"{SS_bam_file}.{normalize_max_cov_level}.bam"
        norm_bam_checkpoint = norm_bam_filename + ".ok"

        if not os.path.exists(norm_bam_checkpoint):
            if use_bamsifter:
                sift_bam_with_bamsifter(SS_bam_file, norm_bam_filename, normalize_max_cov_level, bamsifter_prog)
            else:
                sift_bam(SS_bam_file, norm_bam_filename, normalize_max_cov_level, read_start_bin_size, args.stream_bin_after)
            subprocess.check_call(f"touch {norm_bam_checkpoint}", shell=True)
        
        SS_norm_bam_files.append(norm_bam_filename)
        

    # merge the norm SS bam filenames into the final output file

    cmd = f"samtools merge -f {output_bam_filename} " + " ".join(SS_norm_bam_files)
    pipeliner.add_commands([Command(cmd, "SS_merge.ok")])


    cmd = f"samtools index {output_bam_filename}"
    pipeliner.add_commands([Command(cmd, "index_merged.ok")])

    pipeliner.run()

    logger.info("Done.  See SS-normalized bam: {}".format(output_bam_filename))

    sys.exit(0)


def sift_bam(SS_bam_file, norm_bam_filename, normalize_max_cov_level, read_start_bin_size, stream_bin_after=1000000):

    bamfile_reader = pysam.AlignmentFile(SS_bam_file, "rb")

    bam_writer = pysam.AlignmentFile(norm_bam_filename, "wb", template=bamfile_reader)

    prev_chrom = -1
    prev_read_bin = -1

    read_queue = list()

    # A bin's reads are held in memory and sampled down when the bin ends. That is fine for
    # ordinary bins, but one locus can hold millions of molecules (e.g. IGK in plasma cells)
    # and then the list alone exhausts the task's memory. Past STREAM_AFTER reads the bin
    # switches to reservoir sampling, which keeps only normalize_max_cov_level reads. Bins
    # below the switch take exactly the same path as before, so their output is unchanged.
    STREAM_AFTER = stream_bin_after
    reservoir = None   # list of (index, read) once a bin has switched to reservoir sampling
    n_in_bin = 0

    def write_reads(read_list):

        if len(read_list) > normalize_max_cov_level:
            rand_indices = sorted(random.sample(range(len(read_list)), normalize_max_cov_level))
            read_list = [read_list[i] for i in rand_indices]
        
        for read in read_list:
            bam_writer.write(read)
        
        return

    def start_reservoir(read_list):
        # Algorithm R over the reads seen so far, then continued read by read in add_read.
        res = [(i, read_list[i]) for i in range(normalize_max_cov_level)]
        for i in range(normalize_max_cov_level, len(read_list)):
            j = random.randint(0, i)
            if j < normalize_max_cov_level:
                res[j] = (i, read_list[i])
        return res

    def flush_bin():
        nonlocal reservoir, n_in_bin
        if reservoir is not None:
            # keep the reads in input (coordinate) order
            for _, read in sorted(reservoir, key=lambda x: x[0]):
                bam_writer.write(read)
            logger.info(f"bin with {n_in_bin} reads sampled by streaming to {len(reservoir)}")
            reservoir = None
        elif len(read_queue) > 0:
            write_reads(read_queue)
        read_queue.clear()
        n_in_bin = 0

    
    # until_eof: the input bam may have no index. Unplaced reads sort last and are dropped.
    for read in bamfile_reader.fetch(until_eof=True):

        if read.reference_id < 0:
            break

        start_pos = read.reference_start + 1
        read_bin = int(start_pos / read_start_bin_size)
        chrom = read.reference_id

                    
        if prev_chrom != chrom or read_bin != prev_read_bin:
            flush_bin()

        if reservoir is None:
            read_queue.append(read)
            if len(read_queue) >= STREAM_AFTER and STREAM_AFTER > normalize_max_cov_level:
                reservoir = start_reservoir(read_queue)
                read_queue.clear()
        else:
            j = random.randint(0, n_in_bin)
            if j < normalize_max_cov_level:
                reservoir[j] = (n_in_bin, read)
        n_in_bin += 1
        
        prev_chrom = chrom
        prev_read_bin = read_bin

    flush_bin()

    bam_writer.close()
    bamfile_reader.close()
    
    return


def sift_bam_with_bamsifter(SS_bam_file, norm_bam_filename, normalize_max_cov_level, bamsifter_prog):

    if not os.path.exists(bamsifter_prog):
        raise RuntimeError(f"bamsifter executable not found at: {bamsifter_prog}")

    cmd = " ".join([
        bamsifter_prog,
        f"-c {normalize_max_cov_level}",
        f"-o {norm_bam_filename}",
        SS_bam_file,
    ])

    logger.info("Running bamsifter on %s", SS_bam_file)
    subprocess.check_call(cmd, shell=True)

    return

    
if __name__=='__main__':
    main()
