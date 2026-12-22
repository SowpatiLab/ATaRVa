import pysam
import sys
from pathlib import Path
from shlex import quote


def fasta_check(path):
    """
    checks file existence and format of reference fasta

    :param path: path to reference fasta file
    """
    try:
        f = pysam.FastaFile(path)
        f.close()
    except (FileNotFoundError, ValueError, OSError) as e:
        print(f"Error: {path} is not a valid FASTA file. {str(e)}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print("An unexpected error occurred:", str(e), file=sys.stderr)
        sys.exit(1)


def bam_check(path, aln_format, fasta):
    """
    checks file existence and format of alignment file

    :param path: path to alignment file
    :param aln_format: format of the alignment file
    :param fasta: path to reference fasta file (required to decode CRAM).
    """
    try:
        b = pysam.AlignmentFile(path, aln_format, reference_filename=fasta)
        header = b.header
        if 'HD' in header and 'SO' in header['HD']:
            sort_order = header['HD']['SO']
            if sort_order == 'coordinate':
                pass
                # print(f"Alignment file sort order: {sort_order}")
            else:
                print(f"Alignment file sort order: {sort_order}. It should be sorted by \'coordinate\'!!", file=sys.stderr)
                output = Path(path).with_name(f"sorted_{Path(path).stem}.bam")
                print(f"Use: samtools sort -o {quote(str(output))} {quote(str(path))}", file=sys.stderr)
                sys.exit(1)
        else:
            print("No sort order specified in the header.", file=sys.stderr)
            output = Path(path).with_name(f"sorted_{Path(path).stem}.bam")
            print(f"Use: samtools sort -o {quote(str(output))} {quote(str(path))}", file=sys.stderr)
            sys.exit(1)

        b.close()
    except (FileNotFoundError, ValueError, OSError) as e:
        print(f"Error: {path} is not a valid alignment file. {str(e)}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print("An unexpected error occurred:", str(e), file=sys.stderr)
        sys.exit(1)


def tabix_check(path, contigs=None):
    """
    Validate a tabix file and check that it indexes the requested contigs.

    :param path: path to the tabix file
    :param contigs: list of contigs to check for in the index
    """

    try:
        with pysam.TabixFile(path) as tbx:
            missing = sorted(set(contigs) - set(tbx.contigs)) if contigs else []
    except (FileNotFoundError, ValueError, OSError) as e:
        print(f"Error: {path} is not a valid tabix file. {str(e)}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print("An unexpected error occurred:", str(e), file=sys.stderr)
        sys.exit(1)
    if missing:
        sys.exit(f"Error: contigs missing from the tabix index for {path}: {', '.join(missing)}")


def check_alnfile(bamfile, args):
    """
    Inspect alignment tags and estimate the read length used for region splitting.

    :param bamfile: path to the alignment file
    :param args: command line arguments
    :returns: sampled mean read length, or 0.0 when no eligible mapped reads are found
    """
    n_reads   = 0
    aln_file  = pysam.AlignmentFile(bamfile, args.aln_format, reference_filename=args.fasta)
    bases     = 0
    annotation = None
    for read in aln_file.fetch():
        if (read.flag & 0X400) or (read.flag & 0X100): continue 

        n_reads += 1
        bases   += read.query_length
        if read.has_tag('cs'):
            annotation = 'cs tag'
            break
        elif (read.cigarstring != None) and (('X' in read.cigarstring) or ('=' in read.cigarstring)):
            annotation = 'extended CIGAR (= / X operations)'
            break
        elif read.has_tag('MD'):
            annotation = 'MD tag'
            break
        if n_reads > 1000:
            break

    aln_file.close()

    if not n_reads:
        print(f"No eligible mapped reads found in {bamfile}; read-length estimate: 0 bp.", file=sys.stderr)
    elif annotation:
        print(f"Detected {annotation} in a sampled read from {bamfile}. "
              "Each read is parsed using its available alignment annotations.", file=sys.stderr)
    else:
        noun = 'read' if n_reads == 1 else 'reads'
        print(f"No cs/MD tags or extended CIGAR detected in {n_reads} sampled {noun} from {bamfile}. "
              "Reads without these annotations use reference comparison.", file=sys.stderr)

    return bases/n_reads if n_reads > 0 else 0.0
