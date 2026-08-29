let doc = """
Label pileup postion by estimated read counts in chunk from bam index.
Based on https://github.com/papaemmelab/split_bed_by_index

Usage:
  label_position_by_index [options] <BED> <BAM> <OUT>

Arguments:
  <BED>     Input bed file
  <BAM>     Input bam file
  <OUT>     Output bed file

Options:
  -h --help                 Show this screen.
  -v --version              Show version.
"""

# import algorithm
import docopt
import math
import os
# import sequtils
import streams
import strutils
import tables
import times
import hts
import memfiles

const chunk_size = 16_384

proc `/`(s1: openArray[int|float], s2: openArray[int|float]): seq[float] =
    let len = s1.len
    assert len == s2.len
    newSeq(result, len)
    for i in 0 ..< len:
        if s2[i] != 0:
            result[i] = s1[i] / s2[i]
        else:
            result[i] = 0

proc `/`(s: openArray[int|float], v: int|float): seq[float] =
    assert v != 0
    let d = float(v)
    newSeq(result, s.len)
    for i in 0 ..< s.len:
        result[i] = float(s[i]) / d

proc readIndex(fs: FileStream, sizes: var seq[seq[int]], total_bytes: var seq[int], total_reads: var seq[int]) =
    # read index and set sizes, total_bytes, and total_reads
    discard fs.readStr(4)
    var n_ref = fs.readInt32()
    var first_read = 0
    var last_read = 0
    for chr in 0..<n_ref:
        sizes.add(newSeq[int]())
        var n_bin = fs.readInt32()
        for bins in 0..<n_bin:
            var bin = fs.readUint32()
            var n_chunk = fs.readInt32()
            for chunk in 0..<n_chunk:
                var chunk_beg = fs.readUint64()
                var chunk_end = fs.readUint64()
                if bin == 37450:
                    if chunk == 0:
                        first_read = int(chunk_beg)
                        last_read = int(chunk_end)
                    elif chunk == 1:
                        total_reads.add(int(chunk_beg) + int(chunk_end))
        if total_reads.len < chr+1:
            total_reads.add(0)
        var n_intv = fs.readInt32()
        var offset = first_read
        for intv in 0..<n_intv:
            var ioffset = fs.readUint64()
            if ioffset == 0:
                ioffset = offset.uint64
            if intv != 0:
                sizes[chr].add(int(ioffset) - int(offset))
                if intv == (n_intv - 1):
                    sizes[chr].add(int(last_read) - int(ioffset))
            offset = int(ioffset)
        total_bytes.add(sum(sizes[chr]))
    var n_no_coor = fs.readUint64()
    fs.close()


proc labelPosition(chrom: string, contig: int, position: int, sizes: seq[seq[int]], bytes_per_read: float, out_bed: File) =
    # split a region and write to file
    let chunk = sizes[contig][int(position / chunk_size)]
    # echo $chunk & " 8"
    let est_reads = float(chunk)/bytes_per_read
    out_bed.write(format("$1\t$2\t$3\n", chrom, position, est_reads))


proc main() =
    let args = docopt(doc, version = "0.1.0")
    echo "BED: ", $args["<BED>"]
    echo "BAM: ", $args["<BAM>"]
    echo "OUT: ", $args["<OUT>"]

    var
        bam:Bam
        sizes = newSeq[seq[int]]() # matrix of bytes per chunk per contig
        total_bytes = newSeq[int]() # bytes per contig
        total_reads = newSeq[int]() # reads per contig
        idx_path: string

    let
        time = now()
        out_bed = system.open($args["<OUT>"], fmWrite)
        bam_path = $args["<BAM>"]
        bed_path = $args["<BED>"]

    # build target map
    open(bam, bampath, index=true)
    let target_map = newTable[string, int]()
    for target in targets(bam.hdr):
        target_map[target.name] = target.tid
    close(bam)

    # find index
    if os.fileExists(bam_path & ".bai"):
        idx_path = bam_path & ".bai"
    elif os.fileExists(bam_path.replace(".bam",".bai")):
        idx_path = bam_path.replace(".bam",".bai")
    else:
        raise newException(ValueError, "Bam index could not be found")

    # read index
    let idx = newFileStream(idx_path, fmRead)
    readIndex(idx, sizes, total_bytes, total_reads)
    close(idx)

    # calculate average bytes per read
    # let bytes_per_read = sum(total_bytes/total_reads)/float((total_reads).len)
    let bytes_per_read = sum(total_bytes[0 .. 20]/total_reads[0 .. 20])/float(total_reads[0 .. 20].len)

    # loop through positions and label
    for line in memfiles.open(bed_path).lines:
        let
            split = line.split('\t', 1)
            chrom = split[0]
            position = parseInt(split[1])
        labelPosition(chrom, target_map[chrom], position, sizes, bytes_per_read, out_bed)
    echo ""
    echo "Elapsed time: " & $(now() - time)
    close(out_bed)

when isMainModule:
  main()
