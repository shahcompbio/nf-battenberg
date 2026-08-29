let doc = """
Allele Count but in Nim

Usage:
  allele_count [options] <BED> <BAM> <OUT>

Arguments:
  <BED>     Input BED file
  <BAM>     Input BAM file
  <OUT>     Output BED file

Options:
  -h --help                 Show this screen.
  --mapq <mapq>             Minimum mapping quality [default: 35].
  --baseq <baseq>           Minimum base quality [default: 20].
  -t --threads <threads>    Number of BAM decompression threads [default: 0].
  --no-header                Don't include header in output.
"""

import hts
import hts/private/hts_concat
import hile
import tables
import times
import os
import docopt
import strutils
import progress
import sequtils
import math
import sets
# import memfiles

proc primary(aln: Record): bool {.inline.} =
  return not (aln.flag.secondary or aln.flag.supplementary)

proc pileup(bam:Bam, chrom: string, position:int, cfg:Config): seq[char] =
  ## From https://github.com/brentp/hileup/blob/master/src/hile.nim
  var overlap_lookup = initHashSet[string]()
  for aln in bam.query(chrom, position, position + 1):
    if aln.mapping_quality < cfg.MinMappingQuality: continue
    if cfg.IncludeFlags != 0 and (cfg.IncludeFlags and aln.flag.uint16) != cfg.IncludeFlags: continue
    if cfg.ExcludeFlags != 0 and (cfg.ExcludeFlags and aln.flag.uint16) != 0: continue

    var
      r_off = aln.start
      q_off = 0

    for op in aln.cigar:

      if r_off > position: break

      let cons = op.consumes
      if cons.query:
        q_off += op.len
      if cons.reference:
        r_off += op.len

      if r_off < position: continue

      if not (cons.query and cons.reference):
        continue

      var over = r_off - position
      if over > q_off: break
      if over < 0: continue

      if aln.tid == aln.mate_tid and overlap_lookup.len > 0 and not overlap_lookup.missingOrExcl(aln.qname):
        continue

      if cfg.MinBaseQuality > 0'u8 or cfg.TrackBaseQualities:
        var bq = aln.base_quality_at((q_off - over).int)
        if bq < cfg.MinBaseQuality:
          continue

      var c = aln.base_at((q_off - over).int)
      result.add(c)

      if not aln.primary or aln.stop <= aln.mate_pos or aln.mate_pos > position or aln.tid != aln.mate_tid or aln.start > aln.mate_pos:
        continue
      overlap_lookup.incl(aln.qname)

let
    args = docopt(doc)
    time = now()
    bed_path = $args["<BED>"]
    mapq_thresh = parseUInt($args["--mapq"])
    baseq_thresh = parseUInt($args["--baseq"])
    no_header = args["--no-header"]

var
    bam: Bam
    output = open($args["<OUT>"], fmWrite)

if not open(bam, $args["<BAM>"], index=true, threads=parseInt($args["--threads"])):
    quit "bad bam"

let cfg = Config(MinBaseQuality: uint8(baseq_thresh), MinMappingQuality: uint8(mapq_thresh), ExcludeFlags: BAM_FUNMAP or BAM_FSECONDARY or BAM_FQCFAIL or BAM_FDUP)

var total = 0
import memfiles
for line in memSlices(memfiles.open(bed_path)):
    inc(total)
echo format("Piling up $1 positions",total)

var bar = newProgressBar(total=total)
bar.start()

var count = 0
if not no_header:
  output.write("#CHR\tPOS\tCount_A\tCount_C\tCount_G\tCount_T\tGood_depth\n")
for line in memfiles.open(bed_path).lines:
    let
        split = line.split('\t', 1)
        chrom = split[0]
        position = parseInt(split[1])
        bases = bam.pileup(chrom, position-1, cfg)
        base_counts = toCountTable(bases)
        good_depth = base_counts['A'] + base_counts['C'] + base_counts['G'] + base_counts['T']
    output.write(format("$1\t$2\t$3\t$4\t$5\t$6\t$7\n", chrom, position, base_counts['A'], base_counts['C'] ,base_counts['G'], base_counts['T'], good_depth))
    inc(count)
    # bar.increment()
    if count mod 5_000 == 0:
        bar.tick(5_000)
    # if count > 100_000:
    #     break
bar.finish()
output.close()
bam.close()
echo now() - time
