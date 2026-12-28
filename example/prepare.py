"""Generate tiny synthetic test inputs in an empty working directory."""

import random
import subprocess
from pathlib import Path


def samtools(*args):
    subprocess.run(["samtools", *args], check=True)


def main():
    Path("data").mkdir()
    Path("indexes").mkdir()
    sequence = "".join(random.Random(7).choices("ACGT", k=5000))
    Path("data/genome.fa").write_text(f">chr21\n{sequence}\n")
    import re
    with Path("data/sites.tsv").open("w") as stream:
        print("chromosome", "start", "end", "unit", sep="\t", file=stream)
        for match in re.finditer(r"([ACGT])\1{3,}", sequence):
            print("chr21", match.start()+1, match.end(), match[1], sep="\t", file=stream)
    samtools("faidx", "data/genome.fa")
    samtools("dict", "-o", "indexes/genome.dict", "data/genome.fa")
    with Path("data/reads.sam").open("w") as out:
        print("@HD\tVN:1.6\tSO:coordinate", file=out)
        print("@SQ\tSN:chr21\tLN:5000", file=out)
        print("@RG\tID:lane1\tPL:ILLUMINA\tLB:lib1\tSM:Case-01", file=out)
        # One duplicate group and an independent pair.
        for start, names in [(500, ("a", "b")), (2500, ("c",))]:
            for flag, pos, mate, span in [(99, start, start + 300, 400),
                                          (147, start + 300, start, -400)]:
                for name in names:
                    print(name, flag, "chr21", pos, 60, "100M", "=", mate, span,
                          sequence[pos - 1:pos + 99], "I" * 100, "RG:Z:lane1", "MC:Z:100M",
                          "NM:i:0", sep="\t", file=out)
    samtools("view", "-T", "data/genome.fa", "-O", "cram,version=3.0,store_nm=1",
             "-o", "data/reads.cram", "data/reads.sam")
    samtools("index", "data/reads.cram", "indexes/reads.crai")
    Path("data/genome.fa.fai").rename("indexes/genome.fai")


if __name__ == "__main__":
    main()
