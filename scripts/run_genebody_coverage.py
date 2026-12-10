#!/usr/bin/env python3
"""Run RSeQC's geneBody_coverage.py with support for both .bai and .csi BAM indexes.

RSeQC's qcmodule.getBamFiles checks only for a .bai index file even though the
underlying pysam/htslib reader natively supports .csi indexes (required for
chromosomes >512 Mb). This wrapper extends getBamFiles to accept .csi indexes
before executing geneBody_coverage.py.
"""

import os
import runpy
import shutil
import sys
from pathlib import Path

from qcmodule import getBamFiles


def _find_index(bam_path):
    bam = Path(bam_path)
    candidates = (
        Path(str(bam) + ".bai"),
        bam.with_suffix(".bai"),
        Path(str(bam) + ".csi"),
        bam.with_suffix(".csi"),
    )
    for idx in candidates:
        if idx.is_file():
            return idx
    return None


def _isbamfile_with_csi(infile):
    bam = Path(infile).expanduser()
    if not bam.is_file() or bam.suffix.lower() != ".bam":
        return False
    try:
        if bam.stat().st_size == 0:
            print(f"The size of {bam} is 0! Skip it.", file=sys.stderr)
            return False
    except OSError as exc:
        print(f"Cannot access {bam}: {exc}. Skip it.", file=sys.stderr)
        return False
    if _find_index(bam) is None:
        print(
            f"Warning: BAM index (.bai or .csi) does not exist for {bam}! Skip it.",
            file=sys.stderr,
        )
        return False
    return True


def main():
    if hasattr(getBamFiles, "_find_bai"):
        getBamFiles._find_bai = _find_index
    getBamFiles.isbamfile = _isbamfile_with_csi

    script = shutil.which("geneBody_coverage.py")
    if not script:
        sys.exit("Error: geneBody_coverage.py not found in PATH")

    sys.argv = [script] + sys.argv[1:]
    runpy.run_path(script, run_name="__main__")


if __name__ == "__main__":
    main()
