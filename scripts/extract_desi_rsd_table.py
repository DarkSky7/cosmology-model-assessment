#!/usr/bin/env python
"""Extract the six DESI DR1 full-shape f*sigma8 measurements (arXiv:2411.12021v5).

SOURCE
    DESI Collaboration, "DESI 2024 V: Full-Shape Galaxy Clustering from Galaxies and
    Quasars", arXiv:2411.12021v5, Appendix A -- the Gaussian approximation of the
    ShapeFit compressed datavector and covariance, per redshift bin. We take the
    **ShapeFit + BAO-reconstruction** vector (the paper's baseline).

    Rows: the f*sigma8 entry of the datavector and its diagonal covariance element,
    for the six bins BGS 0.30, LRG1 0.51, LRG2 0.71, LRG3 0.92, ELG2 1.32, QSO 1.49.

    Reproduce the text:
        curl -sL -o desi2024v.pdf https://arxiv.org/pdf/2411.12021v5
        pdftotext -layout desi2024v.pdf desi2024v.txt
        python scripts/extract_desi_rsd_table.py desi2024v.txt data/rsd/desi_dr1_fsigma8.csv

WHAT IS DELIBERATELY NOT DONE (stated in the CSV header and the report)
    * Only the DIAGONAL of the published covariance is kept. The bins are correlated
      (the paper publishes the full 4x4 per bin and the cross-bin structure is not in
      this appendix); a diagonal chi2 over-counts information -- the same caveat as the
      K&P18 compilation.
    * The quoted f*sigma8 is the ShapeFit-compressed parameter, whose amplitude is s8
      (Eq. 4.10 of the paper) rather than sigma8. Table 9 notes the reported ratio
      includes the m-correction factor, and we take the appendix datavector as
      published without further conversion. It is therefore a *modern anchor* for the
      growth shape, not a drop-in replacement for sigma8-normalised compilations.
    * No Alcock-Paczynski fiducial correction is applied here either.
"""
import hashlib
import re
import sys

FIELDS = ("tracer", "z_eff", "fsigma8", "sigma", "cov_diag_x1e4", "year")

# The baseline block starts here in the v5 text; ShapeFit-alone is the earlier half.
BASELINE_MARK = "ShapeFit fits in combination with the BAO recon"

BLOCK = re.compile(r"For the (\w+) sample at zeff = ([0-9.]+) we find")
NUM = re.compile(r"-?\d+\.\d+")

# spot values (v5) -- the extraction fails loudly if these move
SPOT = {"BGS": 0.396326, "QSO": 0.436849}


def parse(text):
    i = text.find(BASELINE_MARK)
    if i < 0:
        raise SystemExit("baseline-mark not found: is this the v5 text?")
    body = text[i:]
    lines = body.splitlines()
    rows = []
    for n, line in enumerate(lines):
        m = BLOCK.search(line)
        if not m:
            continue
        tracer, z = m.group(1), float(m.group(2))
        # the block ends at the next "For the ... sample" or at appendix B
        j = n + 1
        while j < len(lines) and not BLOCK.search(lines[j]) and "B Consistency tests" not in lines[j]:
            j += 1
        block = lines[n:j]

        # f*sigma8 datavector entry: the number on the line just above "f s8(z)"
        fs8 = None
        for k, l in enumerate(block):
            if re.search(r"f\s*s8\(", l):
                for back in range(k - 1, max(k - 5, -1), -1):
                    if block[back].strip():
                        nums = NUM.findall(block[back])
                        if nums:
                            fs8 = float(nums[-1])
                            break
                break
        if fs8 is None:
            raise SystemExit("no f*sigma8 value parsed for %s" % tracer)

        # covariance: upper triangle of the 4x4; a33 (the f*sigma8 diagonal) is token 7
        t0 = None
        for k, l in enumerate(block):
            if "following covariance" in l:
                t0 = k
                break
        if t0 is None:
            raise SystemExit("no covariance block for %s" % tracer)
        # layout of the 4x4 upper triangle (pdftotext -layout):
        #   row1: a11 a12 a13 a14
        #   row2: (contains "10-4")  -  a22 a23 a24
        #   row3: -  -  a33 [a34]
        #   row4: [ - ]  a44
        # so a33 is the first number on the first numeric line AFTER the "10-4" row.
        i2 = None
        for k in range(t0 + 1, len(block)):
            if "10-4" in block[k] or "10−4" in block[k]:
                i2 = k
                break
        if i2 is None:
            raise SystemExit("%s: no '10-4' covariance row found" % tracer)
        a33 = None
        for k in range(i2 + 1, len(block)):
            nums = NUM.findall(block[k])
            if nums:
                a33 = float(nums[0])
                break
        if a33 is None:
            raise SystemExit("%s: no covariance diagonal parsed" % tracer)
        if not (0.0 < a33 < 5000.0):
            raise SystemExit("%s: implausible f*sigma8 covariance diagonal %r" % (tracer, a33))
        sigma = (a33 * 1e-4) ** 0.5
        rows.append({"tracer": tracer, "z_eff": z, "fsigma8": fs8, "sigma": sigma,
                     "cov_diag_x1e4": a33, "year": 2024})
    return rows


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    raw = open(src, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    text = raw.decode("latin-1")
    rows = parse(text)

    if len(rows) != 6:
        raise SystemExit("expected 6 bins, parsed %d" % len(rows))
    tracers = [r["tracer"] for r in rows]
    if tracers != ["BGS", "LRG1", "LRG2", "LRG3", "ELG2", "QSO"]:
        raise SystemExit("tracer order changed: %r" % tracers)
    zs = [r["z_eff"] for r in rows]
    if zs != sorted(zs):
        raise SystemExit("bins not ascending in z: %r" % zs)
    for name, val in SPOT.items():
        got = next(r["fsigma8"] for r in rows if r["tracer"] == name)
        if abs(got - val) > 1e-6:
            raise SystemExit("spot check failed for %s: %r != %r" % (name, got, val))

    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# DESI DR1 full-shape f*sigma8, ShapeFit+BAO compressed datavector\n")
        fh.write("# source: DESI 2024 V, arXiv:2411.12021v5, Appendix A (baseline: ShapeFit + BAO reconstruction)\n")
        fh.write("# extracted from the PDF text by scripts/extract_desi_rsd_table.py (not retyped)\n")
        fh.write("# sha256(pdftotext text) = %s\n" % sha)
        fh.write("# caveats: DIAGONAL errors only (published bins are correlated); f*sigma8 is the\n")
        fh.write("# ShapeFit-compressed parameter (s8 convention, paper Eq. 4.10); no AP fiducial correction.\n")
        fh.write(",".join(FIELDS) + "\n")
        for r in rows:
            fh.write("%s,%.2f,%.6f,%.6f,%.6f,%d\n"
                     % (r["tracer"], r["z_eff"], r["fsigma8"], r["sigma"],
                        r["cov_diag_x1e4"], r["year"]))
    print("wrote %s (%d rows)" % (dst, len(rows)))
    for r in rows:
        print("  %-5s z=%.2f  f*sigma8=%.6f +- %.6f" % (r["tracer"], r["z_eff"],
                                                         r["fsigma8"], r["sigma"]))


if __name__ == "__main__":
    main()
