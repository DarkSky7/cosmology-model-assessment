#!/usr/bin/env python
"""Extract the 63-point f*sigma8 compilation from Kazantzidis & Perivolaropoulos 2018.

SOURCE
    L. Kazantzidis & L. Perivolaropoulos, "Evolution of the f sigma_8 tension with the
    Planck15/LambdaCDM determination and implications for modified gravity theories",
    arXiv:1803.01337v4 (2018), Table II -- 63 RSD points published 2006-2018.

WHY THIS SCRIPT EXISTS
    The table is NOT retyped from memory or from a web summary. It is parsed out of the
    publisher's PDF with `pdftotext -layout`, and the parser is verified by count, range
    and cross-checks that fail loudly. Two arXiv IDs recalled from memory for this
    literature were already wrong once during this project (see docs/SPACE.md section 5);
    an unverified data point is worse than a missing one.

    The extraction is reproducible:
        curl -sL -o kp2018.pdf https://arxiv.org/pdf/1803.01337v4
        pdftotext -layout kp2018.pdf kp2018.txt
        python scripts/extract_rsd_table.py kp2018.txt data/rsd/kp2018_fsigma8.csv

    Re-running it against a later version of the paper MUST be treated as a new dataset
    (the paper's own early/late split depends on the publication years in column 6).

WHAT THE CSV CARRIES
    index, dataset, z, fsigma8, sigma, ref, year  -- and nothing inferred. The fiducial
    cosmology column is deliberately NOT carried: we do not implement the Alcock-Paczynski
    fiducial correction (Eq. 1.7), and the paper measures that correction at <=3% for
    z < 1. Its absence is stated in the report rather than silently applied.
"""

import hashlib
import re
import sys

FIELDS = ("index", "dataset", "z", "fsigma8", "sigma", "ref", "year")

# pdftotext renders the "+-" glyph as U+FFFD (or as a literal +/- in other builds).
PLUSMINUS = ("\ufffd", "\u00b1", "+/-")

YEAR_RE = re.compile(r"\b(20\d\d)\s*$|\b(20\d\d)\b")
REF_RE = re.compile(r"\[[^\]]*\]")


def parse_plusminus(line):
    """Split a row at the +- glyph -> (left part, error string)."""
    for sep in PLUSMINUS:
        if sep in line:
            left, right = line.split(sep, 1)
            m = re.match(r"\s*([0-9]*\.?[0-9]+)", right)
            if not m:
                raise ValueError("no error value after +- in: %r" % line)
            return left, float(m.group(1))
    raise ValueError("no +- glyph in: %r" % line)


def parse_table(text):
    rows = []
    for raw in text.splitlines():
        line = raw.rstrip()
        # a data row starts with an integer index followed by a dataset name
        m = re.match(r"^\s*(\d{1,2})\s+(\S.*)$", line)
        if not m:
            continue
        index = int(m.group(1))
        if not (1 <= index <= 200):        # table has 63 rows; loose upper guard
            continue
        rest = m.group(2)
        try:
            left, sigma = parse_plusminus(rest)
        except ValueError:
            continue                        # not a data row (prose, headers, figures)
        tokens = left.split()
        # strip reference tags that can appear before the numbers
        tokens = [t for t in tokens if not REF_RE.fullmatch(t)]
        if len(tokens) < 3:
            continue
        try:
            value = float(tokens[-1])
            z = float(tokens[-2])
        except ValueError:
            continue
        dataset = " ".join(tokens[:-2]).strip()
        if not dataset or not re.match(r"^[A-Za-z0-9]", dataset):
            continue
        years = [int(y) for y in re.findall(r"\b(20\d\d)\b", line)]
        year = years[-1] if years else None
        refs = REF_RE.findall(line)
        ref = refs[0] if refs else ""
        rows.append({"index": index, "dataset": dataset, "z": z,
                     "fsigma8": value, "sigma": sigma, "ref": ref, "year": year})
    return rows


def validate(rows):
    """Loud checks -- the only thing standing between a parse bug and a published number."""
    errs = []
    idx = [r["index"] for r in rows]
    if len(rows) != 63:
        errs.append("expected 63 data rows, parsed %d" % len(rows))
    if idx != list(range(1, len(rows) + 1)):
        errs.append("index column is not 1..N consecutive: %s" % idx[:12])
    for r in rows:
        if not (0.0 <= r["z"] <= 3.0):
            errs.append("index %d: implausible z=%r" % (r["index"], r["z"]))
        if not (0.02 <= r["sigma"] <= 0.30):
            errs.append("index %d: implausible sigma=%r" % (r["index"], r["sigma"]))
        if not (0.1 <= r["fsigma8"] <= 1.0):
            errs.append("index %d: implausible fsigma8=%r" % (r["index"], r["fsigma8"]))
        if r["year"] is None or not (2005 <= r["year"] <= 2019):
            errs.append("index %d: bad year %r" % (r["index"], r["year"]))
    # spot values quoted verbatim in the extracted text and in the paper's abstract
    spot = {1: ("SDSS-LRG", 0.35, 0.440, 0.050),
            3: ("2dFGRS", 0.17, 0.510, 0.060),
            10: ("WiggleZ", 0.44, 0.413, 0.080),
            27: ("FastSound", 1.40, 0.482, 0.116)}
    for i, (name, z, v, s) in spot.items():
        r = rows[i - 1]
        if (r["dataset"] != name or abs(r["z"] - z) > 1e-9
                or abs(r["fsigma8"] - v) > 1e-9 or abs(r["sigma"] - s) > 1e-9):
            errs.append("spot check failed at index %d: %r vs %s %s %s %s"
                        % (i, r, name, z, v, s))
    if errs:
        raise SystemExit("EXTRACTION FAILED:\n  " + "\n  ".join(errs))
    return True


def main(argv):
    if len(argv) != 3:
        raise SystemExit("usage: extract_rsd_table.py <kp2018.txt> <out.csv>")
    src, out = argv[1], argv[2]
    text = open(src, encoding="utf-8", errors="replace").read()
    rows = parse_table(text)
    validate(rows)
    pdf = src.rsplit(".", 1)[0] + ".pdf"
    try:
        sha = hashlib.sha256(open(pdf, "rb").read()).hexdigest()
    except OSError:
        sha = "(pdf not present beside the text file)"
    header = [
        "# f*sigma8 RSD compilation -- Kazantzidis & Perivolaropoulos 2018, Table II",
        "# arXiv:1803.01337v4 (2018). 63 points published 2006-2018.",
        "# Extracted mechanically by scripts/extract_rsd_table.py from pdftotext -layout",
        "# output; NOT transcribed by hand and NOT taken from any secondary source.",
        "# source_pdf_sha256: %s" % sha,
        "# columns: index,dataset,z,fsigma8,sigma,ref,year",
        "# NOT carried: the per-point fiducial cosmology (the Alcock-Paczynski correction",
        "#   of their Eq. 1.7, measured by the authors at <=3%% for z<1, is not applied).",
        "#   Points are NOT independent (overlapping samples and repeat analyses of the",
        "#   same survey) and no full covariance exists -- diagonal errors are an",
        "#   approximation the source paper also makes, and it over-counts information.",
    ]
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(header) + "\n")
        fh.write(",".join(FIELDS) + "\n")
        for r in rows:
            fh.write("%d,%s,%.6g,%.6g,%.6g,%s,%d\n"
                     % (r["index"], r["dataset"].replace(",", " "), r["z"],
                        r["fsigma8"], r["sigma"], r["ref"].replace(",", " "), r["year"]))
    zs = [r["z"] for r in rows]
    print("wrote %s: %d rows, z in [%.3f, %.3f], years %d-%d"
          % (out, len(rows), min(zs), max(zs),
             min(r["year"] for r in rows), max(r["year"] for r in rows)))
    print("EXTRACTION OK (63 rows, index 1..63 consecutive, 4 spot checks pass)")


if __name__ == "__main__":
    main(sys.argv)
