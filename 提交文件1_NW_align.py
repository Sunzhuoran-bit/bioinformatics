#!/usr/bin/env python3
"""
Needleman-Wunsch global alignment with affine gap penalties.

This script is intentionally self-contained. It uses only the Python standard
library and does not call any existing dynamic-programming alignment package.
"""

from __future__ import annotations

import argparse
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple
from xml.sax.saxutils import escape


GAP_OPEN = -11
GAP_EXTEND = -1
NEG_INF = -10**12

DEFAULT_FASTA = "uniprotkb_protein_name_myoglobin_standard20_A.fast.fasta"
DEFAULT_OUTPUT = "提交文件2_myoglobin_NW_results.xlsx"


BLOSUM62_TEXT = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
""".strip()


def parse_blosum62(text: str = BLOSUM62_TEXT) -> Dict[Tuple[str, str], int]:
    lines = [line.split() for line in text.splitlines() if line.strip()]
    headers = lines[0]
    matrix: Dict[Tuple[str, str], int] = {}
    for row in lines[1:]:
        aa = row[0]
        scores = row[1:]
        if len(scores) != len(headers):
            raise ValueError(f"Bad BLOSUM62 row for {aa}")
        for bb, score in zip(headers, scores):
            matrix[(aa, bb)] = int(score)
    return matrix


BLOSUM62 = parse_blosum62()


@dataclass(frozen=True)
class FastaRecord:
    uniprot_id: str
    header: str
    sequence: str


@dataclass(frozen=True)
class AlignmentResult:
    seq1_id: str
    seq2_id: str
    score: int
    aligned_seq1: str
    aligned_seq2: str
    identity_by_seq1_length: float
    identity_by_seq2_length: float


def parse_fasta(path: Path) -> List[FastaRecord]:
    records: List[FastaRecord] = []
    header = ""
    chunks: List[str] = []

    def flush() -> None:
        if not header:
            return
        sequence = "".join(chunks).replace(" ", "").upper()
        parts = header.split("|")
        if len(parts) >= 3:
            uniprot_id = parts[1]
        else:
            uniprot_id = header[1:].split()[0]
        records.append(FastaRecord(uniprot_id, header, sequence))

    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line
                chunks = []
            else:
                chunks.append(line)
        flush()

    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    return records


def nw_affine_align(seq1: str, seq2: str) -> Tuple[int, str, str]:
    """Global alignment using BLOSUM62 and affine gap penalties."""
    n = len(seq1)
    m = len(seq2)

    # State numbers used in traceback matrices.
    M_STATE = 0
    X_STATE = 1  # seq1 character aligned to a gap in seq2
    Y_STATE = 2  # gap in seq1 aligned to a seq2 character

    m_score = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    x_score = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
    y_score = [[NEG_INF] * (m + 1) for _ in range(n + 1)]

    m_trace = [bytearray(m + 1) for _ in range(n + 1)]
    x_trace = [bytearray(m + 1) for _ in range(n + 1)]
    y_trace = [bytearray(m + 1) for _ in range(n + 1)]

    m_score[0][0] = 0

    for i in range(1, n + 1):
        if i == 1:
            x_score[i][0] = GAP_OPEN
            x_trace[i][0] = M_STATE
        else:
            x_score[i][0] = x_score[i - 1][0] + GAP_EXTEND
            x_trace[i][0] = X_STATE

    for j in range(1, m + 1):
        if j == 1:
            y_score[0][j] = GAP_OPEN
            y_trace[0][j] = M_STATE
        else:
            y_score[0][j] = y_score[0][j - 1] + GAP_EXTEND
            y_trace[0][j] = Y_STATE

    for i in range(1, n + 1):
        aa = seq1[i - 1]
        prev_m_row = m_score[i - 1]
        prev_x_row = x_score[i - 1]
        prev_y_row = y_score[i - 1]
        cur_m_row = m_score[i]
        cur_x_row = x_score[i]
        cur_y_row = y_score[i]
        cur_m_trace = m_trace[i]
        cur_x_trace = x_trace[i]
        cur_y_trace = y_trace[i]

        for j in range(1, m + 1):
            bb = seq2[j - 1]
            substitution = BLOSUM62[(aa, bb)]

            best_diag = prev_m_row[j - 1]
            prev_state = M_STATE
            diag_x = prev_x_row[j - 1]
            diag_y = prev_y_row[j - 1]
            if diag_x > best_diag:
                best_diag = diag_x
                prev_state = X_STATE
            if diag_y > best_diag:
                best_diag = diag_y
                prev_state = Y_STATE
            cur_m_row[j] = best_diag + substitution
            cur_m_trace[j] = prev_state

            best_x = prev_x_row[j] + GAP_EXTEND
            prev_state = X_STATE
            open_x = prev_m_row[j] + GAP_OPEN
            if open_x > best_x:
                best_x = open_x
                prev_state = M_STATE
            cur_x_row[j] = best_x
            cur_x_trace[j] = prev_state

            best_y = cur_y_row[j - 1] + GAP_EXTEND
            prev_state = Y_STATE
            open_y = cur_m_row[j - 1] + GAP_OPEN
            if open_y > best_y:
                best_y = open_y
                prev_state = M_STATE
            cur_y_row[j] = best_y
            cur_y_trace[j] = prev_state

    best_score = m_score[n][m]
    state = M_STATE
    if x_score[n][m] > best_score:
        best_score = x_score[n][m]
        state = X_STATE
    if y_score[n][m] > best_score:
        best_score = y_score[n][m]
        state = Y_STATE

    aligned1: List[str] = []
    aligned2: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == M_STATE:
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            state = m_trace[i][j]
            i -= 1
            j -= 1
        elif state == X_STATE:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            state = x_trace[i][j]
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            state = y_trace[i][j]
            j -= 1

    aligned1.reverse()
    aligned2.reverse()
    return best_score, "".join(aligned1), "".join(aligned2)


def identity_values(aligned1: str, aligned2: str, len1: int, len2: int) -> Tuple[float, float]:
    matches = sum(1 for a, b in zip(aligned1, aligned2) if a == b and a != "-")
    return matches / len1, matches / len2


def score_alignment(aligned1: str, aligned2: str) -> int:
    """Recompute an alignment score from two aligned sequences."""
    total = 0
    gap_in_seq1_open = False
    gap_in_seq2_open = False

    for a, b in zip(aligned1, aligned2):
        if a == "-" and b == "-":
            raise ValueError("An alignment column cannot contain two gaps")
        if a == "-":
            total += GAP_EXTEND if gap_in_seq1_open else GAP_OPEN
            gap_in_seq1_open = True
            gap_in_seq2_open = False
        elif b == "-":
            total += GAP_EXTEND if gap_in_seq2_open else GAP_OPEN
            gap_in_seq2_open = True
            gap_in_seq1_open = False
        else:
            total += BLOSUM62[(a, b)]
            gap_in_seq1_open = False
            gap_in_seq2_open = False
    return total


def pairwise_alignments(records: Sequence[FastaRecord]) -> Iterable[AlignmentResult]:
    for i in range(len(records)):
        rec1 = records[i]
        for j in range(i + 1, len(records)):
            rec2 = records[j]
            score, aligned1, aligned2 = nw_affine_align(rec1.sequence, rec2.sequence)
            id1, id2 = identity_values(aligned1, aligned2, len(rec1.sequence), len(rec2.sequence))
            yield AlignmentResult(rec1.uniprot_id, rec2.uniprot_id, score, aligned1, aligned2, id1, id2)


def _column_name(index: int) -> str:
    name = ""
    while index:
        index, remainder = divmod(index - 1, 26)
        name = chr(65 + remainder) + name
    return name


def _inline_string_cell(row: int, col: int, value: str, style: int | None = None) -> str:
    ref = f"{_column_name(col)}{row}"
    style_attr = f' s="{style}"' if style is not None else ""
    text = escape(value)
    return f'<c r="{ref}" t="inlineStr"{style_attr}><is><t>{text}</t></is></c>'


def _number_cell(row: int, col: int, value: int | float, style: int | None = None) -> str:
    ref = f"{_column_name(col)}{row}"
    style_attr = f' s="{style}"' if style is not None else ""
    return f'<c r="{ref}"{style_attr}><v>{value}</v></c>'


def write_results_xlsx(results: Sequence[AlignmentResult], output_path: Path) -> None:
    headers = [
        "seq1_uniprot_id",
        "seq2_uniprot_id",
        "NW_affine_score",
        "aligned_seq1_with_gap",
        "aligned_seq2_with_gap",
        "identity_by_seq1_length",
        "identity_by_seq2_length",
    ]

    rows: List[str] = []
    header_cells = [
        _inline_string_cell(1, col, header, style=1)
        for col, header in enumerate(headers, start=1)
    ]
    rows.append('<row r="1">' + "".join(header_cells) + "</row>")

    for row_number, result in enumerate(results, start=2):
        cells = [
            _inline_string_cell(row_number, 1, result.seq1_id),
            _inline_string_cell(row_number, 2, result.seq2_id),
            _number_cell(row_number, 3, result.score),
            _inline_string_cell(row_number, 4, result.aligned_seq1, style=2),
            _inline_string_cell(row_number, 5, result.aligned_seq2, style=2),
            _number_cell(row_number, 6, round(result.identity_by_seq1_length, 6), style=3),
            _number_cell(row_number, 7, round(result.identity_by_seq2_length, 6), style=3),
        ]
        rows.append(f'<row r="{row_number}">' + "".join(cells) + "</row>")

    final_row = len(results) + 1
    sheet_xml = f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
           xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheetViews>
    <sheetView workbookViewId="0">
      <pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>
      <selection pane="bottomLeft" activeCell="A2" sqref="A2"/>
    </sheetView>
  </sheetViews>
  <cols>
    <col min="1" max="1" width="16" customWidth="1"/>
    <col min="2" max="2" width="16" customWidth="1"/>
    <col min="3" max="3" width="16" customWidth="1"/>
    <col min="4" max="5" width="95" customWidth="1"/>
    <col min="6" max="7" width="22" customWidth="1"/>
  </cols>
  <sheetData>
    {''.join(rows)}
  </sheetData>
  <autoFilter ref="A1:G{final_row}"/>
</worksheet>'''

    content_types_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
  <Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>
  <Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>
</Types>'''

    root_rels_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/>
</Relationships>'''

    workbook_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
          xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
    <sheet name="NW_results" sheetId="1" r:id="rId1"/>
  </sheets>
</workbook>'''

    workbook_rels_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>'''

    styles_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <fonts count="2">
    <font><sz val="11"/><name val="Calibri"/></font>
    <font><b/><color rgb="FFFFFFFF"/><sz val="11"/><name val="Calibri"/></font>
  </fonts>
  <fills count="3">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF1F4E79"/><bgColor indexed="64"/></patternFill></fill>
  </fills>
  <borders count="2">
    <border><left/><right/><top/><bottom/><diagonal/></border>
    <border>
      <left style="thin"><color rgb="FFD9E2EC"/></left>
      <right style="thin"><color rgb="FFD9E2EC"/></right>
      <top style="thin"><color rgb="FFD9E2EC"/></top>
      <bottom style="thin"><color rgb="FFD9E2EC"/></bottom>
      <diagonal/>
    </border>
  </borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="4">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1">
      <alignment horizontal="center" vertical="center"/>
    </xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0" applyAlignment="1">
      <alignment vertical="center"/>
    </xf>
    <xf numFmtId="10" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1">
      <alignment horizontal="right" vertical="center"/>
    </xf>
  </cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>'''

    core_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties"
                   xmlns:dc="http://purl.org/dc/elements/1.1/"
                   xmlns:dcterms="http://purl.org/dc/terms/"
                   xmlns:dcmitype="http://purl.org/dc/dcmitype/"
                   xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">
  <dc:title>Myoglobin NW affine alignment results</dc:title>
  <dc:creator>NW affine Python script</dc:creator>
</cp:coreProperties>'''

    app_xml = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"
            xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">
  <Application>Python standard library</Application>
</Properties>'''

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(output_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", content_types_xml)
        zf.writestr("_rels/.rels", root_rels_xml)
        zf.writestr("xl/workbook.xml", workbook_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", workbook_rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
        zf.writestr("xl/styles.xml", styles_xml)
        zf.writestr("docProps/core.xml", core_xml)
        zf.writestr("docProps/app.xml", app_xml)


def run_self_test() -> None:
    if BLOSUM62[("W", "W")] != 11 or BLOSUM62[("A", "A")] != 4:
        raise AssertionError("BLOSUM62 matrix parse failed")

    score, aligned1, aligned2 = nw_affine_align("AC", "AC")
    if (score, aligned1, aligned2) != (13, "AC", "AC"):
        raise AssertionError(f"Unexpected simple match: {score}, {aligned1}, {aligned2}")

    score, aligned1, aligned2 = nw_affine_align("AC", "A")
    if score != score_alignment(aligned1, aligned2):
        raise AssertionError("Traceback score does not match recomputed score")
    if len(aligned1) != len(aligned2):
        raise AssertionError("Aligned strings must have the same length")

    score, aligned1, aligned2 = nw_affine_align("AAAA", "A")
    if score != 4 + GAP_OPEN + 2 * GAP_EXTEND:
        raise AssertionError("Gap opening/extension test failed")

    print("Self-test passed.")
    print(f"Example A C vs A: score={score_alignment('AC', 'A-')}, alignment=AC / A-")


def main() -> None:
    parser = argparse.ArgumentParser(description="NW global alignment with affine gap penalties.")
    parser.add_argument("--fasta", default=DEFAULT_FASTA, help="Input FASTA file.")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="Output .xlsx file.")
    parser.add_argument("--self-test", action="store_true", help="Run small correctness checks and exit.")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return

    fasta_path = Path(args.fasta)
    output_path = Path(args.output)
    start = time.perf_counter()

    records = parse_fasta(fasta_path)
    expected_pairs = len(records) * (len(records) - 1) // 2
    print(f"Loaded {len(records)} FASTA records from {fasta_path}")
    print(f"Running {expected_pairs} pairwise global alignments...")

    results = list(pairwise_alignments(records))
    write_results_xlsx(results, output_path)

    elapsed = time.perf_counter() - start
    print(f"Wrote {len(results)} rows to {output_path}")
    print(f"Elapsed time: {elapsed:.2f} seconds")


if __name__ == "__main__":
    main()
