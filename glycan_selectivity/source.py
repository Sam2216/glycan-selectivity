"""Read the pinned supplemental workbook without a spreadsheet runtime."""


from __future__ import annotations
from dataclasses import dataclass
from hashlib import sha256
from math import isfinite
from pathlib import Path
import re
from urllib.request import urlopen
from xml.etree import ElementTree
from zipfile import ZipFile

SOURCE_URL = "https://ndownloader.figshare.com/files/33907590"
SOURCE_DOI = "https://doi.org/10.1021/acschembio.1c00689.s006"
SOURCE_SHA256 = "2520ee50777ccafaddf603b760156882a324017ce9949d5a469f7f07c6622636"
LECTINS = ("SNA.V", "MAL.I.V", "MAL.I.E", "MAL.II.V", "LFA", "AAL.V")


@dataclass(frozen=True)
class Glycan:
    chart_id: int
    structure: str
    excluded_by_source: bool
    scores: dict[str, float | None]


def verify(contents):
    if sha256(contents).hexdigest() != SOURCE_SHA256:
        raise ValueError("Workbook checksum does not match the archived Table S5.")


def download(path: Path):
    with urlopen(SOURCE_URL, timeout=30) as response:
        contents = response.read(2_000_000)
    verify(contents)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(contents)


def read_table(path: Path) -> list[Glycan]:
    verify(path.read_bytes())
    with ZipFile(path) as workbook:
        sheet = ElementTree.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
        strings = [
            "".join(text.text or "" for text in item.findall(".//{*}t"))
            for item in ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"))
        ]
        styles = ElementTree.fromstring(workbook.read("xl/styles.xml"))

    def read_cells(row):
        cells = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is None:
                continue
            if cell.get("t") == "s":
                value = strings[int(value)]
            column = re.match(r"[A-Z]+", cell.attrib["r"]).group()
            cells[column] = (value.strip(), int(cell.get("s", "0")))
        return cells

    rows = sheet.findall(".//{*}row")
    header = read_cells(next(row for row in rows if row.get("r") == "2"))
    if [header[column][0] for column in ("A", "B")] != [
        "Chart Number", "Structure on Masterlist"
    ]:
        raise ValueError("Unexpected chart ID or structure column.")
    columns = {label: column for column, (label, _) in header.items() if label in LECTINS}
    if columns.keys() != set(LECTINS):
        raise ValueError("A required lectin column is missing.")

    # The workbook defines source exclusions as red-highlighted glycans.
    fills = styles.find("{*}fills")
    red_fills = {
        index for index, fill in enumerate(fills)
        if any(color.get("rgb") == "FFFFC7CE" for color in fill.findall(".//{*}fgColor"))
    }
    excluded_styles = {
        index for index, style in enumerate(styles.find("{*}cellXfs"))
        if int(style.get("fillId", "0")) in red_fills
    }

    glycans = []
    for row in rows:
        cells = read_cells(row)
        chart_id = cells.get("A", ("", 0))[0]
        if not chart_id.isdecimal():
            continue
        structure, style = cells["B"]
        scores = {}
        for lectin, column in columns.items():
            value, _ = cells.get(column, ("", 0))
            score = float(value) if value else None
            if score is not None and not isfinite(score):
                raise ValueError(f"Non-finite score for {lectin}, glycan {chart_id}.")
            scores[lectin] = score
        glycans.append(Glycan(int(chart_id), structure, style in excluded_styles, scores))
    if sorted(glycan.chart_id for glycan in glycans) != list(range(1, 612)):
        raise ValueError("Expected CFG chart IDs 1 through 611 exactly once.")
    if sum(glycan.excluded_by_source for glycan in glycans) != 103:
        raise ValueError("Expected 103 source-flagged glycans.")
    return glycans
