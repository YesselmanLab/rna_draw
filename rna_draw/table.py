"""Tables of structures, one per row: the editor opens them and `rna_draw -table` draws them."""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rna_draw.reactivity.model import parse_value

# Header names each column goes by, lowercased, in order of preference (the editor reads the same).
_COLUMNS = {
    "structure": ["structure", "dot_bracket", "dotbracket", "secondary_structure", "ss"],
    "sequence": ["sequence", "seq"],
    "name": ["name", "id", "construct", "title"],
    "data": ["data", "reactivity", "reactivities", "values", "dms", "shape"],
}
_VALUE_SEPARATORS = re.compile(r"[\s,;\[\]]+")

Row = dict[str, Any]


@dataclass(frozen=True)
class TableRow:
    """One structure of a table.

    Attributes:
        name: The row's name, or `row N` (counted from 1) when the table has none.
        structure: Dot-bracket structure; `+` or `&` separates strands.
        sequence: One letter per nucleotide, or empty.
        data: One value per nucleotide (`None` where missing), or `None` when the row has no data.
    """

    name: str
    structure: str
    sequence: str = ""
    data: list[float | None] | None = None


def read_table(path: str | Path) -> list[TableRow]:
    """Read the structures in a table file.

    The format follows the file ending: `.csv`, `.tsv`, `.json`, `.jsonl` or
    `.parquet` (which needs pandas with pyarrow installed). JSON may be a list
    of rows or any layout `pandas.DataFrame.to_json` writes.

    Args:
        path: The table file.

    Returns:
        A row for each line of the table that holds a structure, in order.

    Raises:
        ValueError: The ending is not a table's, the file holds no table, it
            has no structure column, or a data cell holds something that is
            neither a number nor a missing value.
    """
    path = Path(path)
    ending = path.suffix.lower()
    if ending in (".csv", ".tsv"):
        rows = _delimited_rows(path)
    elif ending == ".json":
        rows = _frame_rows(json.loads(path.read_text(encoding="utf-8")))
    elif ending == ".jsonl":
        lines = path.read_text(encoding="utf-8").splitlines()
        rows = [json.loads(line) for line in lines if line.strip()]
    elif ending == ".parquet":
        rows = _parquet_rows(path)
    else:
        raise ValueError(f"{path.name}: a table ends in .csv, .tsv, .json, .jsonl or .parquet")
    return table_rows(rows)


def table_rows(rows: list[Row]) -> list[TableRow]:
    """Pick the structures out of rows of cells keyed by column name.

    Args:
        rows: The table's rows.

    Returns:
        A `TableRow` for each row that holds a structure.

    Raises:
        ValueError: No column holds structures, or a data cell cannot be read.
    """
    names = list(rows[0]) if rows else []
    columns = {kind: _column(names, aliases) for kind, aliases in _COLUMNS.items()}
    if columns["structure"] is None:
        found = ", ".join(map(str, names)) or "(empty table)"
        wanted = ", ".join(_COLUMNS["structure"])
        raise ValueError(f'no "structure" column among: {found}. A table needs one named {wanted}')

    read = []
    for number, row in enumerate(rows, start=1):
        structure = _text(row.get(columns["structure"]))
        if not structure:
            continue
        name = _text(row.get(columns["name"])) or f"row {number}"
        sequence = _text(row.get(columns["sequence"]))
        read.append(TableRow(name, structure, sequence, _values(row.get(columns["data"]), name)))
    return read


def _column(names: list[str], aliases: list[str]) -> str | None:
    """The column of `names` that goes by the first of `aliases` to be found, in any case."""
    by_lowercase = {str(name).strip().lower(): name for name in reversed(names)}
    return next((by_lowercase[alias] for alias in aliases if alias in by_lowercase), None)


def _text(cell: Any) -> str:
    """A cell as text; an empty or missing cell (also a float NaN from pandas) is ''."""
    if cell is None or cell != cell:
        return ""
    return str(cell).strip()


def _values(cell: Any, name: str) -> list[float | None] | None:
    """A data cell as one value per nucleotide, or `None` for an empty cell.

    The cell is a list, or text with spaces, commas or semicolons between the
    values and brackets around them or not.
    """
    if cell is None or isinstance(cell, float):
        return None
    if isinstance(cell, str):
        tokens: list[Any] = [token for token in _VALUE_SEPARATORS.split(cell) if token]
    else:
        tokens = list(cell)
    if not tokens:
        return None
    try:
        return [None if token is None else parse_value(str(token)) for token in tokens]
    except ValueError:
        raise ValueError(f"{name}: the data holds something that is not a number") from None


def _delimited_rows(path: Path) -> list[Row]:
    """The rows of a CSV or TSV file with a header line; tabs in the header make it a TSV."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = handle.readline()
        handle.seek(0)
        return list(csv.DictReader(handle, delimiter="\t" if "\t" in header else ","))


def _frame_rows(parsed: Any) -> list[Row]:
    """The rows of a data frame saved as JSON, in any layout pandas writes."""
    if isinstance(parsed, list):
        return parsed
    if not isinstance(parsed, dict):
        raise ValueError("not a table: expected rows or columns")
    if isinstance(parsed.get("columns"), list) and isinstance(parsed.get("data"), list):
        return [dict(zip(parsed["columns"], row)) for row in parsed["data"]]
    if not all(isinstance(part, dict) for part in parsed.values()):
        raise ValueError("not a table: expected rows or columns")
    if _column(list(parsed), _COLUMNS["structure"]) is None:
        return list(parsed.values())
    ids = list(next(iter(parsed.values())))
    return [{name: cells.get(row_id) for name, cells in parsed.items()} for row_id in ids]


def _parquet_rows(path: Path) -> list[Row]:
    """The rows of a Parquet file, read with pandas."""
    try:
        import pandas

        return pandas.read_parquet(path).to_dict("records")
    except ImportError:
        raise ValueError(
            f"{path.name}: reading Parquet needs pandas and pyarrow (pip install pandas pyarrow)"
        ) from None


__all__ = ["TableRow", "read_table", "table_rows"]
