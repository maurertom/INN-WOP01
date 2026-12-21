"""Write docs/result_files.md: every table of a complete run in results/, with its columns and types.

usage: checks/list_result_files.py [results folder]

The results folder defaults to `results_dir` of the repository (INNWOP_RESULTS or config.yml). The figure output
(`results/figures/`) is left out. For every file the list gives the analysis notebook that writes it and the note
above the code cell that writes it, the number of rows and the columns with their types.
"""
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "result_files.md"
TABLE_SUFFIXES = {".csv", ".parquet"}
MAX_COLUMNS_LISTED = 14
MAX_NOTE_LENGTH = 220
MIN_NOTE_LENGTH = 30


def results_folder():
    """The results folder of the repository, or the one given on the command line."""
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(ROOT / "src"))
    import innwop as iw

    return Path(iw.io.results_dir()).resolve()


def first_sentence(markdown):
    """The first sentence of a markdown note, on one line; a heading is used only when the note has no text."""
    lines = [line.strip() for line in markdown.split("\n") if line.strip()]
    body = [line for line in lines if not line.startswith("#")]
    if not body:
        body = [line.lstrip("#").strip() for line in lines]
    text = " ".join(body)
    match = re.search(r"^(.+?[.!?])(\s|$)", text)
    sentence = match.group(1) if match else text
    if len(sentence) > MAX_NOTE_LENGTH:
        sentence = sentence[:MAX_NOTE_LENGTH].rsplit(" ", 1)[0] + " ..."
    return sentence


def name_pattern(literal):
    """A regular expression for a result name written in the code; `{...}` of an f-string matches any part."""
    pieces = re.split(r"\{[^}]*\}", literal)
    return re.compile("^" + "[^/]+".join(re.escape(piece) for piece in pieces) + "$")


def call_text(source, start):
    """The text of a call from its opening parenthesis to the matching closing one."""
    depth = 0
    for index in range(start, len(source)):
        if source[index] == "(":
            depth += 1
        elif source[index] == ")":
            depth -= 1
            if depth == 0:
                return source[start:index + 1]
    return source[start:]


def is_read(source, call_start):
    """True when the result path is opened for reading (read_h5ad(io.result(...)) and the like)."""
    before = source[max(0, call_start - 40):call_start]
    return re.search(r"read_[a-z0-9_]*\(\s*(iw\.)?$", before) is not None


def writers_of_results():
    """Per analysis notebook: the result names passed to save_result or io.result, and the note above the cell."""
    found = []
    string_literal = re.compile(r"""f?(["'])((?:\d\d_[a-z0-9_]+)/[^"'\n]+?)\1""")
    write_call = re.compile(r"(save_result|io\.result)\(")
    for notebook_path in sorted((ROOT / "analyses").glob("[0-9][0-9]_*/*.ipynb")):
        if notebook_path.parent.name == "00_upstream":
            continue
        notebook = json.loads(notebook_path.read_text())
        name = str(notebook_path.relative_to(ROOT / "analyses").with_suffix(""))
        note = ""
        for cell in notebook["cells"]:
            source = "".join(cell["source"])
            if cell["cell_type"] == "markdown":
                note = first_sentence(source)
                continue
            if cell["cell_type"] != "code":
                continue
            for call in write_call.finditer(source):
                if call.group(1) == "io.result" and is_read(source, call.start()):
                    continue
                arguments = call_text(source, call.end() - 1)
                for match in string_literal.finditer(arguments):
                    literal = match.group(2)
                    found.append(dict(pattern=name_pattern(literal), literal=literal, notebook=name, note=note))
    return found


def writers_from_readmes():
    """Per analysis folder README: the notebook, what it does, and the file names or patterns it writes."""
    found = []
    row = re.compile(r"^\| `(\d\d_[^`]+)\.ipynb` \| ([^|]+) \| [^|]* \| ([^|]+) \|")
    for readme in sorted((ROOT / "analyses").glob("[0-9][0-9]_*/README.md")):
        folder = readme.parent.name
        for line in readme.read_text().split("\n"):
            match = row.match(line)
            if match is None:
                continue
            notebook, what, writes = match.groups()
            names = re.findall(r"`([^`]+)`", writes)
            if not names:
                names = [piece.strip() for piece in writes.split(",") if piece.strip()]
            for written in names:
                pattern = re.compile("^" + re.escape(written).replace("\\*", "[^/]*") + "$")
                found.append(dict(folder=folder, pattern=pattern, notebook=f"{folder}/{notebook}",
                                  note=what.strip()[0].upper() + what.strip()[1:] + "."))
    return found


def writer_of(relative_name, writers, readme_writers):
    """The notebook cell that names the file; else the folder README row that lists it."""
    exact = [w for w in writers if w["literal"] == relative_name]
    if exact:
        return exact[0]
    for writer in writers:
        if writer["pattern"].match(relative_name):
            return writer
    folder, name = relative_name.split("/", 1)
    for writer in readme_writers:
        if writer["folder"] == folder and writer["pattern"].match(name):
            return writer
    return None


def type_word(dtype):
    """A short name for a column type."""
    text = str(dtype)
    if text.startswith("dictionary") or text == "category":
        return "category"
    if text in ("string", "large_string", "object"):
        return "text"
    if text.startswith("timestamp") or text.startswith("datetime"):
        return "date"
    if text.startswith("list") or text.startswith("large_list"):
        return "list"
    return {"double": "float64", "float": "float32", "int8": "int8", "int16": "int16", "int32": "int32",
            "int64": "int64", "bool": "bool"}.get(text, text)


def table_columns(path):
    """Rows and (column, type) pairs of a CSV or parquet table."""
    if path.suffix == ".parquet":
        parquet_file = pq.ParquetFile(path)
        schema = parquet_file.schema_arrow
        columns = []
        for field in schema:
            columns.append((field.name, type_word(field.type)))
        return parquet_file.metadata.num_rows, columns
    table = pd.read_csv(path, low_memory=False)
    columns = []
    for column in table.columns:
        dtype = table[column].dtype
        if dtype == object:
            non_missing = table[column].dropna()
            if len(non_missing) and non_missing.map(lambda v: isinstance(v, bool)).all():
                columns.append((column, "bool"))
                continue
        columns.append((column, type_word(dtype)))
    return len(table), columns


def anndata_summary(path):
    """Cells, genes and the parts of an AnnData file, read with h5py."""
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        index_name = obs.attrs["_index"]
        n_obs = len(obs[index_name])
        var = handle["var"]
        n_var = len(var[var.attrs["_index"]])
        obs_columns = [c for c in obs.attrs.get("column-order", []) if c != index_name]
        layers = sorted(handle["layers"].keys()) if "layers" in handle else []
        obsm = sorted(handle["obsm"].keys()) if "obsm" in handle else []
    parts = [f"{n_obs:,} rows (cells or units) by {n_var:,} genes"]
    if obs_columns:
        parts.append("obs: " + ", ".join(f"`{c}`" for c in obs_columns))
    if layers:
        parts.append("layers: " + ", ".join(f"`{c}`" for c in layers))
    if obsm:
        parts.append("obsm: " + ", ".join(f"`{c}`" for c in obsm))
    return n_obs, "; ".join(parts)


def other_summary(path):
    """A short description of a file that is not a table."""
    if path.suffix == ".npz":
        with np.load(path) as arrays:
            return "arrays: " + ", ".join(f"`{k}` {arrays[k].dtype} {arrays[k].shape}" for k in arrays.files)
    if path.suffix == ".json":
        content = json.loads(path.read_text())
        if isinstance(content, dict):
            return "keys: " + ", ".join(f"`{k}`" for k in content)
        return "JSON"
    if path.suffix in (".png", ".pdf"):
        return "picture"
    return ""


def column_text(columns):
    """`name` type, ...; a long list is cut after MAX_COLUMNS_LISTED columns, with the types of the rest."""
    shown = columns[:MAX_COLUMNS_LISTED]
    text = ", ".join(f"`{name}` {kind}" for name, kind in shown)
    rest = columns[MAX_COLUMNS_LISTED:]
    if rest:
        kinds = pd.Series([kind for _, kind in rest]).value_counts()
        kind_text = ", ".join(f"{count} {kind}" for kind, count in kinds.items())
        text += f", and {len(rest)} more ({kind_text})"
    return text


def cell(text):
    """Text safe inside a markdown table cell."""
    return str(text).replace("|", "\\|").replace("\n", " ")


def repository_paths(note, notebook):
    """A note with every file path that is relative to the notebook's folder written from the top of the repository."""
    folder = ROOT / "analyses" / Path(notebook).parent
    for match in re.finditer(r"`([^`\s]+/[^`\s]+)`", note):
        name = match.group(1)
        if (ROOT / name).exists():
            continue
        if not (folder / name).exists():
            continue
        full_name = str((folder / name).relative_to(ROOT))
        note = note.replace(f"`{name}`", f"`{full_name}`")
    return note


def main():
    results = results_folder()
    writers = writers_of_results()
    readme_writers = writers_from_readmes()
    readme_notes = {}
    for writer in readme_writers:
        readme_notes[writer["notebook"]] = writer["note"]
    files = []
    for path in sorted(results.rglob("*")):
        if not path.is_file() or path.name.startswith("."):
            continue
        relative = path.relative_to(results)
        if relative.parts[0] == "figures" or len(relative.parts) < 2:
            continue
        if any(part.endswith(".zarr") for part in relative.parts):
            continue
        files.append(path)

    lines = [
        "# Result files",
        "",
        "Every table that a complete run writes to `results/` (the figures in `results/figures/` aside), by analysis",
        "folder: the notebook that writes it, the note above the code that writes it, the number of rows and the",
        "columns with their types. Written by `checks/list_result_files.py` from a complete run; rerun it after a run",
        "to bring it up to date. Types: text, category, float64, float32, int64, bool; a wide table lists its first",
        f"{MAX_COLUMNS_LISTED} columns and the types of the rest.",
        "",
    ]
    by_folder = {}
    for path in files:
        folder = path.relative_to(results).parts[0]
        by_folder.setdefault(folder, []).append(path)

    zarr_folders = sorted(str(p.relative_to(results)) for p in results.rglob("*.zarr") if p.is_dir())
    not_matched = 0
    for folder, paths in by_folder.items():
        lines += [f"## {folder}", "", "| file | written by | what it holds | rows | columns |", "|---|---|---|---:|---|"]
        for path in paths:
            relative = str(path.relative_to(results))
            writer = writer_of(relative, writers, readme_writers)
            if writer is None:
                not_matched += 1
                written_by = ""
                note = ""
            else:
                written_by = f"`{writer['notebook']}`"
                note = writer["note"]
                says_only_save = note.lower().startswith(("save", "write"))
                if (says_only_save or len(note) < MIN_NOTE_LENGTH) and writer["notebook"] in readme_notes:
                    note = readme_notes[writer["notebook"]]
                note = repository_paths(note, writer["notebook"])
            if path.suffix in TABLE_SUFFIXES:
                rows, columns = table_columns(path)
                columns_text = column_text(columns)
                rows_text = f"{rows:,}"
            elif path.suffix == ".h5ad":
                rows, columns_text = anndata_summary(path)
                rows_text = f"{rows:,}"
            else:
                rows_text = ""
                columns_text = other_summary(path)
            name = str(path.relative_to(results / folder))
            lines.append(f"| `{cell(name)}` | {written_by} | {cell(note)} | {rows_text} | {cell(columns_text)} |")
        lines.append("")
    if zarr_folders:
        lines += ["Image stores (zarr folders, written by the H&E notebooks): "
                  + ", ".join(f"`{z}`" for z in zarr_folders) + ".", ""]
    OUT.write_text("\n".join(lines))
    print(f"{OUT.relative_to(ROOT)}: {len(files)} files in {len(by_folder)} folders; "
          f"{len(files) - not_matched} with their notebook, {not_matched} without")


if __name__ == "__main__":
    main()
