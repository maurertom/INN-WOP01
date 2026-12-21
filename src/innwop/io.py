"""Paths and loaders of the data bundle (``INNWOP_DATA`` or ``data_dir`` in config.yml) and the results."""

from __future__ import annotations

import os
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


@lru_cache
def repo_root() -> Path:
    """The folder that holds ``config.yml``."""
    here = Path.cwd().resolve()
    for folder in [here, *here.parents]:
        if (folder / "config.yml").is_file() and (folder / "src" / "innwop").is_dir():
            return folder
    # outside the checkout: the editable install's src/innwop/
    return Path(__file__).resolve().parents[2]


@lru_cache
def _config() -> dict:
    path = repo_root() / "config.yml"
    return yaml.safe_load(path.read_text()) if path.is_file() else {}


def _folder(env: str, key: str, default: str) -> Path:
    value = os.environ.get(env) or _config().get(key, default)
    path = Path(value).expanduser()
    return path if path.is_absolute() else repo_root() / path


def data_dir() -> Path:
    return _folder("INNWOP_DATA", "data_dir", "data")


def results_dir() -> Path:
    return _folder("INNWOP_RESULTS", "results_dir", "results")


def data_file(*parts: str) -> Path:
    """Path of a file in the data bundle."""
    path = data_dir().joinpath(*parts)
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing. data/README.md says how to get the data bundle.")
    return path


def _object_file(env: str, key: str, name: str) -> Path:
    value = os.environ.get(env) or _config().get(key)
    if not value:
        return data_file("objects", name)
    path = Path(value).expanduser()
    path = path if path.is_absolute() else repo_root() / path
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing ({env} or `{key}` in config.yml points there).")
    return path


def atlas_file() -> Path:
    """``objects/atlas.h5ad`` of the bundle, or the object named by ``INNWOP_ATLAS`` (``atlas_file``)."""
    return _object_file("INNWOP_ATLAS", "atlas_file", "atlas.h5ad")


def xenium_file() -> Path:
    """``objects/xenium.h5ad`` of the bundle, or the object named by ``INNWOP_XENIUM`` (``xenium_file``)."""
    return _object_file("INNWOP_XENIUM", "xenium_file", "xenium.h5ad")


def xenium_cells_file() -> Path:
    """``objects/xenium_cells.parquet``, or the table named by ``INNWOP_XENIUM_CELLS`` (``xenium_cells_file``)."""
    return _object_file("INNWOP_XENIUM_CELLS", "xenium_cells_file", "xenium_cells.parquet")


def read(path: Path | str, **kwargs):
    """Read a table by its file ending (.parquet, .csv, .tsv, with or without .gz); an .h5ad file as an AnnData."""
    path = Path(path)
    name = path.name.removesuffix(".gz")
    if name.endswith(".h5ad"):
        import anndata as ad

        return ad.read_h5ad(path, **kwargs)
    if name.endswith(".parquet"):
        return pd.read_parquet(path, **kwargs)
    if name.endswith(".tsv"):
        return pd.read_csv(path, sep="\t", **kwargs)
    if name.endswith(".csv"):
        return pd.read_csv(path, **kwargs)
    raise ValueError(f"do not know how to read {path.name}")


def write(table: pd.DataFrame, path: Path | str, **kwargs) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".parquet":
        table.to_parquet(path, **kwargs)
    elif path.suffix == ".tsv":
        table.to_csv(path, sep="\t", index=kwargs.pop("index", False), **kwargs)
    else:
        table.to_csv(path, index=kwargs.pop("index", False), **kwargs)
    return path


def repo_table(name: str, **kwargs) -> pd.DataFrame:
    """A small hand-made table kept in the repository, e.g. ``repo_table("marker_genes.csv")``."""
    return read(repo_root().joinpath("tables", *name.split("/")), **kwargs)


def excluded_states(cell_type: str | None = None) -> list[str]:
    """Fine states of the atlas that are not analyzed (``tables/annotation/excluded_states.csv``), in table order.

    With `cell_type`, only the states of that major cell type, e.g. ``excluded_states("Neutrophils")``.
    """
    states = repo_table("annotation/excluded_states.csv")
    if cell_type is not None:
        states = states[states["cell_type"] == cell_type]
    return states["label"].tolist()


def table(name: str, **kwargs) -> pd.DataFrame:
    """A table of the bundle, e.g. ``table("olink/npx_long.csv")``."""
    return read(data_file("tables", *name.split("/")), **kwargs)


def asset(name: str) -> Path:
    """A picture that no code makes (schematic, photograph, image field)."""
    return data_file("assets", *name.split("/"))


def precomputed(name: str) -> Path:
    """Output of a slow or upstream step; ``gse207422_*`` tables from ``INNWOP_GSE207422_TABLES`` when set."""
    parts = name.split("/")
    folder = os.environ.get("INNWOP_GSE207422_TABLES") or _config().get("gse207422_tables")
    if folder and parts[0] != "04_external_cohorts" and parts[-1].startswith("gse207422_"):
        path = Path(folder).expanduser()
        path = (path if path.is_absolute() else repo_root() / path) / parts[-1]
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing (INNWOP_GSE207422_TABLES or `gse207422_tables` in config.yml "
                                    f"points there).")
        return path
    return data_file("precomputed", *parts)


# notebook with a RECOMPUTE switch: conda environment of the rerun
RECOMPUTABLE = {
    "10_treatment_effect/01_composition_sccoda": "innwop01",
    "10_treatment_effect/31_copy_number": "innwop01-cnv",
    "10_treatment_effect/42_milo_treatment": "innwop01",
    "20_response/01_composition_sccoda": "innwop01",
    "20_response/11_tcell_substates": "innwop01",
    "20_response/21_bplasma_gene_sets": "innwop01",
    "40_neutrophil_states/05_rna_velocity": "innwop01-velocity",
    "40_neutrophil_states/06_pseudotime": "innwop01-velocity",
    "40_neutrophil_states/20_augur": "innwop01",
    "40_neutrophil_states/21_milo_response": "innwop01",
    "40_neutrophil_states/27_ligand_receptor": "innwop01",
}

# notebooks that always run in their own environment
ENVIRONMENTS = {
    "05_he_whole_slide/00_example_slide": "innwop01-he",
    "05_he_whole_slide/01_tissue_and_tiles": "innwop01-he",
}


def _notebook_name(name: str) -> str:
    return name.strip().removeprefix("analyses/").removesuffix(".ipynb")


def recompute(notebook: str) -> bool:
    """Whether ``notebook`` reruns its slow step: ``INNWOP_RECOMPUTE`` (or ``recompute``), ``all`` or a comma list."""
    notebook = _notebook_name(notebook)
    if notebook not in RECOMPUTABLE:
        raise ValueError(f"{notebook} has no step to recompute; these do: {', '.join(RECOMPUTABLE)}")
    value = os.environ.get("INNWOP_RECOMPUTE")
    if value is None:
        value = _config().get("recompute") or ""
    names = value if isinstance(value, list) else str(value).split(",")
    names = {_notebook_name(str(n)) for n in names if str(n).strip()}
    unknown = names - set(RECOMPUTABLE) - {"all"}
    if unknown:
        raise ValueError(f"INNWOP_RECOMPUTE names {', '.join(sorted(unknown))}; "
                         f"use 'all' or some of: {', '.join(RECOMPUTABLE)}")
    return "all" in names or notebook in names


def patients() -> pd.DataFrame:
    """One row per patient (index ``patient_id``); ``running_number`` orders the trial patients."""
    return table("patients.csv").set_index("patient_id")


def samples() -> pd.DataFrame:
    """One row per single-cell sample. The index is ``sample_id``."""
    return table("samples.csv").set_index("sample_id")


def clinical() -> pd.DataFrame:
    """Patient-level clinical table. The index is ``patient_id``; dates are day offsets from the first treatment day."""
    return table("clinical.csv").set_index("patient_id")


def sections() -> pd.DataFrame:
    """One row per Xenium section. The index is ``section_id``."""
    return table("sections.csv").set_index("section_id")


def _open(path: Path, backed, load_layers: bool):
    """Read an .h5ad file; backed, the layers stay in the file unless `load_layers` is set."""
    import anndata as ad

    if not backed or load_layers:
        return ad.read_h5ad(path, backed=backed)
    import h5py
    from anndata.io import read_elem, sparse_dataset

    f = h5py.File(path, "r+" if backed is True else backed)     # backed=True is r+, as in anndata
    adata = ad.AnnData(filename=f, **{k: read_elem(f[k]) for k in ("obs", "var", "obsm", "varm", "obsp", "varp", "uns")
                                      if k in f})
    for name in f.get("layers", {}):
        adata.layers[name] = sparse_dataset(f["layers"][name])
    return adata


def atlas(backed: str | None = "r", load_layers: bool = False):
    """The annotated single-cell atlas, backed; ``load_layers=True`` reads the counts into memory (about 15 GB)."""
    return _open(atlas_file(), backed, load_layers)


def pipeline_output(name: str = "atlas", backed: str | None = "r", load_layers: bool = False):
    """``objects/<name>_pipeline_output.h5ad``: every cell the pipeline kept, with counts and embedding."""
    return _open(data_file("objects", f"{name}_pipeline_output.h5ad"), backed, load_layers)


def built(name: str = "atlas", backed: str | None = "r", load_layers: bool = False):
    """An object as ``analyses/03_annotation`` builds it (``results/03_annotation/<name>.h5ad``)."""
    return _open(result_file(f"03_annotation/{name}.h5ad"), backed, load_layers)


def compartment(name: str) -> pd.DataFrame:
    """Per-cell table of one compartment (UMAP coordinates and the labels that only exist there)."""
    return pd.read_parquet(data_file("objects", "compartments", f"{name}.parquet"))


CELL_LABELS = ("sample_id", "patient_id", "tissue_type", "treatment_status", "response_coarse", "cell_type_fine")


def compartment_cells(name: str, labels=CELL_LABELS, *, columns=None, genes=()) -> pd.DataFrame:
    """One compartment table joined on `cell_id` to the atlas cell table; `labels` as strings, `genes` as numbers."""
    atlas = load_result("02_atlas_overview/atlas_cells.parquet", columns=["cell_id", *labels, *genes])
    cells = compartment(name)
    if columns is not None:
        cells = cells[["cell_id", *[c for c in columns if c != "cell_id"]]]
    cells = cells.merge(atlas, on="cell_id", how="left", validate="one_to_one", indicator=True)
    assert (cells.pop("_merge") == "both").all(), f"cells of the {name} table missing from the atlas cell table"
    cells[list(labels)] = cells[list(labels)].astype(str)
    return cells


def xenium(backed: str | None = "r", load_layers: bool = False):
    """The annotated Xenium object (47 sections), backed like `atlas`."""
    return _open(xenium_file(), backed, load_layers)


def xenium_cells(columns: list[str] | None = None) -> pd.DataFrame:
    """Per-cell Xenium table without expression; other columns from the obs of the object (same cell order)."""
    path = xenium_cells_file()
    if columns is None:
        return pd.read_parquet(path)
    import pyarrow.parquet as pq

    have = set(pq.read_schema(path).names)
    df = pd.read_parquet(path, columns=[c for c in columns if c in have] or ["cell_id"])
    other = [c for c in columns if c not in have]
    if other:
        import h5py
        from anndata.io import read_elem

        with h5py.File(xenium_file(), "r") as f:
            for c in other:
                df[c] = read_elem(f["obs"][c])
    return df[list(columns)]


def xenium_outlines(section_id: str) -> pd.DataFrame:
    """Cell outlines of one section, one row per vertex (µm, closed polygons, `cell_id` order)."""
    df = pd.read_parquet(data_file("objects", "xenium_cell_outlines.parquet"),
                         filters=[("section_id", "==", section_id)])
    if df.empty:
        raise KeyError(f"no Xenium section {section_id!r}")
    return df


def neutrophil_velocity(backed: str | None = None):
    """Tumor neutrophils with spliced and unspliced counts as scVelo scaled them, the input of the velocity notebooks."""
    import anndata as ad

    return ad.read_h5ad(data_file("objects", "neutrophil_velocity.h5ad"), backed=backed)


def iter_blocks(adata, genes=None, layer: str | None = None, block: int = 50_000):
    """Yield ``(start, stop, csr)`` row blocks of `X` or ``layers[layer]``, restricted to `genes` in that order."""
    from scipy import sparse

    cols = None
    if genes is not None:
        genes = list(genes)
        cols = adata.var_names.get_indexer(genes)
        if (cols < 0).any():
            raise KeyError(f"not in var_names: {[g for g, c in zip(genes, cols) if c < 0]}")
    mat = adata.layers[layer] if layer else adata.X
    for start in range(0, adata.n_obs, block):
        stop = min(start + block, adata.n_obs)
        m = mat[start:stop]
        if cols is not None:
            m = m[:, cols]
        yield start, stop, m.tocsr() if sparse.issparse(m) else sparse.csr_matrix(m)


def read_rows(adata, cells, layer: str | None = None, block: int = 50_000):
    """Rows as one CSR matrix; `cells` a mask (object order) or names or positions (that order)."""
    from scipy import sparse

    cells = np.asarray(cells)
    if cells.dtype == bool:
        if cells.shape != (adata.n_obs,):
            raise ValueError(f"a mask of {cells.size} entries for {adata.n_obs} cells")
        return sparse.vstack([m[cells[start:stop]] for start, stop, m in iter_blocks(adata, layer=layer, block=block)],
                             format="csr")
    rows = cells.astype(np.int64) if cells.dtype.kind in "iu" else adata.obs_names.get_indexer(cells)
    if (rows < 0).any():
        raise KeyError(f"{int((rows < 0).sum())} cells are not in the object")
    # read in file order, then put the rows back in the order asked for
    order = np.argsort(rows, kind="stable")
    wanted = rows[order]
    parts = []
    for start, stop, m in iter_blocks(adata, layer=layer, block=block):
        lo, hi = np.searchsorted(wanted, [start, stop])
        parts.append(m[wanted[lo:hi] - start])
    return sparse.vstack(parts, format="csr")[np.argsort(order)]


def result(name: str) -> Path:
    """Path of a result, e.g. ``result("20_response/tcell_de.parquet")``. The folder is created."""
    path = results_dir().joinpath(*name.split("/"))
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def save_result(table: pd.DataFrame, name: str, **kwargs) -> None:
    """Write a table to the results folder, e.g. ``save_result(df, "20_response/tcell_de.parquet")``."""
    write(table, result(name), **kwargs)


def result_file(name: str) -> Path:
    """Path of a result that must already exist."""
    path = results_dir().joinpath(*name.split("/"))
    if not path.exists():
        folder = name.split("/")[0]
        raise FileNotFoundError(f"{path} is missing. Run the notebooks in analyses/{folder}/ first, "
                                f"or copy the shipped results (see data/README.md).")
    return path


def load_result(name: str, **kwargs):
    """A table (or an .h5ad object) written by an analysis notebook, e.g. ``load_result("20_response/de.parquet")``."""
    return read(result_file(name), **kwargs)
