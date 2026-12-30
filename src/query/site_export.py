"""Export AREE's queryable tables as Parquet for the site's in-browser explorer.

`aree export-site-data` writes docs/explore/data/:

* evidence.parquet   — every harmonized evidence record (the EVIDENCE_COLUMNS
                       subset), sorted by standardized feature id so a gene
                       lookup touches only the row groups holding that gene;
* features.parquet   — one row per distinct identifier combination (standardized,
                       original, orthogroup), the small index a lookup searches first;
* candidates.parquet — every ranked candidate, with gene symbol and description
                       for real genes (from the built crosswalks);
* studies.parquet    — one row per registered study;
* cards.parquet      — the markdown of every exported candidate's evidence card,
                       keyed by card file name (read by `query` in site-data mode,
                       for servers that answer without the pipeline's reports/);
* meta.json          — build date, row counts, real/simulated split, and the
                       interpretation note shown on the page.

docs/explore.qmd queries these with DuckDB-WASM in the visitor's browser. DuckDB
reads Parquet over HTTP range requests, fetching only the columns and row groups
a query needs, so the full evidence table never has to be downloaded.

Requires pyarrow (the `site` extra): pip install -e ".[site]"
"""
from __future__ import annotations

import datetime as _dt
import http.client
import json
import shutil
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

import query
from common import REPO_ROOT, load_vocab, resolve_species, species_term_for_taxid

DEFAULT_OUT_DIR = REPO_ROOT / "docs" / "explore" / "data"

# Where the Pages build publishes these tables.
PUBLISHED_DATA_URL = "https://sr320.github.io/AREE/explore/data/"

# Small row groups keep a single-gene lookup to a few hundred KB of transfer.
ROW_GROUP_SIZE = 20_000
# Cards are kilobytes of markdown each, so a card lookup decompresses one small group.
CARD_ROW_GROUP_SIZE = 500

# Columns written as real booleans, so `WHERE is_predictive_baseline` works in SQL.
BOOLEAN_COLUMNS = {"simulated", "is_predictive_baseline"}


def _normalize(df: pd.DataFrame) -> pd.DataFrame:
    """One consistent Parquet type per column: bool, float, or nullable text."""
    df = df.copy()
    for col in df.columns:
        if col in BOOLEAN_COLUMNS:
            df[col] = df[col].astype(str).str.strip().str.lower().isin({"true", "1", "yes"})
        elif col in query.NUMERIC_COLUMNS:
            df[col] = pd.to_numeric(df[col], errors="coerce")
        elif df[col].dtype == object:
            df[col] = df[col].map(lambda v: None if v is None or (isinstance(v, float) and pd.isna(v)) else str(v))
    return df


def _with_gene_names(candidates: pd.DataFrame) -> pd.DataFrame:
    """Add gene_symbol and gene_description for gene candidates whose ID is in a built
    crosswalk (NCBI GeneID or GFF-route gene_id); blank otherwise (demo IDs, proteins, metabolites)."""
    from reporting.dashboard import gene_annotation_frame

    names = gene_annotation_frame()
    ids = candidates["feature_id_standardized"].astype(str)
    is_gene = candidates["feature_type"].astype(str) == "gene"
    by_id = names.set_index("feature_id")
    out = candidates.copy()
    for col in ("gene_symbol", "gene_description"):
        mapped = ids.map(by_id[col]).where(is_gene) if len(by_id) else None
        if col in out.columns and mapped is not None:
            has_val = out[col].notna() & (out[col].astype(str).str.strip() != "")
            out[col] = out[col].where(has_val, mapped)
        elif col not in out.columns:
            out[col] = mapped
    return out


def _write(df: pd.DataFrame, path: Path, row_group_size: int = ROW_GROUP_SIZE) -> None:
    try:
        df.to_parquet(path, index=False, compression="zstd", row_group_size=row_group_size)
    except ImportError as exc:
        raise SystemExit('Exporting site data needs pyarrow: pip install -e ".[site]"') from exc


def _split(df: pd.DataFrame) -> dict:
    if df.empty or "simulated" not in df.columns:
        return {"total": len(df), "real": 0, "simulated": 0}
    sim = df["simulated"].astype(bool)
    return {"total": len(df), "real": int((~sim).sum()), "simulated": int(sim.sum())}


def _add_species_accepted(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.assign(species_accepted=pd.Series(dtype=object))
    out = df.copy()
    accepted = pd.Series(None, index=out.index, dtype=object)
    if "species_taxid" in out.columns:
        taxid_map = {
            t: term["scientific_name"]
            for t in out["species_taxid"].dropna().unique()
            if (term := species_term_for_taxid(t)) is not None
        }
        accepted = out["species_taxid"].map(taxid_map)
    if "species" in out.columns:
        missing = accepted.isna()
        if missing.any():
            sp_map = {
                s: (r.scientific_name if (r := resolve_species(s)) is not None else s)
                for s in out.loc[missing, "species"].dropna().unique()
            }
            accepted = accepted.where(~missing, out["species"].map(sp_map))
    out["species_accepted"] = accepted
    return out


def export_site_data(out_dir: Path = DEFAULT_OUT_DIR,
                     sources: query.Sources = query.DEFAULT_SOURCES,
                     include_simulated: bool = False) -> dict:
    """Write the explorer's Parquet tables and meta.json; return the meta document.

    Simulated demo studies and their evidence are left out unless
    include_simulated is set: they are pipeline fixtures, not findings.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    evidence = sources.evidence()
    if not evidence.empty:
        evidence = evidence[[c for c in query.EVIDENCE_COLUMNS if c in evidence.columns]]
        # Sorted by standardized id, then original id (which orders the unresolved
        # rows at the end), so exact-id lookups prune to a few row groups.
        evidence = _add_species_accepted(_normalize(evidence)).sort_values(
            ["feature_id_standardized", "feature_id_original", "study_id"], na_position="last")
    else:
        evidence = _add_species_accepted(pd.DataFrame(columns=query.EVIDENCE_COLUMNS))

    candidates = sources.candidates()
    if not candidates.empty:
        candidates = candidates[[c for c in query.CANDIDATE_COLUMNS if c in candidates.columns]].copy()
        candidates["card_file"] = candidates["card_file"].map(
            lambda p: Path(p).name if isinstance(p, str) and p else None)
        candidates = _add_species_accepted(_normalize(_with_gene_names(candidates)))
    else:
        candidates = _add_species_accepted(pd.DataFrame(columns=query.CANDIDATE_COLUMNS))

    studies = _normalize(query.study_table(sources))

    evidence = query._filter_simulated(evidence, include_simulated)
    candidates = query._filter_simulated(candidates, include_simulated)
    studies = query._filter_simulated(studies, include_simulated)
    tables = {"evidence": evidence, "features": _feature_index(evidence),
              "candidates": candidates, "studies": studies}
    for name, df in tables.items():
        _write(df.reset_index(drop=True), out_dir / f"{name}.parquet")
    cards = _cards(candidates, sources)
    _write(cards, out_dir / "cards.parquet", row_group_size=CARD_ROW_GROUP_SIZE)

    meta = {
        "generated": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "aree_version": _aree_version(),
        "tables": {name: {"file": f"{name}.parquet", "columns": list(df.columns), **_split(df)}
                   for name, df in tables.items()},
        "cards": {"file": "cards.parquet", "total": len(cards)},
        "facets": {
            "evidence": _facets(evidence, ["phenotype", "stressor", "species_accepted", "species", "feature_type",
                                           "tissue", "life_stage", "mapping_confidence"]),
            "candidates": _facets(candidates, ["phenotype", "tier", "evidence_class", "contrast_type",
                                               "species_accepted", "feature_type"]),
        },
        "labels": {
            "phenotype": {tid: t.get("label", tid) for tid, t in load_vocab("phenotype_ontology").items()},
            "stressor": {tid: t.get("label", tid) for tid, t in load_vocab("stressor_ontology").items()},
        },
        "artifacts": query.artifacts(sources),
        "note": query.INTERPRETATION_NOTE,
    }
    (out_dir / "meta.json").write_text(json.dumps(meta, indent=2))
    return meta


def _cards(candidates: pd.DataFrame, sources: query.Sources) -> pd.DataFrame:
    """One row per rendered card among the exported candidates, sorted by file name
    so a lookup by name reads only the row groups that can hold it."""
    names = sorted({n for n in candidates.get("card_file", pd.Series(dtype=object)).dropna() if n})
    rows = [(name, (sources.cards_dir / name).read_text())
            for name in names if (sources.cards_dir / name).exists()]
    return pd.DataFrame(rows, columns=["card_file", "markdown"])


FEATURE_INDEX_COLUMNS = ["feature_id_standardized", "feature_id_original", "orthogroup_id",
                         "feature_type", "species", "simulated"]


def _feature_index(evidence: pd.DataFrame) -> pd.DataFrame:
    """One row per distinct identifier combination, with its record count.

    The page searches this small table (substring matches included) to resolve
    what the user typed, then fetches evidence by exact id, so a lookup never
    scans the full evidence file.
    """
    cols = [c for c in FEATURE_INDEX_COLUMNS if c in evidence.columns]
    if evidence.empty:
        return pd.DataFrame(columns=[*FEATURE_INDEX_COLUMNS, "n_records"])
    return (evidence[cols].astype({c: object for c in cols if c != "simulated"})
            .fillna({c: "" for c in cols if c != "simulated"})
            .groupby(cols, dropna=False).size().rename("n_records").reset_index()
            .replace({"": None})
            .sort_values(["feature_id_standardized", "feature_id_original"], na_position="last"))


def _facets(df: pd.DataFrame, columns: list[str]) -> dict:
    """Distinct values per filter column, for the page's dropdowns."""
    return {c: sorted(df[c].dropna().astype(str).unique().tolist()) for c in columns if c in df.columns}


def _aree_version() -> str:
    from aree import __version__
    return __version__


# Waits between download attempts, in seconds.
FETCH_RETRY_WAITS = (2, 10, 30)


def _download(url: str, dest: Path, timeout: int, waits: tuple[float, ...] | None = None) -> None:
    """Save `url` to `dest`, retrying server errors and dropped connections.

    A request the server rejects outright (404, 403) fails at once.
    """
    waits = FETCH_RETRY_WAITS if waits is None else waits
    partial = dest.with_name(dest.name + ".part")
    for wait in (*waits, None):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as response, partial.open("wb") as out:
                shutil.copyfileobj(response, out)
                expected = response.headers.get("Content-Length")
                if expected is not None and out.tell() != int(expected):
                    raise ConnectionError(f"{url}: received {out.tell()} of {expected} bytes")
            break
        except urllib.error.HTTPError as exc:
            if wait is None or not (exc.code == 429 or exc.code >= 500):
                raise
        except (urllib.error.URLError, ConnectionError, TimeoutError, http.client.HTTPException):
            if wait is None:
                raise
        time.sleep(wait)
    partial.replace(dest)


def fetch_site_data(dest: Path = DEFAULT_OUT_DIR, base_url: str = PUBLISHED_DATA_URL) -> dict:
    """Download the published tables and evidence cards into `dest`; return their meta.

    With these, `aree mcp --data-dir` (or any `query.Sources.from_site_data`) answers
    from the same data as the public site, without running the pipeline.
    """
    base_url = base_url.rstrip("/") + "/"
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    # Kept aside until every table is in place, so a failed fetch leaves no new meta.json.
    incoming_meta = dest / "meta.json.new"
    _download(base_url + "meta.json", incoming_meta, timeout=60)
    meta = json.loads(incoming_meta.read_text())
    incoming_meta.unlink()
    files = [table["file"] for table in meta["tables"].values()]
    if "cards" in meta:
        files.append(meta["cards"]["file"])
    for name in files:
        if Path(name).name != name:
            raise ValueError(f"Refusing to write {name!r} outside {dest}")
        _download(base_url + name, dest / name, timeout=300)
    (dest / "meta.json").write_text(json.dumps(meta, indent=2))
    return meta
