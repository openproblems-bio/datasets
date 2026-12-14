# /// script
# requires-python = ">=3.12"
# dependencies = ["h5py", "numpy", "scipy", "pyyaml"]
# ///
"""Audit the spatial sources on Zenodo read by the zenodo and zenodo_slidetags loaders.

Reads every h5ad listed in zenodo.py over HTTP range requests and streams every Slide-tags
tarball listed in zenodo_slidetags.py, without keeping any of the data, then prints a Markdown
report: the raw facts per source, followed by a summary table with one row per dataset. The
label columns in the summary are classified by name and categories only, so review them.

Run from the root of the repository:

    uv run scripts/create_resources/helpers/audit_spatial_sources.py [--only <id substring>] > audit.md
"""

import argparse
import csv
import gzip
import http.client
import io
import json
import re
import sys
import tarfile
import time
import urllib.error
import urllib.request
from collections import Counter, OrderedDict
from pathlib import Path

import h5py
import numpy as np

# the launch scripts, in the parent directory
LAUNCH_SCRIPTS = Path(__file__).resolve().parents[1]
USER_AGENT = "openproblems-datasets-audit"
MIN_INTERVAL = 0.6  # seconds between requests; Zenodo allows ~133 requests per minute
SAMPLE_SIZE = 200_000  # stored values sampled per matrix for the integer check
ROW_SAMPLE = 200  # rows summed at the start and in the middle of each matrix
STATS = {"requests": 0, "bytes": 0}

UNIT = {
  "visium": "spot", "dbitseq": "spot", "merfish": "cell", "seqfish": "cell",
  "slideseqv2": "bead", "starmap": "cell", "stereoseq": "bin (unsure)", "slidetags": "cell (nucleus)",
}
COMPUTED = re.compile(r"leiden|louvain|kmeans|seurat_clusters", re.I)
DOMAIN = re.compile(r"region|domain|layer|tissue|struct|area|anatom|compart|zone|niche|organ", re.I)
CELL_TYPE = re.compile(r"cell.?type|celltype|class|annot|ident|label|lineage|cluster|type", re.I)
SPATIAL = re.compile(r"spatial|coord|^xy|loc|position", re.I)
ENSEMBL = re.compile(r"^ENS[A-Z]*G\d{6,}(\.\d+)?$")
FLYBASE = re.compile(r"^FBgn\d+$")
NUMBER = re.compile(r"^-?\d+(\.\d+)?$")
TOTALS = ("total_counts", "n_counts")  # then any column starting with nCount


def load_sources():
  """Every file the Zenodo and Slide-tags launch scripts read, once, as a dataset with that file as input.

  A file that several datasets read (the two planes of seqFISH) is audited under the id of the
  first; a labels file under the id of its dataset with `_labels` appended.
  """
  sys.path.insert(0, str(LAUNCH_SCRIPTS))
  import zenodo
  import zenodo_slidetags

  sources = {}
  for dataset in zenodo.DATASETS + zenodo_slidetags.DATASETS:
    sources.setdefault(dataset["input"], dataset)
    if "input_labels" in dataset:
      labels = {**dataset, "id": f"{dataset['id']}_labels", "input": dataset["input_labels"]}
      sources.setdefault(labels["input"], labels)
  return list(sources.values())


# --- HTTP ---------------------------------------------------------------------------------------
# Plain urllib rather than fsspec, so every request can be throttled, retried on 429 and counted.

_last_request = [0.0]


def request(url, headers=None):
  """Open a URL politely: one at a time, throttled, retrying 429 and 5xx with backoff."""
  for attempt in range(8):
    wait = MIN_INTERVAL - (time.monotonic() - _last_request[0])
    if wait > 0:
      time.sleep(wait)
    _last_request[0] = time.monotonic()
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, **(headers or {})})
    try:
      resp = urllib.request.urlopen(req, timeout=120)
    except urllib.error.HTTPError as e:
      if e.code != 429 and e.code < 500:
        raise
      try:
        delay = float(e.headers.get("Retry-After"))
      except (TypeError, ValueError):  # absent, or an HTTP date
        delay = min(5 * 2**attempt, 120)
      print(f"  HTTP {e.code}, retrying in {delay:.0f}s", file=sys.stderr)
      time.sleep(delay)
      continue
    except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
      delay = min(5 * 2**attempt, 120)
      print(f"  {e}, retrying in {delay:.0f}s", file=sys.stderr)
      time.sleep(delay)
      continue
    STATS["requests"] += 1
    remaining = resp.headers.get("x-ratelimit-remaining")
    if remaining is not None and int(remaining) < 5:
      time.sleep(30)
    return resp
  raise RuntimeError(f"giving up on {url} after repeated failures")


def fetch_range(url, start, end):
  """Fetch bytes start..end (inclusive), returning them and the total size of the file."""
  for attempt in range(4):
    resp = request(url, {"Range": f"bytes={start}-{end}"})
    try:
      if resp.status != 206:
        raise RuntimeError(f"server ignored the range request (HTTP {resp.status})")
      total = int(resp.headers["Content-Range"].rsplit("/", 1)[1])
      data = resp.read()
    except (OSError, http.client.IncompleteRead) as e:
      print(f"  read failed ({e}), retrying", file=sys.stderr)
      time.sleep(5 * 2**attempt)
      continue
    finally:
      resp.close()
    STATS["bytes"] += len(data)
    return data, total
  raise RuntimeError(f"giving up on bytes {start}-{end} of {url}")


class HttpFile(io.RawIOBase):
  """A read-only, seekable file over HTTP range requests, with an LRU cache of blocks."""

  def __init__(self, url, block_size=2 << 20, max_blocks=64):
    self.url, self.block_size, self.max_blocks = url, block_size, max_blocks
    self.blocks = OrderedDict()
    self.pos = 0
    self.size = None
    self._block(0)

  def _block(self, i):
    if i in self.blocks:
      self.blocks.move_to_end(i)
      return self.blocks[i]
    start = i * self.block_size
    end = start + self.block_size - 1
    if self.size is not None:
      end = min(end, self.size - 1)
    data, self.size = fetch_range(self.url, start, end)
    self.blocks[i] = data
    if len(self.blocks) > self.max_blocks:
      self.blocks.popitem(last=False)
    return data

  def readable(self):
    return True

  def seekable(self):
    return True

  def tell(self):
    return self.pos

  def seek(self, offset, whence=io.SEEK_SET):
    base = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence]
    self.pos = base + offset
    return self.pos

  def readinto(self, b):
    n = max(0, min(len(b), self.size - self.pos))
    view = memoryview(b)
    done = 0
    while done < n:
      i, off = divmod(self.pos + done, self.block_size)
      chunk = self._block(i)[off:off + n - done]
      view[done:done + len(chunk)] = chunk
      done += len(chunk)
    self.pos += n
    return n


class CountingReader(io.RawIOBase):
  """Count the bytes read from a streamed response."""

  def __init__(self, resp):
    self.resp = resp

  def readable(self):
    return True

  def readinto(self, b):
    n = self.resp.readinto(b)
    STATS["bytes"] += n
    return n


# --- h5ad ---------------------------------------------------------------------------------------

def attr(node, key, default=""):
  value = node.attrs.get(key, default)
  return value.decode() if isinstance(value, bytes) else value


def encoding(node):
  enc = attr(node, "encoding-type")
  if not enc and attr(node, "h5sparse_format"):
    enc = attr(node, "h5sparse_format") + "_matrix"
  return enc


def read_values(ds):
  """Read a 1-d dataset or nullable array, decoding strings."""
  if isinstance(ds, h5py.Group):  # nullable arrays: values plus a mask
    values = read_values(ds["values"])
    if "mask" in ds:
      mask = ds["mask"][()].astype(bool)
      values = values.astype(object if values.dtype == object else float)
      values[mask] = None if values.dtype == object else np.nan
    return values
  if h5py.check_string_dtype(ds.dtype) is not None:
    return np.asarray(ds.asstr()[()], dtype=object)
  values = ds[()]
  if values.dtype.kind in "SO":
    values = np.array([v.decode() if isinstance(v, bytes) else v for v in values], dtype=object)
  return values


def to_py(x):
  return x.item() if isinstance(x, np.generic) else x


def summarize_labels(values):
  """Summarize the categories or string values of a label column."""
  counts = Counter(str(v) for v in values)
  return {
    "n_categories": len(counts),
    "numeric_categories": bool(counts) and all(NUMBER.match(c) for c in counts),
    "largest": counts.most_common(3),
  }


def summarize_categorical(cats, codes):
  counts = np.bincount(codes[codes >= 0], minlength=len(cats))
  return {
    "dtype": "categorical",
    "n_categories": len(cats),
    "categories": cats[:10],
    "numeric_categories": bool(cats) and all(NUMBER.match(c) for c in cats),
    "n_missing": int((codes < 0).sum()),
    "largest": [(cats[i], int(counts[i])) for i in np.argsort(-counts)[:3]],
  }


def summarize_column(node):
  """Summarize one obs column, stored as an anndata encoded element."""
  enc = encoding(node)
  if isinstance(node, h5py.Group) and "categories" in node:
    return summarize_categorical([str(c) for c in read_values(node["categories"])], node["codes"][()])
  if isinstance(node, h5py.Group) and "values" in node:  # nullable integer, boolean or string
    out = summarize_array(read_values(node))
    return out if out["dtype"] == "string" else {**out, "dtype": enc}
  return summarize_array(read_values(node))


def summarize_array(values):
  if values.dtype == object:
    return {"dtype": "string", "first": [str(v) for v in values[:3]], **summarize_labels(values)}
  if values.dtype.kind == "b":
    return {"dtype": "bool", "n_true": int(values.sum())}
  finite = values[np.isfinite(values)] if values.dtype.kind == "f" else values
  out = {"dtype": str(values.dtype), "n_missing": int(len(values) - len(finite))}
  if len(finite):
    out["min"], out["max"] = to_py(finite.min()), to_py(finite.max())
    out["n_unique"] = int(len(np.unique(finite)))
  return out


def summarize_dataframe(group):
  """Summarize an anndata dataframe group: its index and every column."""
  if isinstance(group, h5py.Dataset):  # anndata < 0.7 stored dataframes as compound datasets
    table = group[()]
    columns = {}
    for name in table.dtype.names:
      values = table[name]
      if values.dtype.kind == "S":
        values = np.array([v.decode() for v in values], dtype=object)
      columns[name] = values
    index_key = "index" if "index" in columns else table.dtype.names[0]
    return index_key, columns.pop(index_key), {k: summarize_array(v) for k, v in columns.items()}
  index_key = attr(group, "_index")
  order = list(attr(group, "column-order", [])) or [k for k in group if k not in (index_key, "__categories")]
  legacy = group.get("__categories", {})  # anndata 0.7 stored categories apart from the codes
  columns = {}
  for k in map(str, order):
    if k in legacy:
      cats = [str(c) for c in read_values(legacy[k])]
      columns[k] = summarize_categorical(cats, group[k][()])
    else:
      columns[k] = summarize_column(group[k])
  return index_key, read_values(group[index_key]), columns


def sparse_row_sums(node, start, stop):
  """Row sums of rows start..stop of a csr group."""
  indptr = node["indptr"][start:stop + 1]
  cumsum = np.concatenate([[0], np.cumsum(node["data"][indptr[0]:indptr[-1]], dtype=float)])
  return cumsum[indptr[1:] - indptr[0]] - cumsum[indptr[:-1] - indptr[0]]


def summarize_matrix(node, totals=None):
  """Summarize X or a layer from a sample of its stored values and rows.

  `integer` only says whether the sampled values are whole numbers. The signals for whether
  they are counts are the ratio of row sums to an obs total-counts column (`totals`, a name and
  an array), the share of non-zero values equal to 1, their median and the explicit zeros.
  """
  enc = encoding(node) or ("array" if isinstance(node, h5py.Dataset) else "")
  if isinstance(node, h5py.Group):
    data = node["data"]
    n = data.shape[0]
    mid = max(0, n // 2 - SAMPLE_SIZE // 2)
    sample = np.concatenate([data[:SAMPLE_SIZE], data[mid:mid + SAMPLE_SIZE]])
    out = {"encoding": enc, "dtype": str(data.dtype), "nnz": n}
    out["stored_zeros"] = round(float((sample == 0).mean()), 3) if sample.size else None
    n_rows = len(node["indptr"]) - 1
    row_mid = max(0, n_rows // 2 - ROW_SAMPLE // 2)
    rows = np.r_[0:min(ROW_SAMPLE, n_rows), row_mid:min(row_mid + ROW_SAMPLE, n_rows)]
    if enc == "csr_matrix":  # summing rows of a csc matrix would mean reading all of it
      sums = np.concatenate([sparse_row_sums(node, 0, min(ROW_SAMPLE, n_rows)),
                             sparse_row_sums(node, row_mid, min(row_mid + ROW_SAMPLE, n_rows))])
    else:
      sums = None
  else:
    n_rows = max(1, SAMPLE_SIZE // max(1, node.shape[1]))
    mid = max(0, node.shape[0] // 2 - n_rows // 2)
    blocks = [node[:n_rows], node[mid:mid + n_rows]]
    sample = np.concatenate([b.ravel() for b in blocks])
    rows = np.r_[0:len(blocks[0]), mid:mid + len(blocks[1])]
    sums = np.concatenate([b.sum(axis=1) for b in blocks]) if node.ndim == 2 else None
    out = {"encoding": enc, "dtype": str(node.dtype), "shape": tuple(node.shape)}
    out["sample_fraction_zero"] = round(float((sample == 0).mean()), 3) if sample.size else None
  finite = np.isfinite(sample) if sample.dtype.kind == "f" else np.ones(sample.shape, bool)
  out["n_sampled"] = int(sample.size)
  out["integer"] = bool(sample.dtype.kind in "iub" or (finite.all() and np.all(sample == np.round(sample))))
  if sample.size:
    out["sample_min"], out["sample_max"] = to_py(sample.min()), to_py(sample.max())
  nonzero = sample[finite & (sample != 0)]
  if nonzero.size:
    out["share_ones"] = to_py(np.mean(nonzero == 1))
    out["median_nonzero"] = to_py(np.median(nonzero))
  if totals is not None and sums is not None and len(totals[1]) >= rows.max(initial=-1) + 1:
    expected = np.asarray(totals[1], dtype=float)[rows]
    ok = np.isfinite(expected) & (expected > 0)
    if ok.any():
      out["totals_column"] = totals[0]
      out["row_sum_ratio"] = round(float(np.median(sums[ok] / expected[ok])), 3)
  return out


def find_totals(obs):
  """The name and values of an obs column holding total counts per observation, if any."""
  if not isinstance(obs, h5py.Group):
    return None
  names = [k for k in TOTALS if k in obs] + sorted(k for k in obs if k.startswith("nCount"))
  for name in names:
    if isinstance(obs[name], h5py.Dataset) and obs[name].dtype.kind in "iuf":
      return name, obs[name][()]
  return None


def summarize_coordinates(values):
  """Ranges and nearest-neighbour spacing of an n x 2 or n x 3 array of coordinates."""
  from scipy.spatial import cKDTree

  values = np.asarray(values, dtype=float)
  out = {}
  for axis, name in zip(range(values.shape[1]), "xyz"):
    out[f"{name}_range"] = (to_py(np.nanmin(values[:, axis])), to_py(np.nanmax(values[:, axis])))
  ok = np.isfinite(values).all(axis=1)
  out["n_missing"] = int((~ok).sum())
  points = values[ok]
  out["integer_valued"] = bool(np.all(points == np.round(points)))
  if len(points) > 1:
    tree = cKDTree(points)
    idx = np.random.default_rng(0).choice(len(points), min(5000, len(points)), replace=False)
    dist, _ = tree.query(points[idx], k=2)
    out["median_nn_distance"] = to_py(np.round(np.median(dist[:, 1]), 4))
    out["n_duplicated_positions"] = int(len(points) - len(np.unique(points, axis=0)))
  return out


def describe_uns(node):
  enc = encoding(node)
  if isinstance(node, h5py.Group):
    keys = list(node.keys())
    shown = ", ".join(keys[:6]) + (", ..." if len(keys) > 6 else "")
    return f"{enc or 'dict'} ({shown})" if keys else (enc or "dict")
  if enc == "string" or (node.shape == () and h5py.check_string_dtype(node.dtype) is not None):
    return "string"
  if enc == "numeric-scalar" or node.shape == ():
    return f"scalar {node.dtype}"
  return f"{enc or 'array'} {tuple(node.shape)} {node.dtype}"


def id_kind(names):
  names = [str(n) for n in names]
  if not names:
    return "none"
  ens = sum(bool(ENSEMBL.match(n)) for n in names) / len(names)
  fly = sum(bool(FLYBASE.match(n)) for n in names) / len(names)
  if ens > 0.9:
    return "ensembl"
  if fly > 0.9:
    return "flybase"
  if ens + fly < 0.1:
    return "symbols"
  return f"mixed ({ens:.0%} Ensembl, {fly:.0%} FlyBase)"


def summarize_h5ad(f):
  """Summarize an h5ad file opened with h5py, reading as little of it as possible."""
  obs_index_key, obs_names, obs = summarize_dataframe(f["obs"])
  var_index_key, var_names, var_columns = summarize_dataframe(f["var"])
  out = {"n_obs": len(obs_names), "n_vars": len(var_names), "obs": obs}

  out["obsm"] = {}
  for key, node in f.get("obsm", {}).items():
    if isinstance(node, h5py.Group):
      out["obsm"][key] = {"shape": (len(obs_names), len(node.keys())), "dataframe": list(node.keys())}
      continue
    entry = {"shape": tuple(node.shape), "dtype": str(node.dtype)}
    if node.ndim == 2 and 2 <= node.shape[1] <= 3 and node.dtype.kind in "iuf":
      entry.update(summarize_coordinates(node[()]))
    entry["named_spatial"] = bool(SPATIAL.search(key))
    out["obsm"][key] = entry

  out["uns"] = {key: describe_uns(node) for key, node in f.get("uns", {}).items()}

  ids = {k: id_kind(read_values(f["var"][k])) for k, v in var_columns.items()
         if v["dtype"] == "string" and isinstance(f["var"], h5py.Group)}
  out["var"] = {
    "index_name": None if var_index_key in ("_index", "index") else var_index_key,
    "columns": list(var_columns),
    "first_names": [str(n) for n in var_names[:5]],
    "id_kind": id_kind(var_names),
    "column_id_kinds": {k: v for k, v in ids.items() if v != "symbols"},
    "n_duplicated": int(len(var_names) - len(set(var_names))),
  }
  out["obs_index"] = {"name": obs_index_key, "first": [str(n) for n in obs_names[:3]],
                      "n_duplicated": int(len(obs_names) - len(set(obs_names)))}

  totals = find_totals(f["obs"])
  out["x"] = summarize_matrix(f["X"], totals) if "X" in f else None
  out["layers"] = {key: summarize_matrix(node, totals) for key, node in f.get("layers", {}).items()}
  if "raw" in f:
    raw = f["raw"]
    _, raw_var, _ = summarize_dataframe(raw["var"])
    out["raw"] = {"n_vars": len(raw_var), "x": summarize_matrix(raw["X"], totals) if "X" in raw else None}
  out["other"] = [k for k in f.keys() if k not in ("X", "obs", "var", "obsm", "uns", "layers", "raw")]
  out["other"] = {k: list(f[k].keys()) if isinstance(f[k], h5py.Group) else "dataset" for k in out["other"]}
  return out


def audit_h5ad(url):
  with HttpFile(url) as fh, h5py.File(fh, "r") as f:
    out = summarize_h5ad(f)
    out["file_size"] = fh.size
  return out


# --- Slide-tags ---------------------------------------------------------------------------------

def audit_slidetags(url):
  """Stream a Slide-tags tarball, reading the members the loader needs in memory."""
  needed = {"spatial.csv", "matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"}
  out = {"members": []}
  resp = request(url)
  out["file_size"] = int(resp.headers.get("Content-Length", 0)) or None
  barcodes = None
  try:
    with tarfile.open(fileobj=CountingReader(resp), mode="r|gz") as tar:
      for member in tar:
        out["members"].append((member.name, member.size))
        base = Path(member.name).name
        if base not in needed or not member.isfile():
          continue
        fh = tar.extractfile(member)
        if base == "spatial.csv":
          out["spatial"] = summarize_spatial_csv(fh.read().decode())
        elif base == "matrix.mtx.gz":
          with gzip.GzipFile(fileobj=fh) as gz:
            header = [gz.readline().decode().strip()]
            while header[-1].startswith("%"):
              header.append(gz.readline().decode().strip())
          out["mtx_header"] = header[0]
          n_rows, n_cols, nnz = map(int, header[-1].split())
          out["mtx"] = {"n_rows": n_rows, "n_cols": n_cols, "nnz": nnz}
        elif base == "barcodes.tsv.gz":
          barcodes = gzip.decompress(fh.read()).decode().split()
          out["barcodes"] = {"n": len(barcodes), "first": barcodes[:3]}
        elif base == "features.tsv.gz":
          rows = [line.split("\t") for line in gzip.decompress(fh.read()).decode().splitlines()]
          out["features"] = {
            "n": len(rows),
            "n_columns": len(rows[0]),
            "first": ["\t".join(r) for r in rows[:3]],
            "id_kind": id_kind(r[0] for r in rows),
            "n_duplicated_symbols": len(rows) - len({r[1] for r in rows}) if len(rows[0]) > 1 else None,
            "feature_types": dict(Counter(r[2] for r in rows)) if len(rows[0]) > 2 else None,
          }
        needed.discard(base)
        if not needed:
          out["stopped_early"] = True
          break
  finally:
    resp.close()
  out["missing_members"] = sorted(needed)
  if barcodes is not None and "spatial" in out:
    out["spatial"]["n_in_matrix"] = len(set(out["spatial"].pop("_barcodes")) & set(barcodes))
  return out


def summarize_spatial_csv(text):
  rows = list(csv.reader(io.StringIO(text)))
  header, types, data = rows[0], rows[1], rows[2:]
  coords = np.array([[float(r[1]), float(r[2])] for r in data])
  out = {
    "header_rows": [",".join(header), ",".join(types)],
    "first_rows": [",".join(r) for r in data[:3]],
    "n_rows": len(data),
    "n_duplicated_barcodes": len(data) - len({r[0] for r in data}),
    **summarize_coordinates(coords),
    "_barcodes": [r[0] for r in data],
  }
  for i in range(3, len(header)):
    labels = Counter(r[i] for r in data)
    out[f"column {header[i]}"] = {"n_distinct": len(labels), "counts": labels.most_common()}
  return out


# --- report -------------------------------------------------------------------------------------

def fmt(x):
  if isinstance(x, float):
    return f"{x:.4g}"
  if isinstance(x, tuple) and all(isinstance(v, (int, float)) for v in x):
    return "[" + ", ".join(fmt(v) for v in x) + "]"
  return str(x)


def mb(n):
  return f"{n / 1e6:.1f} MB" if n else "unknown"


def describe_column(c):
  if c["dtype"] == "categorical":
    s = f"{c['n_categories']} categories: {', '.join(c['categories'])}"
    if c["n_categories"] > 10:
      s += ", ..."
    s += f"; largest {c['largest']}"
    if c["n_missing"]:
      s += f"; {c['n_missing']} missing"
    return s
  if c["dtype"] == "string":
    return f"{c['n_categories']} distinct; first {c['first']}; largest {c['largest']}"
  if "min" in c:
    s = f"min {fmt(c['min'])}, max {fmt(c['max'])}, {c['n_unique']} unique"
    return s + (f", {c['n_missing']} missing" if c.get("n_missing") else "")
  return ", ".join(f"{k} {v}" for k, v in c.items() if k != "dtype")


def describe_matrix(m):
  if not m:
    return "absent"
  if "nnz" in m:
    size = f"nnz {m['nnz']}, {pct(m.get('stored_zeros'))} explicit zeros in sample"
  else:
    size = f"shape {m['shape']}, {pct(m.get('sample_fraction_zero'))} zeros in sample"
  return (f"{m['encoding']} {m['dtype']}, {size}; sampled {m['n_sampled']} stored values: "
          f"integer-valued {m['integer']}, min {fmt(m.get('sample_min'))}, max {fmt(m.get('sample_max'))}, "
          f"{counts_signals(m)}")


def pct(x):
  return "?" if x is None else f"{x:.0%}"


def counts_signals(m):
  ratio = f"row sums / `{m['totals_column']}` {fmt(m['row_sum_ratio'])}" if "row_sum_ratio" in m else "no row-sum check"
  return f"{pct(m.get('share_ones'))} of non-zero values are 1, median non-zero {fmt(m.get('median_nonzero'))}, {ratio}"


def describe_coordinates(e):
  parts = [f"{k[0]} {fmt(e[k])}" for k in ("x_range", "y_range", "z_range") if k in e]
  if "median_nn_distance" in e:
    parts.append(f"median NN distance {fmt(e['median_nn_distance'])}")
  parts.append("integer-valued" if e.get("integer_valued") else "non-integer")
  if e.get("n_missing"):
    parts.append(f"{e['n_missing']} missing")
  if e.get("n_duplicated_positions"):
    parts.append(f"{e['n_duplicated_positions']} duplicated positions")
  return "; ".join(parts)


def section_h5ad(src, s):
  lines = [
    f"- file size {mb(s['file_size'])}",
    f"- n_obs × n_vars: {s['n_obs']} × {s['n_vars']}",
    f"- obs index: `{s['obs_index']['name']}`, first {s['obs_index']['first']}, "
    f"{s['obs_index']['n_duplicated']} duplicated",
    f"- X: {describe_matrix(s['x'])}",
  ]
  for key, m in s["layers"].items():
    lines.append(f"- layers[`{key}`]: {describe_matrix(m)}")
  if not s["layers"]:
    lines.append("- layers: none")
  if "raw" in s:
    lines.append(f"- raw: {s['raw']['n_vars']} vars; raw/X: {describe_matrix(s['raw']['x'])}")
  v = s["var"]
  lines += [
    f"- var index name: `{v['index_name']}`; first names {v['first_names']}; ids look like: "
    f"{v['id_kind']}; {v['n_duplicated']} duplicated names",
    f"- var columns: {', '.join(f'`{c}`' for c in v['columns']) or 'none'}"
    + (f"; columns holding ids: {v['column_id_kinds']}" if v["column_id_kinds"] else ""),
    f"- uns: {', '.join(f'`{k}`: {t}' for k, t in s['uns'].items()) or 'none'}",
  ]
  if s["other"]:
    lines.append(f"- other groups: {s['other']}")
  lines += ["", "obs columns:", "", "| column | dtype | values |", "|---|---|---|"]
  for name, c in s["obs"].items():
    lines.append(f"| `{name}` | {c['dtype']} | {describe_column(c)} |")
  if not s["obs"]:
    lines.append("| (none) | | |")
  lines += ["", "obsm:", "", "| key | shape | dtype | coordinates |", "|---|---|---|---|"]
  for key, e in s["obsm"].items():
    coords = describe_coordinates(e) if "x_range" in e else e.get("dataframe", "")
    lines.append(f"| `{key}` | {e['shape']} | {e.get('dtype', 'dataframe')} | {coords} |")
  if not s["obsm"]:
    lines.append("| (none) | | | |")
  return lines


def section_slidetags(src, s):
  lines = [f"- file size {mb(s['file_size'])}"]
  lines.append("- members seen: " + ", ".join(f"`{n}` ({mb(z)})" for n, z in s["members"]))
  if s["missing_members"]:
    lines.append(f"- members not found: {s['missing_members']}")
  if s.get("stopped_early"):
    lines.append("- stopped streaming once the needed members were seen")
  if "mtx" in s:
    m = s["mtx"]
    lines.append(f"- matrix.mtx.gz header `{s['mtx_header']}`; "
                 f"{m['n_rows']} rows × {m['n_cols']} columns, nnz {m['nnz']}")
  if "barcodes" in s:
    lines.append(f"- barcodes.tsv.gz: {s['barcodes']['n']} barcodes, first {s['barcodes']['first']}")
  if "features" in s:
    f = s["features"]
    lines.append(f"- features.tsv.gz: {f['n']} features, {f['n_columns']} columns, first {f['first']}; ids look like: "
                 f"{f['id_kind']}; {f['n_duplicated_symbols']} duplicated symbols; feature types {f['feature_types']}")
  if "spatial" in s:
    sp = s["spatial"]
    lines += ["- spatial.csv:", "", "  ```"] + [f"  {r}" for r in sp["header_rows"] + sp["first_rows"]] + ["  ```", ""]
    lines.append(f"- spatial.csv: {sp['n_rows']} rows, {sp['n_duplicated_barcodes']} duplicated barcodes, "
                 f"{sp.get('n_in_matrix', 'unknown')} barcodes also in the matrix; coordinates (columns 2, 3): "
                 f"{describe_coordinates(sp)}")
    for key, value in sp.items():
      if key.startswith("column "):
        lines.append(f"- {key}: {value['n_distinct']} distinct: "
                     + ", ".join(f"{n} ({c})" for n, c in value["counts"]))
  return lines


def classify_labels(columns, n_obs):
  """Sort label-like obs columns into cell type, spatial domain and other, by name only."""
  found = {"cell_type": [], "domain": [], "other": []}
  for name, c in columns.items():
    if c["dtype"] not in ("categorical", "string"):
      continue
    if c["n_categories"] <= 1 or c["n_categories"] >= 0.5 * n_obs:
      continue
    computed = bool(COMPUTED.search(name)) or c["numeric_categories"]
    tag = "computed" if computed else "author? unsure"
    kind = "domain" if DOMAIN.search(name) else "cell_type" if CELL_TYPE.search(name) else "other"
    if computed and kind == "other":
      kind = "cell_type"
    found[kind].append((name, c["n_categories"], tag))
  return found


def ground_truth_level(found):
  """1 point each for a cell-type and a spatial-domain column that is not computed. Whether people made or verified
  a column only shows in the evidence of the audit file of the dataset, so this is a guess from the names."""
  score = sum(any(t != "computed" for _, _, t in found[k]) for k in ("cell_type", "domain"))
  return ["none", "moderate", "rich"][min(score, 2)], score


def summary_row(src, s):
  tech = src["id"].split("/")[1]
  base = [f"`{src['id']}`", tech, src.get("organism", "")]
  if "error" in s:
    return base + [f"ERROR: {s['error']}"] + [""] * 8

  def labels(items):
    return "; ".join(f"`{n}` ({k}, {t})" for n, k, t in items) or "none"

  if tech == "slidetags":
    sp = s.get("spatial", {})
    mtx = s.get("mtx", {})
    cols = [(k.removeprefix("column "), v["n_distinct"], "author? unsure")
            for k, v in sp.items() if k.startswith("column ")]
    found = {"cell_type": cols, "domain": [], "other": []}
    shape = f"{sp.get('n_in_matrix', '?')} × {mtx.get('n_rows', '?')}"
    coords = f"spatial.csv cols 2–3; {describe_coordinates(sp)}" if sp else "missing"
    integer = {"integer": "yes (mtx field integer)", "real": "no (mtx field real)"}.get(
      s.get("mtx_header", "").split()[3] if s.get("mtx_header") else "", "unknown")
    feats = s.get("features", {}).get("id_kind", "unknown")
  else:
    found = classify_labels(s["obs"], s["n_obs"])
    shape = f"{s['n_obs']} × {s['n_vars']}"
    spatial = [(k, e) for k, e in s["obsm"].items() if "x_range" in e]
    spatial = [(k, e) for k, e in spatial if e["named_spatial"]] or spatial
    coords = "; ".join(f"`{k}`: {describe_coordinates(e)}" for k, e in spatial) or "none in obsm"
    def is_int(m):  # explicit zeros or row sums below the totals suggest a transform, not counts
      if not m:
        return "absent"
      out = "integer-valued" if m["integer"] else "not integer-valued"
      if m.get("stored_zeros"):
        out += f", {pct(m['stored_zeros'])} explicit zeros"
      if "row_sum_ratio" in m:
        out += f", row sums / `{m['totals_column']}` {fmt(m['row_sum_ratio'])}"
      if "share_ones" in m:
        out += f", {pct(m['share_ones'])} ones, median {fmt(m['median_nonzero'])}"
      return out

    integer = f"X: {is_int(s['x'])}"
    for key, m in s["layers"].items():
      integer += f"; {key}: {is_int(m)}"
    if "raw" in s:
      integer += f"; raw/X: {is_int(s['raw']['x'])}"
    feats = s["var"]["id_kind"] + (f" (+ var {s['var']['column_id_kinds']})" if s["var"]["column_id_kinds"] else "")
  level, score = ground_truth_level(found)
  return base + [shape, UNIT.get(tech, "?"), coords, labels(found["cell_type"]), labels(found["domain"]),
                 labels(found["other"]), integer, feats, f"{level} ({score})"]


def main():
  parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
  parser.add_argument("--only", help="only audit the sources whose id contains this substring")
  parser.add_argument("--json", type=Path, help="also write the raw facts to this JSON file")
  args = parser.parse_args()

  sources = load_sources()
  if args.only:
    sources = [s for s in sources if args.only in s["id"]]

  results = {}
  for src in sources:
    print(f"auditing {src['id']}", file=sys.stderr)
    try:
      if src["id"].startswith("zenodo_slidetags/"):
        results[src["id"]] = audit_slidetags(src["input"])
      else:
        results[src["id"]] = audit_h5ad(src["input"])
    except Exception as e:  # report and carry on with the other sources
      results[src["id"]] = {"error": f"{type(e).__name__}: {e}"}
      print(f"  failed: {results[src['id']]['error']}", file=sys.stderr)

  out = ["# Audit of the Zenodo and Slide-tags spatial sources", ""]
  out.append(f"{len(sources)} sources; {STATS['requests']} HTTP requests; {mb(STATS['bytes'])} fetched.")
  for src in sources:
    s = results[src["id"]]
    out += ["", f"## `{src['id']}`", "",
            f"- {src.get('dataset_name')}; {src.get('organism')}",
            f"- <{src['input']}>"]
    if "error" in s:
      out.append(f"- **could not be read**: {s['error']}")
      continue
    try:
      render = section_slidetags if src["id"].startswith("zenodo_slidetags/") else section_h5ad
      out += render(src, s)
    except Exception as e:  # one odd source must not take the whole report down
      s["error"] = f"rendering failed: {type(e).__name__}: {e}"
      out.append(f"- **{s['error']}**")

  header = ["dataset id", "technology", "organism", "n_obs × n_vars", "observation unit",
            "coordinate key and apparent units", "candidate cell-type column",
            "candidate spatial-domain / region column", "other label columns",
            "integer-valued? (and counts signals)",
            "feature ids", "expected ground-truth level"]
  out += ["", "## Summary", "",
          "Label columns are classified by name and categories only: `computed` means a clustering "
          "name or numeric categories, `author? unsure` means anything else.", "",
          "`integer-valued` only says the sampled stored values are whole numbers, not that they are "
          "counts: counts have row sums equal to the obs total-counts column, many values of 1 and no "
          "explicit zeros.", "",
          "| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
  for src in sources:
    try:
      row = summary_row(src, results[src["id"]])
    except Exception as e:
      row = summary_row(src, {"error": f"summary failed: {type(e).__name__}: {e}"})
      results[src["id"]]["error"] = row[3]
    out.append("| " + " | ".join(row) + " |")
  print("\n".join(out))

  if args.json:
    args.json.write_text(json.dumps(results, indent=1, default=str))
  failed = [k for k, v in results.items() if "error" in v]
  print(f"done: {len(sources) - len(failed)} read, {len(failed)} failed, {mb(STATS['bytes'])} fetched", file=sys.stderr)
  sys.exit(1 if failed else 0)


if __name__ == "__main__":
  main()
