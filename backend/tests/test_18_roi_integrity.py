"""Synthetic fixtures for the ROI 15 failures. No external slide or converter needed."""
import json
import os
from pathlib import Path
import subprocess

import anndata as ad
import numpy as np
import pytest
from scipy import sparse
import tifffile
import zarr

from backend.src.api.spatial import _get_expr
from backend.src.cellpose_counter.counter import count_rna_per_cell
from backend.src.export.loupe_exporter import LoupeExporter
from backend.src.export.xenium_counts import verify_cell_totals
from backend.src.utils.counts import raw_counts
from backend.src.utils.slide_reader import open_slide


@pytest.mark.parametrize("compression", [None, "deflate"])
def test_strip_crop_last_partial_strip(tmp_path, compression, monkeypatch):
    img = np.arange(31 * 28 * 3, dtype=np.uint8).reshape(31, 28, 3)
    path = tmp_path / "crop.tif"
    tifffile.imwrite(path, img, rowsperstrip=7, compression=compression)
    monkeypatch.setattr(tifffile.TiffPage, "asarray", lambda *args: pytest.fail("full read"))
    np.testing.assert_array_equal(open_slide(path).read_region(2, 5, 20, 26), img[5:, 2:22])


@pytest.mark.parametrize("bad", [-1.1, np.nan, np.inf, 0.25])
def test_scaled_expression_cannot_be_counts(bad):
    a = ad.AnnData(np.array([[bad], [0.0]]))
    with pytest.raises(ValueError):
        raw_counts(a)
    a.layers["counts"] = sparse.csr_matrix([[3], [0]])
    np.testing.assert_allclose(_get_expr(a, ["0"]), np.log1p([3, 0]))


def test_rounding_is_explicit_and_recorded(tmp_path):
    a = ad.AnnData(sparse.csr_matrix([[5], [8]]))
    a.obsm["spatial"] = np.array([[10.8, 10.0], [11.1, 10.0]])
    path, mask = tmp_path / "bins.h5ad", tmp_path / "mask.npy"
    a.write_h5ad(path)
    np.save(mask, np.array([[1, 2], [1, 2]], dtype=np.int32))
    default = count_rna_per_cell(path, mask, 10, 10)
    archive = count_rna_per_cell(path, mask, 10, 10, coordinate_mode="floor")
    np.testing.assert_array_equal(default.X.toarray().ravel(), [0, 13])
    np.testing.assert_array_equal(archive.X.toarray().ravel(), [5, 8])
    assert archive.uns["rna_counting"]["coordinate_mode"] == "floor"
    with pytest.raises(ValueError):
        count_rna_per_cell(path, mask, 10, 10, coordinate_mode="typo")


def test_single_and_merged_loupe_ids(tmp_path):
    a = ad.AnnData(np.ones((2, 1)))
    a.obs_names = ["cell_7", "R__cell_8"]
    src, dest = tmp_path / "src.json", tmp_path / "out.json"
    exporter = LoupeExporter(poly_json_path=src)
    codes, mapping = exporter._assign_barcodes(a)
    src.write_text(json.dumps({"features": [
        {"properties": {"full_id": key}, "geometry": {"coordinates": [[0.25, 1.5]]}}
        for key in [7, "R__8", "99"]
    ]}))
    exporter._create_geojson(mapping, dest)
    assert [f["properties"]["barcode"] for f in json.loads(dest.read_text())["features"]] == codes
    with pytest.raises(ValueError):
        exporter._create_geojson({}, dest)


@pytest.mark.parametrize("mode", ["ok", "empty", "failed"])
def test_loupe_checks_new_output(tmp_path, monkeypatch, mode):
    import loupepy
    import importlib
    setup = importlib.import_module("loupepy.setup")
    base = tmp_path / "Application Support"
    base.mkdir()
    converter = base / ("loupe_converter.exe" if os.name == "nt" else "loupe_converter")
    converter.touch()
    monkeypatch.setattr(setup, "_get_install_path", lambda: base)
    out = base / "previous.cloupe"
    out.write_bytes(b"old")

    def write_h5(adata, tmp_file, **kwargs):
        assert adata.X[0, 0] == 5
        Path(tmp_file).touch()

    def convert(args, check):
        assert check and args[0] == str(converter)
        if mode == "failed":
            raise subprocess.CalledProcessError(1, args)
        Path(args[-1].split("=", 1)[1]).write_bytes(b"new" if mode == "ok" else b"")

    monkeypatch.setattr(loupepy, "create_loupe_from_anndata", write_h5)
    monkeypatch.setattr(subprocess, "run", convert)
    a = ad.AnnData(np.array([[-1.5]]))
    a.layers["counts"] = np.array([[5]])
    if mode == "ok":
        LoupeExporter._create_cloupe(a, out)
        assert out.read_bytes() == b"new"
    else:
        with pytest.raises((RuntimeError, subprocess.CalledProcessError)):
            LoupeExporter._create_cloupe(a, out)
        assert out.read_bytes() == b"old"


def test_xenium_totals_are_per_cell_and_idempotent(tmp_path):
    path = tmp_path / "matrix.zip"
    a = ad.AnnData(sparse.csr_matrix([[1, 2, 4], [0, 0, 0]]))
    with zarr.ZipStore(str(path), mode="w") as store:
        g = zarr.group(store=store).create_group("cell_features")
        g.attrs.put(dict(major_version=3, number_cells=2,
                         feature_ids=[*a.var_names, "Total transcripts"]))
        g.array("cell_id", np.array([[0, 1], [1, 1]], dtype="u4"))
        for k, v in dict(data=[1, 2, 4, 1, 2, 4], indices=[0, 0, 0, 0, 1, 2],
                         indptr=[0, 1, 2, 3, 6]).items():
            g.array(k, np.array(v, dtype="u4"))
    verify_cell_totals(path, a)
    before = path.read_bytes()
    verify_cell_totals(path, a)
    assert path.read_bytes() == before
    with zarr.ZipStore(str(path), mode="r") as store:
        g = zarr.open_group(store, mode="r")["cell_features"]
        assert g["data"][:].tolist() == [1, 2, 4, 7]
        assert g["indices"][:].tolist() == [0, 0, 0, 0]
    a.X[0, 0] = 2
    with pytest.raises(ValueError):
        verify_cell_totals(path, a)


def test_converter_missing_does_not_prompt(tmp_path, monkeypatch):
    import importlib
    from backend.src.export import LoupeSetupError

    setup = importlib.import_module("loupepy.setup")
    monkeypatch.setattr(setup, "_get_install_path", lambda: tmp_path)
    with pytest.raises(LoupeSetupError, match="loupepy.setup"):
        LoupeExporter._create_cloupe(ad.AnnData(np.ones((1, 1))), tmp_path / "out.cloupe")
