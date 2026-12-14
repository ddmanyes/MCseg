"""
Stage 5 — Loupe Browser 匯出模組

將 Proseg 分割結果（h5ad + GeoJSON 多邊形）轉換為：
1. .cloupe 檔案（透過 loupepy）
2. .geojson 檔案（匹配條碼後的細胞邊界，供 Loupe Browser 匯入）

設計要點
--------
- 條碼：優先使用 10X 白名單（backend/src/export/10x_whitelist.txt），
  不存在時自動生成符合格式的假條碼。
- 分類欄位限制：唯一值 > 32,000 自動轉為整數 cat codes（Loupe 限制）。
- GeoJSON：使用 ijson 串流讀取，禁止整體 json.load 大型檔案。

移植自：Proseg-Zarr-Integration/scripts/export_to_loupe_merged.py
"""

from __future__ import annotations

import gzip
import json
import logging
import errno
import os
import subprocess
import tempfile
import random
import shutil
from pathlib import Path
from typing import Optional

import anndata
import scanpy as sc

from backend.src.export import LoupeSetupError

logger = logging.getLogger("pipeline.export.loupe")

# 白名單檔案位置（與本模組同目錄）
_WHITELIST_PATH = Path(__file__).parent / "10x_whitelist.txt"


class LoupeExporter:
    """
    將 Proseg 分割結果匯出為 Loupe Browser 相容格式。

    Parameters
    ----------
    poly_json_path:
        combined_proseg_results_qc.json 路徑（GeoJSON，可以是 .gz 壓縮）。
        若未提供則只產生 .cloupe，不輸出 GeoJSON。
    whitelist_path:
        10X 白名單條碼檔案路徑。若為 None，使用模組預設路徑，
        不存在時自動生成假條碼。
    """

    def __init__(
        self,
        poly_json_path: Optional[str | Path] = None,
        whitelist_path: Optional[str | Path] = None,
    ) -> None:
        self.poly_json_path = Path(poly_json_path) if poly_json_path else None
        self.whitelist_path = (
            Path(whitelist_path) if whitelist_path else _WHITELIST_PATH
        )

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def export(self, h5ad_path: str | Path, output_dir: str | Path) -> Path:
        """
        主要匯出入口。

        Parameters
        ----------
        h5ad_path:
            已過 QC 的 AnnData h5ad 檔案路徑。
        output_dir:
            輸出目錄（會自動建立）。

        Returns
        -------
        Path
            .cloupe 檔案路徑。
        """
        h5ad_path = Path(h5ad_path)
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        output_cloupe = output_dir / (h5ad_path.stem + ".cloupe")
        output_geojson = output_dir / (h5ad_path.stem + ".geojson")

        logger.info("=== Stage 5 Loupe Browser 匯出開始 ===")
        logger.info(f"h5ad: {h5ad_path}")
        logger.info(f"輸出目錄: {output_dir}")

        # 確認 loupepy / ijson 可用
        self._ensure_dependencies()

        # 1. 載入 AnnData
        adata = self._load_adata(h5ad_path)

        # 2. 指派 10X 條碼
        barcodes, original_id_to_barcode = self._assign_barcodes(adata)

        # 3. 前處理 AnnData（分類欄位、obs_names 替換）
        adata = self._prepare_adata(adata, barcodes)

        # Validate both files before replacing a previous export.
        with tempfile.TemporaryDirectory(dir=output_dir) as staging:
            bundle = Path(staging) / output_cloupe.name
            regions = Path(staging) / output_geojson.name
            if self.poly_json_path and self.poly_json_path.exists():
                self._create_geojson(original_id_to_barcode, regions)
            self._create_cloupe(adata, bundle)
            bundle.replace(output_cloupe)
            if regions.exists():
                regions.replace(output_geojson)

        logger.info("=== Loupe Browser 匯出完成 ===")
        logger.info(f"1. 開啟 Loupe Browser，載入：{output_cloupe}")
        if self.poly_json_path and self.poly_json_path.exists() and output_geojson.exists():
            logger.info(
                f"2. Tools → Import Custom Region → {output_geojson}"
            )
        return output_cloupe

    # ------------------------------------------------------------------
    # Private helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _ensure_dependencies() -> None:
        """確認 loupepy 和 ijson 已安裝（否則提示使用 uv add）。"""
        missing = []
        try:
            import loupepy  # noqa: F401
        except ImportError:
            missing.append("loupepy")
        try:
            import ijson  # noqa: F401
        except ImportError:
            missing.append("ijson")

        if missing:
            pkg_list = " ".join(missing)
            raise ImportError(
                f"缺少必要套件：{pkg_list}。請執行：uv add {pkg_list}"
            )

    @staticmethod
    def _load_adata(h5ad_path: Path) -> anndata.AnnData:
        """載入 AnnData。"""
        logger.info(f"載入 AnnData：{h5ad_path}")
        adata = sc.read_h5ad(h5ad_path)
        logger.info(f"AnnData 載入完成：{len(adata)} 個細胞，{adata.n_vars} 個基因。")
        return adata

    def _assign_barcodes(
        self, adata: anndata.AnnData
    ) -> tuple[list[str], dict[str, str]]:
        """
        為每個細胞指派 10X 格式條碼。

        優先順序：
        1. 從白名單檔案讀取
        2. 白名單不足時拒絕重複分配
        3. 白名單不存在時自動生成假條碼

        Returns
        -------
        barcodes:
            長度為 len(adata) 的條碼列表（含 -1 後綴）。
        original_id_to_barcode:
            原始 obs_names → 條碼 的對應字典。
        """
        num_cells = len(adata)
        logger.info(f"為 {num_cells} 個細胞生成 10X 條碼...")

        if self.whitelist_path.exists():
            with open(self.whitelist_path, "r") as f:
                valid_barcodes = [line.strip() for line in f if line.strip()]

            if num_cells <= len(valid_barcodes):
                barcodes = [f"{valid_barcodes[i]}-1" for i in range(num_cells)]
                logger.info(f"從白名單取用 {num_cells} 個條碼。")
            else:
                raise ValueError("10X 白名單不足，無法為所有細胞分配唯一條碼")
        else:
            logger.warning(
                f"白名單不存在：{self.whitelist_path}，自動生成假條碼。"
            )
            barcodes = _generate_fake_barcodes(num_cells)

        if len(set(barcodes)) != num_cells or not adata.obs_names.is_unique:
            raise ValueError("細胞 ID 或條碼重複")
        original_id_to_barcode = {
            orig: bc for orig, bc in zip(adata.obs_names, barcodes)
        }
        # Merge 模式：obs_names 為 "{roi}__cell_{N}"，GeoJSON full_id 為 "{roi}__{N}"
        # 補上別名映射確保 GeoJSON 能正確對應條碼
        for orig, bc in list(original_id_to_barcode.items()):
            if orig.startswith("cell_") and orig[5:].isdigit():
                original_id_to_barcode.setdefault(orig[5:], bc)
            if "__cell_" in orig:
                parts = orig.split("__cell_", 1)
                if len(parts) == 2:
                    alias = f"{parts[0]}__{parts[1]}"
                    original_id_to_barcode.setdefault(alias, bc)
        return barcodes, original_id_to_barcode

    @staticmethod
    def _prepare_adata(
        adata: anndata.AnnData, barcodes: list[str]
    ) -> anndata.AnnData:
        """
        前處理 AnnData 使其符合 Loupe 要求：
        1. 確保 Proseg_Cell_ID 欄位存在。
        2. 分類欄位唯一值 > 32,000 轉為整數 cat codes（Loupe 限制）。
        3. 以條碼替換 obs_names。
        """
        num_cells = len(adata)

        if "Proseg_Cell_ID" not in adata.obs:
            adata.obs["Proseg_Cell_ID"] = range(num_cells)

        for col in adata.obs.columns:
            dtype_str = str(adata.obs[col].dtype)
            if adata.obs[col].dtype == "object" or dtype_str == "category":
                n_unique = adata.obs[col].nunique()
                if n_unique > 32_000:
                    logger.warning(
                        f"欄位 '{col}' 有 {n_unique} 個唯一值，超過 Loupe 32k 限制，"
                        "轉換為整數 cat codes。"
                    )
                    adata.obs[col] = adata.obs[col].astype("category").cat.codes
                else:
                    adata.obs[col] = adata.obs[col].astype("category")

        adata.obs_names = barcodes
        return adata

    @staticmethod
    def _create_cloupe(adata: anndata.AnnData, output_cloupe: Path) -> None:
        """呼叫 loupepy 建立 .cloupe 檔案。"""
        import loupepy

        from loupepy.setup import _get_install_path
        from backend.src.utils.counts import raw_counts

        converter = _get_install_path() / "loupe_converter"
        if os.name == "nt" and not converter.is_file():
            converter = converter.with_suffix(".exe")
        if not converter.is_file():
            raise LoupeSetupError(
                "尚未安裝 Loupe Converter，請先在終端機執行 "
                "uv run python -c 'import loupepy; loupepy.setup()' 並確認授權"
            )

        # loupepy reads X even when a layer is requested. Generate H5 only,
        # then invoke the converter without a shell and check a fresh output.
        adata.X = raw_counts(adata)
        with tempfile.TemporaryDirectory(dir=output_cloupe.parent) as work:
            if os.name == "nt" and not converter.suffix:
                converter = Path(shutil.copyfile(converter, Path(work) / "loupe_converter.exe"))
            source = Path(work) / "input.h5"
            target = Path(work) / "output.cloupe"
            loupepy.create_loupe_from_anndata(
                adata, tmp_file=str(source), test_mode=True, clean_tmp_file=False,
            )
            try:
                subprocess.run(
                    [str(converter), "create", f"--input={source}", f"--output={target}"],
                    check=True,
                )
            except OSError as exc:
                if exc.errno in (errno.ENOEXEC, getattr(errno, "EBADARCH", 86)):
                    raise LoupeSetupError("Loupe Converter 架構不符，Apple Silicon 請檢查 Rosetta 2") from exc
                raise
            if not target.is_file() or not target.stat().st_size:
                raise RuntimeError("Loupe Converter 未產生有效的 .cloupe 檔案")
            target.replace(output_cloupe)

    def _create_geojson(
        self,
        original_id_to_barcode: dict[str, str],
        output_geojson: Path,
    ) -> None:
        """
        串流讀取大型 GeoJSON（ijson），將 full_id 映射為條碼，
        輸出 Loupe 相容的 GeoJSON 檔案。

        使用 ijson 串流讀取，避免整體 json.load 大型檔案導致 OOM。
        """
        import ijson

        logger.info(
            f"串流讀取多邊形 JSON（ijson）：{self.poly_json_path}"
        )

        out_features: list[dict] = []

        try:
            # 同時支援 .gz 壓縮和純文字 JSON
            if self.poly_json_path.name.endswith(".gz"):
                f = gzip.open(self.poly_json_path, "rb")
            else:
                f = open(self.poly_json_path, "rb")

            with f:
                features = ijson.items(f, "features.item", use_float=True)
                for feature in features:
                    full_id = str(feature.get("properties", {}).get("full_id", ""))
                    if full_id not in original_id_to_barcode:
                        continue

                    barcode = original_id_to_barcode[full_id]
                    out_features.append(
                        {
                            "type": "Feature",
                            "properties": {
                                "barcode": barcode,
                                "cell_id": full_id,
                            },
                            "geometry": feature["geometry"],
                        }
                    )

        except (gzip.BadGzipFile, OSError) as exc:
            logger.error(f"讀取 JSON 檔案失敗：{exc}")
            raise
        except Exception as exc:
            logger.error(f"解析 JSON 資料錯誤：{exc}")
            raise

        if not out_features:
            raise ValueError("GeoJSON 沒有匹配的細胞邊界，請核對細胞 ID")
        out_geo = {"type": "FeatureCollection", "features": out_features}
        logger.info(f"寫出 GeoJSON：{output_geojson}（{len(out_features)} 個特徵）")
        with open(output_geojson, "w", encoding="utf-8") as f:
            json.dump(out_geo, f)

        logger.info(f"GeoJSON 寫出完成：{output_geojson}")


# ------------------------------------------------------------------
# 條碼生成工具函式
# ------------------------------------------------------------------

def _generate_fake_barcodes(n: int) -> list[str]:
    """
    生成符合 10X 格式的假條碼（16bp ATCG + -1 後綴）。

    使用固定 seed=42 確保可重現性。
    生成的條碼去重後取前 n 個，確保每個細胞擁有唯一條碼。
    """
    _MAX_UNIQUE = 4 ** 16  # 4,294,967,296
    if n > _MAX_UNIQUE:
        raise ValueError(
            f"要求條碼數 {n} 超過 16bp ACGT 空間上限 {_MAX_UNIQUE}，"
            "無法保證唯一性"
        )
    bases = "ACGT"
    rng = random.Random(42)
    barcodes: set[str] = set()

    while len(barcodes) < n:
        bc = "".join(rng.choices(bases, k=16))
        barcodes.add(bc)

    return [f"{bc}-1" for bc in sorted(barcodes)[:n]]
