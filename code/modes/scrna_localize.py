"""Mode: single-cell cell-type localization of candidate genes (STUB).

Purpose: given candidate genes, report which ovarian cell types (granulosa,
theca, oocyte, stroma) express them, and at which follicle stage.

Requires a processed single-cell object. Registered datasets:
    GSE001_scrna_human  -- raw fastq (status: raw_needs_processing) -> must be
                           processed (Cell Ranger + QC + annotation) before use.

TODO:
  - add a processed dataset (h5ad/rds) to the catalog
  - load with scanpy/anndata, subset to ovarian cell types
  - return per-gene expression fraction / mean by cell type + direction context
"""

from __future__ import annotations


def run(dataset_id, genes, cell_key="cell_type", out_dir=None):
    raise NotImplementedError(
        "scrna_localize requires a processed single-cell object; "
        "GSE001_scrna_human is raw fastq (needs Cell Ranger). "
        "Register a processed h5ad/rds in the catalog first."
    )
