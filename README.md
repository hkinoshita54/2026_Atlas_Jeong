
# 2026_Atlas_Jeong

## 1. Project overview

- Dataset: Jeong et al.  Clin Cancer Res. 2021 Dec 1;27(23):6529-6542.
- Original publication: DOI: 10.1158/1078-0432.CCR-21-0792 
- GEO accession: GSE167297
- Data type: Human gastric cancer scRNA-seq
- Main software: R/Seurat, Python/Scanpy

### Purpose

Dataset-specific processing, quality control, integration, and cell-type annotation.
The resulting annotated objects may be used as inputs for the separate `2026_human_GC_Atlas` project.

## 2. Input data

Original data (typically cellranger outputs) downloaded from GEO, OMIX, etc. are stored in `data/`.
Original data are treated as read-only.

## 3. Analysis workflow

| Step | Main script | Output | Status |
|------|-------------|--------|--------|
| Data loading | TBD | Seurat object | TBD |
| QC | TBD | QC-filtered object | TBD |
| Integration | TBD | Integrated object | TBD |
| Cell annotation | TBD | Annotated object | TBD |
| Cell-type extraction | TBD | Cell-type RDS files | TBD |

See `notes/scripts.md` for details.

## 4. Important output objects

| Object | Description | Generating script |
|--------|-------------|-------------------|
| TBD | TBD | TBD |

Major R objects are stored in `out_data/RDSfiles/`.
AnnData objects are stored in `out_data/adata/`.

See `notes/data_objects.md` for details.

## 5. Important analysis decisions

Record major dataset-specific decisions here,
such as:

- Sample inclusion or exclusion
- QC criteria
- Integration method
- Cell-type annotation approach
- Known limitations

Detailed explanations belong in `notes/`.

## 6. Current project status

- Last reviewed: [YYYY-MM-DD]
- Completed analyses: TBD
- Analyses requiring verification: TBD
- Known unresolved issues: TBD
