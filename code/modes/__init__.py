"""Omics analysis modes registry.

Each mode: a reusable analysis pattern for one omics family or a cross-family
step. Modes read data only via the catalog.

    bulk_deg          bulk transcriptome differential (group vs group)
    metabolome_diff   metabolome differential (group vs group)
    mr                two-sample Mendelian randomization
    scrna_localize    single-cell cell-type localization
    triangulate       direction-aware cross-layer triangulation + conflict
"""

MODES = {
    "bulk_deg": "modes.bulk_deg",
    "metabolome_diff": "modes.metabolome_diff",
    "panel_direction": "modes.panel_direction",
    "meta_direction": "modes.meta_direction",
    "meta_conflict": "modes.meta_conflict",
    "reliability": "modes.reliability",
    "cohort_meta": "modes.cohort_meta",
    "coexpr_hub": "modes.coexpr_hub",
    "pathway_integration": "modes.pathway_integration",
    "coloc": "modes.coloc",
    "ml_screen": "modes.ml_screen",
    "string_ppi": "modes.string_ppi",
    "regulon_activity": "modes.regulon_activity",
    "metab_gene_corr": "modes.metab_gene_corr",
    "smr": "modes.smr",
    "voi": "modes.voi",
    "report": "modes.report",
    "figure_report": "modes.figure_report",
    "lit_exclude": "modes.lit_exclude",
    "judge_evidence": "modes.judge_evidence",
    "report_html": "modes.report_html",
    "upstream_regulators": "modes.upstream_regulators",
    "figure_upstream": "modes.figure_upstream",
    "evidence_gate": "modes.evidence_gate",
    "mr": "modes.mr",
    "scrna_localize": "modes.scrna_localize",
    "triangulate": "modes.triangulate",
}
