from proteomics_pipeline.pipeline import build_parser


def test_parser_supports_de_and_wgcna_commands() -> None:
    parser = build_parser()

    de_args = parser.parse_args(["run-de", "--cohort", "luad"])
    wgcna_args = parser.parse_args(["run-wgcna", "--cohort", "brca"])
    enrichment_args = parser.parse_args(["run-enrichment", "--cohort", "luad"])
    survival_args = parser.parse_args(["run-survival", "--cohort", "luad"])
    multiomics_args = parser.parse_args(["run-multiomics", "--cohort", "brca"])
    biomarkers_args = parser.parse_args(["run-biomarkers", "--cohort", "brca"])

    assert de_args.command == "run-de"
    assert de_args.cohort == "luad"
    assert wgcna_args.command == "run-wgcna"
    assert wgcna_args.cohort == "brca"
    assert enrichment_args.command == "run-enrichment"
    assert survival_args.command == "run-survival"
    assert multiomics_args.command == "run-multiomics"
    assert biomarkers_args.command == "run-biomarkers"
