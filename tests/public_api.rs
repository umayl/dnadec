use dnadec::{
    decompile_fasta, CalibrationFloors, CalibrationUnavailableReason, CallbackScope,
    CandidateOperatorSite, IrModule, OperatorStructure, OrfSpan, RegulatoryEdge,
};

const PROMOTER: &str = "TTGACAAAAAAAAAAAAAAAAAATATAAT";
const RBS: &str = "AGGAGGAAAAAAA";
const REPEAT: &str = "ACGTACGACGTAC";

#[test]
fn public_types_and_in_memory_pipeline_are_available() {
    let span = OrfSpan {
        start: 0,
        end: 30,
        strand: '+',
    };
    let candidate = CandidateOperatorSite {
        callback_index: 0,
        motif: REPEAT.to_string(),
        count: 1,
        span: 0..REPEAT.len(),
        strand: '+',
        structure: OperatorStructure::DirectRepeat,
        regulator: None,
        effect: None,
    };
    let callback = CallbackScope {
        index: 0,
        orf: span,
        promoter: "promoter_sigma70".to_string(),
        initiation: "RBS".to_string(),
        latch: false,
        candidate_operator_sites: vec![candidate],
        unlinked_operator_locks: vec!["!lock_0(ACGTACGACGTAC*x1)".to_string()],
    };
    let edge = RegulatoryEdge {
        regulator: 0,
        target: 0,
        motif: "ACGTAC".to_string(),
        count: 1,
        sign: '?',
    };
    let module = IrModule {
        name: "api".to_string(),
        callbacks: vec![callback],
        regulatory_edges: vec![edge],
        calibration: CalibrationFloors {
            sigma70_promoter: None,
            sigma32_promoter: None,
            rbs: None,
            terminator_dg: None,
            uncalibrated_reason: Some(CalibrationUnavailableReason::InputTooShort),
        },
    };
    assert_eq!(
        module.callbacks[0].candidate_operator_sites[0].structure,
        OperatorStructure::DirectRepeat
    );

    let fasta = ">api\nACGTACGTACGTACGT\n";
    let automatic = decompile_fasta(fasta, None).unwrap();
    let authoritative_empty = decompile_fasta(fasta, Some(&[])).unwrap();
    assert!(automatic.callbacks.is_empty());
    assert!(authoritative_empty.callbacks.is_empty());
}

#[test]
fn external_orfs_anchor_callbacks_and_direct_repeats() {
    let sequence = format!(
        "CCCC{}{}{}{}ATG{}{}TAA",
        PROMOTER,
        REPEAT,
        RBS,
        "",
        "GCT".repeat(40),
        ""
    );
    let start = 4 + PROMOTER.len() + REPEAT.len() + RBS.len();
    let end = start + 3 + 40 * 3 + 3;
    let fasta = format!(">api\n{}\n", sequence);
    let span = OrfSpan {
        start,
        end,
        strand: '+',
    };

    let automatic = decompile_fasta(&fasta, None).unwrap();
    let module = decompile_fasta(&fasta, Some(&[span])).unwrap();
    let authoritative_empty = decompile_fasta(&fasta, Some(&[])).unwrap();
    assert_eq!(automatic.callbacks.len(), 1);
    assert!(authoritative_empty.callbacks.is_empty());
    assert_eq!(module.callbacks.len(), 1);
    assert_eq!(module.callbacks[0].orf.start, start);
    assert_eq!(module.callbacks[0].orf.end, end);
    assert!(module.callbacks[0]
        .candidate_operator_sites
        .iter()
        .any(|candidate| candidate.structure == OperatorStructure::DirectRepeat));
}
