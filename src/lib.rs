use std::collections::HashSet;
use std::env;
use std::fs;
use std::process;

#[cfg(feature = "derivatives")]
pub mod passes;

/// A zero-based, half-open coding interval on the input FASTA sequence.
///
/// `strand` is `'+'` for the forward strand and `'-'` for the reverse strand.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct OrfSpan {
    /// Inclusive start coordinate.
    pub start: usize,
    /// Exclusive end coordinate.
    pub end: usize,
    /// Coding-strand marker: `'+'` or `'-'`.
    pub strand: char,
}

/// Structural class assigned to a candidate operator sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OperatorStructure {
    /// A Watson–Crick inverted repeat.
    InvertedRepeat,
    /// Two identical forward-orientation repeats separated by a spacer.
    DirectRepeat,
}

/// A structural operator candidate with no inferred regulator or effect.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CandidateOperatorSite {
    /// Index of the associated callback in [`IrModule::callbacks`].
    pub callback_index: usize,
    /// Sequence representation emitted for this candidate.
    pub motif: String,
    /// Number of adjacent, identical candidate occurrences grouped together.
    pub count: usize,
    /// Zero-based, half-open coordinates on the supplied FASTA.
    pub span: std::ops::Range<usize>,
    /// Candidate orientation on the input sequence.
    pub strand: char,
    /// Repeat structure, without a functional interpretation.
    pub structure: OperatorStructure,
    /// Regulator identity is intentionally unresolved.
    pub regulator: Option<String>,
    /// Regulatory effect is intentionally unresolved.
    pub effect: Option<String>,
}

/// One callback scope produced by the sequence pipeline.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CallbackScope {
    /// Stable index of this callback in the module.
    pub index: usize,
    /// Coding interval in zero-based, half-open coordinates.
    pub orf: OrfSpan,
    /// Promoter class supporting this callback.
    pub promoter: String,
    /// Initiation evidence selected for this callback.
    pub initiation: String,
    /// Whether this callback is inside a detected feedback latch.
    pub latch: bool,
    /// Unlinked operator candidates retained as abstention metadata.
    pub candidate_operator_sites: Vec<CandidateOperatorSite>,
    /// Explicit unlinked lock annotations corresponding to the candidates.
    pub unlinked_operator_locks: Vec<String>,
}

/// Structured result of decompiling one FASTA sequence.
#[derive(Clone, Debug, PartialEq)]
pub struct IrModule {
    /// FASTA record identifier when available.
    pub name: String,
    /// Callback scopes and their sequence-derived evidence.
    pub callbacks: Vec<CallbackScope>,
    /// Candidate regulatory edges. Unknown signs remain `'?'`.
    pub regulatory_edges: Vec<RegulatoryEdge>,
    /// Analytical q99 thresholds for match scores and q1 for terminator energy.
    pub calibration: CalibrationFloors,
}

/// Analytical null thresholds. `None` means calibration was unavailable.
#[derive(Clone, Debug, PartialEq)]
pub struct CalibrationFloors {
    /// σ70 promoter match-count q99 floor.
    pub sigma70_promoter: Option<usize>,
    /// σ32 promoter match-count q99 floor.
    pub sigma32_promoter: Option<usize>,
    /// RBS match-count q99 floor.
    pub rbs: Option<usize>,
    /// Terminator ΔG q1 lower-tail floor in kcal/mol.
    pub terminator_dg: Option<f64>,
    /// Why one or more thresholds could not be calculated.
    pub uncalibrated_reason: Option<CalibrationUnavailableReason>,
}

/// Reason an analytical calibration threshold is unavailable.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CalibrationUnavailableReason {
    /// Fewer than 8 nucleotides were supplied.
    InputTooShort,
    /// There were no valid canonical dinucleotide observations.
    InsufficientTransitions,
    /// The observed transition matrix had no stochastic branching.
    DegenerateTransitionMatrix,
    /// The requested tail could not be resolved from the finite model.
    UndefinedTail,
}

/// Error returned when FASTA or supplied coding coordinates are invalid.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DecompileError(pub String);

impl std::fmt::Display for DecompileError {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl std::error::Error for DecompileError {}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum EmitTarget {
    Default,
    Ir,
    Python,
    Verilog,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum UncertaintyMode {
    Report,
    Error,
    Omit,
}

#[derive(Clone, Debug)]
struct Config {
    #[cfg(feature = "derivatives")]
    passes: passes::Options,
    input_path: String,
    gff_path: Option<String>,
    circular: bool,
    non_strict: bool,
    trace_gates: bool,
    emit: EmitTarget,
    uncertainty: UncertaintyMode,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum SwitchKind {
    Promoter(String),
    OperatorSiteCandidate(String),
    Rbs,
    LeaderlessTss,
    Coupled(usize),
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct SwitchEntry {
    kind: SwitchKind,
    count: usize,
    positions: Vec<usize>,
}

#[derive(Clone, Debug)]
struct CandidateGene {
    start: usize,
    end: usize,
    strand: char,
    prom_pos: usize,
    prom_end: usize,
    terminator_end: Option<usize>,
    prom_type: String,
    init_mode: String,
    promoter_matches: usize,
    rbs_matches: Option<usize>,
    terminator_dg: Option<f64>,
    unterminated: bool,
    uncertain_evidence: bool,
    uncertainty_reasons: Vec<&'static str>,
    coupled_to: Option<usize>,
}

#[derive(Clone, Debug)]
struct NoiseFloors {
    sigma70_prom_floor: Option<usize>,
    sigma32_prom_floor: Option<usize>,
    rbs_floor: Option<usize>,
    term_floor: Option<f64>,
    uncalibrated_reason: Option<CalibrationUnavailableReason>,
}

const NULL_QUANTILE_PERCENT: usize = 99;
const MIN_ORF_LEN: usize = 30;
const MIN_COUPLED_ORF_CODONS: usize = 3;
const MIN_STEM: usize = 6;
const MAX_STEM: usize = 12;
const MIN_LOOP: usize = 3;
const MAX_LOOP: usize = 8;
const TAIL_WIN: usize = 8;
const MIN_TAIL_THYMINE_COUNT: u8 = 4;
const MIN_OPERATOR_STEM: usize = 6;
const MAX_OPERATOR_STEM: usize = 10;
const INVALID_SIXMER: u16 = u16::MAX;
const REFERENCE_TEMPERATURE_K: f64 = 310.15;
// SantaLucia & Hicks (2004), Table 4: length-dependent DNA hairpin-loop entropy
// for 3..=8 unpaired bases; ΔH = 0. DOI: 10.1146/annurev.biophys.32.110601.141800.
const HAIRPIN_LOOP_ENTROPY_CAL_PER_MOL_K: [f64; 6] = [-11.3, -11.3, -10.6, -12.9, -13.5, -13.9];

struct BasePlanes {
    high: Vec<u16>,
    low: Vec<u16>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RegulatoryEdge {
    /// Index of the candidate regulator callback.
    pub regulator: usize,
    /// Index of the target callback.
    pub target: usize,
    /// Shared candidate motif.
    pub motif: String,
    /// Number of grouped motif occurrences.
    pub count: usize,
    /// Regulatory sign; `'?'` denotes abstention.
    pub sign: char,
}

fn exit_err(msg: &str) -> ! {
    eprintln!("Error: {}", msg);
    process::exit(1);
}

fn parse_args() -> Config {
    let args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        eprintln!("Usage: dnadec <input.fasta> [--gff <path>] [--circular] [--non-strict] [--uncertainty <report|error|omit>] [--emit <default|ir|python|verilog>] [--trace-gates]");
        #[cfg(feature = "derivatives")]
        eprintln!("Additional pass: --pass derivatives [--region-size <bp>]");
        process::exit(1);
    }

    #[cfg(feature = "derivatives")]
    let mut passes = passes::Options::default();
    let mut input_path = None;
    let mut gff_path = None;
    let mut circular = false;
    let mut non_strict = false;
    let mut trace_gates = false;
    let mut emit = EmitTarget::Default;
    let mut uncertainty = UncertaintyMode::Report;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            #[cfg(feature = "derivatives")]
            "--pass" | "--region-size" => {
                let flag = &args[i];
                i += 1;
                let value = args
                    .get(i)
                    .unwrap_or_else(|| exit_err(&format!("{flag} requires a value")));
                passes
                    .set(flag, value)
                    .unwrap_or_else(|error| exit_err(&error.0));
            }
            #[cfg(not(feature = "derivatives"))]
            "--pass" => exit_err("rebuild with --features derivatives to use --pass"),
            "--circular" => circular = true,
            "--non-strict" => non_strict = true,
            "--trace-gates" => trace_gates = true,
            "--gff" => {
                i += 1;
                let Some(path) = args.get(i) else {
                    exit_err("--gff requires a GFF3 file path");
                };
                gff_path = Some(path.clone());
            }
            "--uncertainty" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    exit_err("--uncertainty requires a mode (report, error, omit)");
                };
                uncertainty = match val.as_str() {
                    "report" => UncertaintyMode::Report,
                    "error" => UncertaintyMode::Error,
                    "omit" => UncertaintyMode::Omit,
                    other => exit_err(&format!("unknown --uncertainty mode '{}'", other)),
                };
            }
            "--emit" => {
                i += 1;
                let Some(val) = args.get(i) else {
                    exit_err("--emit requires a target (default, ir, python, verilog)");
                };
                emit = match val.as_str() {
                    "default" => EmitTarget::Default,
                    "ir" => EmitTarget::Ir,
                    "python" => EmitTarget::Python,
                    "verilog" => EmitTarget::Verilog,
                    other => exit_err(&format!("unknown --emit target '{}'", other)),
                };
            }
            flag if flag.starts_with('-') => exit_err(&format!("unknown flag '{}'", flag)),
            path => input_path = Some(path.to_string()),
        }
        i += 1;
    }

    let Some(input_path) = input_path else {
        exit_err("missing input .fasta file");
    };
    if trace_gates && (emit != EmitTarget::Ir || !non_strict || circular || gff_path.is_some()) {
        exit_err("--trace-gates requires --non-strict --emit ir on a linear FASTA without --gff");
    }

    Config {
        #[cfg(feature = "derivatives")]
        passes,
        input_path,
        gff_path,
        circular,
        non_strict,
        trace_gates,
        emit,
        uncertainty,
    }
}

fn resolve_shared_motif_edges(
    genes: &[CandidateGene],
    row_ptr: &[usize],
    switches: &[SwitchEntry],
) -> Vec<RegulatoryEdge> {
    let mut edges = Vec::new();
    for left in 0..genes.len().saturating_sub(1) {
        let right = left + 1;
        if genes[left].coupled_to.is_some()
            || genes[right].coupled_to.is_some()
            || genes[left].uncertain_evidence
            || genes[right].uncertain_evidence
            || genes[left].strand != genes[right].strand
        {
            continue;
        }
        let left_sites = &switches[row_ptr[left]..row_ptr[left + 1]];
        let right_sites = &switches[row_ptr[right]..row_ptr[right + 1]];
        for left_switch in left_sites {
            let SwitchKind::OperatorSiteCandidate(motif) = &left_switch.kind else {
                continue;
            };
            for right_switch in right_sites {
                let SwitchKind::OperatorSiteCandidate(right_motif) = &right_switch.kind else {
                    continue;
                };
                if motif != right_motif {
                    continue;
                }
                for (regulator, target, switch, linked_motif) in [
                    (left, right, right_switch, right_motif),
                    (right, left, left_switch, motif),
                ] {
                    edges.push(RegulatoryEdge {
                        regulator,
                        target,
                        motif: linked_motif.clone(),
                        count: switch.count,
                        sign: '?',
                    });
                }
            }
        }
    }
    edges.sort_by(|left, right| {
        (left.regulator, left.target, &left.motif).cmp(&(
            right.regulator,
            right.target,
            &right.motif,
        ))
    });
    edges.dedup();
    edges
}

fn read_fasta_record(path: &str) -> Result<(String, Vec<u8>), DecompileError> {
    let content = fs::read_to_string(path)
        .map_err(|error| DecompileError(format!("failed to read '{}': {}", path, error)))?;
    parse_fasta_text(&content)
}

fn parse_gff3(
    text: &str,
    fasta_id: &str,
    sequence_len: usize,
) -> Result<Vec<OrfSpan>, DecompileError> {
    let mut spans = Vec::new();
    for (line_index, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != 9 {
            return Err(DecompileError(format!(
                "malformed GFF3 line {}: expected 9 tab-separated fields",
                line_index + 1
            )));
        }
        if fields[2] != "CDS" {
            continue;
        }
        if fields[0] != fasta_id {
            return Err(DecompileError(format!(
                "GFF3 sequence ID '{}' does not match FASTA ID '{}'",
                fields[0], fasta_id
            )));
        }
        if fields[8] != "." {
            for attribute in fields[8]
                .split(';')
                .filter(|attribute| !attribute.is_empty())
            {
                let Some((key, value)) = attribute.split_once('=') else {
                    return Err(DecompileError(format!(
                        "malformed GFF3 attribute on line {}",
                        line_index + 1
                    )));
                };
                if key.is_empty() || value.is_empty() {
                    return Err(DecompileError(format!(
                        "malformed GFF3 attribute on line {}",
                        line_index + 1
                    )));
                }
            }
        }
        let start_1: usize = fields[3].parse().map_err(|_| {
            DecompileError(format!(
                "invalid GFF3 start coordinate on line {}",
                line_index + 1
            ))
        })?;
        let end_1: usize = fields[4].parse().map_err(|_| {
            DecompileError(format!(
                "invalid GFF3 end coordinate on line {}",
                line_index + 1
            ))
        })?;
        if start_1 == 0 || end_1 < start_1 || end_1 > sequence_len {
            return Err(DecompileError(format!(
                "invalid GFF3 coordinates {}..{} on line {} for sequence length {}",
                start_1,
                end_1,
                line_index + 1,
                sequence_len
            )));
        }
        let strand = match fields[6] {
            "+" => '+',
            "-" => '-',
            other => {
                return Err(DecompileError(format!(
                    "unsupported GFF3 CDS strand '{}' on line {}",
                    other,
                    line_index + 1
                )))
            }
        };
        spans.push(OrfSpan {
            start: start_1 - 1,
            end: end_1,
            strand,
        });
    }
    validate_orf_spans(&spans, sequence_len)?;
    Ok(spans)
}

#[inline]
fn comp_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'N',
    }
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| comp_base(b)).collect()
}

fn encode_bases(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&base| base_idx(base) as u8).collect()
}

fn pack_sixmers(codes: &[u8]) -> Vec<u16> {
    if codes.len() < 6 {
        return Vec::new();
    }
    let mut packed = vec![0_u16; codes.len() - 5];
    let mut rolling = 0_u16;
    let mut invalid_count = 0_usize;
    for (index, &code) in codes.iter().enumerate() {
        if code > 3 {
            invalid_count += 1;
        }
        if index >= 6 && codes[index - 6] > 3 {
            invalid_count -= 1;
        }
        rolling = ((rolling << 2) | (code as u16 & 3)) & 0x0fff;
        if index >= 5 {
            packed[index - 5] = if invalid_count == 0 {
                rolling
            } else {
                INVALID_SIXMER
            };
        }
    }
    packed
}

const fn pack_consensus(sequence: [u8; 6]) -> u16 {
    let mut packed = 0_u16;
    let mut index = 0;
    while index < sequence.len() {
        let code = match sequence[index] {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 0,
        };
        packed = (packed << 2) | code;
        index += 1;
    }
    packed
}

#[inline]
fn sixmer_mismatches(sequence: u16, consensus: u16) -> usize {
    let differences = sequence ^ consensus;
    ((differences | (differences >> 1)) & 0x0555).count_ones() as usize
}

fn reverse_complement_codes(codes: &[u8]) -> Vec<u8> {
    codes
        .iter()
        .rev()
        .map(|code| if *code < 4 { code ^ 3 } else { 4 })
        .collect()
}

fn pack_base_planes(codes: &[u8]) -> BasePlanes {
    let mut high = vec![0_u16; codes.len()];
    let mut low = vec![0_u16; codes.len()];
    if codes.len() < MAX_STEM {
        return BasePlanes { high, low };
    }

    let mut high_word = 0_u16;
    let mut low_word = 0_u16;
    for (index, &code) in codes.iter().take(MAX_STEM).enumerate() {
        high_word |= u16::from(code >> 1) << index;
        low_word |= u16::from(code & 1) << index;
    }
    for start in 0..=codes.len() - MAX_STEM {
        high[start] = high_word;
        low[start] = low_word;
        if start + MAX_STEM < codes.len() {
            high_word =
                (high_word >> 1) | (u16::from(codes[start + MAX_STEM] >> 1) << (MAX_STEM - 1));
            low_word = (low_word >> 1) | (u16::from(codes[start + MAX_STEM] & 1) << (MAX_STEM - 1));
        }
    }
    BasePlanes { high, low }
}

#[inline]
fn base_idx(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

// SantaLucia (1998), unified DNA nearest-neighbor ΔG°37 values at 1 M NaCl,
// indexed by the 5' dinucleotide (AA through TT). DOI: 10.1073/pnas.95.4.1460.
const NN_DG: [f64; 16] = [
    -1.00, -1.44, -1.28, -0.88, -1.45, -1.84, -2.17, -1.28, -1.30, -2.24, -1.84, -1.44, -0.58,
    -1.30, -1.45, -1.00,
];

fn duplex_dg(codes: &[u8]) -> f64 {
    codes
        .windows(2)
        .map(|pair| NN_DG[pair[0] as usize * 4 + pair[1] as usize])
        .sum()
}

#[derive(Clone, Debug)]
struct MarkovBackground {
    initial: [f64; 4],
    transition: [[f64; 4]; 4],
    valid_transitions: usize,
}

fn markov_background(seq: &[u8]) -> MarkovBackground {
    let mut base_counts = [0_usize; 4];
    let mut transition_counts = [[0_usize; 4]; 4];
    let mut valid_transitions = 0;
    let mut previous: Option<usize> = None;
    for &base in seq {
        let current = base_idx(base);
        if current >= 4 {
            previous = None;
            continue;
        }
        base_counts[current] += 1;
        if let Some(from) = previous {
            transition_counts[from][current] += 1;
            valid_transitions += 1;
        }
        previous = Some(current);
    }

    let total_bases = base_counts.iter().sum::<usize>();
    let initial = if total_bases == 0 {
        [0.0; 4]
    } else {
        std::array::from_fn(|base| base_counts[base] as f64 / total_bases as f64)
    };
    let transition = std::array::from_fn(|from| {
        let row_total = transition_counts[from].iter().sum::<usize>();
        if row_total == 0 {
            [0.0; 4]
        } else {
            std::array::from_fn(|to| transition_counts[from][to] as f64 / row_total as f64)
        }
    });
    MarkovBackground {
        initial,
        transition,
        valid_transitions,
    }
}

fn transition_power(matrix: [[f64; 4]; 4], exponent: usize) -> [[f64; 4]; 4] {
    let mut result = [[0.0; 4]; 4];
    for i in 0..4 {
        result[i][i] = 1.0;
    }
    let mut base = matrix;
    let mut power = exponent;
    while power > 0 {
        if power & 1 == 1 {
            result = multiply_matrices(result, base);
        }
        base = multiply_matrices(base, base);
        power >>= 1;
    }
    result
}

fn multiply_matrices(left: [[f64; 4]; 4], right: [[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut product = [[0.0; 4]; 4];
    for row in 0..4 {
        for middle in 0..4 {
            for column in 0..4 {
                product[row][column] += left[row][middle] * right[middle][column];
            }
        }
    }
    product
}

#[cfg(test)]
fn single_box_score_distribution(background: &MarkovBackground, consensus: &[u8]) -> [f64; 7] {
    let mut states = [[0.0; 7]; 4];
    let first_expected = base_idx(consensus[0]) as u8;
    for base in 0..4 {
        states[base][usize::from(base as u8 == first_expected)] = background.initial[base];
    }
    for &expected in &consensus[1..] {
        let mut next = [[0.0; 7]; 4];
        let expected = base_idx(expected) as u8;
        for previous in 0..4 {
            for score in 0..=6 {
                if states[previous][score] == 0.0 {
                    continue;
                }
                for base in 0..4 {
                    let next_score = score + usize::from(base as u8 == expected);
                    next[base][next_score] +=
                        states[previous][score] * background.transition[previous][base];
                }
            }
        }
        states = next;
    }
    let mut distribution = [0.0; 7];
    for state in states {
        for score in 0..=6 {
            distribution[score] += state[score];
        }
    }
    distribution
}

const NULL_TAIL_PROBABILITY: f64 = (100 - NULL_QUANTILE_PERCENT) as f64 / 100.0;
const CDF_TOLERANCE: f64 = 1e-12;
const START_CODONS: [(usize, usize, usize); 3] = [(0, 3, 2), (2, 3, 2), (3, 3, 2)];

#[inline]
fn window_matches(window: u16, consensus: u16) -> usize {
    6 - sixmer_mismatches(window, consensus)
}

/// Exact P(best score over every spacer alternative <= `score`) for the
/// per-position promoter statistic, under the first-order Markov background.
/// States are the last five bases and the -35 box match count; a state is
/// dropped as soon as any completed -10 window pushes the total above `score`.
fn promoter_score_cdf(
    background: &MarkovBackground,
    first: &[u8; 6],
    second: &[u8; 6],
    spacers: &std::ops::RangeInclusive<usize>,
    score: usize,
) -> f64 {
    let box10 = pack_consensus(*second);
    let first_codes: [usize; 6] = std::array::from_fn(|index| base_idx(first[index]));
    let last_position = 11 + *spacers.end();
    let tenbox_ends = (11 + *spacers.start())..=last_position;

    let mut states = vec![[0.0_f64; 7]; 1024];
    for base in 0..4 {
        states[base][usize::from(base == first_codes[0])] = background.initial[base];
    }
    for position in 1..=last_position {
        let mut next = vec![[0.0_f64; 7]; 1024];
        let scoring_tenbox = tenbox_ends.contains(&position);
        for history in 0..1024_usize {
            let previous = history & 3;
            for box35_matches in 0..=6 {
                let mass = states[history][box35_matches];
                if mass == 0.0 {
                    continue;
                }
                for base in 0..4_usize {
                    let probability = mass * background.transition[previous][base];
                    if probability == 0.0 {
                        continue;
                    }
                    let window = (((history << 2) | base) & 0x0fff) as u16;
                    let matches35 = if position <= 5 {
                        box35_matches + usize::from(base == first_codes[position])
                    } else {
                        box35_matches
                    };
                    if scoring_tenbox && matches35 + window_matches(window, box10) > score {
                        continue;
                    }
                    next[usize::from(window & 0x03ff)][matches35] += probability;
                }
            }
        }
        states = next;
    }
    states.iter().flatten().sum()
}

fn promoter_floor(
    background: &MarkovBackground,
    first: &[u8; 6],
    second: &[u8; 6],
    spacers: std::ops::RangeInclusive<usize>,
) -> Option<usize> {
    // q99 of the null per-position best score: the smallest score whose CDF
    // reaches 99%. Windows and spacer alternatives overlap, so the CDF of the
    // maximum is computed jointly rather than bounded.
    (0..=12).find(|&score| {
        promoter_score_cdf(background, first, second, &spacers, score)
            >= 1.0 - NULL_TAIL_PROBABILITY - CDF_TOLERANCE
    })
}

/// Mass of "no SD window scores above `score`" jointly with a start codon at
/// index 21. The twelve windows (offsets 4..=15) end at positions 5..=16.
fn rbs_survival_mass(background: &MarkovBackground, score: usize) -> f64 {
    let shine_dalgarno = pack_consensus(*b"AGGAGG");
    let mut states = vec![0.0_f64; 1024];
    for base in 0..4 {
        states[base] = background.initial[base];
    }
    for position in 1..=20 {
        let mut next = vec![0.0_f64; 1024];
        for history in 0..1024_usize {
            let mass = states[history];
            if mass == 0.0 {
                continue;
            }
            let previous = history & 3;
            for base in 0..4_usize {
                let probability = mass * background.transition[previous][base];
                let window = (((history << 2) | base) & 0x0fff) as u16;
                if probability == 0.0
                    || (5..=16).contains(&position)
                        && window_matches(window, shine_dalgarno) > score
                {
                    continue;
                }
                next[usize::from(window & 0x03ff)] += probability;
            }
        }
        states = next;
    }
    states
        .iter()
        .enumerate()
        .map(|(history, mass)| {
            let previous = history & 3;
            let codon_probability: f64 = START_CODONS
                .iter()
                .map(|&(first, second, third)| {
                    background.transition[previous][first]
                        * background.transition[first][second]
                        * background.transition[second][third]
                })
                .sum();
            mass * codon_probability
        })
        .sum()
}

fn rbs_floor(background: &MarkovBackground) -> Option<usize> {
    // Conditional on a start codon, as the scanner only scores RBS windows
    // upstream of ATG/GTG/TTG.
    let total = rbs_survival_mass(background, 6);
    if !(total > 0.0 && total.is_finite()) {
        return None;
    }
    (0..=6).find(|&score| {
        rbs_survival_mass(background, score) / total >= 1.0 - NULL_TAIL_PROBABILITY - CDF_TOLERANCE
    })
}

fn terminator_q1_floor(background: &MarkovBackground) -> Option<f64> {
    // An event is a perfect stem/loop starting at a position. A stem s with
    // loop l and the longer stem s+1 with loop l-2 share an outer pair, so each
    // nested chain is represented by its most stable member: the event whose
    // inward extension does not also pair. The best hairpin per position is
    // then the minimum over (almost disjoint) chain tops, and the cutoff is the
    // lower 1% of their energy mass conditional on a hairpin existing.
    let mut events = Vec::new();
    for stem_len in MIN_STEM..=MAX_STEM {
        let mut states = [[0.0_f64; 4000]; 4];
        for base in 0..4 {
            states[base][0] = background.initial[base];
        }
        let mut current_max = 0_usize;
        for _ in 1..stem_len {
            let mut next = [[0.0_f64; 4000]; 4];
            for previous in 0..4 {
                for energy in 0..=current_max {
                    let mass = states[previous][energy];
                    if mass == 0.0 {
                        continue;
                    }
                    for base in 0..4 {
                        let stack = (NN_DG[previous * 4 + base] * 100.0).round() as i32;
                        let next_energy = (energy as i32 + stack + 300) as usize;
                        next[base][next_energy] += mass
                            * background.transition[previous][base]
                            * background.transition[base ^ 3][previous ^ 3];
                    }
                }
            }
            current_max += 300;
            states = next;
        }

        for loop_len in MIN_LOOP..=MAX_LOOP {
            let bridge = transition_power(background.transition, loop_len + 1);
            let loop_dg = hairpin_loop_initiation_dg(loop_len)?;
            let can_extend = stem_len < MAX_STEM && loop_len >= MIN_LOOP + 2;
            let inner = transition_power(background.transition, loop_len.saturating_sub(1));
            for last_base in 0..4 {
                let mut bridge_probability = bridge[last_base][last_base ^ 3];
                if can_extend {
                    bridge_probability -= (0..4)
                        .map(|first_loop_base| {
                            background.transition[last_base][first_loop_base]
                                * inner[first_loop_base][first_loop_base ^ 3]
                                * background.transition[first_loop_base ^ 3][last_base ^ 3]
                        })
                        .sum::<f64>();
                }
                if bridge_probability <= 0.0 {
                    continue;
                }
                for energy in 0..=current_max {
                    let probability = states[last_base][energy] * bridge_probability;
                    if probability <= 0.0 {
                        continue;
                    }
                    let dg = (energy as i32 - 300 * (stem_len as i32 - 1)) as f64 / 100.0 + loop_dg;
                    events.push((dg, probability));
                }
            }
        }
    }

    let total: f64 = events.iter().map(|event| event.1).sum();
    if !(total > 0.0 && total.is_finite()) {
        return None;
    }
    events.sort_by(|left, right| left.0.total_cmp(&right.0));
    let target = total * NULL_TAIL_PROBABILITY;
    let mut cumulative = 0.0;
    for (dg, probability) in events {
        cumulative += probability;
        if cumulative >= target - CDF_TOLERANCE * total {
            return Some(dg);
        }
    }
    None
}

fn score_promoter_box(
    sixmers: &[u16],
    i: usize,
    box35: u16,
    box10: u16,
    spacers: std::ops::RangeInclusive<usize>,
    label: &'static str,
) -> Option<(usize, usize, &'static str)> {
    if i >= sixmers.len() {
        return None;
    }
    if sixmers[i] == INVALID_SIXMER {
        return None;
    }
    let matches35 = 6 - sixmer_mismatches(sixmers[i], box35);

    let mut best = None;
    for spacer in spacers {
        let pos10 = i + 6 + spacer;
        if pos10 >= sixmers.len() {
            continue;
        }
        if sixmers[pos10] == INVALID_SIXMER {
            continue;
        }
        let end10 = pos10 + 6;
        let matches10 = 6 - sixmer_mismatches(sixmers[pos10], box10);
        let matches = matches35 + matches10;
        if best.map_or(true, |(best_matches, _, _)| matches > best_matches) {
            best = Some((matches, end10, label));
        }
    }
    best
}

fn score_promoters_at(sixmers: &[u16], i: usize) -> [Option<(usize, usize, &'static str)>; 2] {
    let s70 = score_promoter_box(
        sixmers,
        i,
        pack_consensus(*b"TTGACA"),
        pack_consensus(*b"TATAAT"),
        16..=18,
        "promoter_sigma70",
    );
    let s32 = score_promoter_box(
        sixmers,
        i,
        pack_consensus(*b"CTTGAA"),
        pack_consensus(*b"CCCCAT"),
        13..=17,
        "promoter_sigma32",
    );
    [s70, s32]
}

fn score_rbs_before(sixmers: &[u16], start_codon: usize) -> Option<usize> {
    let sd = pack_consensus(*b"AGGAGG");
    let mut best: Option<usize> = None;
    for offset in 4..=15 {
        if start_codon < offset + 6 {
            continue;
        }
        let pos = start_codon - offset - 6;
        if pos >= sixmers.len() {
            continue;
        }
        if sixmers[pos] == INVALID_SIXMER {
            continue;
        }
        let matches = 6 - sixmer_mismatches(sixmers[pos], sd);
        if best.map_or(true, |best_matches| matches > best_matches) {
            best = Some(matches);
        }
    }
    best
}

fn thymine_tail_counts(seq: &[u8]) -> Vec<u8> {
    let mut counts = vec![0_u8; seq.len() + 1];
    if seq.len() < TAIL_WIN {
        return counts;
    }
    let mut count = seq[..TAIL_WIN].iter().filter(|&&base| base == b'T').count() as u8;
    counts[0] = count;
    for start in 1..=seq.len() - TAIL_WIN {
        count -= u8::from(seq[start - 1] == b'T');
        count += u8::from(seq[start + TAIL_WIN - 1] == b'T');
        counts[start] = count;
    }
    counts
}

fn terminator_start_candidates(tail_counts: &[u8]) -> Vec<u8> {
    let sequence_len = tail_counts.len().saturating_sub(1);
    let max_tail_start = sequence_len.saturating_sub(TAIL_WIN);
    let min_tail_offset = 2 * MIN_STEM + MIN_LOOP;
    let max_tail_offset = 2 * MAX_STEM + MAX_LOOP;
    let initial_end = max_tail_offset.min(max_tail_start);
    let mut supported_tails = 0;
    if initial_end >= min_tail_offset {
        supported_tails = (min_tail_offset..=initial_end)
            .filter(|&start| tail_counts[start] >= MIN_TAIL_THYMINE_COUNT)
            .count();
    }

    let mut candidates = vec![0; sequence_len];
    for start in 0..sequence_len {
        candidates[start] = u8::from(supported_tails > 0);

        let leaving = start + min_tail_offset;
        if leaving <= max_tail_start && tail_counts[leaving] >= MIN_TAIL_THYMINE_COUNT {
            supported_tails -= 1;
        }
        let entering = start + max_tail_offset + 1;
        if entering <= max_tail_start && tail_counts[entering] >= MIN_TAIL_THYMINE_COUNT {
            supported_tails += 1;
        }
    }
    candidates
}

#[cfg(test)]
fn count_stem_pairs(codes: &[u8], left_start: usize, right_start: usize, stem: usize) -> usize {
    let mut paired = 0;
    for k in 0..stem {
        let left = codes[left_start + k];
        let right = codes[right_start + stem - 1 - k];
        if left == (right ^ 3) {
            paired += 1;
        }
    }
    paired
}

fn count_packed_stem_pairs(
    left: &BasePlanes,
    right_reverse_complement: &BasePlanes,
    left_start: usize,
    right_reverse_start: usize,
    stem: usize,
) -> usize {
    let mask = (1_u16 << stem) - 1;
    let left_high = left.high[left_start] & mask;
    let left_low = left.low[left_start] & mask;
    let right_high = right_reverse_complement.high[right_reverse_start] & mask;
    let right_low = right_reverse_complement.low[right_reverse_start] & mask;
    let differences = (left_high ^ right_high) | (left_low ^ right_low);
    stem - (differences & mask).count_ones() as usize
}

fn hairpin_loop_initiation_dg(loop_len: usize) -> Option<f64> {
    let entropy = *HAIRPIN_LOOP_ENTROPY_CAL_PER_MOL_K.get(loop_len.checked_sub(MIN_LOOP)?)?;
    Some(-REFERENCE_TEMPERATURE_K * entropy / 1000.0)
}

fn score_hairpin_at(
    seq: &[u8],
    codes: &[u8],
    base_planes: &BasePlanes,
    reverse_planes: &BasePlanes,
    tail_counts: Option<&[u8]>,
    i: usize,
) -> Option<(f64, usize)> {
    let mut best = None;
    for stem in MIN_STEM..=MAX_STEM {
        for loop_len in MIN_LOOP..=MAX_LOOP {
            let end2 = i + 2 * stem + loop_len;
            if end2 > seq.len()
                || tail_counts.is_some() && end2 + TAIL_WIN > seq.len()
                || !seq[i..end2]
                    .iter()
                    .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
            {
                continue;
            }
            if tail_counts.map_or(false, |tails| tails[end2] < MIN_TAIL_THYMINE_COUNT) {
                continue;
            }
            let right_start = i + stem + loop_len;
            let reverse_start = seq.len() - right_start - stem;
            if count_packed_stem_pairs(base_planes, reverse_planes, i, reverse_start, stem) != stem
            {
                continue;
            }
            let Some(loop_dg) = hairpin_loop_initiation_dg(loop_len) else {
                continue;
            };
            let dg = duplex_dg(&codes[i..i + stem]) + loop_dg;
            if best.map_or(true, |(best_dg, _)| dg < best_dg) {
                best = Some((dg, end2));
            }
        }
    }
    best
}

fn score_terminator_at(
    seq: &[u8],
    codes: &[u8],
    base_planes: &BasePlanes,
    reverse_planes: &BasePlanes,
    tail_counts: &[u8],
    i: usize,
) -> Option<(f64, usize)> {
    let (dg, tail_start) = score_hairpin_at(
        seq,
        codes,
        base_planes,
        reverse_planes,
        Some(tail_counts),
        i,
    )?;
    Some((dg, tail_start + TAIL_WIN))
}

#[inline]
fn is_start_codon(c: &[u8]) -> bool {
    matches!(c, b"ATG" | b"GTG" | b"TTG")
}

#[inline]
fn is_stop_codon(c: &[u8]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

fn find_stop_in_frame(seq: &[u8], start: usize, limit: usize) -> Option<usize> {
    let mut pos = start + 3;
    while pos + 3 <= seq.len() && pos < limit {
        if is_stop_codon(&seq[pos..pos + 3]) {
            return Some(pos + 3);
        }
        pos += 3;
    }
    None
}

fn operator_motif_at(seq: &[u8], codes: &[u8], pos: usize) -> Option<(usize, f64)> {
    let mut best: Option<(usize, f64)> = None;
    for stem in (MIN_OPERATOR_STEM..=MAX_OPERATOR_STEM).rev() {
        let motif_len = 2 * stem;
        if pos + motif_len > seq.len() {
            continue;
        }
        if !seq[pos..pos + motif_len]
            .iter()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
        {
            continue;
        }
        let paired = (0..stem).all(|k| seq[pos + k] == comp_base(seq[pos + motif_len - 1 - k]));
        if !paired {
            continue;
        }
        let dg = duplex_dg(&codes[pos..pos + stem]);
        if best.map_or(true, |(best_len, best_dg)| {
            dg < best_dg || (dg == best_dg && motif_len > best_len)
        }) {
            best = Some((motif_len, dg));
        }
    }
    best
}

const MAX_LOW_COMPLEXITY_PERIOD: usize = 3;

// Homopolymer, dinucleotide, and trinucleotide runs repeat themselves at every
// offset, and a unit that is more than 80% one base is a poly-N tract with a
// point difference; neither is a tandem binding site.
fn is_low_complexity_unit(unit: &[u8]) -> bool {
    let dominant_base_count = b"ACGT"
        .iter()
        .map(|&base| unit.iter().filter(|&&observed| observed == base).count())
        .max()
        .unwrap_or(0);
    dominant_base_count * 5 > unit.len() * 4
        || (1..=MAX_LOW_COMPLEXITY_PERIOD.min(unit.len() - 1))
            .any(|period| (period..unit.len()).all(|index| unit[index] == unit[index - period]))
}

const MAX_DIRECT_SPACER: usize = 15;

fn is_unambiguous_base(base: u8) -> bool {
    matches!(base, b'A' | b'C' | b'G' | b'T')
}

// Whether some repeat length in 6..=10 and spacer in 1..=15 makes `total_len`
// an exact direct repeat starting at `pos`.
fn is_direct_repeat_at(seq: &[u8], pos: usize, total_len: usize) -> bool {
    (MIN_OPERATOR_STEM..=MAX_OPERATOR_STEM).any(|repeat_len| {
        let Some(spacer_len) = total_len.checked_sub(2 * repeat_len) else {
            return false;
        };
        let second_start = pos + repeat_len + spacer_len;
        let end = pos + total_len;
        (1..=MAX_DIRECT_SPACER).contains(&spacer_len)
            && end <= seq.len()
            && seq[pos..end].iter().copied().all(is_unambiguous_base)
            && seq[pos..pos + repeat_len] == seq[second_start..end]
    })
}

// Direct repeats are reported once per maximal exact match, not once per
// (length, spacer) sub-window: a candidate starts where the match along its
// copy-to-copy distance cannot extend to the left, and uses the longest unit
// (at most 10 bp) the match supports.
fn direct_repeat_lengths_at(seq: &[u8], pos: usize) -> Vec<usize> {
    let mut total_lengths = Vec::new();
    for distance in (MIN_OPERATOR_STEM + 1)..=(MAX_OPERATOR_STEM + MAX_DIRECT_SPACER) {
        if pos + distance >= seq.len() {
            break;
        }
        if pos > 0 && is_unambiguous_base(seq[pos - 1]) && seq[pos - 1] == seq[pos - 1 + distance] {
            continue;
        }
        let run = (0..MAX_OPERATOR_STEM)
            .take_while(|&offset| {
                pos + distance + offset < seq.len()
                    && is_unambiguous_base(seq[pos + offset])
                    && seq[pos + offset] == seq[pos + distance + offset]
            })
            .count();
        let repeat_len = run.min(distance - 1);
        if repeat_len < MIN_OPERATOR_STEM
            || distance - repeat_len > MAX_DIRECT_SPACER
            || is_low_complexity_unit(&seq[pos..pos + repeat_len])
        {
            continue;
        }
        total_lengths.push(distance + repeat_len);
    }
    total_lengths
}

fn calibrate_noise_floors(seq: &[u8]) -> NoiseFloors {
    let background = markov_background(seq);
    let distinct_bases = background
        .initial
        .iter()
        .filter(|&&frequency| frequency > 0.0)
        .count();
    let reason = if seq.len() < 8 {
        Some(CalibrationUnavailableReason::InputTooShort)
    } else if background.valid_transitions == 0 {
        Some(CalibrationUnavailableReason::InsufficientTransitions)
    } else if distinct_bases < 2
        || background
            .transition
            .iter()
            .all(|row| row.iter().filter(|&&probability| probability > 0.0).count() <= 1)
    {
        Some(CalibrationUnavailableReason::DegenerateTransitionMatrix)
    } else {
        None
    };
    if reason.is_some() {
        return NoiseFloors {
            sigma70_prom_floor: None,
            sigma32_prom_floor: None,
            rbs_floor: None,
            term_floor: None,
            uncalibrated_reason: reason,
        };
    }

    let mut floors = NoiseFloors {
        sigma70_prom_floor: promoter_floor(&background, b"TTGACA", b"TATAAT", 16..=18),
        sigma32_prom_floor: promoter_floor(&background, b"CTTGAA", b"CCCCAT", 13..=17),
        rbs_floor: rbs_floor(&background),
        term_floor: terminator_q1_floor(&background),
        uncalibrated_reason: None,
    };
    if floors.sigma70_prom_floor.is_none()
        || floors.sigma32_prom_floor.is_none()
        || floors.rbs_floor.is_none()
        || floors.term_floor.is_none()
    {
        floors.uncalibrated_reason = Some(CalibrationUnavailableReason::UndefinedTail);
    }
    floors
}

fn promoter_noise_floor<'a>(label: &str, floors: &'a NoiseFloors) -> Option<usize> {
    match label {
        "promoter_sigma70" => floors.sigma70_prom_floor,
        "promoter_sigma32" => floors.sigma32_prom_floor,
        _ => None,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GateExit {
    NoPromoter,
    Terminator,
    PromoterOverlap,
    Initiation,
    NoStop,
    Short,
    Skipped,
    Candidate,
    Conflict,
    Emitted,
}

struct StartEvent {
    base: usize,
    strand: char,
    exit: GateExit,
    length: Option<usize>,
}

impl GateExit {
    fn label(self) -> &'static str {
        match self {
            Self::NoPromoter => "NoPromoter",
            Self::Terminator => "Terminator",
            Self::PromoterOverlap => "PromoterOverlap",
            Self::Initiation => "Initiation",
            Self::NoStop => "NoStop",
            Self::Short => "Short",
            Self::Skipped => "Skipped",
            Self::Candidate => unreachable!("pending candidate after conflict resolution"),
            Self::Conflict => "Conflict",
            Self::Emitted => "Emitted",
        }
    }
}

/// Pass 0: Scan one strand through calibrated motif, initiation, ORF, and terminator gates.
fn scan_strand(
    seq: &[u8],
    codes: &[u8],
    sixmers: &[u16],
    base_planes: &BasePlanes,
    reverse_planes: &BasePlanes,
    strand: char,
    floors: &NoiseFloors,
    non_strict: bool,
    errors: &mut Vec<String>,
    // A circular record is scanned twice end to end. Promoters in the second
    // copy repeat the first and are only read up to the end of the copy.
    ring: Option<usize>,
    mut trace: Option<&mut Vec<StartEvent>>,
) -> Vec<CandidateGene> {
    let n = seq.len();
    let tracing = trace.is_some();
    let mut record = |pos: usize, exit, length| {
        if let Some(events) = trace.as_deref_mut() {
            if pos + 3 <= n && is_start_codon(&seq[pos..pos + 3]) {
                events.push(StartEvent {
                    base: if strand == '+' { pos } else { n - 1 - pos },
                    strand,
                    exit,
                    length,
                });
            }
        }
    };
    let tail_counts = thymine_tail_counts(seq);
    let term_start_candidates = terminator_start_candidates(&tail_counts);
    let mut terminators: Vec<(usize, usize, f64)> = Vec::new();
    let mut i = 0;
    while i < n {
        if term_start_candidates[i] != 0 {
            if let Some((dg, end)) =
                score_terminator_at(seq, codes, base_planes, reverse_planes, &tail_counts, i)
            {
                if floors.term_floor.map_or(true, |floor| dg <= floor) {
                    terminators.push((i, end, dg));
                    i = end;
                    continue;
                }
            }
        }
        i += 1;
    }
    let mut candidates = Vec::new();
    let mut active_prom: Option<(usize, usize, usize, &'static str, bool)> = None;
    let mut term_idx = 0;
    let mut pos = 0;

    while pos < n {
        while term_idx < terminators.len() && terminators[term_idx].1 <= pos {
            term_idx += 1;
        }

        let promoter_candidates = score_promoters_at(sixmers, pos);
        let mut supported_promoters = [None, None];
        let mut supported_count = 0;
        let mut fallback_promoter = None;
        for candidate in promoter_candidates.into_iter().flatten() {
            if fallback_promoter.map_or(true, |best: (usize, usize, &'static str)| {
                candidate.0 > best.0
            }) {
                fallback_promoter = Some(candidate);
            }
            if promoter_noise_floor(candidate.2, floors).map_or(false, |floor| candidate.0 >= floor)
            {
                supported_promoters[supported_count] = Some(candidate);
                supported_count += 1;
            }
        }
        let selected = supported_promoters
            .iter()
            .flatten()
            .copied()
            .max_by_key(|candidate| candidate.0)
            .or(fallback_promoter);
        if let Some((promoter_matches, end10, label)) = selected {
            let replaces_active = active_prom
                .as_ref()
                .map_or(true, |current| promoter_matches > current.2);
            if replaces_active {
                let uncertain_promoter = promoter_noise_floor(label, floors)
                    .map_or(true, |floor| promoter_matches < floor)
                    || supported_count > 1;
                active_prom = Some((pos, end10, promoter_matches, label, uncertain_promoter));
            }
        }

        let Some((prom_pos, prom_end10, prom_matches, prom_label, uncertain_promoter)) =
            active_prom.as_ref()
        else {
            record(pos, GateExit::NoPromoter, None);
            pos += 1;
            continue;
        };

        let next_term = terminators.get(term_idx).copied();
        if let Some((t_start, _, _)) = next_term {
            if pos >= t_start {
                record(pos, GateExit::Terminator, None);
                active_prom = None;
                pos += 1;
                continue;
            }
        }

        if pos + 3 > n || !is_start_codon(&seq[pos..pos + 3]) {
            pos += 1;
            continue;
        }

        if *prom_end10 > pos {
            record(pos, GateExit::PromoterOverlap, None);
            pos += 1;
            continue;
        }
        let rbs_score = score_rbs_before(sixmers, pos);
        let rbs_supported = rbs_score
            .zip(floors.rbs_floor)
            .map_or(false, |(score, floor)| score >= floor);
        let has_rbs = rbs_supported;
        let leaderless_ok = pos >= *prom_end10 + 5 && pos <= *prom_end10 + 9;
        let coupled_ok = candidates.last().map_or(false, |prev: &CandidateGene| {
            prev.strand == strand && prev.end > pos && (1..=4).contains(&(prev.end - pos))
        });
        let init_mode = if has_rbs {
            "RBS"
        } else if leaderless_ok {
            "leaderless_TSS+1"
        } else if coupled_ok {
            "coupled"
        } else {
            record(pos, GateExit::Initiation, None);
            pos += 1;
            continue;
        };

        let scan_limit = next_term.map_or(n, |(t_start, _, _)| t_start);
        let Some(stop_end) = find_stop_in_frame(seq, pos, scan_limit) else {
            record(pos, GateExit::NoStop, None);
            pos += 1;
            continue;
        };

        let orf_len = stop_end - pos;
        let minimum_orf_len = if init_mode == "coupled" {
            MIN_COUPLED_ORF_CODONS * 3
        } else {
            MIN_ORF_LEN
        };
        if orf_len < minimum_orf_len {
            record(pos, GateExit::Short, Some(orf_len));
            pos += 1;
            continue;
        }

        let promoter_overlaps_start = *prom_end10 > pos;
        let uncertain_rbs = init_mode == "RBS" && !rbs_supported;
        if next_term.is_none() && !non_strict {
            if !*uncertain_promoter
                && !uncertain_rbs
                && !promoter_overlaps_start
                && ring.is_none_or(|len| *prom_pos < len)
            {
                errors.push(format!(
                    "Error: Unterminated transcript starting at @span: {}..{} (missing downstream terminator)",
                    prom_pos, strand
                ));
            }
            active_prom = None;
            pos = stop_end;
            continue;
        }

        let term_dg = next_term.map(|(_, _, dg)| dg);
        let uncertain_terminator = next_term.map_or(false, |(_, _, dg)| {
            floors.term_floor.map_or(false, |floor| dg > floor)
        });
        let mut uncertainty_reasons = Vec::with_capacity(4);
        if *uncertain_promoter {
            uncertainty_reasons.push("WARN: UNCERTAIN_PROMOTER");
        }
        if uncertain_rbs {
            uncertainty_reasons.push("WARN: UNCERTAIN_RBS");
        }
        if uncertain_terminator {
            uncertainty_reasons.push("WARN: UNCERTAIN_TERMINATOR");
        }
        if promoter_overlaps_start {
            uncertainty_reasons.push("WARN: PROMOTER_OVERLAPS_START");
        }
        candidates.push(CandidateGene {
            start: pos,
            end: stop_end,
            strand,
            prom_pos: *prom_pos,
            prom_end: *prom_end10,
            terminator_end: next_term.map(|(_, end, _)| end),
            prom_type: prom_label.to_string(),
            init_mode: init_mode.to_string(),
            promoter_matches: *prom_matches,
            rbs_matches: rbs_score,
            terminator_dg: term_dg,
            unterminated: next_term.is_none(),
            uncertain_evidence: !uncertainty_reasons.is_empty(),
            uncertainty_reasons,
            coupled_to: None,
        });
        let next = stop_end.saturating_sub(4);
        if tracing {
            record(pos, GateExit::Candidate, Some(orf_len));
            for skipped in pos + 1..next {
                record(skipped, GateExit::Skipped, None);
            }
        }
        pos = next;
    }

    candidates
}

fn candidate_evidence_cmp(left: &CandidateGene, right: &CandidateGene) -> std::cmp::Ordering {
    let terminator_order = match (left.terminator_dg, right.terminator_dg) {
        (Some(left), Some(right)) => left.total_cmp(&right),
        (Some(_), None) => std::cmp::Ordering::Less,
        (None, Some(_)) => std::cmp::Ordering::Greater,
        (None, None) => std::cmp::Ordering::Equal,
    };
    terminator_order
        .then_with(|| right.promoter_matches.cmp(&left.promoter_matches))
        .then_with(|| right.rbs_matches.cmp(&left.rbs_matches))
}

/// Pass 0.5: Preserve explicit TGATG overlaps and abstain on unresolved frame conflicts.
fn resolve_conflicts(
    mut candidates: Vec<CandidateGene>,
    circular: bool,
    orig_len: usize,
) -> Vec<CandidateGene> {
    candidates.sort_by(|left, right| {
        left.start
            .cmp(&right.start)
            .then_with(|| candidate_evidence_cmp(left, right))
    });

    let mut components: Vec<Vec<CandidateGene>> = Vec::new();
    for candidate in candidates {
        let overlaps_last = components.last().map_or(false, |component| {
            component
                .iter()
                .map(|member| member.end)
                .max()
                .map_or(false, |end| candidate.start < end)
        });
        if overlaps_last {
            components.last_mut().unwrap().push(candidate);
        } else {
            components.push(vec![candidate]);
        }
    }

    let mut winners = Vec::new();
    for mut component in components {
        if component.len() == 1 {
            winners.push(component.pop().unwrap());
            continue;
        }

        let is_coupled_chain = component.windows(2).all(|pair| {
            pair[0].strand == pair[1].strand
                && (1..=4).contains(&pair[0].end.saturating_sub(pair[1].start))
        });
        if !is_coupled_chain {
            if let Some(best) = component.into_iter().min_by(candidate_evidence_cmp) {
                winners.push(best);
            }
            continue;
        }

        let first_index = winners.len();
        for offset in 1..component.len() {
            if component[offset].strand == '+' {
                component[offset].coupled_to = Some(first_index + offset - 1);
            } else {
                component[offset - 1].coupled_to = Some(first_index + offset);
            }
        }
        winners.extend(component);
    }

    if !circular {
        return winners;
    }

    let mut seen: HashSet<(usize, usize, char)> = HashSet::new();
    let mut deduped = Vec::new();
    for g in winners {
        if g.start >= orig_len {
            continue;
        }
        let key = (g.start % orig_len, g.end % orig_len, g.strand);
        if seen.insert(key) {
            deduped.push(g);
        }
    }
    deduped
}

fn push_dedup_switch(slice: &mut Vec<SwitchEntry>, kind: SwitchKind, position: Option<usize>) {
    if let Some(last) = slice.last_mut() {
        let within_repeat_spacing = match (&last.kind, position, last.positions.last()) {
            (
                SwitchKind::OperatorSiteCandidate(motif),
                Some(position),
                Some(&previous_position),
            ) => position.abs_diff(previous_position) == motif.len(),
            _ => true,
        };
        if last.kind == kind && within_repeat_spacing {
            last.count += 1;
            if let Some(position) = position {
                last.positions.push(position);
            }
            return;
        }
    }
    slice.push(SwitchEntry {
        kind,
        count: 1,
        positions: position.into_iter().collect(),
    });
}

/// Pass 1: Intergenic CSR slicer with physical-pairing operator candidates.
fn build_csr_switches(
    fwd_seq: &[u8],
    rev_seq: &[u8],
    fwd_codes: &[u8],
    rev_codes: &[u8],
    genes: &[CandidateGene],
) -> (Vec<usize>, Vec<SwitchEntry>) {
    let n = fwd_seq.len();
    let mut previous_plus = vec![None; genes.len()];
    let mut next_minus = vec![None; genes.len()];
    let mut last_plus = None;
    for (idx, gene) in genes.iter().enumerate() {
        previous_plus[idx] = last_plus;
        if gene.strand == '+' {
            last_plus = Some(idx);
        }
    }
    let mut next_negative = None;
    for idx in (0..genes.len()).rev() {
        next_minus[idx] = next_negative;
        if genes[idx].strand == '-' {
            next_negative = Some(idx);
        }
    }

    let mut row_ptr = Vec::with_capacity(genes.len() + 1);
    let mut col_switches: Vec<SwitchEntry> = Vec::new();
    row_ptr.push(0);

    for (idx, g) in genes.iter().enumerate() {
        let mut local: Vec<SwitchEntry> = Vec::new();

        if let Some(parent_idx) = g.coupled_to {
            push_dedup_switch(&mut local, SwitchKind::Coupled(parent_idx), None);
            col_switches.extend(local);
            row_ptr.push(col_switches.len());
            continue;
        }

        let (strand_seq, strand_codes, s_start) = if g.strand == '+' {
            (fwd_seq, fwd_codes, g.start)
        } else {
            (rev_seq, rev_codes, n - g.end)
        };

        let previous_idx = if g.strand == '+' {
            previous_plus[idx]
        } else {
            next_minus[idx]
        };
        let is_operon_follower = previous_idx.map_or(false, |previous_idx| {
            genes[previous_idx].prom_pos == g.prom_pos
        });
        let prev_end = previous_idx.map_or(0, |previous_idx| {
            let previous_gene_end = if g.strand == '+' {
                genes[previous_idx].end
            } else {
                n - genes[previous_idx].start
            };
            if is_operon_follower {
                previous_gene_end
            } else {
                genes[previous_idx]
                    .terminator_end
                    .unwrap_or(previous_gene_end)
            }
        });

        if !is_operon_follower {
            push_dedup_switch(&mut local, SwitchKind::Promoter(g.prom_type.clone()), None);
        }

        // Exclude the known promoter and the preceding transcription unit's terminator.
        let operator_intervals = if is_operon_follower {
            [(prev_end.min(s_start), s_start), (0, 0)]
        } else {
            [
                (prev_end.min(s_start), g.prom_pos.min(s_start)),
                (g.prom_end.max(prev_end).min(s_start), s_start),
            ]
        };
        for (region_start, region_end) in operator_intervals {
            if region_start >= region_end {
                continue;
            }
            let Some(utr) = strand_seq.get(region_start..region_end) else {
                exit_err(&format!(
                    "internal error: invalid dependency interval (strand={}, gene={}..{}, promoter_end={}, previous_end={}, region_start={}, region_end={}, gene_start={}, sequence_len={}, previous_gene={:?}, operon_follower={})",
                    g.strand,
                    g.start,
                    g.end,
                    g.prom_end,
                    prev_end,
                    region_start,
                    region_end,
                    s_start,
                    strand_seq.len(),
                    previous_idx,
                    is_operon_follower
                ));
            };
            let Some(utr_codes) = strand_codes.get(region_start..region_end) else {
                exit_err("internal error: invalid operator code interval");
            };
            let mut scan = 0;
            while scan + 2 * MIN_OPERATOR_STEM <= utr.len() {
                let Some((len, _dg)) = operator_motif_at(utr, utr_codes, scan) else {
                    scan += 1;
                    continue;
                };
                let motif = String::from_utf8_lossy(&utr[scan..scan + len]).into_owned();
                let oriented_start = region_start + scan;
                let genome_start = if g.strand == '+' {
                    oriented_start
                } else {
                    n - oriented_start - len
                };
                push_dedup_switch(
                    &mut local,
                    SwitchKind::OperatorSiteCandidate(motif),
                    Some(genome_start),
                );
                scan += len;
            }
        }

        let direct_start = prev_end.min(s_start).max(s_start.saturating_sub(120));
        let direct_end = s_start.saturating_add(25).min(n);
        if direct_start < direct_end {
            let direct_window = &strand_seq[direct_start..direct_end];
            let mut seen_direct = HashSet::new();
            for scan in 0..direct_window.len() {
                for total_len in direct_repeat_lengths_at(direct_window, scan) {
                    if !seen_direct.insert((scan, total_len)) {
                        continue;
                    }
                    let motif = String::from_utf8_lossy(&direct_window[scan..scan + total_len])
                        .into_owned();
                    let oriented_start = direct_start + scan;
                    let genome_start = if g.strand == '+' {
                        oriented_start
                    } else {
                        n - oriented_start - total_len
                    };
                    push_dedup_switch(
                        &mut local,
                        SwitchKind::OperatorSiteCandidate(motif),
                        Some(genome_start),
                    );
                }
            }
        }

        if g.init_mode == "leaderless_TSS+1" {
            push_dedup_switch(&mut local, SwitchKind::LeaderlessTss, None);
        } else if g.init_mode != "external_ORF" {
            push_dedup_switch(&mut local, SwitchKind::Rbs, None);
        }

        col_switches.extend(local);
        row_ptr.push(col_switches.len());
    }

    (row_ptr, col_switches)
}

fn format_switch_default(sw: &SwitchEntry) -> String {
    match &sw.kind {
        SwitchKind::Promoter(p) => format!("{}*x{}", p, sw.count),
        SwitchKind::OperatorSiteCandidate(m) => format!("!lock({})*x{}", m, sw.count),
        SwitchKind::Rbs => format!("RBS*x{}", sw.count),
        SwitchKind::LeaderlessTss => format!("leaderless_TSS+1*x{}", sw.count),
        SwitchKind::Coupled(parent) => format!("coupled(gene_{})", parent),
    }
}

fn layer_scopes_and_latches(
    gene_count: usize,
    edges: &[RegulatoryEdge],
) -> (Vec<usize>, HashSet<usize>) {
    let mut dependencies = vec![Vec::new(); gene_count];
    for edge in edges {
        if edge.regulator < gene_count && edge.target < gene_count {
            dependencies[edge.target].push(edge.regulator);
        }
    }

    let mut scopes = vec![0; gene_count];
    let mut latch_nodes = HashSet::new();
    let mut state = vec![0_u8; gene_count];
    let mut dependent_count = vec![0; gene_count];
    for node_dependencies in &dependencies {
        for &dependency in node_dependencies {
            dependent_count[dependency] += 1;
        }
    }

    let mut roots: Vec<usize> = (0..gene_count)
        .filter(|&node| dependent_count[node] == 0)
        .collect();
    roots.extend(0..gene_count);
    for root in roots {
        if state[root] != 0 {
            continue;
        }
        state[root] = 1;
        let mut stack = vec![(root, 0_usize, 0_usize)];
        while let Some(&(node, depth, next_dependency)) = stack.last() {
            if next_dependency == dependencies[node].len() {
                state[node] = 2;
                stack.pop();
                continue;
            }

            let dependency = dependencies[node][next_dependency];
            stack.last_mut().unwrap().2 += 1;
            match state[dependency] {
                0 => {
                    state[dependency] = 1;
                    scopes[dependency] = depth + 1;
                    stack.push((dependency, depth + 1, 0));
                }
                1 => {
                    if let Some(cycle_start) = stack
                        .iter()
                        .position(|(active, _, _)| *active == dependency)
                    {
                        latch_nodes.insert(stack[cycle_start].0);
                    }
                }
                _ => scopes[dependency] = scopes[dependency].min(depth + 1),
            }
        }
    }
    (scopes, latch_nodes)
}

/// Pass 2b: Emit lifted Scope/CSR IR into the requested target language
fn emit_output(
    cfg: &Config,
    orig_len: usize,
    genes: &[CandidateGene],
    row_ptr: &[usize],
    col_switches: &[SwitchEntry],
    scopes: &[usize],
    latch_nodes: &HashSet<usize>,
    regulatory_edges: &[RegulatoryEdge],
    trace: &[StartEvent],
    #[cfg(feature = "derivatives")] passes: Option<&passes::PassIr>,
) {
    match cfg.emit {
        EmitTarget::Ir => println!("IR_MODULE {} {{", cfg.input_path),
        EmitTarget::Python => println!("# Trans-decompiled by dnadec from {}", cfg.input_path),
        EmitTarget::Verilog => println!("// Trans-decompiled by dnadec from {}", cfg.input_path),
        EmitTarget::Default => {}
    }

    #[cfg(feature = "derivatives")]
    if let Some(ir) = passes {
        let prefix = match cfg.emit {
            EmitTarget::Default => "",
            EmitTarget::Ir => "  ",
            EmitTarget::Python => "# ",
            EmitTarget::Verilog => "// ",
        };
        ir.emit(prefix);
    }
    for event in trace {
        let strand = event.strand;
        let base = event.base;
        let exit = event.exit.label();
        match event.length {
            Some(len) => println!("  START_TRACE {strand} {base} {exit} {len}"),
            None => println!("  START_TRACE {strand} {base} {exit} ."),
        }
    }
    for edge in regulatory_edges {
        let annotation = format!(
            "REGULATORY_EDGE gene_{} {} gene_{} [motif={}*x{}; effect={}]",
            edge.regulator,
            match edge.sign {
                '-' => "-|",
                '+' => "+|",
                _ => "?",
            },
            edge.target,
            edge.motif,
            edge.count,
            if edge.sign == '?' {
                "unknown"
            } else if edge.sign == '-' {
                "repression"
            } else {
                "activation"
            }
        );
        match cfg.emit {
            EmitTarget::Default => println!("// {}", annotation),
            EmitTarget::Ir => println!("  {}", annotation),
            EmitTarget::Python => println!("# {}", annotation),
            EmitTarget::Verilog => println!("// {}", annotation),
        }
    }
    if cfg.emit == EmitTarget::Python && !latch_nodes.is_empty() {
        println!("while circuit_active:  # scope_0_loops [LATCH]");
    }

    for i in 0..genes.len() {
        let g = &genes[i];
        let span_start = if cfg.circular {
            g.start % orig_len
        } else {
            g.start
        };
        let span_end = if cfg.circular {
            g.end % orig_len
        } else {
            g.end
        };
        let is_latch = latch_nodes.contains(&i);
        let mut warnings = Vec::new();
        if g.unterminated {
            warnings.push("WARN: UNTERMINATED_READTHROUGH");
        }
        if g.uncertain_evidence {
            warnings.push("WARN: UNCERTAIN_SEQUENCE_EVIDENCE");
            warnings.extend(g.uncertainty_reasons.iter().copied());
        }
        let warn = if warnings.is_empty() {
            String::new()
        } else {
            format!(" [{}]", warnings.join("] ["))
        };
        let switches = &col_switches[row_ptr[i]..row_ptr[i + 1]];
        if cfg.uncertainty != UncertaintyMode::Omit {
            for switch in switches {
                let SwitchKind::OperatorSiteCandidate(motif) = &switch.kind else {
                    continue;
                };
                for &position in &switch.positions {
                    let start = if cfg.circular {
                        position % orig_len
                    } else {
                        position
                    };
                    let end = if cfg.circular {
                        (position + motif.len()) % orig_len
                    } else {
                        position + motif.len()
                    };
                    let annotation = format!(
                        "CANDIDATE_OPERATOR_SITE gene_{} motif={} span={}..{} strand={}",
                        i, motif, start, end, g.strand
                    );
                    match cfg.emit {
                        EmitTarget::Default | EmitTarget::Verilog => {
                            println!("// {}", annotation)
                        }
                        EmitTarget::Ir => println!("  {}", annotation),
                        EmitTarget::Python => println!("# {}", annotation),
                    }
                }
            }
        }
        let candidate_sites: Vec<String> = if cfg.uncertainty == UncertaintyMode::Omit {
            Vec::new()
        } else {
            switches
                .iter()
                .filter_map(|sw| match &sw.kind {
                    SwitchKind::OperatorSiteCandidate(m)
                        if !regulatory_edges.iter().any(|edge| {
                            edge.sign != '?' && edge.target == i && edge.motif == *m
                        }) =>
                    {
                        Some(format!("{}*x{}", m, sw.count))
                    }
                    _ => None,
                })
                .collect()
        };
        let unlinked_locks: Vec<String> = candidate_sites
            .iter()
            .enumerate()
            .map(|(index, site)| format!("!lock_{}({})", index, site))
            .collect();
        let linked_sites: Vec<&RegulatoryEdge> = regulatory_edges
            .iter()
            .filter(|edge| edge.target == i && edge.sign != '?')
            .collect();
        let candidate_sites_note = if candidate_sites.is_empty() {
            String::new()
        } else {
            format!(
                " [CANDIDATE_OPERATOR_SITES: {}]",
                candidate_sites.join(", ")
            )
        };
        let candidate_cis_edges: Vec<String> = candidate_sites
            .iter()
            .map(|site| {
                format!(
                    "operator_site({}) -> gene_{} [regulator=unknown, effect=unknown]",
                    site, i
                )
            })
            .collect();
        let candidate_cis_edges_note = if candidate_cis_edges.is_empty() {
            String::new()
        } else {
            format!(" [CANDIDATE_CIS_EDGES: {}]", candidate_cis_edges.join(", "))
        };
        let unlinked_locks_note = if unlinked_locks.is_empty() {
            String::new()
        } else {
            format!(" [UNLINKED_OPERATOR_LOCKS: {}]", unlinked_locks.join(", "))
        };
        let dependencies: Vec<&SwitchEntry> = switches
            .iter()
            .filter(|sw| match &sw.kind {
                SwitchKind::OperatorSiteCandidate(m) => {
                    linked_sites.iter().any(|edge| edge.motif == *m)
                }
                _ => true,
            })
            .collect();

        match cfg.emit {
            EmitTarget::Default => {
                let scope_tag = if is_latch {
                    format!("scope_{}_loops [LATCH]", scopes[i])
                } else {
                    format!("scope_{}", scopes[i])
                };
                let conds: Vec<String> = dependencies
                    .iter()
                    .filter_map(|sw| match &sw.kind {
                        SwitchKind::OperatorSiteCandidate(m) => linked_sites
                            .iter()
                            .find(|edge| edge.motif == *m)
                            .map(|edge| {
                                let gate = if edge.sign == '-' { "!lock" } else { "lock" };
                                format!("{}({})*x{}", gate, m, sw.count)
                            }),
                        _ => Some(format_switch_default(sw)),
                    })
                    .collect();
                println!(
                    "{}: if ({}) {{ emit(gene_{}); }} // @span: {}..{} ({}){}{}{}{}",
                    scope_tag,
                    conds.join(", "),
                    i,
                    span_start,
                    span_end,
                    g.strand,
                    warn,
                    candidate_sites_note,
                    candidate_cis_edges_note,
                    unlinked_locks_note
                );
            }
            EmitTarget::Ir => {
                let scope_tag = if is_latch {
                    format!("CALLBACK_SCOPE_{}_LOOPS [LATCH]", scopes[i])
                } else {
                    format!("CALLBACK_SCOPE_{}", scopes[i])
                };
                let deps: Vec<String> = dependencies
                    .iter()
                    .filter_map(|sw| match &sw.kind {
                        SwitchKind::Promoter(p) => Some(format!("{}(x{})", p, sw.count)),
                        SwitchKind::OperatorSiteCandidate(m) => linked_sites
                            .iter()
                            .find(|edge| edge.motif == *m)
                            .map(|edge| {
                                let gate = if edge.sign == '-' { "NOT" } else { "" };
                                format!("{} lock({})(x{})", gate, m, sw.count)
                                    .trim_start()
                                    .to_string()
                            }),
                        SwitchKind::Rbs => Some(format!("RBS(x{})", sw.count)),
                        SwitchKind::LeaderlessTss => {
                            Some(format!("leaderless_TSS+1(x{})", sw.count))
                        }
                        SwitchKind::Coupled(p) => Some(format!("COUPLED(gene_{})", p)),
                    })
                    .collect();
                println!("  {}:", scope_tag);
                println!(
                    "    CALLBACK gene_{} @span({}..{}, '{}'){}",
                    i, span_start, span_end, g.strand, warn
                );
                // Gate positions are strand-local, even after ORFs are lifted to the reference.
                let reference_base = |pos: usize| {
                    let p = pos % orig_len;
                    if g.strand == '+' { p } else { orig_len - 1 - p }
                };
                let optional = |n: Option<usize>| n.map_or_else(|| ".".into(), |v| v.to_string());
                let promoter = (g.prom_type != "external_unknown").then_some(g.prom_pos);
                println!(
                    "      GATE_EVIDENCE gene_{i} promoter_base={} initiation={} terminator_last={} promoter_matches={} rbs_matches={} terminator_dg={}",
                    optional(promoter.map(reference_base)),
                    g.init_mode,
                    optional(g.terminator_end.map(|end| reference_base(end - 1))),
                    optional(promoter.map(|_| g.promoter_matches)),
                    optional(g.rbs_matches),
                    g.terminator_dg.map_or_else(|| ".".into(), |v| v.to_string()),
                );
                if !candidate_sites.is_empty() {
                    println!(
                        "    CANDIDATE_OPERATOR_SITES [ {} ]",
                        candidate_sites.join(", ")
                    );
                    println!(
                        "    CANDIDATE_CIS_EDGES [ {} ]",
                        candidate_cis_edges.join(", ")
                    );
                    println!(
                        "    UNLINKED_OPERATOR_LOCKS [ {} ]",
                        unlinked_locks.join(", ")
                    );
                }
                println!("      DEPENDS_ALL [ {} ]", deps.join(", "));
                println!("      EMIT gene_{}", i);
            }
            EmitTarget::Python => {
                let conds: Vec<String> = dependencies
                    .iter()
                    .filter_map(|sw| match &sw.kind {
                        SwitchKind::Promoter(p) => Some(p.clone()),
                        SwitchKind::OperatorSiteCandidate(m) => linked_sites
                            .iter()
                            .find(|edge| edge.motif == *m)
                            .map(|edge| {
                                let gate = if edge.sign == '-' { "not " } else { "" };
                                format!("{}lock_{} >= {}", gate, m, sw.count)
                            }),
                        SwitchKind::Rbs => Some("rbs".to_string()),
                        SwitchKind::LeaderlessTss => Some("leaderless_tss_1".to_string()),
                        SwitchKind::Coupled(p) => Some(format!("coupled_gene_{}", p)),
                    })
                    .collect();
                let python_indent = if latch_nodes.is_empty() { "" } else { "    " };
                println!(
                    "{}if {}:  # @span: {}..{} ({}){}",
                    python_indent,
                    conds.join(" and "),
                    span_start,
                    span_end,
                    g.strand,
                    warn
                );
                if !candidate_sites.is_empty() {
                    println!(
                        "{}# CANDIDATE_OPERATOR_SITES: {}",
                        python_indent,
                        candidate_sites.join(", ")
                    );
                    println!(
                        "{}# CANDIDATE_CIS_EDGES: {}",
                        python_indent,
                        candidate_cis_edges.join(", ")
                    );
                    println!(
                        "{}# UNLINKED_OPERATOR_LOCKS: {}",
                        python_indent,
                        unlinked_locks.join(", ")
                    );
                }
                println!("{}    gene_{} = emit(\"gene_{}\")", python_indent, i, i);
            }
            EmitTarget::Verilog => {
                let gates: Vec<String> = dependencies
                    .iter()
                    .filter_map(|sw| match &sw.kind {
                        SwitchKind::Promoter(p) => Some(p.clone()),
                        SwitchKind::OperatorSiteCandidate(m) => linked_sites
                            .iter()
                            .find(|edge| edge.motif == *m)
                            .map(|edge| {
                                let gate = if edge.sign == '-' { "~" } else { "" };
                                format!("{}(lock_{}_x{})", gate, m, sw.count)
                            }),
                        SwitchKind::Rbs => Some("rbs".to_string()),
                        SwitchKind::LeaderlessTss => Some("leaderless_tss_1".to_string()),
                        SwitchKind::Coupled(p) => Some(format!("coupled_gene_{}", p)),
                    })
                    .collect();
                let latch_note = if is_latch { " // latch feedback" } else { "" };
                println!(
                    "assign gene_{} = {}; // @span: {}..{} ({}){}{}",
                    i,
                    gates.join(" & "),
                    span_start,
                    span_end,
                    g.strand,
                    latch_note,
                    warn
                );
                if !candidate_sites.is_empty() {
                    println!(
                        "// CANDIDATE_OPERATOR_SITES gene_{}: {}",
                        i,
                        candidate_sites.join(", ")
                    );
                    println!("// CANDIDATE_CIS_EDGES: {}", candidate_cis_edges.join(", "));
                    println!("// UNLINKED_OPERATOR_LOCKS: {}", unlinked_locks.join(", "));
                }
            }
        }
    }

    if cfg.emit == EmitTarget::Ir {
        println!("}}");
    }
}

fn report_calibration(floors: &NoiseFloors) {
    eprintln!(
        "Null calibration: analytical first-order Markov model; match-count q{}, ΔG q{} lower tail",
        NULL_QUANTILE_PERCENT,
        100 - NULL_QUANTILE_PERCENT
    );
    let reason = match floors.uncalibrated_reason {
        Some(CalibrationUnavailableReason::InputTooShort) => "input shorter than 8 bp",
        Some(CalibrationUnavailableReason::InsufficientTransitions) => {
            "insufficient valid dinucleotide observations"
        }
        Some(CalibrationUnavailableReason::DegenerateTransitionMatrix) => {
            "degenerate transition matrix"
        }
        Some(CalibrationUnavailableReason::UndefinedTail) => "undefined analytical null tail",
        None => "calibration unavailable",
    };
    for (name, threshold) in [
        (
            "sigma70 promoter",
            floors.sigma70_prom_floor.map(|v| v.to_string()),
        ),
        (
            "sigma32 promoter",
            floors.sigma32_prom_floor.map(|v| v.to_string()),
        ),
        ("RBS", floors.rbs_floor.map(|v| v.to_string())),
        (
            "terminator ΔG",
            floors.term_floor.map(|v| format!("{v:.3} kcal/mol")),
        ),
    ] {
        if let Some(threshold) = threshold {
            eprintln!("Calibrated {name}: {threshold}");
        } else {
            eprintln!("Uncalibrated {name}: {reason}");
        }
    }
}

struct PipelineData {
    orig_len: usize,
    trace: Vec<StartEvent>,
    sequence: Vec<u8>,
    genes: Vec<CandidateGene>,
    row_ptr: Vec<usize>,
    switches: Vec<SwitchEntry>,
    scopes: Vec<usize>,
    latch_nodes: HashSet<usize>,
    regulatory_edges: Vec<RegulatoryEdge>,
    floors: NoiseFloors,
}

fn validate_orf_spans(spans: &[OrfSpan], sequence_len: usize) -> Result<(), DecompileError> {
    let mut ordered: Vec<_> = spans.iter().collect();
    for span in spans {
        if span.start >= span.end {
            return Err(DecompileError(format!(
                "invalid ORF interval {}..{}: start must be less than end",
                span.start, span.end
            )));
        }
        if span.end > sequence_len {
            return Err(DecompileError(format!(
                "ORF interval {}..{} exceeds sequence length {}",
                span.start, span.end, sequence_len
            )));
        }
        if !matches!(span.strand, '+' | '-') {
            return Err(DecompileError(format!(
                "invalid ORF strand '{}': expected '+' or '-'",
                span.strand
            )));
        }
        if span.end - span.start < MIN_ORF_LEN {
            return Err(DecompileError(format!(
                "ORF interval {}..{} is shorter than {} bp",
                span.start, span.end, MIN_ORF_LEN
            )));
        }
    }
    ordered.sort_by_key(|span| (span.start, span.end));
    for pair in ordered.windows(2) {
        if pair[0] == pair[1] {
            return Err(DecompileError(format!(
                "duplicate ORF interval {}..{} on strand {}",
                pair[0].start, pair[0].end, pair[0].strand
            )));
        }
        if pair[1].start < pair[0].end {
            return Err(DecompileError(format!(
                "overlapping ORF intervals {}..{} and {}..{}",
                pair[0].start, pair[0].end, pair[1].start, pair[1].end
            )));
        }
    }
    Ok(())
}

fn scan_external_orfs(
    seq: &[u8],
    codes: &[u8],
    sixmers: &[u16],
    base_planes: &BasePlanes,
    reverse_planes: &BasePlanes,
    strand: char,
    spans: &[OrfSpan],
    floors: &NoiseFloors,
    non_strict: bool,
    errors: &mut Vec<String>,
) -> Vec<CandidateGene> {
    let mut genes = Vec::new();
    let tails = thymine_tail_counts(seq);
    for span in spans.iter().filter(|span| span.strand == strand) {
        let start = if strand == '+' {
            span.start
        } else {
            seq.len() - span.end
        };
        let end = start + (span.end - span.start);
        let promoter_begin = start.saturating_sub(120);
        let mut selected: Option<(usize, usize, usize, &'static str)> = None;
        for pos in promoter_begin..start {
            for (matches, promoter_end, label) in
                score_promoters_at(sixmers, pos).into_iter().flatten()
            {
                if promoter_end > start {
                    continue;
                }
                if selected.map_or(true, |current| matches > current.2) {
                    selected = Some((pos, promoter_end, matches, label));
                }
            }
        }
        let (prom_pos, prom_end, promoter_matches, prom_label, uncertain_promoter) =
            if let Some((pos, promoter_end, matches, label)) = selected {
                let calibrated_floor = promoter_noise_floor(label, floors);
                (
                    pos,
                    promoter_end,
                    matches,
                    label,
                    calibrated_floor.map_or(true, |floor| matches < floor),
                )
            } else {
                (start, start, 0, "external_unknown", true)
            };
        let rbs_score = score_rbs_before(sixmers, start);
        let rbs_supported = rbs_score
            .zip(floors.rbs_floor)
            .map_or(false, |(score, floor)| score >= floor);
        let leaderless = start >= prom_end.saturating_add(5) && start <= prom_end.saturating_add(9);
        let init_mode = if rbs_supported {
            "RBS"
        } else if leaderless {
            "leaderless_TSS+1"
        } else {
            "external_ORF"
        };

        let mut terminator = None;
        let search_end = (end + 2 * MAX_STEM + MAX_LOOP + TAIL_WIN).min(seq.len());
        for pos in end..search_end {
            if let Some((dg, term_end)) =
                score_terminator_at(seq, codes, base_planes, reverse_planes, &tails, pos)
            {
                if floors.term_floor.map_or(true, |floor| dg <= floor) {
                    terminator = Some((dg, term_end));
                    break;
                }
            }
        }
        let unterminated = terminator.is_none();
        if unterminated && !non_strict && !uncertain_promoter {
            errors.push(format!(
                "Error: Unterminated externally anchored transcript at {}..{} ({})",
                span.start, span.end, strand
            ));
        }
        let mut uncertainty_reasons = Vec::new();
        if uncertain_promoter {
            uncertainty_reasons.push("WARN: UNCERTAIN_PROMOTER");
        }
        if init_mode == "RBS" && !rbs_supported {
            uncertainty_reasons.push("WARN: UNCERTAIN_RBS");
        }
        genes.push(CandidateGene {
            start,
            end,
            strand,
            prom_pos,
            prom_end,
            terminator_end: terminator.map(|(_, term_end)| term_end),
            prom_type: prom_label.to_string(),
            init_mode: init_mode.to_string(),
            promoter_matches,
            rbs_matches: rbs_score,
            terminator_dg: terminator.map(|(dg, _)| dg),
            unterminated,
            uncertain_evidence: !uncertainty_reasons.is_empty(),
            uncertainty_reasons,
            coupled_to: None,
        });
    }
    genes
}

fn analyze_sequence(
    raw_seq: &[u8],
    cfg: &Config,
    orfs: Option<&[OrfSpan]>,
) -> Result<PipelineData, DecompileError> {
    if let Some(spans) = orfs {
        if cfg.circular {
            return Err(DecompileError(
                "external ORF coordinates are not supported with --circular".to_string(),
            ));
        }
        validate_orf_spans(spans, raw_seq.len())?;
    }
    let orig_len = raw_seq.len();
    let work_seq = if cfg.circular {
        let mut doubled = Vec::with_capacity(orig_len * 2);
        doubled.extend_from_slice(raw_seq);
        doubled.extend_from_slice(raw_seq);
        doubled
    } else {
        raw_seq.to_vec()
    };
    let rev_seq = reverse_complement(&work_seq);
    let work_codes = encode_bases(&work_seq);
    let rev_codes = reverse_complement_codes(&work_codes);
    let work_sixmers = pack_sixmers(&work_codes);
    let rev_sixmers = pack_sixmers(&rev_codes);
    let work_planes = pack_base_planes(&work_codes);
    let rev_planes = pack_base_planes(&rev_codes);
    let floors = calibrate_noise_floors(&work_seq);
    let mut errors = Vec::new();
    let mut trace = Vec::new();
    let mut candidates = if let Some(spans) = orfs {
        scan_external_orfs(
            &work_seq,
            &work_codes,
            &work_sixmers,
            &work_planes,
            &rev_planes,
            '+',
            spans,
            &floors,
            cfg.non_strict,
            &mut errors,
        )
    } else {
        scan_strand(
            &work_seq,
            &work_codes,
            &work_sixmers,
            &work_planes,
            &rev_planes,
            '+',
            &floors,
            cfg.non_strict,
            &mut errors,
            cfg.circular.then_some(orig_len),
            cfg.trace_gates.then_some(&mut trace),
        )
    };
    let mut reverse_candidates = if let Some(spans) = orfs {
        scan_external_orfs(
            &rev_seq,
            &rev_codes,
            &rev_sixmers,
            &rev_planes,
            &work_planes,
            '-',
            spans,
            &floors,
            cfg.non_strict,
            &mut errors,
        )
    } else {
        scan_strand(
            &rev_seq,
            &rev_codes,
            &rev_sixmers,
            &rev_planes,
            &work_planes,
            '-',
            &floors,
            cfg.non_strict,
            &mut errors,
            cfg.circular.then_some(orig_len),
            cfg.trace_gates.then_some(&mut trace),
        )
    };
    for gene in &mut reverse_candidates {
        let forward_start = work_seq.len() - gene.end;
        let forward_end = work_seq.len() - gene.start;
        gene.start = forward_start;
        gene.end = forward_end;
    }
    candidates.extend(reverse_candidates);
    if !errors.is_empty() && !cfg.non_strict {
        return Err(DecompileError(errors.join("\n")));
    }
    if !cfg.non_strict {
        candidates.retain(|gene| !gene.uncertain_evidence);
    }
    let genes = resolve_conflicts(candidates, cfg.circular, orig_len);
    if cfg.trace_gates {
        // Candidates cannot be classified until overlapping calls on both strands settle.
        let emitted: HashSet<_> = genes
            .iter()
            .map(|g| (g.strand, if g.strand == '+' { g.start } else { g.end - 1 }))
            .collect();
        for event in &mut trace {
            if event.exit == GateExit::Candidate {
                event.exit = if emitted.contains(&(event.strand, event.base)) {
                    GateExit::Emitted
                } else {
                    GateExit::Conflict
                };
            }
        }
    }
    let (row_ptr, switches) =
        build_csr_switches(&work_seq, &rev_seq, &work_codes, &rev_codes, &genes);
    let regulatory_edges = resolve_shared_motif_edges(&genes, &row_ptr, &switches);
    let (scopes, latch_nodes) = layer_scopes_and_latches(genes.len(), &regulatory_edges);
    Ok(PipelineData {
        orig_len,
        trace,
        sequence: work_seq,
        genes,
        row_ptr,
        switches,
        scopes,
        latch_nodes,
        regulatory_edges,
        floors,
    })
}

fn parse_fasta_text(fasta: &str) -> Result<(String, Vec<u8>), DecompileError> {
    let mut name = "in_memory.fasta".to_string();
    let mut sequence = Vec::new();
    let mut saw_header = false;
    for (line_index, line) in fasta.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if saw_header {
                return Err(DecompileError(
                    "multiple FASTA records are not supported; process one sequence per input"
                        .to_string(),
                ));
            }
            name = header.split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                name = "in_memory.fasta".to_string();
            }
            saw_header = true;
            continue;
        }
        for base in trimmed.bytes().filter(|base| !base.is_ascii_whitespace()) {
            let upper = base.to_ascii_uppercase();
            if matches!(upper, b'A' | b'C' | b'G' | b'T') {
                sequence.push(upper);
            } else if matches!(
                upper,
                b'N' | b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V'
            ) {
                sequence.push(b'N');
            } else {
                return Err(DecompileError(format!(
                    "unsupported FASTA base '{}' on line {}; expected A, C, G, or T",
                    base as char,
                    line_index + 1
                )));
            }
        }
    }
    if sequence.is_empty() {
        return Err(DecompileError(
            "no valid A/C/G/T nucleotides found in FASTA input".to_string(),
        ));
    }
    Ok((name, sequence))
}

/// Decompile FASTA data in memory using the deterministic sequence pipeline.
///
/// `orfs` uses zero-based, half-open coordinates and `'+'`/`'-'` strand markers.
/// `None` invokes automatic ORF discovery; `Some(&[])` deliberately supplies no
/// ORFs. IUPAC ambiguous sequence symbols are retained as non-canonical
/// boundaries: transitions touching them and motif windows containing them
/// are excluded. Other unsupported symbols are rejected.
///
/// ```
/// use dnadec::decompile_fasta;
///
/// let module = decompile_fasta(">tiny\nACGTACGT\n", Some(&[])).unwrap();
/// assert!(module.callbacks.is_empty());
/// ```
pub fn decompile_fasta(fasta: &str, orfs: Option<&[OrfSpan]>) -> Result<IrModule, DecompileError> {
    let (name, sequence) = parse_fasta_text(fasta)?;
    let cfg = Config {
        #[cfg(feature = "derivatives")]
        passes: passes::Options::default(),
        input_path: name.clone(),
        gff_path: None,
        circular: false,
        non_strict: true,
        trace_gates: false,
        emit: EmitTarget::Default,
        uncertainty: UncertaintyMode::Report,
    };
    let output = analyze_sequence(&sequence, &cfg, orfs)?;
    let reverse_sequence = reverse_complement(&output.sequence);
    let callbacks = output
        .genes
        .iter()
        .enumerate()
        .map(|(index, gene)| {
            let local_switches = &output.switches[output.row_ptr[index]..output.row_ptr[index + 1]];
            let mut candidate_operator_sites = Vec::new();
            for switch in local_switches {
                let SwitchKind::OperatorSiteCandidate(motif) = &switch.kind else {
                    continue;
                };
                for &position in &switch.positions {
                    let end = position + motif.len();
                    let (oriented_sequence, oriented_start) = if gene.strand == '+' {
                        (&output.sequence, position)
                    } else {
                        (&reverse_sequence, output.sequence.len() - end)
                    };
                    let direct =
                        is_direct_repeat_at(oriented_sequence, oriented_start, motif.len());
                    candidate_operator_sites.push(CandidateOperatorSite {
                        callback_index: index,
                        motif: motif.clone(),
                        count: switch.count,
                        span: position..end,
                        strand: gene.strand,
                        structure: if direct {
                            OperatorStructure::DirectRepeat
                        } else {
                            OperatorStructure::InvertedRepeat
                        },
                        regulator: None,
                        effect: None,
                    });
                }
            }
            let mut unlinked_operator_locks = Vec::new();
            for switch in local_switches {
                if let SwitchKind::OperatorSiteCandidate(motif) = &switch.kind {
                    let lock_index = unlinked_operator_locks.len();
                    unlinked_operator_locks
                        .push(format!("!lock_{}({}*x{})", lock_index, motif, switch.count));
                }
            }
            CallbackScope {
                index,
                orf: OrfSpan {
                    start: gene.start,
                    end: gene.end,
                    strand: gene.strand,
                },
                promoter: gene.prom_type.clone(),
                initiation: gene.init_mode.clone(),
                latch: output.latch_nodes.contains(&index),
                candidate_operator_sites,
                unlinked_operator_locks,
            }
        })
        .collect();
    Ok(IrModule {
        name,
        callbacks,
        regulatory_edges: output.regulatory_edges,
        calibration: CalibrationFloors {
            sigma70_promoter: output.floors.sigma70_prom_floor,
            sigma32_promoter: output.floors.sigma32_prom_floor,
            rbs: output.floors.rbs_floor,
            terminator_dg: output.floors.term_floor,
            uncalibrated_reason: output.floors.uncalibrated_reason,
        },
    })
}

pub fn run_cli() {
    let cfg = parse_args();
    let (fasta_id, raw_seq) = read_fasta_record(&cfg.input_path).unwrap_or_else(|error| {
        exit_err(&format!("invalid FASTA '{}': {}", cfg.input_path, error))
    });
    #[cfg(feature = "derivatives")]
    let passes = cfg
        .passes
        .run(&fasta_id, &raw_seq, cfg.circular)
        .unwrap_or_else(|error| exit_err(&error.0));
    let external_orfs = cfg.gff_path.as_ref().map(|path| {
        let content = fs::read_to_string(path).unwrap_or_else(|error| {
            exit_err(&format!("failed to read GFF3 '{}': {}", path, error))
        });
        parse_gff3(&content, &fasta_id, raw_seq.len())
            .unwrap_or_else(|error| exit_err(&format!("invalid GFF3 '{}': {}", path, error)))
    });
    let output = match analyze_sequence(&raw_seq, &cfg, external_orfs.as_deref()) {
        Ok(output) => output,
        Err(error) => {
            for line in error.to_string().lines() {
                eprintln!("{line}");
            }
            process::exit(1);
        }
    };
    report_calibration(&output.floors);
    if cfg.uncertainty == UncertaintyMode::Error {
        for i in 0..output.genes.len() {
            if let Some(site) = output.switches[output.row_ptr[i]..output.row_ptr[i + 1]]
                .iter()
                .find_map(|sw| match &sw.kind {
                    SwitchKind::OperatorSiteCandidate(m) => Some(m),
                    _ => None,
                })
            {
                exit_err(&format!(
                    "unresolved operator-site candidate '{}' associated with gene_{}; choose --uncertainty report or omit",
                    site, i
                ));
            }
        }
    }
    emit_output(
        &cfg,
        output.orig_len,
        &output.genes,
        &output.row_ptr,
        &output.switches,
        &output.scopes,
        &output.latch_nodes,
        &output.regulatory_edges,
        &output.trace,
        #[cfg(feature = "derivatives")]
        passes.as_ref(),
    );
}

#[cfg(test)]
mod tests {
    use super::{
        calibrate_noise_floors, comp_base, count_packed_stem_pairs, count_stem_pairs,
        direct_repeat_lengths_at, encode_bases, hairpin_loop_initiation_dg, is_direct_repeat_at,
        is_low_complexity_unit, is_start_codon, layer_scopes_and_latches, markov_background,
        operator_motif_at, pack_base_planes, pack_consensus, pack_sixmers, parse_fasta_text,
        parse_gff3, promoter_score_cdf, push_dedup_switch, rbs_survival_mass,
        reverse_complement_codes, score_hairpin_at, score_promoters_at, score_rbs_before,
        score_terminator_at, single_box_score_distribution, sixmer_mismatches, terminator_q1_floor,
        terminator_start_candidates, thymine_tail_counts, transition_power, validate_orf_spans,
        CalibrationUnavailableReason, MarkovBackground, OrfSpan, RegulatoryEdge, SwitchEntry,
        SwitchKind, INVALID_SIXMER,
    };

    fn skewed_background() -> MarkovBackground {
        let transition = [
            [0.34, 0.18, 0.26, 0.22],
            [0.30, 0.26, 0.16, 0.28],
            [0.24, 0.29, 0.27, 0.20],
            [0.20, 0.20, 0.25, 0.35],
        ];
        MarkovBackground {
            initial: transition_power(transition, 64)[0],
            transition,
            valid_transitions: 1_000_000,
        }
    }

    // Test-only fixed-sequence sampler: the pipeline itself uses no RNG.
    fn sample_markov_chain(background: &MarkovBackground, length: usize) -> Vec<u8> {
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next_unit = || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut mixed = state;
            mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            mixed ^= mixed >> 31;
            (mixed >> 11) as f64 / (1_u64 << 53) as f64
        };
        let pick = |row: &[f64; 4], unit: f64| {
            let mut cumulative = 0.0;
            for (base, probability) in row.iter().enumerate() {
                cumulative += probability;
                if unit < cumulative {
                    return base;
                }
            }
            3
        };
        let mut previous = pick(&background.initial, next_unit());
        let mut sequence = Vec::with_capacity(length);
        for _ in 0..length {
            sequence.push(b"ACGT"[previous]);
            previous = pick(&background.transition[previous], next_unit());
        }
        sequence
    }

    #[test]
    fn analytical_cdfs_match_a_sampled_markov_chain() {
        let background = skewed_background();
        let sequence = sample_markov_chain(&background, 2_000_000);
        let codes = encode_bases(&sequence);
        let sixmers = pack_sixmers(&codes);

        for (index, first, second, spacers) in [
            (0, b"TTGACA", b"TATAAT", 16..=18),
            (1, b"CTTGAA", b"CCCCAT", 13..=17),
        ] {
            let mut histogram = [0_usize; 13];
            for position in 0..sixmers.len() {
                if let Some((matches, _, _)) = score_promoters_at(&sixmers, position)[index] {
                    histogram[matches] += 1;
                }
            }
            let total = histogram.iter().sum::<usize>() as f64;
            let mut cumulative = 0;
            for score in 0..=12 {
                cumulative += histogram[score];
                let analytic = promoter_score_cdf(&background, first, second, &spacers, score);
                assert!(
                    (cumulative as f64 / total - analytic).abs() < 0.004,
                    "promoter {index} score {score}: sampled {}, analytic {analytic}",
                    cumulative as f64 / total
                );
            }
        }

        let mut histogram = [0_usize; 7];
        for position in 21..sequence.len() - 3 {
            if is_start_codon(&sequence[position..position + 3]) {
                histogram[score_rbs_before(&sixmers, position).unwrap()] += 1;
            }
        }
        let total = histogram.iter().sum::<usize>() as f64;
        let all = rbs_survival_mass(&background, 6);
        let mut cumulative = 0;
        for score in 0..=6 {
            cumulative += histogram[score];
            let analytic = rbs_survival_mass(&background, score) / all;
            assert!(
                (cumulative as f64 / total - analytic).abs() < 0.006,
                "rbs score {score}: sampled {}, analytic {analytic}",
                cumulative as f64 / total
            );
        }
    }

    #[test]
    fn analytical_terminator_floor_tracks_the_sampled_hairpin_quantile() {
        let background = skewed_background();
        let sequence = sample_markov_chain(&background, 3_000_000);
        let codes = encode_bases(&sequence);
        let base_planes = pack_base_planes(&codes);
        let reverse_planes = pack_base_planes(&reverse_complement_codes(&codes));
        let mut energies: Vec<f64> = (0..sequence.len())
            .filter_map(|position| {
                score_hairpin_at(
                    &sequence,
                    &codes,
                    &base_planes,
                    &reverse_planes,
                    None,
                    position,
                )
                .map(|(dg, _)| dg)
            })
            .collect();
        energies.sort_by(f64::total_cmp);
        let sampled = energies[(energies.len() / 100).saturating_sub(1)];
        let analytic = terminator_q1_floor(&background).unwrap();
        assert!(
            (sampled - analytic).abs() < 1.5,
            "sampled q1 {sampled}, analytic q1 {analytic}, {} hairpin positions",
            energies.len()
        );
    }

    #[test]
    fn sigma32_consensus_matches_its_declared_spacer() {
        let sequence = b"CCCCCTTGAAGGGGGGGGGGGGGGGCCCCAT";
        let sixmers = pack_sixmers(&encode_bases(sequence));
        let matches = score_promoters_at(&sixmers, 4);
        assert!(
            matches
                .into_iter()
                .flatten()
                .any(|(_, _, label)| label == "promoter_sigma32"),
            "{:?}",
            matches
        );
    }

    #[test]
    fn packed_sixmer_mismatch_count_matches_basewise_comparison() {
        let consensus = pack_consensus(*b"AGGAGG");
        for packed in 0..4096_u16 {
            let expected = (0..6)
                .filter(|&index| {
                    ((packed >> (10 - index * 2)) & 3) != ((consensus >> (10 - index * 2)) & 3)
                })
                .count();
            assert_eq!(sixmer_mismatches(packed, consensus), expected);
        }
    }

    #[test]
    fn markov_matrix_uses_empirical_base_and_transition_frequencies() {
        let background = markov_background(b"AAACGT");
        assert_eq!(background.valid_transitions, 5);
        assert!((background.initial[0] - 0.5).abs() < 1e-12);
        assert!((background.transition[0][0] - 2.0 / 3.0).abs() < 1e-12);
        assert!((background.transition[0][1] - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(background.transition[3], [0.0; 4]);
    }

    #[test]
    fn short_or_transitionless_inputs_are_uncalibrated() {
        let floors = calibrate_noise_floors(b"ACGTACG");
        assert!(floors.sigma70_prom_floor.is_none());
        assert!(floors.sigma32_prom_floor.is_none());
        assert!(floors.rbs_floor.is_none());
        assert!(floors.term_floor.is_none());
        assert_eq!(
            floors.uncalibrated_reason,
            Some(CalibrationUnavailableReason::InputTooShort)
        );
        let repetitive = calibrate_noise_floors(b"AAAAAAAA");
        assert!(repetitive.sigma70_prom_floor.is_none());
        assert_eq!(
            repetitive.uncalibrated_reason,
            Some(CalibrationUnavailableReason::DegenerateTransitionMatrix)
        );
    }

    #[test]
    fn uniform_markov_box_scores_match_the_binomial_distribution() {
        let background = MarkovBackground {
            initial: [0.25; 4],
            transition: [[0.25; 4]; 4],
            valid_transitions: 100,
        };
        let distribution = single_box_score_distribution(&background, b"AGGAGG");
        for score in 0..=6 {
            let factorial = |value: usize| (1..=value).product::<usize>().max(1) as f64;
            let choose = factorial(6) / (factorial(score) * factorial(6 - score));
            let binomial = choose * 0.25_f64.powi(score as i32) * 0.75_f64.powi(6 - score as i32);
            assert!(
                (distribution[score] - binomial).abs() < 1e-12,
                "score {score}: expected {binomial}, got {}",
                distribution[score]
            );
        }
    }

    #[test]
    fn analytical_calibration_is_repeatable_and_has_a_lower_energy_tail() {
        let sequence = b"ACGTACGTGCGCGCGCGAAAGCGCGCTTTTTT";
        assert_eq!(
            calibrate_noise_floors(sequence).term_floor,
            calibrate_noise_floors(sequence).term_floor
        );
        let background = markov_background(sequence);
        assert!(terminator_q1_floor(&background).is_some());
    }

    #[test]
    fn direct_repeats_cover_inclusive_length_and_spacer_bounds() {
        let six = b"ACGTACGACGTAC";
        assert!(direct_repeat_lengths_at(six, 0).contains(&13));
        let ten = b"ACGTACGTACGACGTACGTAC";
        assert!(direct_repeat_lengths_at(ten, 0).contains(&21));
        let spacer_fifteen = b"ACGTACGGGGGGGGGGGGGGGACGTAC";
        assert!(direct_repeat_lengths_at(spacer_fifteen, 0).contains(&27));
        assert!(direct_repeat_lengths_at(b"ACGTACGACGTAC", 0).contains(&13));
    }

    #[test]
    fn direct_repeat_scanner_rejects_mismatches_and_out_of_range_lengths() {
        assert!(direct_repeat_lengths_at(b"ACGTACGACGTTC", 0).is_empty());
        assert!(direct_repeat_lengths_at(b"ACGTAGACGTA", 0).is_empty());
        let spacer_sixteen = format!("ACGTAC{}ACGTAC", "G".repeat(16));
        assert!(direct_repeat_lengths_at(spacer_sixteen.as_bytes(), 0).is_empty());
        assert!(direct_repeat_lengths_at(b"AAAAAGAAAAA", 0).is_empty());
    }

    #[test]
    fn direct_repeats_report_one_candidate_per_maximal_match() {
        let array = b"GATATATATATCGATATATATATCGATATATATATC";
        let starts: Vec<(usize, Vec<usize>)> = (0..array.len())
            .map(|position| (position, direct_repeat_lengths_at(array, position)))
            .filter(|(_, lengths)| !lengths.is_empty())
            .collect();
        assert_eq!(starts[0], (0, vec![22, 34]));
        assert!(
            starts
                .iter()
                .map(|(_, lengths)| lengths.len())
                .sum::<usize>()
                <= 6
        );
        assert!(is_direct_repeat_at(array, 0, 22));
        assert!(!is_direct_repeat_at(array, 0, 12));
    }

    #[test]
    fn direct_repeat_scanner_skips_low_complexity_tracts() {
        for tract in ["AAAAAAAAAAAAAAAA", "ATATATATATATATATAT", &"GCT".repeat(8)] {
            let tract = tract.as_bytes();
            let hits = (0..tract.len())
                .filter(|&position| !direct_repeat_lengths_at(tract, position).is_empty())
                .count();
            assert_eq!(hits, 0, "{}", String::from_utf8_lossy(tract));
        }
        assert!(!is_low_complexity_unit(b"ACGTACGTAC"));
        assert!(!is_low_complexity_unit(b"GATATATATA"));
        assert!(is_low_complexity_unit(b"GCTGCTG"));
        assert!(is_low_complexity_unit(b"CAAAAAAAAA"));
        assert!(is_low_complexity_unit(b"CAAAAA"));
    }

    #[test]
    fn gff3_uses_one_based_inclusive_coordinates_and_only_cds_features() {
        let gff = concat!(
            "##gff-version 3\n",
            "chrom\tref\tgene\t1\t30\t.\t+\t.\tID=gene0\n",
            "chrom\tref\tCDS\t2\t31\t.\t-\t0\tID=cds0\n"
        );
        let spans = parse_gff3(gff, "chrom", 31).unwrap();
        assert_eq!(
            spans,
            [OrfSpan {
                start: 1,
                end: 31,
                strand: '-'
            }]
        );
        assert!(parse_gff3("", "chrom", 31).unwrap().is_empty());
        assert!(parse_gff3("other\tref\tCDS\t1\t30\t.\t+\t0\tID=cds0\n", "chrom", 31).is_err());
    }

    #[test]
    fn external_orf_validation_rejects_bad_spans_and_overlaps() {
        assert!(validate_orf_spans(
            &[OrfSpan {
                start: 5,
                end: 4,
                strand: '+'
            }],
            100
        )
        .is_err());
        assert!(validate_orf_spans(
            &[
                OrfSpan {
                    start: 0,
                    end: 40,
                    strand: '+'
                },
                OrfSpan {
                    start: 30,
                    end: 70,
                    strand: '-'
                }
            ],
            100
        )
        .is_err());
    }

    #[test]
    fn ambiguous_fasta_bases_break_transitions_and_are_not_canonical_matches() {
        let (_, sequence) = parse_fasta_text(">ambiguous\nACGTRACGT\n").unwrap();
        assert_eq!(sequence, b"ACGTNACGT");
        let background = markov_background(&sequence);
        assert_eq!(background.valid_transitions, 6);
        let codes = encode_bases(&sequence);
        assert!(pack_sixmers(&codes).contains(&INVALID_SIXMER));
        assert!(parse_fasta_text(">one\nACGT\n>two\nTGCA\n").is_err());
    }

    #[test]
    fn operator_detection_requires_a_physical_palindromic_stem() {
        let motif = b"GATATATATATC";
        assert_eq!(
            operator_motif_at(motif, &encode_bases(motif), 0).map(|(len, _)| len),
            Some(motif.len())
        );
        let non_palindrome = b"TCCCTATCTCCCTATC";
        assert_eq!(
            operator_motif_at(non_palindrome, &encode_bases(non_palindrome), 0),
            None
        );
    }

    #[test]
    fn hairpin_initiation_uses_the_published_loop_length_table() {
        assert!(hairpin_loop_initiation_dg(3).unwrap() > 0.0);
        assert!(hairpin_loop_initiation_dg(8).unwrap() > 0.0);
        assert_eq!(hairpin_loop_initiation_dg(9), None);
    }

    #[test]
    fn graph_pass_marks_only_cycles_in_supplied_edges() {
        let edges = [
            RegulatoryEdge {
                regulator: 0,
                target: 1,
                motif: "AATT".to_string(),
                count: 1,
                sign: '-',
            },
            RegulatoryEdge {
                regulator: 1,
                target: 0,
                motif: "ATAT".to_string(),
                count: 1,
                sign: '-',
            },
        ];
        let (scopes, latches) = layer_scopes_and_latches(2, &edges);
        assert_eq!(scopes.len(), 2);
        assert_eq!(latches.len(), 1);
        assert!(latches.contains(&0));
        assert_eq!(scopes[1], 1);

        let (_, no_latches) = layer_scopes_and_latches(2, &[]);
        assert!(no_latches.is_empty());
    }

    #[test]
    fn packed_stem_pair_counts_match_the_base_pair_rule() {
        let bases = [b'A', b'C', b'G', b'T'];
        for &left in &bases {
            for &right in &bases {
                let mut sequence = [b'A'; 12];
                sequence[0] = left;
                sequence[11] = right;
                let codes = encode_bases(&sequence);
                let expected = usize::from(left == comp_base(right));
                assert_eq!(count_stem_pairs(&codes, 0, 11, 1), expected);
                let reverse_codes = reverse_complement_codes(&codes);
                let left_planes = pack_base_planes(&codes);
                let reverse_planes = pack_base_planes(&reverse_codes);
                assert_eq!(
                    count_packed_stem_pairs(&left_planes, &reverse_planes, 0, 0, 1),
                    expected,
                    "left={} right={}",
                    left as char,
                    right as char
                );
            }
        }
        for &left0 in &bases {
            for &left1 in &bases {
                for &right0 in &bases {
                    for &right1 in &bases {
                        let mut sequence = [b'A'; 12];
                        sequence[0] = left0;
                        sequence[1] = left1;
                        sequence[10] = right0;
                        sequence[11] = right1;
                        let codes = encode_bases(&sequence);
                        let reverse_codes = reverse_complement_codes(&codes);
                        let left_planes = pack_base_planes(&codes);
                        let reverse_planes = pack_base_planes(&reverse_codes);
                        assert_eq!(
                            count_packed_stem_pairs(&left_planes, &reverse_planes, 0, 0, 2),
                            count_stem_pairs(&codes, 0, 10, 2),
                            "left={}{} right={}{}",
                            left0 as char,
                            left1 as char,
                            right0 as char,
                            right1 as char
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn terminator_scanner_accepts_four_ts_in_an_eight_base_tail() {
        let sequence = b"GCGCGCGCGAAAGCGCGCGCTTTTTT";
        let codes = encode_bases(sequence);
        let reverse_codes = reverse_complement_codes(&codes);
        let planes = pack_base_planes(&codes);
        let reverse_planes = pack_base_planes(&reverse_codes);
        let tail_counts = thymine_tail_counts(sequence);
        assert!(
            score_terminator_at(sequence, &codes, &planes, &reverse_planes, &tail_counts, 0)
                .is_some()
        );

        let noncontiguous_tail = b"GCGCGCGCGAAAGCGCGCGCTTATTT";
        let noncontiguous_codes = encode_bases(noncontiguous_tail);
        let noncontiguous_reverse_codes = reverse_complement_codes(&noncontiguous_codes);
        let noncontiguous_planes = pack_base_planes(&noncontiguous_codes);
        let noncontiguous_reverse_planes = pack_base_planes(&noncontiguous_reverse_codes);
        let noncontiguous_counts = thymine_tail_counts(noncontiguous_tail);
        assert!(score_terminator_at(
            noncontiguous_tail,
            &noncontiguous_codes,
            &noncontiguous_planes,
            &noncontiguous_reverse_planes,
            &noncontiguous_counts,
            0
        )
        .is_some());
    }

    #[test]
    fn thymine_tail_table_matches_every_eight_base_window() {
        let sequence = b"TTTTATATTTTTAAAAT";
        let counts = thymine_tail_counts(sequence);
        for start in 0..=sequence.len() - super::TAIL_WIN {
            let expected = sequence[start..start + super::TAIL_WIN]
                .iter()
                .filter(|&&base| base == b'T')
                .count() as u8;
            assert_eq!(counts[start], expected);
        }
    }

    #[test]
    fn terminator_prefilter_matches_all_possible_hairpin_offsets() {
        let sequence = b"TTTTATATTTTTAAAATGCGCGCAAAGCGCGCTTTTTT";
        let tails = thymine_tail_counts(sequence);
        let candidates = terminator_start_candidates(&tails);
        for start in 0..sequence.len() {
            let expected = (super::MIN_STEM..=super::MAX_STEM).any(|stem| {
                (super::MIN_LOOP..=super::MAX_LOOP).any(|loop_len| {
                    let tail_start = start + 2 * stem + loop_len;
                    tail_start + super::TAIL_WIN <= sequence.len()
                        && tails[tail_start] >= super::MIN_TAIL_THYMINE_COUNT
                })
            });
            assert_eq!(candidates[start] != 0, expected);
        }
    }

    #[test]
    fn operator_repeat_compression_requires_contiguous_sites() {
        let motif = || SwitchKind::OperatorSiteCandidate("GATATATATATC".to_string());
        let mut switches: Vec<SwitchEntry> = Vec::new();
        push_dedup_switch(&mut switches, motif(), Some(100));
        push_dedup_switch(&mut switches, motif(), Some(112));
        push_dedup_switch(&mut switches, motif(), Some(150));

        assert_eq!(switches.len(), 2);
        assert_eq!(switches[0].count, 2);
        assert_eq!(switches[0].positions, [100, 112]);
        assert_eq!(switches[1].count, 1);
        assert_eq!(switches[1].positions, [150]);
    }
}
