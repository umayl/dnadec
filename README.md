**Author:** Oladapo Oyelaja  
**Date:** 20 December 2026

# `dnadec`: A Deterministic DNA-to-IR Prototype

Look at a raw `.fasta` file and you see an unbroken wall of four letters: `A`, `T`, `C`, and `G`. Many established gene-prediction pipelines use statistical models to rank candidate features. `dnadec` explores an alternative deterministic sequence-rule approach—lifting sequence gates into an intermediate representation (IR) without trained weights or species databases.

The default pipeline is a chain of sequence gates: promoter evidence opens a transcriptional unit; an initiation signal admits a start codon; an in-frame stop defines a callback; a terminator closes the unit. Optional [interval annotations](#ib-interval-annotations) describe the original sequence without changing callbacks. `dnadec` is an experimental static analyzer, not a validated whole-genome annotator.

```text
raw .fasta (A, C, G, T)
  │
  ▼  Pass 0: Null Calibration (analytical first-order Markov model, 4×4 transition matrix)
[ Genome-Specific Background Floors: Promoter q99, RBS q99, Hairpin ΔG q1 ]
  │
  ▼  Pass 1: Biophysical Sequence Gates & 5'-UTR Operator Scan (inverted + direct repeats)
[ Promoter (σ70/σ32) ─► RBS / Coupling ─► ORF (ATG..STOP) ─► Terminator (ΔG + poly-T) ]
  │
  ▼  Pass 2: CSR Dependency Slicing & Cycle Quarantine
[ Shared Motifs ─► Feedback Loops ([LATCH]) ─► Unlinked Annotations (!lock_N) ]
  │
  ▼  Code Generation
[ Lifted IR (--emit ir) | Guarded Rules (default) | Python (--emit python) | Verilog (--emit verilog) ]
```

# I. Architecture and Primitives

### I.A. Default sequence passes

`dnadec` operates in pure Rust `std` with zero external dependencies. Genome-wide work is `O(N + K log K + M)`, where `N` is sequence length, `K` is the candidate ORF count, and `M` is the number of caller-supplied ORF spans; the fixed-size calibration and bounded local repeat scan add constant work per sequence position/ORF. Auxiliary sequence state is `O(N)`.

- **Analytical Markov Null Calibration:** Pass 0 counts canonical bases and adjacent canonical dinucleotides in one `O(N)` pass, then row-normalizes the empirical `4×4` transition matrix. Each floor is an exact quantile of the per-position null under that chain, not a bound: the promoter floor comes from a dynamic program over the last five bases and the `-35` match count that tracks the best score over all spacers jointly; the RBS floor comes from a dynamic program over the twelve overlapping Shine–Dalgarno windows conditioned on a start codon; the terminator floor counts only the maximal member of each nested stem/loop chain and takes the `1%` lower tail of hairpin ΔG. Match-count floors are the smallest `v` with `P(max score ≤ v) ≥ 0.99`. No RNG, seeds, trained parameters, or organism database is used. IUPAC ambiguous bases are retained as non-canonical boundaries: transitions touching them and motif windows containing them are excluded. Inputs that are too short, have no valid transitions, have a degenerate transition matrix, or have an undefined tail are explicitly reported as `Uncalibrated ...`. Unit tests compare each analytical distribution against a `2M`–`3M` base sample drawn from the same chain.
- **Promoter and Initiation Gates:** σ70 (`TTGACA` / `TATAAT`, spacer `16..=18 bp`) and σ32 (`CTTGAA` / `CCCCAT`, spacer `13..=17 bp`) boxes require at least `4/6` matches per box (or higher if raised by Pass 0 calibration). Shine–Dalgarno RBS scoring requires at least `4/6` matches to `AGGAGG` at `4..=15 bp` upstream of a start codon (`ATG`/`GTG`/`TTG`). Callbacks require an in-frame `STOP` (`TAA`/`TAG`/`TGA`) and a minimum coding span of `30 bp` (10 codons), or `1..=4 bp` translational overlap (`coupled(gene_i)`), or leaderless spacing (`5..=9 bp` downstream of the `-10` box).
- **Transcriptional-Unit Closure:** Candidate rho-independent terminators evaluate inverted-repeat stems (`6..=12 bp`) and loops (`3..=8 bp`) using nearest-neighbor Watson–Crick base-pair stacking energies (`ΔG`) paired with a downstream poly-T tract (`≥ 4` Ts in an `8 bp` window). Default strict mode halts on unsupported read-through spans; `--non-strict` emits them with an explicit `[WARN: UNTERMINATED_READTHROUGH]` annotation.
- **Unwrapped Circular Topology (`--circular`):** Circular plasmids and chromosomes are unrolled once (`seq + seq`), keeping all interval overlap math strictly linear across passes and deferring `% orig_len` until final `@span` emission.
- **CSR Dependency Slicing & Scope Latches:** Pass 1 retains the existing inverted-repeat operator scan and adds direct repeats of `6..=10 bp` with `1..=15 bp` spacers in the `-120..+25 bp` promoter/5'-UTR window. A direct repeat is reported once per maximal exact match (it starts where the match cannot extend left and uses the longest unit up to `10 bp`), not once per length/spacer sub-window, and units that are periodic with period `≤ 3` or more than `80%` one base are skipped as low-complexity tracts. The emitted motif spans both repeat copies and the spacer. Identical adjacent hits compress into multiplicity terms (`*xN`) only when start coordinates are contiguous. Pass 2 emits unresolved candidates as `CANDIDATE_OPERATOR_SITES`, `CANDIDATE_CIS_EDGES`, and `!lock_N(...)` annotations (`regulator=unknown, effect=unknown`); repeat geometry does not assign a regulator or boolean sign.
- **External ORFs and Library API:** `src/lib.rs` exposes `decompile_fasta(...)`, `OrfSpan`, `IrModule`, `CallbackScope`, `RegulatoryEdge`, and `CandidateOperatorSite`. `None` uses the existing automatic scanner; `Some(&[])` means an authoritative empty set. `--gff <path>` accepts GFF3 `CDS` records only, converting one-based inclusive coordinates once to zero-based half-open spans. FASTA IDs must match CDS sequence IDs.

**Evidence in the IR.** Each `CALLBACK` has a `GATE_EVIDENCE` row. `promoter_base` is the first base of the selected promoter in transcription order, **not** a transcription start site. `terminator_last` is the final base of the tail window, not a measured transcript end. Both are zero-based reference positions, including on the reverse strand. The other fields record the chosen initiation mechanism, promoter and RBS match counts and terminator energy. `.` means unavailable. These annotations describe the scanner's evidence; they do not change the calls.

**Optional scanner trace.** `--non-strict --emit ir --trace-gates` on a linear
FASTA without `--gff` adds `START_TRACE <strand> <base> <exit> <length>` for
every recognized start on both strands. The key is strand plus the zero-based
first base in transcription order (`end - 1` on the reverse strand). A missing
key is not a rejection. `NoPromoter`, `Terminator`, `PromoterOverlap`,
`Initiation`, `NoStop` and `Short` identify the first observed exit.
`Skipped` means the scanner advanced over the position without checking it.
Candidates wait for overlap resolution before becoming `Conflict` or `Emitted`.
Only `Short`, `Conflict` and `Emitted` have a measured span length in bases;
`.` means unavailable. This costs one extra record per recognized start. It
does not retry skipped positions, modify callbacks or establish biological cause.

### I.B. Interval annotations

```sh
cargo run --release --features derivatives -- record.fasta --circular --pass derivatives --region-size 5000 --emit ir
```

- **Ordered intervals.** `--region-size` is 1 through 65535 bases (default 1024). IDs index zero-based, half-open spans within a record and partition. The final interval may be shorter. `REGION` gives three one-hot finite differences (mean L1 norm divided by `2^k`), boundary contrast (total variation from the preceding interval) and 16 directed transition counts in A,C,G,T row order. Differences and contrast are truncated to thousandths; `.` means unavailable. Windows belong to their last base and reset at ambiguity. A large contrast is a compositional change, not a regulatory boundary.
- **Circular records.** Windows and contrast cross the reference cut. At each interval start `p`, compute `length * (G-C before p) - p * (G-C overall)`. Only unique, distinct minimum and maximum positions yield a `GC_SKEW_CANDIDATE`. They nominate origin and terminus, not measured landmarks. `arms` lists the two forward half-open region ranges modulo the interval count. Flat or tied profiles do not select an axis.
- **Scope.** Without `--pass` nothing is added. Python and Verilog carry annotations as comments. The library offers [derive_fasta and derive_circular_fasta](src/passes.rs). Neither makes a regulatory call.

# II. Case Study: Synthetic Toggle Fixture

Passes 0 through 2 lower sequence coordinates into a structured Intermediate Representation of callback dependencies and feedback cycles, supporting structured text (`default`), `ir`, `python`, and `verilog` emitters.

The output block below is the verbatim output of the current build on `fixtures/toggle_switch.fasta`; the two `GATATATATATCGATATATATA…` candidates on `gene_0` are direct repeats of the planted operator array.

```bash
dnadec fixtures/toggle_switch.fasta
```

### 1. Lifted Scope / CSR Intermediate Representation (`--emit ir`)

```text
Null calibration: analytical first-order Markov model; match-count q99, ΔG q1 lower tail
Calibrated sigma70 promoter: 6
Calibrated sigma32 promoter: 6
Calibrated RBS: 3
Calibrated terminator ΔG: -8.115 kcal/mol
IR_MODULE fixtures/toggle_switch.fasta {
  REGULATORY_EDGE gene_0 ? gene_1 [motif=GATATATATATC*x1; effect=unknown]
  REGULATORY_EDGE gene_1 ? gene_0 [motif=GATATATATATC*x3; effect=unknown]
  CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=84..96 strand=+
  CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=96..108 strand=+
  CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=108..120 strand=+
  CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATA span=84..106 strand=+
  CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATATCGATATATATA span=84..118 strand=+
  CALLBACK_SCOPE_0_LOOPS [LATCH]:
    CALLBACK gene_0 @span(182..884, '+')
      GATE_EVIDENCE gene_0 promoter_base=122 initiation=RBS terminator_last=936 promoter_matches=12 rbs_matches=6 terminator_dg=-14.245305
    CANDIDATE_OPERATOR_SITES [ GATATATATATC*x3, GATATATATATCGATATATATA*x1, GATATATATATCGATATATATATCGATATATATA*x1 ]
    CANDIDATE_CIS_EDGES [ operator_site(GATATATATATC*x3) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown] ]
    UNLINKED_OPERATOR_LOCKS [ !lock_0(GATATATATATC*x3), !lock_1(GATATATATATCGATATATATA*x1), !lock_2(GATATATATATCGATATATATATCGATATATATA*x1) ]
      DEPENDS_ALL [ promoter_sigma70(x1), RBS(x1) ]
      EMIT gene_0
  CANDIDATE_OPERATOR_SITE gene_1 motif=GATATATATATC span=959..971 strand=+
  CALLBACK_SCOPE_1:
    CALLBACK gene_1 @span(1048..1750, '+')
      GATE_EVIDENCE gene_1 promoter_base=988 initiation=RBS terminator_last=1802 promoter_matches=12 rbs_matches=6 terminator_dg=-14.245305
    CANDIDATE_OPERATOR_SITES [ GATATATATATC*x1 ]
    CANDIDATE_CIS_EDGES [ operator_site(GATATATATATC*x1) -> gene_1 [regulator=unknown, effect=unknown] ]
    UNLINKED_OPERATOR_LOCKS [ !lock_0(GATATATATATC*x1) ]
      DEPENDS_ALL [ promoter_sigma70(x1), RBS(x1) ]
      EMIT gene_1
}
```

### 2. Multi-Target Emitter Examples

#### Default Structured Output (`--emit default`)
```rust
// REGULATORY_EDGE gene_0 ? gene_1 [motif=GATATATATATC*x1; effect=unknown]
// REGULATORY_EDGE gene_1 ? gene_0 [motif=GATATATATATC*x3; effect=unknown]
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=84..96 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=96..108 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=108..120 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATA span=84..106 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATATCGATATATATA span=84..118 strand=+
scope_0_loops [LATCH]: if (promoter_sigma70*x1, RBS*x1) { emit(gene_0); } // @span: 182..884 (+) [CANDIDATE_OPERATOR_SITES: GATATATATATC*x3, GATATATATATCGATATATATA*x1, GATATATATATCGATATATATATCGATATATATA*x1] [CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x3) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown]] [UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x3), !lock_1(GATATATATATCGATATATATA*x1), !lock_2(GATATATATATCGATATATATATCGATATATATA*x1)]
// CANDIDATE_OPERATOR_SITE gene_1 motif=GATATATATATC span=959..971 strand=+
scope_1: if (promoter_sigma70*x1, RBS*x1) { emit(gene_1); } // @span: 1048..1750 (+) [CANDIDATE_OPERATOR_SITES: GATATATATATC*x1] [CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x1) -> gene_1 [regulator=unknown, effect=unknown]] [UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x1)]
```

#### Python-Style Output (`--emit python`)
```python
# Trans-decompiled by dnadec from fixtures/toggle_switch.fasta
# REGULATORY_EDGE gene_0 ? gene_1 [motif=GATATATATATC*x1; effect=unknown]
# REGULATORY_EDGE gene_1 ? gene_0 [motif=GATATATATATC*x3; effect=unknown]
while circuit_active:  # scope_0_loops [LATCH]
# CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=84..96 strand=+
# CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=96..108 strand=+
# CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=108..120 strand=+
# CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATA span=84..106 strand=+
# CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATATCGATATATATA span=84..118 strand=+
    if promoter_sigma70 and rbs:  # @span: 182..884 (+)
    # CANDIDATE_OPERATOR_SITES: GATATATATATC*x3, GATATATATATCGATATATATA*x1, GATATATATATCGATATATATATCGATATATATA*x1
    # CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x3) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown]
    # UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x3), !lock_1(GATATATATATCGATATATATA*x1), !lock_2(GATATATATATCGATATATATATCGATATATATA*x1)
        gene_0 = emit("gene_0")
# CANDIDATE_OPERATOR_SITE gene_1 motif=GATATATATATC span=959..971 strand=+
    if promoter_sigma70 and rbs:  # @span: 1048..1750 (+)
    # CANDIDATE_OPERATOR_SITES: GATATATATATC*x1
    # CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x1) -> gene_1 [regulator=unknown, effect=unknown]
    # UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x1)
        gene_1 = emit("gene_1")
```

#### Verilog-Style Output (`--emit verilog`)
```verilog
// Trans-decompiled by dnadec from fixtures/toggle_switch.fasta
// REGULATORY_EDGE gene_0 ? gene_1 [motif=GATATATATATC*x1; effect=unknown]
// REGULATORY_EDGE gene_1 ? gene_0 [motif=GATATATATATC*x3; effect=unknown]
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=84..96 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=96..108 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATC span=108..120 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATA span=84..106 strand=+
// CANDIDATE_OPERATOR_SITE gene_0 motif=GATATATATATCGATATATATATCGATATATATA span=84..118 strand=+
assign gene_0 = promoter_sigma70 & rbs; // @span: 182..884 (+) // latch feedback
// CANDIDATE_OPERATOR_SITES gene_0: GATATATATATC*x3, GATATATATATCGATATATATA*x1, GATATATATATCGATATATATATCGATATATATA*x1
// CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x3) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown], operator_site(GATATATATATCGATATATATATCGATATATATA*x1) -> gene_0 [regulator=unknown, effect=unknown]
// UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x3), !lock_1(GATATATATATCGATATATATA*x1), !lock_2(GATATATATATCGATATATATATCGATATATATA*x1)
// CANDIDATE_OPERATOR_SITE gene_1 motif=GATATATATATC span=959..971 strand=+
assign gene_1 = promoter_sigma70 & rbs; // @span: 1048..1750 (+)
// CANDIDATE_OPERATOR_SITES gene_1: GATATATATATC*x1
// CANDIDATE_CIS_EDGES: operator_site(GATATATATATC*x1) -> gene_1 [regulator=unknown, effect=unknown]
// UNLINKED_OPERATOR_LOCKS: !lock_0(GATATATATATC*x1)
```

# III. Emergent Circuit Logic

- **Implicit Boolean Conjunction (`AND`) with Honest Operator Abstention:** Verified cis-initiation dependencies surviving the sequence gates within the same 5' CSR slice form a conjunction (`AND` / `&`), whereas unlinked operator palindromes (`CANDIDATE_OPERATOR_SITES`, `CANDIDATE_CIS_EDGES`, `UNLINKED_OPERATOR_LOCKS`) are emitted as explicit metadata annotations rather than unverified boolean `NOT` gates.
- **Spatial Tandem Repeat Compression:** Identical adjacent operator hits within `35 bp` collapse into a single multiplicity term (`GATATATATATC*x3` / `!lock_0(GATATATATATC*x3)`), while separated sites remain distinct entries.
- **Feedback Cycle Quarantine (`[LATCH]`):** During Pass 2's backward depth-first traversal, an `active_path` recursion stack detects bidirectional feedback cycles (`gene_0 ? gene_1` and `gene_1 ? gene_0`) and isolates them into `scope_0_loops [LATCH]`.
- **Operon & Coupling Propagation:** Downstream callbacks inside polycistronic transcripts sharing one upstream promoter and one downstream terminator emit clean `if (RBS*x1)` or `if (coupled(gene_0))` guards without requiring internal promoters.

# IV. Benchmarks, Scaling, and Usage

Built in pure Rust `std` with zero external dependencies, `dnadec` is evaluated against synthetic constructs and the full *Escherichia coli* K-12 reference genome (`NC_000913.3`, `4,641,652 bp`).

- **Current RegulonDB run:** On Windows 11 Home, Intel Core i5-8400T, `rustc 1.99.1` release build, the benchmark reported a median non-strict runtime of **`8.86 s`** (about **`0.52 Mb/s`**) and a log-log scaling exponent of **`0.911`**. Strict mode exited with status `1` and emitted no ORFs. Non-strict mode predicted `5,594` ORFs against `4,435` references:
  - **Gene detection (`IoU ≥ 0.50`):** **`26.84% F1`** (`24.06%` precision, `30.35%` recall; `1,346` matched genes).
  - **Gene detection (`IoU ≥ 0.90`):** **`19.34% F1`** (`17.34%` precision, `21.87%` recall; `970` matched genes).
  - **Gene detection (`IoU = 1.00`):** **`17.29% F1`** (`15.50%` precision, `19.55%` recall; `867` exact matches).
  - **Operator-site matching (center within 10 bp):** **`3.48% F1`** (`3.32%` precision, `3.65%` recall; `100` matched of `3,012` predicted sites vs. `2,742` confirmed/strong references). Within 5 bp: `2.64% F1`; within 0 bp: `0.70% F1`.
  - **Signed regulatory edges:** `0` signed edges predicted against `4,057` confirmed/strong references; unknown signs remain abstained.
- **Current synthetic run:** Across `80` held-out constructs (`40` positive, `40` negative), gene detection achieved **`74.07% F1`** (`58.82%` precision, `100%` recall; `40` exact matches, `68` predicted ORFs, `28` false positives). Operator-site detection achieved **`75.60% F1`** (`60.77%` precision, `100%` recall; `130` predicted sites, `79` of `79` planted sites matched). The planted operators are palindromic, so the direct-repeat scan contributes only extra candidates here; this benchmark is not biological validation.
- **Controlled baseline comparison:** The committed `HEAD` (Monte Carlo shuffle, no direct-repeat scan) was built from `git archive` and run through the same two scripts on the same machine. Only the runtime and scaling rows are comparable as a speed claim; the others show what the changes cost or gained:

  | Metric | `HEAD` | Current |
  | --- | --- | --- |
  | RegulonDB median runtime | `26.70 s` | `8.86 s` |
  | Log-log scaling exponent | `0.982` | `0.911` |
  | Gene F1 (`IoU ≥ 0.50`) | `26.86%` | `26.84%` |
  | Operator-site F1 (within 10 bp) | `2.50%` (`47` matched of `1,020`) | `3.48%` (`100` matched of `3,012`) |
  | Synthetic gene F1 | `59.8%` | `74.1%` |
  | Synthetic operator-site F1 | `72.4%` (`95.8%` precision, `58.2%` recall) | `75.6%` (`60.8%` precision, `100%` recall) |

  Calibrated floors on the *E. coli* genome agree between the two methods (σ70 / σ32 / RBS match counts `7 / 8 / 5` for both; terminator ΔG `−9.202` analytical vs. `−9.212` Monte Carlo), which is why gene F1 is unchanged. The speedup comes from removing the shuffle. Direct repeats trade precision for recall: operator-site precision on the synthetic benchmark fell from `95.8%` to `60.8%`, and genome-wide site predictions roughly tripled (`1,020` to `3,012`) for a `0.98` point F1 gain at the 10 bp tolerance. Peak memory was not measured.
- **Test status:** `cargo test --release` passed all unit, integration, public API, and documentation tests.

### Quick Start

```bash
git clone https://github.com/umayl/dnadec.git
cd dnadec
cargo build --release

# Decompile a linear circuit (Strict Mode by default)
./target/release/dnadec fixtures/toggle_switch.fasta

# Decompile a circular plasmid (handles genes split across index 0)
./target/release/dnadec plasmid.fasta --circular

# Use annotated CDS coordinates from a GFF3 file (CDS features only)
./target/release/dnadec wild.fasta --gff wild.gff3 --non-strict

# Emit IR, Python, or Verilog HDL
./target/release/dnadec fixtures/toggle_switch.fasta --emit ir
./target/release/dnadec fixtures/toggle_switch.fasta --emit python
./target/release/dnadec fixtures/toggle_switch.fasta --emit verilog

# Run synthetic and RegulonDB genome benchmarks
python benchmarks/synthetic_eval.py
python benchmarks/regulondb_eval.py

# Permit Rho-terminated or partial contigs with inline warnings
./target/release/dnadec wild_contig.fasta --non-strict
```

### In-Memory Rust API

Coordinates in `OrfSpan` are zero-based and half-open. `None` invokes automatic ORF discovery; `Some(&[])` deliberately disables discovery and yields no callbacks. GFF3 `CDS` records are converted from one-based inclusive coordinates at the CLI boundary.

```rust
use dnadec::{decompile_fasta, OrfSpan};

let sequence = "ACGT".repeat(200);
let fasta = format!(">contig\n{}\n", sequence);
let automatic = decompile_fasta(&fasta, None)?;

let supplied = [OrfSpan {
    start: 100,
    end: 430,
    strand: '+',
}];
let anchored = decompile_fasta(&fasta, Some(&supplied))?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

The public result is an `IrModule` containing `CallbackScope`s, unknown-sign `RegulatoryEdge`s, `CandidateOperatorSite`s, and calibration thresholds. One FASTA record is accepted per invocation. Unsupported FASTA symbols are errors; IUPAC ambiguity codes are retained as non-canonical boundaries and excluded from transition counts and motif windows. Externally supplied spans must be in bounds, at least `30 bp`, non-overlapping, and use `'+'` or `'-'`. Circular mode and external spans cannot currently be combined.

# V. Biological Boundaries and Known Limitations

The default decompiler relies on 1D sequence-intrinsic rules without external proteome context. The optional lattice experiment does not lift these limitations:

- **Protein-Assisted & Non-Canonical Regulation:** Wild bacterial operons relying on external activator proteins (`CRP`, `AraC`) to rescue weak `-35` boxes, non-Shine–Dalgarno initiation, or **Rho helicase** termination without a hairpin cannot be resolved from 1D sequence geometry alone.
- **Trans-Acting Repressor Identity:** Inverted and direct repeats are structural candidates only. Their sequence geometry cannot establish regulator identity, binding affinity, or activation/repression sign; outputs remain `regulator=unknown, effect=unknown`.
- **Calibration Limitations:** The first-order Markov model treats canonical transitions as the background and is not a trained classifier or organism-specific model. Floors are exact under that model, so they are only as good as the first-order assumption; on very short or near-periodic inputs the floor rests on few null events (a `365 bp` fixture's terminator floor is estimated from `349` hairpin positions) and can differ substantially from a shuffle-based estimate. Floors are computed from the forward strand only.
- **Direct-Repeat False Positives:** An exact `6 bp` repeat with a `1..=15 bp` spacer occurs by chance about `0.5` times per `145 bp` window in random sequence, so the `6..=10` scan is deliberately permissive. Maximal-match reporting and the low-complexity filter remove redundancy, not chance matches. Genome-wide, only `3.3%` of predicted sites fall within `10 bp` of a confirmed/strong RegulonDB site.
- **GFF3 Policy:** Only `CDS` records are used. The CLI currently accepts one FASTA record ID per GFF input and rejects mismatched IDs, malformed coordinates, unsupported strand values, overlapping ORFs, or combining external ORFs with circular mode.
- **Prokaryotic Scope:** Eukaryotic genomes—characterized by intron splicing, chromatin accessibility, and distal enhancers—fall outside linear prokaryotic coordinate scanning.

# VI. Conclusion

`dnadec` demonstrates how deterministic 1D sequence intervals can be lifted into a structured CSR/scope intermediate representation and lowered into multi-target circuit code without trained statistical models—while empirically mapping the boundary where 1D sequence physics stops and 3D cellular/proteome context begins.

# Acknowledgements & Conceptual Independence

The multi-pass biophysical decompilation pipeline, transcriptional-unit closure rules, and CSR-to-scope control-flow mapping presented in `dnadec` were conceptualized and engineered independently in zero-dependency standard-library Rust. Standard biophysical primitives and thermodynamic parameters—including the first-order Markov dinucleotide background model, canonical prokaryotic consensus motifs (σ70, σ32, Shine–Dalgarno), and nearest-neighbor Watson–Crick base-pair stacking free energies (ΔG)—are implemented directly from established molecular biology and bioinformatics literature.
