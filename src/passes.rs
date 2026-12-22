//! Optional, interval-indexed evidence. No pass changes the sequence-only callbacks.

use crate::{base_idx, parse_fasta_text, DecompileError};

#[derive(Default, Debug, Clone)]
pub(crate) struct Options {
    derivatives: bool,
    width: Option<u16>,
}

impl Options {
    pub(crate) fn set(&mut self, flag: &str, value: &str) -> Result<(), DecompileError> {
        let invalid = || DecompileError(format!("invalid {flag} value '{value}'"));
        match (flag, value) {
            ("--pass", "derivatives") => self.derivatives = true,
            ("--region-size", _) => self.width = Some(value.parse().map_err(|_| invalid())?),
            _ => return Err(invalid()),
        }
        Ok(())
    }

    pub(crate) fn run(
        &self,
        name: &str,
        seq: &[u8],
        circular: bool,
    ) -> Result<Option<PassIr>, DecompileError> {
        if !self.derivatives {
            return if self.width.is_some() {
                Err(DecompileError("--region-size requires --pass".into()))
            } else {
                Ok(None)
            };
        }
        derive(name, seq, self.width.unwrap_or(1024), circular).map(Some)
    }
}

/// Region IDs are indices in `regions`, scoped to this record and partition.
#[derive(Debug, PartialEq, Eq)]
pub struct PassIr {
    pub name: String,
    pub width: u16,
    pub regions: Vec<Region>,
    /// Unique extrema at region starts, only on a circular reference.
    pub skew_axis: Option<SkewAxis>,
}

#[derive(Debug, PartialEq, Eq)]
pub struct SkewAxis {
    pub origin_region: usize,
    pub terminus_region: usize,
}

fn skew_axis(seq: &[u8], regions: &[Region]) -> Option<SkewAxis> {
    let mut sum = 0i128;
    let mut scores = Vec::with_capacity(regions.len());
    for region in regions {
        scores.push(sum);
        for &base in &seq[region.span.clone()] {
            sum += i128::from(base == b'G') - i128::from(base == b'C');
        }
    }
    // Remove linear drift so both sides of the reference cut agree.
    for (score, region) in scores.iter_mut().zip(regions) {
        *score = *score * seq.len() as i128 - sum * region.span.start as i128;
    }
    let unique = |value: &i128| {
        let mut hits = scores.iter().enumerate().filter(|(_, s)| *s == value);
        let (index, _) = hits.next()?;
        hits.next().is_none().then_some(index)
    };
    let origin_region = unique(scores.iter().min()?)?;
    let terminus_region = unique(scores.iter().max()?)?;
    (origin_region != terminus_region).then_some(SkewAxis {
        origin_region,
        terminus_region,
    })
}

/// Counts belong to the interval containing the last base of each valid window.
#[derive(Default, Debug, PartialEq, Eq)]
pub struct Region {
    pub span: std::ops::Range<usize>,
    /// Row-major (from, to) in A,C,G,T order.
    pub transitions: [u16; 16],
    pub windows: [u16; 3],
    /// Half the L1 norm of each one-hot difference, summed over valid windows.
    pub variation: [u32; 3],
    /// Total variation distance to the previous transition distribution, in thousandths.
    pub boundary: Option<u16>,
}

impl Region {
    /// Normalized differences in thousandths. No observations is not a zero.
    pub fn changes(&self) -> [Option<u16>; 3] {
        std::array::from_fn(|i| {
            let max = u32::from(self.windows[i]) << i;
            (self.variation[i] * 1000)
                .checked_div(max)
                .map(|v| v as u16)
        })
    }

    fn distance(&self, other: &Self) -> Option<u16> {
        let a = u64::from(self.windows[0]);
        let b = u64::from(other.windows[0]);
        let delta: u64 = self
            .transitions
            .iter()
            .zip(other.transitions)
            .map(|(&x, y)| (u64::from(x) * b).abs_diff(u64::from(y) * a))
            .sum();
        (delta * 500).checked_div(a * b).map(|d| d as u16)
    }
}

/// Derive categorical differences on the forward reference, retaining span coordinates.
pub fn derive_fasta(fasta: &str, width: u16) -> Result<PassIr, DecompileError> {
    let (name, seq) = parse_fasta_text(fasta)?;
    derive(&name, &seq, width, false)
}

pub fn derive_circular_fasta(fasta: &str, width: u16) -> Result<PassIr, DecompileError> {
    let (name, seq) = parse_fasta_text(fasta)?;
    derive(&name, &seq, width, true)
}

/// A circular record is read from its origin, but windows and boundary
/// contrast continue across the junction: the last region precedes region 0.
fn derive(name: &str, seq: &[u8], width: u16, circular: bool) -> Result<PassIr, DecompileError> {
    if width == 0 {
        return Err(DecompileError("region size must be positive".into()));
    }
    let size = usize::from(width);
    let mut regions = Vec::with_capacity(seq.len().div_ceil(size));
    let mut state = Window::default();
    if circular {
        let mut discard = Region::default();
        for &base in &seq[seq.len().saturating_sub(3)..] {
            state.push(base, &mut discard);
        }
    }
    for (id, chunk) in seq.chunks(size).enumerate() {
        let start = id * size;
        let mut region = Region {
            span: start..start + chunk.len(),
            ..Region::default()
        };
        for &base in chunk {
            state.push(base, &mut region);
        }
        region.boundary = regions.last().and_then(|prev| region.distance(prev));
        regions.push(region);
    }
    if circular && regions.len() > 1 {
        regions[0].boundary = regions[0].distance(&regions[regions.len() - 1]);
    }
    Ok(PassIr {
        name: name.into(),
        width,
        skew_axis: if circular {
            skew_axis(seq, &regions)
        } else {
            None
        },
        regions,
    })
}

#[derive(Default)]
struct Window {
    previous: [[i8; 4]; 3],
    valid: usize,
    pair: usize,
}

impl Window {
    fn push(&mut self, base: u8, region: &mut Region) {
        let code = base_idx(base);
        if code > 3 {
            self.valid = 0;
            return;
        }
        self.pair = ((self.pair << 2) | code) & 15;
        if self.valid > 0 {
            region.transitions[self.pair] += 1;
        }
        let mut current = [0i8; 4];
        current[code] = 1;
        for (order, last) in self.previous.iter_mut().enumerate() {
            let old = std::mem::replace(last, current);
            if order >= self.valid {
                break;
            }
            current = std::array::from_fn(|i| current[i] - old[i]);
            region.windows[order] += 1;
            region.variation[order] += current
                .iter()
                .map(|v| u32::from(v.unsigned_abs()))
                .sum::<u32>()
                / 2;
        }
        self.valid = (self.valid + 1).min(3);
    }
}
impl PassIr {
    pub(crate) fn emit(&self, prefix: &str) {
        let value = |x: Option<u16>| x.map_or_else(|| ".".into(), |n| n.to_string());
        println!(
            "{prefix}INTERVALS {} width={} regions={}",
            self.name,
            self.width,
            self.regions.len()
        );
        for (id, region) in self.regions.iter().enumerate() {
            let [first, second, third] = region.changes().map(value);
            println!(
                "{prefix}REGION {id} {:?} {first} {second} {third} {} transitions={:?}",
                region.span,
                value(region.boundary),
                region.transitions
            );
        }
        if let Some(axis) = &self.skew_axis {
            let o = axis.origin_region;
            let t = axis.terminus_region;
            println!("{prefix}GC_SKEW_CANDIDATE origin_region={o} terminus_region={t} arms={o}..{t},{t}..{o}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn skew_uses_actual_boundary_positions_and_abstains_on_ties() {
        let axis = |s| derive_circular_fasta(s, 2).unwrap().skew_axis;
        assert_eq!(
            axis("CCGGG"),
            Some(SkewAxis {
                origin_region: 1,
                terminus_region: 0
            })
        );
        assert_eq!(axis("CCGGCCGG"), None);
        assert_eq!(axis("GGGGG"), None);
        assert_eq!(axis("A"), None);
        assert_eq!(derive_fasta("CCGGG", 2).unwrap().skew_axis, None);
    }

    #[test]
    fn circular_windows_and_contrast_cross_the_origin() {
        let linear = derive(">r", b"ACGTTGCA", 4, false).unwrap();
        let ring = derive(">r", b"ACGTTGCA", 4, true).unwrap();
        assert_eq!(linear.regions[0].boundary, None);
        assert_eq!(ring.regions[0].boundary, ring.regions[1].boundary);
        assert_eq!(linear.regions[0].transitions[0], 0);
        assert_eq!(ring.regions[0].transitions[0], 1);
        assert_eq!(ring.regions[1], linear.regions[1]);
    }

    #[test]
    fn ordered_windows_cross_chunks_but_not_ambiguity() {
        let ir = derive_fasta(">r\nACACNTG", 2).unwrap();
        assert_eq!(ir.regions[1].transitions[4], 1);
        assert_eq!(ir.regions[1].transitions[1], 1);
        assert_eq!(ir.regions[1].changes(), [Some(1000); 3]);
        assert_eq!(ir.regions[1].boundary, Some(500));
        assert_eq!(ir.regions[2].changes(), [None; 3]);
        assert_eq!(ir.regions[3].windows, [1, 0, 0]);
        assert_eq!(ir.regions[3].transitions[14], 1);
        assert_eq!(ir.regions[3].span, 6..7);
        assert!(derive_fasta("AC", 0).is_err());
    }

    #[test]
    fn differences_are_invariant_under_alphabet_permutation_not_order() {
        let read = |s| derive_fasta(s, 4).unwrap().regions[0].variation;
        assert_eq!(read("AACC"), read("TTGG"));
        assert_ne!(read("AACC"), read("ACAC"));
        assert_eq!(read("AAAA"), [0; 3]);
    }
}
