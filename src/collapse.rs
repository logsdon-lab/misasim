use std::ops::Range;

use rust_lapper::Interval;

use crate::sequence::SequenceSegment;

pub fn create_collapse(
    seq: &str,
    regions: impl Iterator<Item = Interval<usize, Range<usize>>>,
) -> Vec<SequenceSegment> {
    for region in regions {}
    todo!()
}
