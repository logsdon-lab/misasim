use std::{fmt::Debug, fs::read_to_string};

use eyre::bail;
use json::JsonValue;
use noodles::fasta::Record;
use rust_lapper::{Interval, Lapper};

use crate::{
    breaks::create_breaks,
    cli::Misassembly,
    collapse::create_collapse,
    false_dup::create_false_dup,
    inversion::create_inversion,
    io::PAF,
    misjoin::create_deletion,
    sequence::SequenceSegment,
    utils::{generate_random_seq_ranges, subtract_intervals, subtract_misassembled_sequences},
};

impl Misassembly {
    /// Generate split sequences from `seq` within given regions.
    fn generate_split_sequences<T>(
        &self,
        fa: &Record,
        regions: &Lapper<usize, T>,
        seed: Option<u64>,
        paf: Option<&Vec<PAF>>,
        randomize_length: bool,
    ) -> eyre::Result<Vec<SequenceSegment>>
    where
        T: Eq + Clone + Send + Sync + Debug,
    {
        let seq = str::from_utf8(fa.sequence().as_ref())?;
        Ok(match self {
            Misassembly::Misjoin { number, length } => create_deletion(
                seq,
                generate_random_seq_ranges(
                    seq.len(),
                    regions,
                    *length,
                    *number,
                    seed,
                    randomize_length,
                )?,
                false,
            ),
            Misassembly::Gap { number, length } => create_deletion(
                seq,
                generate_random_seq_ranges(
                    seq.len(),
                    regions,
                    *length,
                    *number,
                    seed,
                    randomize_length,
                )?,
                true,
            ),
            Misassembly::Inversion { number, length } => create_inversion(
                seq,
                generate_random_seq_ranges(
                    seq.len(),
                    regions,
                    *length,
                    *number,
                    seed,
                    randomize_length,
                )?,
            ),
            Misassembly::Collapse { number, length } => {
                // Records for this target sequence
                let Some(paf) = paf else {
                    bail!("PAF required for collapses.");
                };
                // Intersect this with the input regions, keeping only regions HERE that are in input regions.
                // * This allows us to use multiple types.
                // We cannot just use regions as we don't have any mapping information
                let range_regions = Lapper::new(
                    paf.iter()
                        .map(|rec| Interval {
                            start: rec.tst,
                            stop: rec.tend,
                            val: rec,
                        })
                        .filter(|itv| regions.find(itv.start, itv.stop).count() != 0)
                        .collect(),
                );

                let regions = generate_random_seq_ranges(
                    seq.len(),
                    &range_regions,
                    *length,
                    *number,
                    seed,
                    randomize_length,
                )?;
                create_collapse(regions, range_regions)?
            }
            Misassembly::FalseDuplication {
                number,
                length,
                max_duplications,
                as_contig,
            } => create_false_dup(
                seq,
                generate_random_seq_ranges(
                    seq.len(),
                    regions,
                    *length,
                    *number,
                    seed,
                    randomize_length,
                )?,
                seed,
                *max_duplications,
                *as_contig,
            ),
            Misassembly::Break { number } => create_breaks(generate_random_seq_ranges(
                seq.len(),
                regions,
                1,
                *number,
                seed,
                false,
            )?),
            // TODO: Haplotype switch.
            _ => {
                bail!("Invalid option. {self:?}");
            }
        })
    }
}

pub fn create_all_sequences(
    command: &Misassembly,
    seq: &Record,
    record_regions: &Lapper<usize, ()>,
    seed: Option<u64>,
    paf: Option<&Vec<PAF>>,
    randomize_length: bool,
) -> eyre::Result<Vec<SequenceSegment>> {
    let mut all_sequences = vec![];

    if let Misassembly::Multiple { path } = command {
        let mut original_record_regions = record_regions.clone();

        let json_str = read_to_string(path)?;
        let JsonValue::Array(json_misassemblies) = json::parse(&json_str)? else {
            bail!("First JSON value must be an array. ({json_str})");
        };

        for (i, json_misassembly) in json_misassemblies.into_iter().enumerate() {
            // Offset seed by 1 to ensure locations are different.
            let seed = seed.map(|seed| seed + i as u64);

            let misassembly: Misassembly = json_misassembly.try_into()?;
            let misassembly_seqs = misassembly.generate_split_sequences(
                seq,
                &original_record_regions,
                seed,
                paf,
                randomize_length,
            )?;
            all_sequences.extend(misassembly_seqs.iter().cloned());
            let itree_seqs = Lapper::new(misassembly_seqs.into_iter().map(|s| s.itv).collect());

            // Then remove these regions from lapper.
            let mut new_itvs = vec![];
            for itv in original_record_regions.iter() {
                let ovl = itree_seqs.find(itv.start, itv.stop);
                new_itvs.extend(subtract_intervals(
                    itv.clone(),
                    ovl.into_iter().map(|itv| Interval {
                        start: itv.start,
                        stop: itv.stop,
                        val: (),
                    }),
                ));
            }
            original_record_regions = Lapper::new(new_itvs);
        }
    } else {
        let mut seqs =
            command.generate_split_sequences(seq, record_regions, seed, paf, randomize_length)?;
        all_sequences.append(&mut seqs);
    }

    let good_sequence_itvs = subtract_misassembled_sequences(
        str::from_utf8(seq.sequence().as_ref())?,
        all_sequences.iter(),
    );
    all_sequences.extend(good_sequence_itvs);

    all_sequences.sort_by_key(|a| a.itv.start);

    Ok(all_sequences)
}

#[cfg(test)]
mod test {
    use crate::{
        cli::Misassembly,
        misassembly::create_all_sequences,
        sequence::{SequenceSegment, SequenceType},
    };
    use noodles::fasta::{
        Record,
        record::{Definition, Sequence},
    };
    use rust_lapper::{Interval, Lapper};
    use std::{path::PathBuf, str::FromStr};

    fn record() -> Record {
        Record::new(
            Definition::new("1", None),
            Sequence::from(b"ATTATTATTGCA".to_vec()),
        )
    }

    #[test]
    fn test_all_false_duplication() {
        let seq = &record();
        let res = create_all_sequences(
            &Misassembly::FalseDuplication {
                number: 1,
                length: 2,
                max_duplications: 2,
                as_contig: false,
            },
            seq,
            &Lapper::new(vec![Interval {
                start: 1,
                stop: 5,
                val: (),
            }]),
            Some(12),
            None,
            true,
        )
        .unwrap();

        assert_eq!(
            res,
            vec![
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 0,
                        stop: 3,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::FalseDuplication,
                    itv: Interval {
                        start: 3,
                        stop: 5,
                        val: Some("ATAT".to_owned())
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 5,
                        stop: 12,
                        val: None
                    }
                },
            ]
        )
    }

    #[test]
    fn test_all_breaks() {
        let seq = &record();
        let res = create_all_sequences(
            &Misassembly::Break { number: 2 },
            seq,
            &Lapper::new(vec![Interval {
                start: 1,
                stop: seq.sequence().len(),
                val: (),
            }]),
            Some(12),
            None,
            true,
        )
        .unwrap();

        assert_eq!(
            res,
            [
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 0,
                        stop: 2,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Break,
                    itv: Interval {
                        start: 2,
                        stop: 2,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 2,
                        stop: 10,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Break,
                    itv: Interval {
                        start: 10,
                        stop: 10,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 10,
                        stop: 12,
                        val: None
                    }
                }
            ]
        )
    }

    #[test]
    fn test_all_misjoin() {
        let seq = &record();
        let res = create_all_sequences(
            &Misassembly::Misjoin {
                number: 2,
                length: 4,
            },
            seq,
            &Lapper::new(vec![Interval {
                start: 1,
                stop: 5,
                val: (),
            }]),
            Some(12),
            None,
            true,
        )
        .unwrap();

        assert_eq!(
            res,
            vec![
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 0,
                        stop: 2,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Misjoin,
                    itv: Interval {
                        start: 2,
                        stop: 3,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Misjoin,
                    itv: Interval {
                        start: 3,
                        stop: 6,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 6,
                        stop: 12,
                        val: None
                    }
                }
            ]
        )
    }

    #[test]
    fn test_all_multiple_types() {
        let seq = &record();
        let file = "test/data/multiple.json";
        let res = create_all_sequences(
            &Misassembly::Multiple {
                path: PathBuf::from_str(file).unwrap(),
            },
            seq,
            &Lapper::new(vec![Interval {
                start: 1,
                stop: seq.sequence().len(),
                val: (),
            }]),
            Some(12),
            None,
            true,
        )
        .unwrap();

        assert_eq!(
            res,
            vec![
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 0,
                        stop: 2,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Inversion,
                    itv: Interval {
                        start: 2,
                        stop: 4,
                        val: Some("TA".to_owned())
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 4,
                        stop: 6,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Misjoin,
                    itv: Interval {
                        start: 6,
                        stop: 9,
                        val: None
                    }
                },
                SequenceSegment {
                    typ: SequenceType::Good,
                    itv: Interval {
                        start: 9,
                        stop: 12,
                        val: None
                    }
                },
            ]
        )
    }
}
