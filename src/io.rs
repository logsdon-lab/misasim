use eyre::{Context, ContextCompat, bail};
use itertools::Itertools;
use noodles::{
    bgzf::{self, IndexedReader},
    fasta::{
        self, Record, Writer,
        record::{Sequence, definition::Definition},
    },
};
use rust_lapper::{Interval, Lapper};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write, stdout},
    path::{Path, PathBuf},
    str::FromStr,
};

use crate::{
    cli::Misassembly,
    sequence::{SequenceSegment, SequenceType},
    utils::{calculate_new_coords, subtract_intervals},
};

type Outfiles = (Box<dyn Write>, Option<BufWriter<File>>);

pub fn get_outfile_writers(
    outfile: Option<PathBuf>,
    outbedfile: Option<PathBuf>,
) -> eyre::Result<Outfiles> {
    let output_fa: Box<dyn Write> = if let Some(outfile) = outfile {
        Box::new(File::create(outfile)?)
    } else {
        Box::new(stdout().lock())
    };
    let output_bed = outbedfile
        .and_then(|f| File::create(f).ok())
        .map(BufWriter::new);

    Ok((output_fa, output_bed))
}

pub enum FastaReader {
    Bgzip(fasta::io::Reader<IndexedReader<File>>),
    Standard(fasta::io::Reader<BufReader<File>>),
}

pub struct Fasta {
    pub(crate) reader: FastaReader,
    pub(crate) index: fasta::fai::Index,
}

impl Fasta {
    pub fn new(infile: impl AsRef<Path>) -> eyre::Result<Self> {
        let (index, gzi) = Self::get_faidx(&infile)?;
        let fh = Self::read_fa(&infile, gzi.as_ref())?;
        Ok(Self { reader: fh, index })
    }

    pub fn lengths(&self) -> HashMap<String, u64> {
        self.index
            .iter()
            .map(|rec| {
                (
                    String::from_utf8(rec.name().to_vec()).unwrap(),
                    rec.length(),
                )
            })
            .collect()
    }

    fn get_faidx(
        fa: &impl AsRef<Path>,
    ) -> eyre::Result<(fasta::fai::Index, Option<bgzf::gzi::Index>)> {
        // https://www.ginkgobioworks.com/2023/03/17/even-more-rapid-retrieval-from-very-large-files-with-rust/
        let fa_path = fa.as_ref().canonicalize()?;
        let is_bgzipped = fa_path.extension().and_then(|e| e.to_str()) == Some("gz");
        let fai_fname = fa_path.with_extension(if is_bgzipped { "gz.fai" } else { "fa.fai" });
        let fai = fasta::fai::read(fai_fname);
        if is_bgzipped {
            let index_reader = bgzf::indexed_reader::Builder::default()
                .build_from_path(fa)
                .with_context(|| format!("Failed to read gzi for {fa_path:?}"))?;
            let gzi = index_reader.index().clone();

            if let Ok(fai) = fai {
                log::debug!("Existing fai index found for {fa_path:?}");
                return Ok((fai, Some(gzi)));
            }
            log::debug!("No existing faidx for {fa_path:?}. Generating...");
            let mut records = Vec::new();
            let mut indexer = fasta::io::Indexer::new(index_reader);
            while let Some(record) = indexer.index_record()? {
                records.push(record);
            }

            Ok((fasta::fai::Index::from(records), Some(gzi)))
        } else {
            if let Ok(fai) = fai {
                return Ok((fai, None));
            }
            log::debug!("No existing faidx for {fa_path:?}. Generating...");
            Ok((fasta::index(fa)?, None))
        }
    }

    pub fn fetch(&mut self, ctg_name: &str, start: u32, stop: u32) -> eyre::Result<fasta::Record> {
        let start_pos = noodles::core::Position::new(start.clamp(1, u32::MAX) as usize).unwrap();
        let stop_pos = noodles::core::Position::new(stop.clamp(1, u32::MAX) as usize).unwrap();
        let region = noodles::core::Region::new(ctg_name, start_pos..=stop_pos);
        match &mut self.reader {
            FastaReader::Bgzip(reader) => Ok({
                let rec = reader.query(&self.index, &region)?;
                let (name, _) = str::from_utf8(rec.name())?
                    .rsplit_once(":")
                    .context("noodles adds :")?;
                Record::new(Definition::new(name, None), rec.sequence().to_owned())
            }),
            FastaReader::Standard(reader) => Ok({
                let rec = reader.query(&self.index, &region)?;
                let (name, _) = str::from_utf8(rec.name())?
                    .rsplit_once(":")
                    .context("noodles adds :")?;
                Record::new(Definition::new(name, None), rec.sequence().to_owned())
            }),
        }
    }

    fn read_fa(
        fa: &impl AsRef<Path>,
        fa_gzi: Option<&bgzf::gzi::Index>,
    ) -> eyre::Result<FastaReader> {
        let fa_file = std::fs::File::open(fa);
        if let Some(fa_gzi) = fa_gzi {
            Ok(FastaReader::Bgzip(
                fa_file
                    .map(|file| bgzf::IndexedReader::new(file, fa_gzi.to_vec()))
                    .map(fasta::io::Reader::new)?,
            ))
        } else {
            Ok(FastaReader::Standard(
                fa_file
                    .map(std::io::BufReader::new)
                    .map(fasta::io::Reader::new)?,
            ))
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
#[allow(clippy::upper_case_acronyms)]
pub struct PAF {
    pub qname: String,
    pub qlen: usize,
    pub qst: usize,
    pub qend: usize,
    pub strand: String,
    pub tname: String,
    pub tlen: usize,
    pub tst: usize,
    pub tend: usize,
    pub matches: usize,
    pub aln_len: usize,
    pub mapq: i32,
    pub cigar: String,
}

pub fn read_paf(infile: &Path) -> eyre::Result<Vec<PAF>> {
    let mut records: Vec<PAF> = vec![];
    let reader = BufReader::new(File::open(infile)?);
    for line in reader.lines() {
        let paf = PAF::from_str(&line?)?;
        records.push(paf);
    }

    Ok(records)
}

impl FromStr for PAF {
    type Err = eyre::Report;

    fn from_str(line: &str) -> Result<Self, Self::Err> {
        let elems = line.split('\t').collect_vec();
        let [
            qname,
            qlen,
            qst,
            qend,
            strand,
            tname,
            tlen,
            tst,
            tend,
            matches,
            aln_len,
            mapq,
            cg,
        ] = elems[0..13]
        else {
            bail!("Invalid PAF-like record: {line}");
        };
        let mapq: i32 = mapq.parse()?;
        let aln_len = aln_len.parse()?;

        Ok(PAF {
            qname: qname.to_string(),
            qlen: qlen.parse()?,
            qst: qst.parse()?,
            qend: qend.parse()?,
            strand: strand.to_string(),
            tname: tname.to_string(),
            tlen: tlen.parse()?,
            tst: tst.parse()?,
            tend: tend.parse()?,
            matches: matches.parse()?,
            aln_len,
            mapq,
            cigar: cg.to_string(),
        })
    }
}

pub fn get_regions(
    mut reader_bed: Option<BufReader<File>>,
) -> Option<HashMap<String, Lapper<usize, ()>>> {
    reader_bed.as_mut().map(|input_bed| {
        let mut regions: HashMap<String, Lapper<usize, ()>> = HashMap::new();

        for rec in input_bed.lines().map_while(Result::ok) {
            let Some((ctg_name, start, end)) =
                rec.trim().split('\t').collect_tuple::<(&str, &str, &str)>()
            else {
                log::error!("Invalid BED3 line: {rec}");
                continue;
            };
            let (Ok(start), Ok(stop)) = (start.parse::<usize>(), end.parse::<usize>()) else {
                log::error!("Invalid start or end coordinate on line {rec}");
                continue;
            };
            let region = Interval {
                start,
                stop,
                val: (),
            };
            regions
                .entry(ctg_name.to_string())
                .and_modify(|r| {
                    r.insert(region.clone());
                })
                .or_insert_with(|| Lapper::new(vec![region]));
        }
        regions
    })
}

/// For writing fastas that induce errors on other contigs (ex. collapse, false dup, etc.)
pub fn write_misassembled_fasta_multiple<'a>(
    command: &Misassembly,
    fa_reader: &mut Fasta,
    fa_lengths: &HashMap<String, u64>,
    misasm_seq: (&Record, Vec<SequenceSegment>),
    other_seqs: impl Iterator<Item = &'a (&'a String, &'a u64)>,
    fa_writer: &mut Writer<Box<dyn Write>>,
) -> eyre::Result<()> {
    let (misasm_rec, misasm_seq_segments) = misasm_seq;
    match command {
        Misassembly::Collapse { .. } => {
            // Get all affected query intervals
            let qitvs = misasm_seq_segments
                .iter()
                .flat_map(|sg| {
                    let Some(qitv) = &sg.itv.val else {
                        return None;
                    };
                    let Some((qname, Some((qst, qend)))) = qitv
                        .rsplit_once(':')
                        .map(|(chrom, coords)| (chrom, coords.split_once('-')))
                    else {
                        return None;
                    };
                    let qst = qst.parse::<usize>().unwrap();
                    let qend = qend.parse::<usize>().unwrap();
                    Some(Interval {
                        start: qst,
                        stop: qend,
                        val: qname,
                    })
                })
                .fold(HashMap::new(), |mut acc, itv| {
                    acc.entry(itv.val)
                        .and_modify(|itvs: &mut Vec<Interval<usize, &str>>| itvs.push(itv.clone()))
                        .or_insert_with(|| vec![itv]);
                    acc
                });

            // Add all other intervals
            for (ctg_name, ctg_len) in other_seqs.filter(|seq| !qitvs.contains_key(seq.0.as_str()))
            {
                let record = fa_reader.fetch(ctg_name, 0, **ctg_len as u32)?;
                fa_writer.write_record(&record)?;
            }

            // subtract to get all other intervals except affected
            for (qname, itvs) in qitvs {
                let ctg_len = fa_lengths[qname];
                let unaffected_qitvs = subtract_intervals(
                    Interval {
                        start: 0,
                        stop: ctg_len as usize,
                        val: "",
                    },
                    itvs.into_iter(),
                );
                for (i, unaffected_qitv) in unaffected_qitvs.iter().enumerate() {
                    let new_ctg_name = format!("{qname}_{i}");
                    let qry_ctg_slice = fa_reader.fetch(
                        qname,
                        unaffected_qitv.start as u32,
                        unaffected_qitv.stop as u32,
                    )?;
                    let new_ctg_rec = Record::new(
                        Definition::new(new_ctg_name, None),
                        qry_ctg_slice.sequence().clone(),
                    );
                    fa_writer.write_record(&new_ctg_rec)?;
                }
            }

            // Add collapsed sequence
            write_misassembled_fasta(misasm_rec, &misasm_seq_segments, fa_writer)?;
        }
        _ => {
            // Write miassembled seq
            write_misassembled_fasta(misasm_rec, &misasm_seq_segments, fa_writer)?;
            // Then, write everything else
            for (ctg_name, ctg_len) in other_seqs {
                let record = fa_reader.fetch(ctg_name, 0, **ctg_len as u32)?;
                fa_writer.write_record(&record)?;
            }
        }
    }
    Ok(())
}

pub fn write_misassembled_fasta(
    seq: &Record,
    seqs: &[SequenceSegment],
    fa_writer: &mut Writer<Box<dyn Write>>,
) -> eyre::Result<()> {
    let mut ctg_num = 0;
    let mut records: HashMap<String, String> = HashMap::new();

    let ctg_name = str::from_utf8(seq.definition().name())?;
    let ctg_seq = str::from_utf8(seq.sequence().as_ref())?;

    for seq in seqs {
        let new_seq_slice = if matches!(
            seq.typ,
            SequenceType::Good | SequenceType::Collapse | SequenceType::FalseDuplicationContig
        ) {
            &ctg_seq[seq.itv.start..seq.itv.stop]
        } else if let Some(misassembled_sequence) = &seq.itv.val {
            misassembled_sequence.as_str()
        } else {
            continue;
        };

        // Is a break, start new contig name.
        let ctg_name = if let SequenceType::Break = seq.typ {
            ctg_num += 1;
            continue;
        } else if let SequenceType::FalseDuplicationContig = seq.typ
            && let Some(dup_seq) = &seq.itv.val
        {
            // Add duplicated contig to assembly with new name with format
            let dup_ctg_name = format!("{ctg_name}_{}-{}_dup", seq.itv.start, seq.itv.stop);
            records.insert(dup_ctg_name, dup_seq.to_owned());
            // And add original contig
            ctg_name.to_owned()
        } else if ctg_num == 0 {
            ctg_name.to_owned()
        } else {
            format!("{ctg_name}_{ctg_num}")
        };

        records
            .entry(ctg_name)
            .and_modify(|seq| seq.push_str(new_seq_slice))
            .or_insert_with(|| new_seq_slice.to_owned());
    }
    for (definition, sequence) in records.into_iter().sorted_by(|a, b| a.0.cmp(&b.0)) {
        fa_writer.write_record(&Record::new(
            Definition::new(definition, None),
            Sequence::from(sequence.into_bytes()),
        ))?;
    }
    Ok(())
}

pub fn write_misassembly_bed(
    ctg_name: &str,
    seqs: &[SequenceSegment],
    bed_writer: &mut BufWriter<File>,
) -> eyre::Result<()> {
    let new_coords = calculate_new_coords(seqs);
    for (seq, new_coords) in seqs.iter().zip(new_coords) {
        let (new_start, new_stop) = (new_coords.start, new_coords.stop);
        let color = seq.typ.as_color();
        writeln!(
            bed_writer,
            "{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t{}",
            ctg_name,
            seq.itv.start, // Original start
            seq.itv.stop,  // Original end
            seq.typ,       // Sequence type
            0,
            // No strand
            new_start, // Adjusted start
            new_stop,  // Adjusted end
            color,     // Red
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod test {
    use std::{
        fs::File,
        io::{BufRead, BufReader, BufWriter, Write},
    };

    use itertools::Itertools;
    use noodles::fasta::{
        Reader, Record, Writer,
        record::{Definition, Sequence},
    };
    use rust_lapper::{Interval, Lapper};

    use crate::{
        cli::Misassembly,
        io::{write_misassembled_fasta, write_misassembly_bed},
        misassembly::create_all_sequences,
        sequence::SequenceSegment,
    };

    fn example_seq() -> (Record, Vec<SequenceSegment>) {
        let rec = Record::new(
            Definition::new("1", None),
            Sequence::from(b"ATTATTATTGCA".to_vec()),
        );
        let itvs = create_all_sequences(
            &Misassembly::Misjoin {
                number: 2,
                length: 4,
            },
            &rec,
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
        (rec, itvs)
    }

    #[test]
    fn test_write_fa() {
        // Create misjoin
        let (rec, seqs) = example_seq();

        // Write to tempfile
        let fname = "test/test.fa";
        {
            let fh = Box::new(BufWriter::new(File::create(fname).unwrap())) as Box<dyn Write>;
            let mut writer = Writer::new(fh);
            write_misassembled_fasta(&rec, &seqs, &mut writer).unwrap()
        };
        // Check that sequence is correctly deleted.
        {
            let mut fh = Reader::new(BufReader::new(File::open(fname).unwrap()));
            let record = fh.records().next().unwrap().unwrap();
            // Remove nts from 2-6 (TATT)
            assert_eq!(
                record,
                Record::new(
                    Definition::new(rec.definition().name(), None),
                    Sequence::from("ATATTGCA".as_bytes().to_vec())
                )
            )
        };
        // Then remove.
        std::fs::remove_file(fname).unwrap();
    }

    #[test]
    fn test_write_bed() {
        let (rec, seqs) = example_seq();

        let fname = "test/test.bed";
        {
            let mut writer = BufWriter::new(File::create(fname).unwrap());
            write_misassembly_bed(str::from_utf8(rec.name()).unwrap(), &seqs, &mut writer).unwrap();
        };
        {
            let fh = BufReader::new(File::open(fname).unwrap());
            let res = fh
                .lines()
                .map_while(Result::ok)
                .map(|l| l.trim().split('\t').map(|e| e.to_owned()).collect_vec())
                .collect_vec();
            assert_eq!(
                res,
                vec![
                    vec![
                        "seq_1".to_owned(),
                        "0".to_owned(),
                        "2".to_owned(),
                        "good".to_owned(),
                        "0".to_owned(),
                        ".".to_owned(),
                        "0".to_owned(),
                        "2".to_owned(),
                        "0,0,0".to_owned()
                    ],
                    vec![
                        "seq_1".to_owned(),
                        "2".to_owned(),
                        "3".to_owned(),
                        "misjoin".to_owned(),
                        "0".to_owned(),
                        ".".to_owned(),
                        "2".to_owned(),
                        "2".to_owned(),
                        "255,0,0".to_owned()
                    ],
                    vec![
                        "seq_1".to_owned(),
                        "3".to_owned(),
                        "6".to_owned(),
                        "misjoin".to_owned(),
                        "0".to_owned(),
                        ".".to_owned(),
                        "2".to_owned(),
                        "2".to_owned(),
                        "255,0,0".to_owned()
                    ],
                    vec![
                        "seq_1".to_owned(),
                        "6".to_owned(),
                        "12".to_owned(),
                        "good".to_owned(),
                        "0".to_owned(),
                        ".".to_owned(),
                        "2".to_owned(),
                        "8".to_owned(),
                        "0,0,0".to_owned()
                    ],
                ]
            )
        }
        std::fs::remove_file(fname).unwrap();
    }
}
