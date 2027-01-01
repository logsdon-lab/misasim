use std::{
    fs::File,
    io::{BufWriter, Write},
    ops::Range,
    path::Path,
};

use eyre::ContextCompat;
use noodles::{fasta::Record, sam::record::Cigar};
use rammap::{Aligner, Preset, Strand};
use rust_lapper::{Interval, Lapper};

use crate::{
    cli::{DEFAULT_COLLAPSE_PAF_MIN_ALN_LEN, DEFAULT_COLLAPSE_PAF_MIN_MAPQ},
    io::{read_paf, PAF},
    sequence::SequenceSegment,
};

pub fn align_seq(target: &Record, query: &Record, outfile: &Path) -> eyre::Result<Vec<PAF>> {
    if outfile.exists() {
        log::info!("Reading mappings from existing PAF file, {outfile:?}");
        let mappings = read_paf(outfile)?;
        assert!(!mappings.is_empty(), "Read no PAF records from {outfile:?}");
        return Ok(mappings);
    }
    let mut writer = BufWriter::new(File::create(outfile)?);
    let mut mappings = vec![];

    let seqs = vec![(
        String::from_utf8(target.name().to_vec())?,
        target.sequence().as_ref().to_vec(),
    )];
    let mut aligner = Aligner::from_seqs(seqs, Preset::Asm5);
    aligner.output_config_mut().eqx = true;

    let qname = str::from_utf8(query.name())?;
    let qseq = query.sequence().as_ref();

    let mut map_res = aligner.map_seq(qname, qseq);
    map_res.mappings.retain(|mapping| {
        mapping.is_primary
            && mapping.mapq >= DEFAULT_COLLAPSE_PAF_MIN_MAPQ
            && mapping.block_len >= DEFAULT_COLLAPSE_PAF_MIN_ALN_LEN
    });
    for aln in &map_res.mappings {
        let strand = match aln.strand {
            Strand::Forward => '+',
            Strand::Reverse => '-',
        };
        let paf = PAF {
            qname: qname.to_string(),
            qlen: qseq.len(),
            qst: aln.query_start,
            qend: aln.query_end,
            strand: strand.to_string(),
            tname: aln.target_name.to_string(),
            tlen: aln.target_len,
            tst: aln.target_start,
            tend: aln.target_end,
            matches: aln.matches,
            aln_len: aln.block_len,
            mapq: aln.mapq,
            cigar: aln.cigar.as_ref().unwrap().to_string(),
        };
        mappings.push(paf);

        // https://github.com/jwanglab/rammap/blob/c1a0b2574445cd78e904d7e90f46b1eb2183ecbc/rammap-core/examples/simple_align.rs#L48
        writeln!(
            &mut writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tcg:Z:{}",
            qname,
            qseq.len(),
            aln.query_start,
            aln.query_end,
            strand,
            aln.target_name,
            aln.target_len,
            aln.target_start,
            aln.target_end,
            aln.matches,
            aln.block_len,
            aln.mapq,
            aln.cigar.as_ref().unwrap()
        )?;
    }

    Ok(mappings)
}

pub fn liftover(
    cg: Cigar,
    qpos: usize,
    tpos: usize,
    st: usize,
    end: usize,
    is_query: bool,
) -> eyre::Result<()> {
    let mut qpos = 0;
    let mut tpos = 0;
    for op in cg.iter() {
        let op = op?;
        // match op.kind() {
        //     Kind::Match => todo!(),
        //     Kind::Insertion => todo!(),
        //     Kind::Deletion => todo!(),
        //     Kind::Skip => todo!(),
        //     Kind::SoftClip => todo!(),
        //     Kind::HardClip => todo!(),
        //     Kind::Pad => todo!(),
        //     Kind::SequenceMatch => todo!(),
        //     Kind::SequenceMismatch => todo!(),
        // }
    }

    Ok(())
}

pub fn create_collapse(
    rec: &Record,
    regions: impl Iterator<Item = Interval<usize, Range<usize>>>,
    range_regions: Lapper<usize, &PAF>,
) -> eyre::Result<Vec<SequenceSegment>> {
    let name = rec.name();
    // Sequence segment should be interval where will be collapsed
    // Need to delete other interval
    let segments = vec![];
    for region in regions {
        let st = region.val.start;
        let end = region.val.end;
        let Some(itv_paf) = range_regions.find(st, end).next() else {
            unreachable!("Should not have interval without PAF record")
        };
        let paf = itv_paf.val;

        let is_query = name != paf.tname.as_bytes();
        let cigar = paf
            .cigar
            .strip_prefix("cg:Z:")
            .with_context(|| format!("Invalid cigar: {}", paf.cigar))?;
        let cigar = Cigar::new(cigar.as_bytes());

        liftover(cigar, paf.qst, paf.tst, st, end, is_query)?;
        eprintln!("{region:?}");
    }
    todo!();
    Ok(segments)
}
