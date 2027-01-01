use std::{
    fs::File,
    io::{BufWriter, Write},
    ops::Range,
    path::Path,
};

use eyre::bail;
use noodles::{
    fasta::Record,
    sam::{alignment::record::cigar::op::Kind, record::Cigar},
};
use rammap::{Aligner, Preset, Strand};
use rust_lapper::{Interval, Lapper};

use crate::{
    cli::{DEFAULT_COLLAPSE_PAF_MIN_ALN_LEN, DEFAULT_COLLAPSE_PAF_MIN_MAPQ},
    io::{PAF, read_paf},
    sequence::{SequenceSegment, SequenceType},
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

    let tname = str::from_utf8(target.name())?;
    let qname = str::from_utf8(query.name())?;

    let tseqs = vec![(tname.to_string(), target.sequence().as_ref().to_vec())];
    let qseq = query.sequence().as_ref();
    let mut aligner = Aligner::from_seqs(tseqs, Preset::Asm5);
    aligner.output_config_mut().eqx = true;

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

impl PAF {
    pub fn liftover(&self, st: usize, end: usize) -> eyre::Result<(usize, usize)> {
        let cg = Cigar::new(self.cigar.trim_prefix("cg:Z:").as_bytes());
        // If reverse, starting alignment on other end
        let mut qpos = if self.strand == "+" {
            self.qst
        } else {
            self.qlen - self.qend
        };
        let mut tpos = self.tst;
        let mut prev_qpos = None;
        let mut prev_tpos = None;
        let mut qst = None;
        let mut qend = None;

        // Clamp query to bounds of alignment
        let st = std::cmp::max(st, self.tst);
        let end = std::cmp::min(end, self.tend);

        #[inline]
        #[allow(clippy::too_many_arguments)]
        fn update_qcoords(
            prev_tpos: Option<usize>,
            prev_qpos: Option<usize>,
            tpos: usize,
            qpos: usize,
            st: usize,
            end: usize,
            qst: &mut Option<usize>,
            qend: &mut Option<usize>,
        ) {
            if let (Some(prev_tpos), Some(prev_qpos)) = (prev_tpos, prev_qpos) {
                log::debug!("t: {prev_tpos}-{tpos} | q: {prev_qpos}-{qpos} | ({st}, {end})");
                if prev_tpos <= st && st <= tpos {
                    let diff = tpos - st;
                    // Choose closest boundary to st to prevent invalid itv on next iter
                    // matches rustybam liftover out
                    let new_qpos = if qpos != prev_qpos { qpos - diff } else { qpos };
                    log::debug!("st: {st} | tpos: {tpos}* | qpos: {qpos}->{new_qpos} ({diff})");
                    *qst = Some(new_qpos)
                }
                if prev_tpos <= end && end <= tpos {
                    let diff = tpos - end;
                    let new_qpos = if qpos != prev_qpos { qpos - diff } else { qpos };
                    log::debug!("end: {end} | tpos: {tpos}* | qpos: {qpos}->{new_qpos} ({diff})");
                    *qend = Some(new_qpos);
                }
            }
        }

        for op in cg.iter() {
            let op = op?;
            let kind = op.kind();
            let len = op.len();

            update_qcoords(
                prev_tpos, prev_qpos, tpos, qpos, st, end, &mut qst, &mut qend,
            );

            if qst.is_some() && qend.is_some() {
                break;
            }
            prev_qpos = Some(qpos);
            prev_tpos = Some(tpos);

            match kind {
                Kind::Insertion => {
                    qpos += len;
                }
                Kind::Deletion => {
                    tpos += len;
                }
                Kind::SoftClip => {
                    qpos += len;
                }
                Kind::Pad | Kind::HardClip => {}
                Kind::Skip | Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    qpos += len;
                    tpos += len;
                }
            }
        }

        // case for last op
        update_qcoords(
            prev_tpos, prev_qpos, tpos, qpos, st, end, &mut qst, &mut qend,
        );

        if let (Some(mut qst), Some(mut qend)) = (qst, qend) {
            if self.strand == "-" {
                let new_qst = self.qlen - qend;
                let new_qend = self.qlen - qst;
                qst = new_qst;
                qend = new_qend;
            }
            if qst > qend {
                bail!("qend ({qend}) is less than qst ({qst})");
            }
            return Ok((qst, qend));
        }
        bail!("Could not liftover {st} and {end} to query coordinates. ({qst:?}-{qend:?})")
    }
}

/// * Approach is similar to [HMM-Flagger](https://pmc.ncbi.nlm.nih.gov/articles/PMC12991106/)'s Falsifier script
pub fn create_collapse(
    regions: impl Iterator<Item = Interval<usize, Range<usize>>>,
    range_regions: Lapper<usize, &PAF>,
) -> eyre::Result<Vec<SequenceSegment>> {
    // Sequence segment should be interval where will be collapsed
    // Need to delete other interval
    let mut segments = vec![];
    for region in regions {
        let st = region.val.start;
        let end = region.val.end;
        let Some(itv_paf) = range_regions.find(st, end).next() else {
            unreachable!("Should not have interval without PAF record")
        };
        let paf = itv_paf.val;
        // Liftover tst and tend to qst and qend
        let lo = paf.liftover(st, end);
        let qname = &paf.qname;
        let Ok((qst, qend)) = lo else {
            log::warn!(
                "Failed to liftover ({st}, {end}) for {paf:?}: {}",
                lo.unwrap_err()
            );
            continue;
        };
        segments.push(SequenceSegment {
            typ: SequenceType::Collapse,
            itv: Interval {
                start: st,
                stop: end,
                val: Some(format!("{qname}:{qst}-{qend}")),
            },
        });
    }
    Ok(segments)
}

#[cfg(test)]
mod tests {
    use std::str::FromStr;

    use crate::io::PAF;
    // Example alignment
    // 14-18         XXXXX
    // 0123456789012345567890....
    // ACTGACTGAAACTGAC-TAGA
    // ------------||||I|D||
    //             TGACGT-AC
    //           01234567789 (forward)
    //               XXXXX
    //             98765433210 (reverse)
    //
    // from rustybam liftover
    // https://github.com/vollgerlab/rustybam/blob/617f61a4a08b10cbed10af97c74bcc72ad13cd0d/src/liftover.rs#L321
    const FWD_PAF: &str = "Q	10	2	10	+	T	40	12	20	3	9	60	cg:Z:4M1I1=1D2=";
    const REV_PAF: &str = "Q	10	2	10	-	T	40	12	20	3	9	60	cg:Z:4M1I1=1D2=";
    const INPUT: [(usize, usize); 6] = [(14, 15), (14, 18), (12, 20), (12, 30), (5, 20), (5, 30)];

    #[test]
    fn test_liftover_fwd() {
        let paf = PAF::from_str(FWD_PAF).unwrap();
        let exp = [(4, 5), (4, 8), (2, 10), (2, 10), (2, 10), (2, 10)];
        for (i, e) in INPUT.iter().zip(exp) {
            let res = paf.liftover(i.0, i.1).unwrap();
            assert_eq!(res, e);
        }
    }
    #[test]
    fn test_liftover_rev() {
        let paf = PAF::from_str(REV_PAF).unwrap();
        let exp = [(7, 8), (4, 8), (2, 10), (2, 10), (2, 10), (2, 10)];
        for (i, e) in INPUT.iter().zip(exp) {
            let res = paf.liftover(i.0, i.1).unwrap();
            assert_eq!(res, e);
        }
    }

    #[test]
    fn test_liftover_boundary_case() {
        let paf = PAF {
            qname: "chr10_PATERNAL:37652706-43850065:1-6197360".to_string(),
            qlen: 6197360,
            qst: 2628258,
            qend: 2639843,
            strand: "+".to_string(),
            tname: "chr10_MATERNAL:37636679-44078637:1-6441959".to_string(),
            tlen: 6441959,
            tst: 2633349,
            tend: 2660205,
            matches: 11397,
            aln_len: 26859,
            mapq: 60,
            cigar: "cg:Z:43=1X47=1X2=2X48=1X111=1X35=1X5=1X35=1X2=1X109=1X96=2X66=1X13=1X49=1X113=2X3=1X57=1X127=1X12=1X9=1X23=1X70=1X56=1X70=1X17=1X29=1X48=1X31=1X32=1X1=1X8=1X1=1X19=1X12=1X2=1X5=1X42=1X2=1X2=1X6=1X56=1X56=1X39=1X7=1X114=1X61=1X108=1X2=1X8=1X10=1D55=1X16=1X15=1X212=1020D33=1X30=1X20=1X37=1X53=1X10=1X1=1X13=1X205=1X28=1X18=1X69=1X21=1X17=1X24=1X51=1X22=1X58=1X43=1X45=1X42=1X61=1X102=1X200=1X76=1X76=1X88=1019D96=1X124=1X146=1X128=1X46=1X39=1X58=1X224=1X9=1X36=1X76=1X58=1X12=1X69=1X139=1X9=1X442=1X7=1X124=1X127=1X20=1X54=1X48=1X18=1X6=1X2=2X52=1X8=2D50=1X36=1X8=2X9=2X1=1X7=1X2=1X311=1X56=1X96=1X17=1X66=1X127=1X46=1X11=1X6=1X46=1X12=1X13=1X35=1357D368=1D105=1X127=1X154=1X443=1X71=1I30=338D10=1X21=1X212=1X97=1X84=1X174=1X127=1X57=1X81=1X160=1X137=1X8=1X28=1X86=1X3=1X65=1X14=1X110=1X266=1X33=2D96=1X307=1X28=1X47=1X190=1X9=1X117=1X6=1X37=1X72=1X55=2X81=1X57=1X26=1X32=1X26=1X68=2I2=1X3=1X6=1X3=1X13=1X21=1X2=1X4=1X46=1X22=1X48=1X7=11534D2=1X37=1X5=1X34=1X25=".to_string(),
        };
        let res = paf.liftover(2645129, 2650129).unwrap();

        assert_eq!(res, (2636483, 2639736));
    }
}
