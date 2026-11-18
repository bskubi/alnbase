//! Resolve mate overlap in a fragment, including a fragment that is chimeric.
//!
//! A sequenced fragment is one linear molecule. R1 reads it from one end, R2
//! from the other, and a chimeric aligner may split either read across loci.
//! Where the two reads reach far enough to meet, the same bases of the fragment
//! were read twice. One mate keeps its copy; the other mate's copy is
//! soft-clipped, so a downstream count sees each base once.
//!
//! # Finding the overlap
//!
//! The overlap is a 3' stretch of both reads, so the mate that gives up its
//! copy loses a suffix: everything from one base through its 3' end. The rule
//! that finds that base is stated for R1 kept and R2 clipped; `--keep r2` swaps
//! the two.
//!
//! 1. A base of R2 is *pairable* when it is aligned to the same reference
//!    position as a base of R1, on the opposite strand. The mates read opposite
//!    strands of the fragment, so their records covering one fragment base
//!    always disagree about orientation.
//! 2. Take R2's pairable base nearest its 5' end, and its partner in R1. If R1
//!    has more than one, take the one nearest R1's 3' end.
//! 3. From there, step R2 toward its 5' end and R1 toward its 3' end, one base
//!    at a time, while the two bases read as copies of one fragment base. This
//!    carries the edge through bases the aligner clipped, such as a junction
//!    tail at R1's 3' end. It stops at a disagreement or at the end of either
//!    read.
//! 4. Clip R2 from where it stopped through its 3' end, in every record of R2.
//!
//! The rule uses no base qualities and refuses nothing. A pair with no pairable
//! base has no overlap.
//!
//! # Known limits
//!
//! - **A locus read twice in one molecule** (sister chromatids, homologues,
//!   `A→B→A` concatemers). If R2's copy of the locus lies outside the overlap
//!   and R1 also read the locus, that copy is pairable, so R2 is clipped from
//!   it. Bases only R2 read are lost; none is counted twice.
//! - **A disagreement in a clipped tail** stops step 3 early, for example a
//!   sequencing error at R1's 3' end. The R2 bases left unclipped copy R1 bases
//!   the aligner did not align, which give no calls, so nothing is counted
//!   twice.
//! - **No pairable bases**, when the overlap is wholly in clipped bases or the
//!   mates were placed on different copies of a repeat. The pair is left alone.
//!
//! # Three coordinate systems
//!
//! | system | domain | definition |
//! |---|---|---|
//! | query index `q` | one record | offset into SEQ as stored, reference-forward |
//! | end index `e` | one read end | offset from the 5' base of the original read |
//! | fragment index `f` | the template | offset along the molecule, 5'→3' on the R1 strand |
//!
//! A tool of this class usually fails because it confuses these three. `e` is
//! what connects them. The code recovers `e` for each record from the clip
//! operations, and `e` is what puts a hard-clipped supplementary and its
//! primary into one coordinate system. A base at R1 end index `e1` and one at
//! R2 end index `e2` are the same fragment base exactly when
//! `e1 + e2 + 1 = L`, the fragment length.
//!
//! Everything here is pure. `overlap_apply` applies a plan to real records. The
//! two are separate, because the reasoning is then easy to test on its own.

use std::collections::HashMap;

use crate::seq::Seq;

// ---------------------------------------------------------------------------
// Input ordering
// ---------------------------------------------------------------------------

/// How a file's records are arranged, as far as this tool cares.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Grouping {
    /// `SO:queryname` -- sorted by name.
    Sorted,
    /// `GO:query` -- grouped by name but not sorted. What `samtools collate`
    /// produces, and much cheaper than a full sort, which matters when the
    /// input is a pipe.
    Collated,
}

/// Check that every alignment of a template will arrive together.
///
/// Pure, and given the header text rather than a file, because the string
/// handling is the part most likely to be subtly wrong and this way it can be
/// tested. Grouping is a correctness requirement: on ungrouped input the tool
/// would resolve the few templates that happen to be adjacent and miss the
/// rest, which is a near-no-op that looks like success.
pub fn check_grouping(header_text: &str) -> Result<Grouping, String> {
    let hd = header_text.lines().find(|l| l.starts_with("@HD"));
    let Some(hd) = hd else {
        return Err(
            "no @HD line, so the record order cannot be verified. Group by name first: \
             `samtools collate -O in.bam | ...`"
                .to_string(),
        );
    };
    let field = |k: &str| {
        hd.split('\t')
            .find_map(|f| f.strip_prefix(k).map(|v| v.trim().to_string()))
    };
    // GO wins: a collated file is legitimately SO:unsorted.
    if field("GO:").as_deref() == Some("query") {
        return Ok(Grouping::Collated);
    }
    match field("SO:").as_deref() {
        Some("queryname") => Ok(Grouping::Sorted),
        Some(other) => Err(format!(
            "records are ordered by {other}, so a template's alignments are not adjacent. \
             Group by name first: `samtools collate -O in.bam | ...`, or \
             `samtools sort -n`."
        )),
        None => Err(
            "the @HD line declares neither SO: nor GO:, so the record order cannot be \
             verified. Group by name first: `samtools collate -O in.bam | ...`"
                .to_string(),
        ),
    }
}

// ---------------------------------------------------------------------------
// CIGAR
// ---------------------------------------------------------------------------

/// A CIGAR operation. `H` and `P` are kept, because a real supplementary record
/// is usually hard-clipped and the leading `H` is what says where its bases sit
/// in the read.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CigarOp {
    M(u32),
    I(u32),
    D(u32),
    N(u32),
    S(u32),
    H(u32),
    P(u32),
}

impl CigarOp {
    pub fn len(self) -> usize {
        match self {
            CigarOp::M(n)
            | CigarOp::I(n)
            | CigarOp::D(n)
            | CigarOp::N(n)
            | CigarOp::S(n)
            | CigarOp::H(n)
            | CigarOp::P(n) => n as usize,
        }
    }
    /// True when the operation advances the position in the read.
    pub fn consumes_query(self) -> bool {
        matches!(self, CigarOp::M(_) | CigarOp::I(_) | CigarOp::S(_))
    }
    /// True when the operation is present in the record's SEQ field. `H` is
    /// not.
    pub fn in_seq(self) -> bool {
        self.consumes_query()
    }
    /// True when the operation carries an observed base placed on the
    /// reference. `S` does not.
    pub fn is_aligned(self) -> bool {
        matches!(self, CigarOp::M(_) | CigarOp::I(_))
    }
    fn with_len(self, n: usize) -> CigarOp {
        let n = n as u32;
        match self {
            CigarOp::M(_) => CigarOp::M(n),
            CigarOp::I(_) => CigarOp::I(n),
            CigarOp::D(_) => CigarOp::D(n),
            CigarOp::N(_) => CigarOp::N(n),
            CigarOp::S(_) => CigarOp::S(n),
            CigarOp::H(_) => CigarOp::H(n),
            CigarOp::P(_) => CigarOp::P(n),
        }
    }
}

/// Full original read length, including bases this record hard-clipped away.
///
/// This is the `len1`/`len2` of the estimator, and it must be the *whole* read:
/// not the aligned span, and not the union of the records' aligned spans. At a
/// ligation junction a few bases of reconstructed sequence often align to
/// neither side and sit in a query gap between records; counting only aligned
/// bases would shorten the read and shift every fragment index past the
/// junction.
pub fn read_length(cigar: &[CigarOp]) -> usize {
    cigar
        .iter()
        .filter(|o| o.consumes_query() || matches!(o, CigarOp::H(_)))
        .map(|o| o.len())
        .sum()
}

// ---------------------------------------------------------------------------
// Alignments
// ---------------------------------------------------------------------------

/// The byte htslib stores for every quality of a record whose QUAL is `*`.
pub const QUAL_MISSING: u8 = 0xff;

/// One alignment record, reduced to what planning needs.
#[derive(Clone, Debug)]
pub struct Aln {
    /// Index of the record within the template, for matching plans back up.
    pub id: usize,
    pub is_r1: bool,
    pub is_reverse: bool,
    pub is_supplementary: bool,
    /// This record's own mapping quality. The overlap frequently falls on a
    /// low-MAPQ supplementary, so the covering record's MAPQ is the one that
    /// matters and the primary's would invert the decision.
    pub mapq: u8,
    pub tid: i32,
    /// 0-based leftmost aligned reference position.
    pub pos: i64,
    pub cigar: Vec<CigarOp>,
    /// The record's own SEQ, reference-forward. Indexed from its first
    /// non-hard-clipped base.
    pub seq: Vec<Seq>,
}

impl Aln {
    pub fn read_length(&self) -> usize {
        read_length(&self.cigar)
    }
    /// Aligned query bases: `M` and `I`.
    pub fn query_len(&self) -> usize {
        self.cigar
            .iter()
            .filter(|o| o.is_aligned())
            .map(|o| o.len())
            .sum()
    }
    /// Bases present in SEQ: `M`, `I` and `S`.
    pub fn seq_len(&self) -> usize {
        self.cigar.iter().filter(|o| o.in_seq()).map(|o| o.len()).sum()
    }
    /// Leading hard clip, which is the offset between SEQ indices and
    /// reference-forward read offsets.
    fn lead_hard(&self) -> usize {
        self.cigar
            .iter()
            .take_while(|o| matches!(o, CigarOp::H(_)))
            .map(|o| o.len())
            .sum()
    }

    /// End index of a SEQ index: its offset from the 5' base of the read.
    ///
    /// SEQ is stored reference-forward, so on a reverse-strand record the SEQ
    /// index runs opposite to the order the bases came off the sequencer. This
    /// inversion is the whole of the strand handling; nothing else in the
    /// module needs to know about orientation except the pairing rule.
    pub fn end_index(&self, s: usize) -> usize {
        let fs = s + self.lead_hard();
        if self.is_reverse {
            self.read_length().saturating_sub(1).saturating_sub(fs)
        } else {
            fs
        }
    }

    /// End index of this record's 5'-most base, i.e. where its segment starts
    /// in the read. On a reverse record that is the far end of SEQ.
    pub fn end_offset(&self) -> usize {
        if self.is_reverse {
            self.read_length()
                .saturating_sub(self.lead_hard())
                .saturating_sub(self.seq_len())
        } else {
            self.lead_hard()
        }
    }

    /// `(SEQ index, aligned, reference position)` for every base in SEQ.
    ///
    /// `S` bases appear with `aligned = false`: they are observations, but not
    /// placed ones. `I` bases appear as aligned with no reference position —
    /// which is exactly right, because fragment indices pair them up with their
    /// twin on the other mate for free, with no insertion-anchor bookkeeping.
    fn seq_map(&self) -> Vec<(bool, Option<i64>)> {
        let mut out = Vec::with_capacity(self.seq_len());
        let mut r = self.pos;
        for op in &self.cigar {
            match *op {
                CigarOp::M(n) => {
                    for k in 0..n as i64 {
                        out.push((true, Some(r + k)));
                    }
                    r += n as i64;
                }
                CigarOp::I(n) => {
                    for _ in 0..n {
                        out.push((true, None));
                    }
                }
                CigarOp::S(n) => {
                    for _ in 0..n {
                        out.push((false, None));
                    }
                }
                CigarOp::D(n) | CigarOp::N(n) => r += n as i64,
                CigarOp::H(_) | CigarOp::P(_) => {}
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Per-end model
// ---------------------------------------------------------------------------

/// One observed base, located in the read rather than in a record.
#[derive(Clone, Copy, Debug)]
struct Base {
    /// Index into the `alns` slice.
    rec: usize,
    /// SEQ index within that record.
    seq: usize,
    aligned: bool,
    refpos: Option<(i32, i64)>,
    reverse: bool,
    mapq: u8,
}

/// One read end, assembled from all of its records into read coordinates.
struct End {
    /// Full original read length. Every record agrees on this via its clips.
    len: usize,
    /// Indexed by end index; `None` where no record covers that base.
    bases: Vec<Option<Base>>,
    /// Records disagreed about the read length.
    inconsistent: bool,
}

impl End {
    fn base(&self, e: usize) -> Option<&Base> {
        self.bases.get(e).and_then(|b| b.as_ref())
    }
}

/// Assemble one end's records into read coordinates.
///
/// Where two records of the same end claim the same base — which happens at a
/// junction the aligner split ambiguously — the claim is resolved in favour of
/// a placed base over an unplaced one, then higher MAPQ, then the earlier
/// record, so the result does not depend on input order.
fn build_end(alns: &[Aln], want_r1: bool, tolerance: usize) -> End {
    let idx: Vec<usize> = (0..alns.len()).filter(|&i| alns[i].is_r1 == want_r1).collect();
    if idx.is_empty() {
        return End { len: 0, bases: Vec::new(), inconsistent: false };
    }
    let lens: Vec<usize> = idx.iter().map(|&i| alns[i].read_length()).collect();
    let len = *lens.iter().max().unwrap();
    let inconsistent = len - lens.iter().min().unwrap() > tolerance;

    let mut bases: Vec<Option<Base>> = vec![None; len];
    for &i in &idx {
        let a = &alns[i];
        for (s, (aligned, rp)) in a.seq_map().into_iter().enumerate() {
            let e = a.end_index(s);
            if e >= len {
                continue;
            }
            let cand = Base {
                rec: i,
                seq: s,
                aligned,
                refpos: rp.map(|p| (a.tid, p)),
                reverse: a.is_reverse,
                mapq: a.mapq,
            };
            match &bases[e] {
                None => bases[e] = Some(cand),
                Some(prev) => {
                    let better = (cand.aligned, cand.mapq) > (prev.aligned, prev.mapq);
                    if better {
                        bases[e] = Some(cand);
                    }
                }
            }
        }
    }
    End { len, bases, inconsistent }
}

// ---------------------------------------------------------------------------
// Options
// ---------------------------------------------------------------------------

/// Which end keeps its copy of the overlap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Keep {
    R1,
    R2,
}

#[derive(Clone, Debug)]
pub struct Options {
    /// Permitted disagreement between a read's records about its length.
    pub length_tolerance: usize,
    pub keep: Keep,
    /// Hard-clip rather than soft-clip the discarded copy.
    pub hard_clip: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self { length_tolerance: 0, keep: Keep::R1, hard_clip: false }
    }
}

// ---------------------------------------------------------------------------
// The plan
// ---------------------------------------------------------------------------

/// What to do to one record.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RecordPlan {
    pub id: usize,
    /// Aligned query bases to clip from the start of the alignment.
    pub clip_front: usize,
    /// ... and from the end.
    pub clip_back: usize,
    /// Make the resulting clips hard rather than soft.
    pub hard_front: bool,
    pub hard_back: bool,
    /// Nothing aligned survives.
    pub drop: bool,
    /// This supplementary becomes the end's primary alignment, because the
    /// end's primary was dropped and this is its 5'-most survivor. The writer
    /// puts this alignment on the dropped primary's record, so the read keeps
    /// exactly one primary line and its whole sequence.
    pub promote: bool,
}

impl RecordPlan {
    pub fn is_empty(&self) -> bool {
        self.clip_front == 0 && self.clip_back == 0 && !self.drop && !self.promote
    }
}

/// A resolved template's numbers, which become its tags.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Resolution {
    /// The fragment length implied by where the clip starts: the clipped
    /// mate's first clipped base and its partner on the kept mate are one
    /// fragment base.
    pub l: usize,
    /// Bases of the clipped mate's read from the clip through its 3' end.
    pub overlap: usize,
    pub kept_r1: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Verdict {
    /// No base of the discarded mate is pairable, or the template is
    /// single-ended.
    NoOverlap,
    Resolved(Resolution),
    /// One read's records disagreed about its length, so end indices are not
    /// trustworthy. Left alone.
    InconsistentLength,
}

#[derive(Clone, Debug, Default)]
pub struct Counts {
    pub bases_clipped: u64,
    pub bases_hard_clipped: u64,
    pub records_dropped: u64,
}

#[derive(Clone, Debug)]
pub struct Outcome {
    pub plans: Vec<RecordPlan>,
    pub verdict: Verdict,
    pub counts: Counts,
}

impl Default for Outcome {
    fn default() -> Self {
        Self { plans: Vec::new(), verdict: Verdict::NoOverlap, counts: Counts::default() }
    }
}

// ---------------------------------------------------------------------------
// Planning
// ---------------------------------------------------------------------------

/// Plan the resolution of one template's alignments.
///
/// `alns` is every primary and supplementary record for one query name.
/// Secondary alignments must not be included: a secondary is the *same bases*
/// placed elsewhere, an alternative hypothesis, so deduplicating it against the
/// primary is meaningless -- they were never both true.
pub fn plan(alns: &[Aln], opts: &Options) -> Outcome {
    let mut out = Outcome {
        plans: alns.iter().map(|a| RecordPlan { id: a.id, ..Default::default() }).collect(),
        ..Default::default()
    };
    decide(&mut out, alns, opts);
    // Every path through `decide` lands here. `finish` drops records and hands
    // a dropped primary's flag to a survivor, so an exit that skipped it would
    // emit a template with no primary -- invisible until some downstream tool
    // that reads primaries only came up short.
    finish(&mut out, alns);
    out
}

/// Fill in `out`'s verdict and per-record edits. See the module documentation.
fn decide(out: &mut Outcome, alns: &[Aln], opts: &Options) {
    let r1 = build_end(alns, true, opts.length_tolerance);
    let r2 = build_end(alns, false, opts.length_tolerance);
    if r1.len == 0 || r2.len == 0 {
        return; // single-ended: nothing to pair against
    }
    if r1.inconsistent || r2.inconsistent {
        out.verdict = Verdict::InconsistentLength;
        return;
    }
    let keep_r1 = opts.keep == Keep::R1;
    let (kept, lost) = if keep_r1 { (&r1, &r2) } else { (&r2, &r1) };

    // Steps 1 and 2: the discarded mate's pairable base nearest its 5' end.
    let Some((mut d, mut k)) = edge(kept, lost) else {
        return;
    };
    // Step 3: toward the discarded mate's 5' end and the kept mate's 3' end.
    while d > 0 && k + 1 < kept.len && copies(alns, kept.base(k + 1), lost.base(d - 1)) {
        d -= 1;
        k += 1;
    }
    // Step 4.
    clip_end(out, alns, !keep_r1, lost.len, d, opts);
    out.verdict = Verdict::Resolved(Resolution { l: d + k + 1, overlap: lost.len - d, kept_r1: keep_r1 });
}

/// The discarded mate's pairable base nearest its 5' end, as `(its end index,
/// its partner's end index on the kept mate)`.
fn edge(kept: &End, lost: &End) -> Option<(usize, usize)> {
    let mut at: HashMap<(i32, i64), Vec<(usize, bool)>> = HashMap::new();
    for (e, b) in kept.bases.iter().enumerate() {
        if let Some(Base { refpos: Some(rp), reverse, .. }) = b {
            at.entry(*rp).or_default().push((e, *reverse));
        }
    }
    lost.bases.iter().enumerate().find_map(|(d, b)| {
        let b = b.as_ref()?;
        let partner = at
            .get(&b.refpos?)?
            .iter()
            .filter(|(_, reverse)| *reverse != b.reverse)
            .map(|(k, _)| *k)
            .max()?;
        Some((d, partner))
    })
}

/// True when two bases, one per mate, read as copies of one fragment base.
///
/// The mates read opposite strands, so in the order each was sequenced their
/// bases are complements. SEQ is stored reference-forward, so a reverse
/// record's base is complemented first to get it as sequenced. A base no record
/// holds, or an ambiguous call, is not a copy of anything.
fn copies(alns: &[Aln], kept: Option<&Base>, lost: Option<&Base>) -> bool {
    let (Some(a), Some(b)) = (kept, lost) else {
        return false;
    };
    let as_read = |x: &Base| {
        let s = alns[x.rec].seq[x.seq];
        if x.reverse { s.complement() } else { s }
    };
    let (x, y) = (as_read(a), as_read(b));
    !x.is_empty() && !x.is_ambiguous() && x == y.complement()
}

/// Clip every base at or past end index `from` on one read end.
///
/// Selection is by which read the record belongs to, not by whether it won any
/// bases in `build_end`. Two records of one read can claim the same read bases
/// at a junction the aligner split ambiguously; `build_end` keeps one per base,
/// but the loser is still in the file still carrying its copy, and a record
/// wholly contained in another would otherwise keep the overlap the rest of the
/// read just gave up.
fn clip_end(out: &mut Outcome, alns: &[Aln], is_r1: bool, len: usize, from: usize, opts: &Options) {
    if from >= len {
        return;
    }
    for i in (0..alns.len()).filter(|&i| alns[i].is_r1 == is_r1) {
        let a = &alns[i];
        let map = a.seq_map();
        let (mut front, mut back) = (0usize, 0usize);
        for (s, (aligned, _)) in map.iter().enumerate() {
            if !aligned {
                continue;
            }
            if a.end_index(s) >= from {
                // End index runs opposite to SEQ index on a reverse record, so
                // a suffix of the read is a prefix of SEQ.
                if a.is_reverse {
                    front += 1;
                } else {
                    back += 1;
                }
            }
        }
        add_clip(&mut out.plans[i], a, front, back, opts);
    }
}

fn add_clip(p: &mut RecordPlan, a: &Aln, front: usize, back: usize, opts: &Options) {
    p.clip_front = p.clip_front.max(front);
    p.clip_back = p.clip_back.max(back);
    if front > 0 && opts.hard_clip {
        p.hard_front = true;
    }
    if back > 0 && opts.hard_clip {
        p.hard_back = true;
    }
    if p.clip_front + p.clip_back >= a.query_len() {
        p.drop = true;
        p.clip_front = 0;
        p.clip_back = 0;
        p.hard_front = false;
        p.hard_back = false;
    }
}

/// Promote a survivor for a dropped primary, and total up the plans.
fn finish(out: &mut Outcome, alns: &[Aln]) {
    // A read whose primary was dropped hands its place to the 5'-most survivor,
    // so the read keeps exactly one primary line (see `overlap_apply::graft`).
    for want_r1 in [true, false] {
        let of_end: Vec<usize> =
            (0..alns.len()).filter(|&i| alns[i].is_r1 == want_r1).collect();
        let primary_gone = of_end
            .iter()
            .any(|&i| !alns[i].is_supplementary && out.plans[i].drop);
        if !primary_gone {
            continue;
        }
        let survivor = of_end
            .iter()
            .filter(|&&i| !out.plans[i].drop && alns[i].is_supplementary)
            .min_by_key(|&&i| alns[i].end_offset());
        if let Some(&i) = survivor {
            out.plans[i].promote = true;
        }
    }

    for p in &out.plans {
        // Hard-clipped bases are a subset of clipped ones, counted per side:
        // a record can be soft-clipped at one end and hard-clipped at the other.
        out.counts.bases_clipped += (p.clip_front + p.clip_back) as u64;
        out.counts.bases_hard_clipped += (p.hard_front as u64) * p.clip_front as u64
            + (p.hard_back as u64) * p.clip_back as u64;
        out.counts.records_dropped += p.drop as u64;
    }
}

// ---------------------------------------------------------------------------
// Applying clips to a CIGAR
// ---------------------------------------------------------------------------

/// Soft-clip `front` and `back` aligned query bases, returning the new CIGAR
/// and reference start.
///
/// Clipping from the front moves POS: the alignment now begins further along
/// the reference by however many reference bases were removed. Clipping from
/// the back does not. Getting that wrong shifts every downstream coordinate
/// silently, so it is the single thing here most worth testing.
pub fn reclip(cigar: &[CigarOp], pos: i64, front: usize, back: usize) -> (Vec<CigarOp>, i64) {
    let mut ops: Vec<CigarOp> = cigar.to_vec();
    let mut pos = pos;

    if front > 0 {
        let (o, moved) = eat(&ops, front);
        ops = o;
        pos += moved as i64;
    }
    if back > 0 {
        // Reversing is the whole of the direction handling: `eat` always works
        // from the head of the list it is given.
        ops.reverse();
        let (o, _) = eat(&ops, back);
        ops = o;
        ops.reverse();
    }

    // An alignment may not begin or end with a deletion: it would assert a
    // reference gap adjacent to nothing. Clipping routinely exposes one, and it
    // sits *inside* the clip, so the search has to look past H and S.
    let clip = |o: &CigarOp| matches!(o, CigarOp::H(_) | CigarOp::S(_));
    loop {
        let Some(i) = ops.iter().position(|o| !clip(o)) else { break };
        match ops[i] {
            CigarOp::D(n) | CigarOp::N(n) => {
                pos += n as i64;
                ops.remove(i);
            }
            CigarOp::P(_) => {
                ops.remove(i);
            }
            _ => break,
        }
    }
    loop {
        let Some(i) = ops.iter().rposition(|o| !clip(o)) else { break };
        if matches!(ops[i], CigarOp::D(_) | CigarOp::N(_) | CigarOp::P(_)) {
            ops.remove(i);
        } else {
            break;
        }
    }

    (merge(&ops), pos)
}

/// Convert the outermost soft clip at one or both ends into a hard clip.
///
/// Returns the new operations and how many SEQ bases to remove from the front
/// and the back, so the caller can keep SEQ and QUAL in step with the CIGAR.
pub fn harden(ops: &[CigarOp], front: bool, back: bool) -> (Vec<CigarOp>, usize, usize) {
    let mut ops = ops.to_vec();
    let mut cut = (0usize, 0usize);
    if front {
        if let Some(i) = ops.iter().position(|o| !matches!(o, CigarOp::H(_))) {
            if let CigarOp::S(n) = ops[i] {
                cut.0 = n as usize;
                ops[i] = CigarOp::H(n);
            }
        }
    }
    if back {
        if let Some(i) = ops.iter().rposition(|o| !matches!(o, CigarOp::H(_))) {
            if let CigarOp::S(n) = ops[i] {
                cut.1 = n as usize;
                ops[i] = CigarOp::H(n);
            }
        }
    }
    (merge(&ops), cut.0, cut.1)
}

/// Convert the first `n` aligned query bases into soft clip, reporting how many
/// reference bases were given up.
///
/// Always works from the head of the list. Clipping the other end is done by
/// reversing before and after, so there is one implementation and no direction
/// to get wrong twice.
fn eat(ops: &[CigarOp], n: usize) -> (Vec<CigarOp>, usize) {
    let mut left = n;
    let mut moved = 0usize;
    let mut out: Vec<CigarOp> = Vec::with_capacity(ops.len() + 2);
    let mut clipped = 0usize;

    for op in ops {
        if left == 0 {
            out.push(*op);
            continue;
        }
        match *op {
            CigarOp::H(_) => out.push(*op),
            CigarOp::S(k) => {
                // Already unaligned; carry it into the new clip.
                clipped += k as usize;
            }
            CigarOp::M(k) => {
                let take = (k as usize).min(left);
                clipped += take;
                moved += take;
                left -= take;
                if (k as usize) > take {
                    out.push(CigarOp::M(k - take as u32));
                }
            }
            CigarOp::I(k) => {
                let take = (k as usize).min(left);
                clipped += take;
                left -= take;
                if (k as usize) > take {
                    out.push(CigarOp::I(k - take as u32));
                }
            }
            CigarOp::D(k) | CigarOp::N(k) => {
                // Between clipped bases, so it is removed with them; but only
                // while still clipping, or it would swallow a real deletion.
                moved += k as usize;
            }
            CigarOp::P(_) => {}
        }
    }

    if clipped > 0 {
        // After any hard clip, which stays outermost.
        let at = out.iter().take_while(|o| matches!(o, CigarOp::H(_))).count();
        out.insert(at, CigarOp::S(clipped as u32));
    }
    (out, moved)
}

/// Collapse adjacent operations of the same kind and drop empty ones.
fn merge(ops: &[CigarOp]) -> Vec<CigarOp> {
    let mut out: Vec<CigarOp> = Vec::with_capacity(ops.len());
    for op in ops {
        if op.len() == 0 {
            continue;
        }
        match out.last_mut() {
            Some(prev) if std::mem::discriminant(prev) == std::mem::discriminant(op) => {
                let n = prev.len() + op.len();
                *prev = prev.with_len(n);
            }
            _ => out.push(*op),
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Accumulated statistics
// ---------------------------------------------------------------------------

/// Run-level totals, written beside the output BAM.
///
/// The only record of how much this step removed, which a reviewer will
/// eventually ask for.
#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub templates: u64,
    pub resolved: u64,
    pub no_overlap: u64,
    pub inconsistent_length: u64,
    pub totals: Counts,
    /// Records kept aligned and QC-flagged under `--contained flag` instead of being dropped.
    pub records_flagged_contained: u64,
}

impl Stats {
    pub fn add(&mut self, out: &Outcome) {
        self.templates += 1;
        match &out.verdict {
            Verdict::NoOverlap => self.no_overlap += 1,
            Verdict::Resolved(_) => self.resolved += 1,
            Verdict::InconsistentLength => self.inconsistent_length += 1,
        }
        let (t, c) = (&mut self.totals, &out.counts);
        t.bases_clipped += c.bases_clipped;
        t.bases_hard_clipped += c.bases_hard_clipped;
        t.records_dropped += c.records_dropped;
    }

    /// Tidy three-column TSV, so it loads with a single `read_csv`.
    pub fn to_tsv(&self) -> String {
        let mut s = String::from("section\tkey\tvalue\n");
        let t = &self.totals;
        for (k, v) in [
            ("templates", self.templates),
            ("resolved", self.resolved),
            ("no_overlap", self.no_overlap),
            ("inconsistent_length", self.inconsistent_length),
            ("bases_clipped", t.bases_clipped),
            ("bases_hard_clipped", t.bases_hard_clipped),
            ("records_dropped", t.records_dropped),
            ("records_flagged_contained", self.records_flagged_contained),
        ] {
            s.push_str(&format!("counts\t{k}\t{v}\n"));
        }
        s
    }
}


// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// A molecule simulator, shared by the example-based and property tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests_support {
    use super::*;

/// Parse a CIGAR string, and render one back.
    ///
    /// Test-only. The module reads CIGARs from records, never from text: `SA`
    /// is stripped rather than parsed, because clipping invalidates it.
    pub fn parse_cigar(s: &str) -> Result<Vec<CigarOp>, String> {
    let mut out = Vec::new();
    let mut num = String::new();
    for c in s.chars() {
        if c.is_ascii_digit() {
            num.push(c);
            continue;
        }
        let n: u32 = num
            .parse()
            .map_err(|_| format!("'{c}' has no length before it"))?;
        num.clear();
        out.push(match c {
            'M' | '=' | 'X' => CigarOp::M(n),
            'I' => CigarOp::I(n),
            'D' => CigarOp::D(n),
            'N' => CigarOp::N(n),
            'S' => CigarOp::S(n),
            'H' => CigarOp::H(n),
            'P' => CigarOp::P(n),
            other => return Err(format!("unknown CIGAR operation '{other}'")),
        });
    }
    if !num.is_empty() {
        return Err(format!("CIGAR ends with a length and no operation: '{num}'"));
    }
    Ok(out)
    }

    pub fn cigar_string(ops: &[CigarOp]) -> String {
    ops.iter()
        .map(|o| {
            let c = match o {
                CigarOp::M(_) => 'M',
                CigarOp::I(_) => 'I',
                CigarOp::D(_) => 'D',
                CigarOp::N(_) => 'N',
                CigarOp::S(_) => 'S',
                CigarOp::H(_) => 'H',
                CigarOp::P(_) => 'P',
            };
            format!("{}{}", o.len(), c)
        })
        .collect()
    }

    pub fn cig(s: &str) -> Vec<CigarOp> {
        parse_cigar(s).unwrap()
    }
    pub fn bases(s: &str) -> Vec<Seq> {
        s.chars().map(|c| Seq::FROM_FASTA[c as usize].unwrap()).collect()
    }

    // ---- a molecule simulator ---------------------------------------------
    //
    // Tests that hand-write CIGARs test the CIGARs. These build a molecule,
    // sequence it from both ends, and let the records fall out, so what is
    // being tested is the thing the tool actually claims: that a fragment's
    // bases can be recovered from its alignments.

    /// One molecule base and where it came from.
    #[derive(Clone, Copy, Debug)]
    pub struct Site {
        pub base: Seq,
        pub tid: i32,
        pub pos: i64,
        /// The molecule runs with the reference here, rather than against it.
        pub fwd: bool,
    }

    /// A stretch of reference, entered in one direction or the other.
    pub struct Seg {
        tid: i32,
        pos: i64,
        fwd: bool,
        bases: &'static str,
    }

    pub fn seg(tid: i32, pos: i64, fwd: bool, bases: &'static str) -> Seg {
        Seg { tid, pos, fwd, bases }
    }

    /// Lay segments end to end into one linear molecule.
    pub fn molecule(segs: &[Seg]) -> Vec<Site> {
        let mut out = Vec::new();
        for s in segs {
            let b = bases(s.bases);
            let n = b.len() as i64;
            for (k, base) in b.into_iter().enumerate() {
                // Against the reference, molecule index k is the k-th base
                // from the far end of the segment.
                let pos = if s.fwd { s.pos + k as i64 } else { s.pos + n - 1 - k as i64 };
                out.push(Site { base, tid: s.tid, pos, fwd: s.fwd });
            }
        }
        out
    }

    /// The base a record would store for this molecule index.
    ///
    /// SEQ is always reference-forward, whichever end read it and whichever way
    /// round the molecule entered the locus. That is why two records covering
    /// one molecule base compare directly, with no complementing anywhere in
    /// the planner.
    pub fn stored(s: &Site) -> Seq {
        if s.fwd { s.base } else { s.base.complement() }
    }

    /// Sequence a molecule from both ends and emit the alignments.
    ///
    /// Each maximal run of molecule bases that stays on one contig, in one
    /// direction, stepping one reference base at a time, becomes one record;
    /// the rest of the read is hard-clipped, as a chimeric aligner would do.
    pub fn sequence(mol: &[Site], len1: usize, len2: usize) -> Vec<Aln> {
        let l = mol.len();
        let mut out: Vec<Aln> = Vec::new();
        for is_r1 in [true, false] {
            let rlen = if is_r1 { len1 } else { len2 };
            // Read position k, and the molecule index it observes.
            let at = |k: usize| if is_r1 { k } else { l - 1 - k };
            let mut k = 0usize;
            while k < rlen.min(l) {
                let mut j = k + 1;
                while j < rlen.min(l) {
                    let (a, b) = (&mol[at(j - 1)], &mol[at(j)]);
                    let step = if is_r1 { b.pos - a.pos } else { b.pos - a.pos };
                    let want = if a.fwd == is_r1 { 1 } else { -1 };
                    if a.tid != b.tid || a.fwd != b.fwd || step != want {
                        break;
                    }
                    j += 1;
                }
                // Read positions [k, j) form one record.
                let sites: Vec<Site> = (k..j).map(|x| mol[at(x)]).collect();
                let fwd_seg = sites[0].fwd;
                let is_reverse = if is_r1 { !fwd_seg } else { fwd_seg };
                let mut sb: Vec<(i64, Seq)> =
                    sites.iter().map(|s| (s.pos, stored(s))).collect();
                sb.sort_by_key(|x| x.0);
                let pos = sb[0].0;
                let seq: Vec<Seq> = sb.iter().map(|x| x.1).collect();
                // Clips are written reference-forward, so on a reverse record
                // the read's tail is the CIGAR's head.
                let (lead, trail) = if is_reverse {
                    (rlen - j, k)
                } else {
                    (k, rlen - j)
                };
                let mut c = Vec::new();
                if lead > 0 {
                    c.push(CigarOp::H(lead as u32));
                }
                c.push(CigarOp::M(seq.len() as u32));
                if trail > 0 {
                    c.push(CigarOp::H(trail as u32));
                }
                out.push(Aln {
                    id: out.len(),
                    is_r1,
                    is_reverse,
                    is_supplementary: k > 0,
                    mapq: 60,
                    tid: sites[0].tid,
                    pos,
                    cigar: c,
                    seq,
                });
                k = j;
            }
        }
        out
    }


    /// Build a molecule from bare segment shapes and a base generator, for the
    /// property tests, which have no fixed sequence to lay down.
    pub fn random_molecule(
        segs: &[(i32, i64, bool, usize)],
        pick: &mut dyn FnMut() -> usize,
    ) -> Vec<Site> {
        const ACGT: [Seq; 4] = [Seq::A, Seq::C, Seq::G, Seq::T];
        let mut out = Vec::new();
        for &(tid, pos, fwd, len) in segs {
            for k in 0..len {
                let p = if fwd { pos + k as i64 } else { pos + len as i64 - 1 - k as i64 };
                out.push(Site { base: ACGT[pick() % 4], tid, pos: p, fwd });
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::tests_support::*;
    use super::*;

    const A80: &str = "ACGTTGCAAGCTTAGCCATGGATCCGTAAGCTTCCGGAATTCGATCGTACGATCGGCTAAGCTTAAGGCCTTAAGCTA";
    const B80: &str = "TTGACCGGTTAACCGGATTCCGGAATTAAGGCCTTGGCCAAGGTTCCAAGGTTAACCGGTTAAGGCCTTAACCGGTAT";

    fn find(out: &Outcome, id: usize) -> &RecordPlan {
        out.plans.iter().find(|p| p.id == id).unwrap()
    }
    fn resolved(out: &Outcome) -> Resolution {
        match out.verdict {
            Verdict::Resolved(r) => r,
            ref v => panic!("expected a resolution, got {v:?}"),
        }
    }
    fn r1_keeps() -> Options {
        Options { keep: Keep::R1, ..Default::default() }
    }
    fn r2_keeps() -> Options {
        Options { keep: Keep::R2, ..Default::default() }
    }

    // ---- input ordering ----------------------------------------------------

    #[test]
    fn name_sorted_and_collated_are_both_accepted() {
        assert_eq!(
            check_grouping("@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100\n").unwrap(),
            Grouping::Sorted
        );
        assert_eq!(
            check_grouping("@HD\tVN:1.6\tSO:unsorted\tGO:query\n").unwrap(),
            Grouping::Collated
        );
    }

    #[test]
    fn anything_ungrouped_is_refused_with_the_command_to_fix_it() {
        let e = check_grouping("@HD\tVN:1.6\tSO:coordinate\n").unwrap_err();
        assert!(e.contains("coordinate"), "{e}");
        assert!(e.contains("collate"), "the message should say how to fix it: {e}");
        assert!(check_grouping("@SQ\tSN:chr1\tLN:100\n").unwrap_err().contains("no @HD"));
        assert!(check_grouping("@HD\tVN:1.6\n").unwrap_err().contains("neither SO: nor GO:"));
    }

    #[test]
    fn header_parsing_is_not_fooled_by_lookalikes() {
        let e = check_grouping("@HD\tVN:1.6\tSO:coordinate\n@CO\tGO:query\n").unwrap_err();
        assert!(e.contains("coordinate"), "GO on a comment line is not the @HD field: {e}");
        assert_eq!(
            check_grouping("@HD\tVN:1.6\tSO:queryname\tSS:queryname:natural\n").unwrap(),
            Grouping::Sorted
        );
    }

    // ---- coordinate systems ------------------------------------------------

    #[test]
    fn read_length_is_the_whole_read_under_either_clip_convention() {
        // Hard- and soft-clipped supplementaries report the same read length:
        // the record says which convention its aligner used, so nothing has to
        // be told.
        assert_eq!(read_length(&cig("80H70M")), 150);
        assert_eq!(read_length(&cig("80S70M")), 150);
        assert_eq!(read_length(&cig("10H5S60M")), 75);
        assert_eq!(read_length(&cig("70M5S75H")), 150);
    }

    #[test]
    fn read_length_counts_bases_that_align_to_neither_side_of_a_junction() {
        // A few bases of reconstructed junction sequence align nowhere and sit
        // in a query gap between the two records. Counting only aligned bases
        // would shorten the read and shift every end index past the junction.
        let a = Aln {
            id: 0, is_r1: true, is_reverse: false, is_supplementary: false, mapq: 60,
            tid: 0, pos: 100, cigar: cig("70M5S75H"), seq: vec![Seq::A; 75],
        };
        assert_eq!(a.read_length(), 150, "the 5 unaligned junction bases still count");
        assert_eq!(a.query_len(), 70, "but they are not aligned");
        assert_eq!(a.end_index(69), 69, "and the aligned bases keep their places");
    }

    #[test]
    fn end_index_inverts_on_a_reverse_record() {
        // SEQ is reference-forward, so on a reverse record the base sequenced
        // first sits at the far end of SEQ.
        let f = Aln {
            id: 0, is_r1: true, is_reverse: false, is_supplementary: false, mapq: 60,
            tid: 0, pos: 0, cigar: cig("20H30M"), seq: vec![Seq::A; 30],
        };
        assert_eq!(f.end_index(0), 20);
        assert_eq!(f.end_index(29), 49);
        let r = Aln { is_reverse: true, ..f.clone() };
        assert_eq!(r.end_index(0), 29, "SEQ 0 is the last base sequenced");
        assert_eq!(r.end_index(29), 0);
    }

    #[test]
    fn hard_clipped_bases_count_toward_the_read_length() {
        // H is absent from SEQ but present in the read, and it is the only
        // thing that says where a supplementary's bases sit.
        let a = Aln {
            id: 0, is_r1: true, is_reverse: false, is_supplementary: true, mapq: 60,
            tid: 0, pos: 500, cigar: cig("70H80M"), seq: vec![Seq::C; 80],
        };
        assert_eq!(a.read_length(), 150);
        assert_eq!(a.end_index(0), 70, "its first base is the read's 71st");
    }

    // ---- finding the overlap -----------------------------------------------

    #[test]
    fn a_plain_overlap_is_clipped_from_the_copy_of_r1s_last_base() {
        // 118bp molecule, 80bp reads: a 42bp overlap.
        let mol = molecule(&[seg(0, 1000, true, A80), seg(0, 1080, true, &B80[..40])]);
        assert_eq!(mol.len(), 118);
        let alns = sequence(&mol, 80, 80);
        let r = resolved(&plan(&alns, &r1_keeps()));
        assert_eq!(r.l, 118, "the molecule's own length");
        assert_eq!(r.overlap, 80 + 80 - 118);
        assert!(r.kept_r1);
    }

    #[test]
    fn mates_that_do_not_meet_are_left_alone() {
        let segs = [seg(0, 1000, true, A80), seg(0, 2000, true, B80)];
        let alns = sequence(&molecule(&segs), 40, 40);
        let out = plan(&alns, &r1_keeps());
        assert_eq!(out.verdict, Verdict::NoOverlap);
        assert!(out.plans.iter().all(|p| p.is_empty()));
    }

    #[test]
    fn a_chimera_overlapping_across_its_junction_is_resolved() {
        // The overlap spans the ligation junction, so it lies on two loci.
        // Reference-interval intersection sees nothing worth resolving on
        // either contig alone.
        let mol = molecule(&[seg(0, 1000, true, &A80[..60]), seg(1, 5000, true, &B80[..60])]);
        let alns = sequence(&mol, 80, 80);
        assert!(alns.len() >= 3, "the junction should split at least one read");
        let r = resolved(&plan(&alns, &r1_keeps()));
        assert_eq!(r.l, 120);
        assert_eq!(r.overlap, 40);
    }

    #[test]
    fn an_inverted_ligation_still_pairs_up() {
        // The second locus entered against the reference. Every record's
        // orientation flips, and the pairing rule -- that the two mates'
        // records disagree about strand -- has to keep holding.
        let mol = molecule(&[seg(0, 1000, true, &A80[..60]), seg(1, 5000, false, &B80[..60])]);
        let r = resolved(&plan(&sequence(&mol, 80, 80), &r1_keeps()));
        assert_eq!(r.l, 120);
        assert_eq!(r.overlap, 40);
    }

    #[test]
    fn a_sheared_self_circle_is_an_ordinary_short_chimera() {
        // A self-ligated restriction fragment, sheared at an interior point,
        // reads p->b, junction, a->p: a circular permutation with every base
        // present exactly once.
        let mol = molecule(&[seg(0, 1040, true, &A80[40..]), seg(0, 1000, true, &A80[..40])]);
        assert_eq!(mol.len(), 78);
        let r = resolved(&plan(&sequence(&mol, 60, 60), &r1_keeps()));
        assert_eq!(r.l, 78);
        assert_eq!(r.overlap, 42);
    }

    #[test]
    fn read_through_clips_all_of_r2() {
        // A 40bp molecule read 60bp from each end: 20 bases of unaligned
        // adapter at each read's 3' end. R2 read nothing R1 did not, so all of
        // it goes, and R1 keeps its adapter soft-clipped as the aligner left it.
        let short = molecule(&[seg(0, 2000, true, &A80[..40])]);
        let mut alns = sequence(&short, 40, 40);
        for a in alns.iter_mut() {
            a.cigar = if a.is_reverse { cig("20S40M") } else { cig("40M20S") };
            a.seq.extend(std::iter::repeat(Seq::A).take(20));
            if a.is_reverse {
                a.seq.rotate_right(20);
            }
        }
        let out = plan(&alns, &r1_keeps());
        let r = resolved(&out);
        assert_eq!(r.l, 40);
        assert_eq!(r.overlap, 60, "the whole of R2");
        let r2 = alns.iter().find(|a| !a.is_r1).unwrap();
        assert!(find(&out, r2.id).drop);
        let r1 = alns.iter().find(|a| a.is_r1).unwrap();
        assert!(find(&out, r1.id).is_empty());
    }

    /// R1's last `n` bases soft-clipped, as an aligner does with a junction
    /// tail. The single R1 record is forward, so they are the CIGAR's tail.
    fn clip_r1_tail(alns: &mut [Aln], n: usize) -> usize {
        let i = alns.iter().position(|a| a.is_r1).unwrap();
        assert!(!alns[i].is_reverse);
        let len = alns[i].seq.len();
        alns[i].cigar = cig(&format!("{}M{}S", len - n, n));
        i
    }

    #[test]
    fn the_edge_is_carried_through_r1s_clipped_tail() {
        // 78bp molecule, 60bp reads: the overlap is fragment bases 18..59.
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let mut alns = sequence(&mol, 60, 60);
        clip_r1_tail(&mut alns, 10);
        // R1's last aligned base is now fragment base 49, but bases 50..59 are
        // still copies of R2's, so the clip still starts at the copy of R1's
        // last base.
        let r = resolved(&plan(&alns, &r1_keeps()));
        assert_eq!(r.l, 78);
        assert_eq!(r.overlap, 42);
    }

    #[test]
    fn a_disagreement_in_the_clipped_tail_stops_the_edge_there() {
        // As above, with a sequencing error at R1's fragment base 55. The step
        // stops before it, so R2 keeps its copies of fragment bases 55..59.
        // Their R1 copies are clipped and give no calls, so nothing is counted
        // twice.
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let mut alns = sequence(&mol, 60, 60);
        let i = clip_r1_tail(&mut alns, 10);
        alns[i].seq[55] = if alns[i].seq[55] == Seq::A { Seq::C } else { Seq::A };
        let r = resolved(&plan(&alns, &r1_keeps()));
        assert_eq!(r.overlap, 37);
    }

    #[test]
    fn a_locus_read_twice_can_cost_r2_bases_only_it_read() {
        // A known limit. The molecule holds one locus twice (sister chromatids
        // ligated end to end). R2's first base is the last base of copy 2,
        // which R1 also read, in copy 1, so it is pairable and the whole of R2
        // is clipped -- though R2's first 36 bases are ones R1 never read.
        // Bases are lost; none is counted twice.
        let mol = molecule(&[seg(0, 1000, true, A80), seg(0, 1000, true, A80)]);
        assert_eq!(mol.len(), 156);
        let alns = sequence(&mol, 120, 120);
        let r = resolved(&plan(&alns, &r1_keeps()));
        assert_eq!(r.overlap, 120, "the true overlap is 84");
    }

    #[test]
    fn records_disagreeing_about_the_read_length_are_left_alone() {
        // One end must hold two records for them to disagree at all, so this
        // needs a chimera: the junction splits R1, and then one half claims a
        // read length the other half contradicts.
        let mol = molecule(&[seg(0, 1000, true, &A80[..40]), seg(1, 5000, true, &B80[..40])]);
        let mut alns = sequence(&mol, 60, 60);
        let first = alns.iter().position(|a| a.is_r1).unwrap();
        assert_eq!(alns.iter().filter(|a| a.is_r1).count(), 2);
        alns[first].cigar = cig("40M");
        let out = plan(&alns, &r1_keeps());
        assert_eq!(out.verdict, Verdict::InconsistentLength);
        assert!(out.plans.iter().all(|p| p.is_empty()));
    }

    #[test]
    fn a_single_ended_template_is_left_alone() {
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let alns: Vec<Aln> = sequence(&mol, 60, 60).into_iter().filter(|a| a.is_r1).collect();
        let out = plan(&alns, &r1_keeps());
        assert!(out.plans.iter().all(|p| p.is_empty()));
    }

    // ---- clipping ----------------------------------------------------------

    #[test]
    fn the_discarded_copy_is_clipped_from_the_reads_own_three_prime_end() {
        // R2 is a reverse record, so the read's 3' tail is the CIGAR's head.
        // Clipping the wrong side would remove the contact anchor and shift POS
        // by the width of the overlap.
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let alns = sequence(&mol, 60, 60);
        let out = plan(&alns, &r1_keeps());
        let r2 = alns.iter().find(|a| !a.is_r1).unwrap();
        assert!(r2.is_reverse);
        let p = find(&out, r2.id);
        assert_eq!(p.clip_back, 0);
        assert_eq!(p.clip_front, resolved(&out).overlap);
        let r1 = alns.iter().find(|a| a.is_r1).unwrap();
        assert!(find(&out, r1.id).is_empty(), "R1 keeps all of its alignment");
    }

    #[test]
    fn keeping_r2_instead_clips_r1() {
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let alns = sequence(&mol, 60, 60);
        let out = plan(&alns, &r2_keeps());
        let r = resolved(&out);
        assert!(!r.kept_r1);
        assert_eq!(r.l, 78);
        let r1 = alns.iter().find(|a| a.is_r1).unwrap();
        let p = find(&out, r1.id);
        assert_eq!(p.clip_back, r.overlap, "R1 is forward: clip its tail");
        assert_eq!(p.clip_front, 0);
    }

    #[test]
    fn a_record_wholly_inside_the_overlap_is_dropped_not_clipped_to_nothing() {
        // R2's 3'-most supplementary lies entirely in the overlap.
        let mol = molecule(&[
            seg(0, 1000, true, &A80[..70]),
            seg(1, 5000, true, &B80[..20]),
            seg(2, 9000, true, &A80[..70]),
        ]);
        let alns = sequence(&mol, 100, 100);
        let out = plan(&alns, &r1_keeps());
        assert_eq!(resolved(&out).l, 160);
        let gone: Vec<usize> = out.plans.iter().filter(|p| p.drop).map(|p| p.id).collect();
        assert!(!gone.is_empty(), "a fully consumed record must go: {:?}", out.plans);
        for id in gone {
            let a = alns.iter().find(|a| a.id == id).unwrap();
            assert!(!a.is_r1, "only the discarded end loses records");
            let p = find(&out, id);
            assert_eq!(p.clip_front + p.clip_back, 0, "dropped, not clipped to zero");
        }
    }

    #[test]
    fn a_record_that_won_no_bases_is_still_clipped() {
        // Two records of one read can claim the same read bases, which is what
        // an aligner does at a junction it split ambiguously. `build_end` keeps
        // one per base, but the loser is still in the file, still carrying
        // those bases, and if the read is the one giving up the overlap then
        // the loser has to give them up too.
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let base = sequence(&mol, 60, 60);

        // A supplementary lying inside the primary's span, losing every base to
        // it on MAPQ, and reaching past the point where R1 gives up: e[5, 35).
        let contained = |cigar: &str, n: usize| Aln {
            id: 99,
            is_r1: true,
            is_reverse: false,
            is_supplementary: true,
            mapq: 1,
            tid: 1,
            pos: 5000,
            cigar: cig(cigar),
            seq: vec![Seq::A; n],
        };

        let mut alns = base.clone();
        alns.push(contained("5H30M25H", 30));
        let out = plan(&alns, &r2_keeps());
        assert_eq!(resolved(&out).l, 78);
        // R1 gives up end indices 18 and up.
        let p = find(&out, 99);
        assert_eq!(p.clip_back, (5..35).filter(|&e| e >= 18).count());
        assert!(!p.drop, "part of it survives, so it is clipped not dropped");

        // And one lying wholly past that point is consumed entirely.
        let mut alns = base;
        alns.push(contained("20H30M10H", 30));
        let out = plan(&alns, &r2_keeps());
        let p = find(&out, 99);
        assert!(p.drop, "nothing of it survives: {p:?}");
        assert_eq!(p.clip_front + p.clip_back, 0, "dropped, not clipped to zero");
    }

    #[test]
    fn a_dropped_primary_hands_its_flag_to_a_survivor() {
        let mol = molecule(&[
            seg(0, 1000, true, &A80[..70]),
            seg(1, 5000, true, &B80[..20]),
            seg(2, 9000, true, &A80[..70]),
        ]);
        let alns = sequence(&mol, 100, 100);
        let out = plan(&alns, &r1_keeps());
        for want_r1 in [true, false] {
            let ids: Vec<usize> =
                alns.iter().filter(|a| a.is_r1 == want_r1).map(|a| a.id).collect();
            let lost_primary = ids
                .iter()
                .any(|&i| !alns[i].is_supplementary && find(&out, i).drop);
            if lost_primary {
                assert!(
                    ids.iter().any(|&i| find(&out, i).promote),
                    "the end must not vanish from tools that read primaries only"
                );
            }
        }
    }

    #[test]
    fn hard_clipping_is_available_but_not_the_default() {
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let alns = sequence(&mol, 60, 60);
        let soft = plan(&alns, &r2_keeps());
        assert!(soft.plans.iter().all(|p| !p.hard_front && !p.hard_back));
        let hard = plan(&alns, &Options { hard_clip: true, ..r2_keeps() });
        assert!(hard.plans.iter().any(|p| p.hard_front || p.hard_back));
    }

    // ---- reclip ------------------------------------------------------------

    #[test]
    fn a_leading_clip_moves_the_position() {
        let (c, p) = reclip(&cig("10M"), 100, 4, 0);
        assert_eq!(cigar_string(&c), "4S6M");
        assert_eq!(p, 104, "POS must advance by the reference bases removed");
    }

    #[test]
    fn a_trailing_clip_does_not() {
        let (c, p) = reclip(&cig("10M"), 100, 0, 4);
        assert_eq!(cigar_string(&c), "6M4S");
        assert_eq!(p, 100);
    }

    #[test]
    fn clipping_absorbs_an_existing_soft_clip() {
        let (c, p) = reclip(&cig("3S10M"), 100, 4, 0);
        assert_eq!(cigar_string(&c), "7S6M");
        assert_eq!(p, 104, "the existing clip consumed no reference");
    }

    #[test]
    fn a_hard_clip_is_preserved_ahead_of_the_new_soft_clip() {
        let (c, p) = reclip(&cig("20H10M"), 100, 4, 0);
        assert_eq!(cigar_string(&c), "20H4S6M");
        assert_eq!(p, 104);
    }

    #[test]
    fn an_insertion_inside_the_clipped_span_consumes_no_reference() {
        let (c, p) = reclip(&cig("2M3I5M"), 100, 5, 0);
        assert_eq!(cigar_string(&c), "5S5M");
        assert_eq!(p, 102, "only the 2 matched bases were reference");
    }

    #[test]
    fn a_deletion_inside_the_clipped_span_is_removed_and_counted() {
        let (c, p) = reclip(&cig("2M3D5M"), 100, 3, 0);
        assert_eq!(cigar_string(&c), "3S4M");
        assert_eq!(p, 106, "2 matched + 3 deleted reference bases");
    }

    #[test]
    fn a_deletion_left_at_an_edge_is_folded_away() {
        let (c, p) = reclip(&cig("2M3D5M"), 100, 2, 0);
        assert_eq!(cigar_string(&c), "2S5M");
        assert_eq!(p, 105);
    }

    #[test]
    fn clipping_from_both_ends() {
        let (c, p) = reclip(&cig("10M"), 100, 3, 2);
        assert_eq!(cigar_string(&c), "3S5M2S");
        assert_eq!(p, 103);
    }

    #[test]
    fn reclip_is_idempotent_on_an_already_clipped_record() {
        let (c1, p1) = reclip(&cig("10M"), 100, 4, 0);
        let (c2, p2) = reclip(&c1, p1, 0, 0);
        assert_eq!(cigar_string(&c2), cigar_string(&c1));
        assert_eq!(p2, p1);
    }

    #[test]
    fn hardening_converts_the_new_clip_and_says_what_seq_to_drop() {
        let (c, _) = reclip(&cig("10M"), 100, 0, 4);
        let (h, front, back) = harden(&c, false, true);
        assert_eq!(cigar_string(&h), "6M4H");
        assert_eq!((front, back), (0, 4), "SEQ and QUAL must lose the same 4");
        // The other end is left alone.
        let (h2, f2, b2) = harden(&cig("3S10M"), true, false);
        assert_eq!(cigar_string(&h2), "3H10M");
        assert_eq!((f2, b2), (3, 0));
    }

    // ---- idempotence -------------------------------------------------------

    #[test]
    fn a_second_pass_finds_nothing_left_to_do() {
        // The discarded copy is soft-clipped, so it is no longer aligned and no
        // longer pairable. Re-running is a no-op by construction.
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        let alns = sequence(&mol, 60, 60);
        let first = plan(&alns, &r1_keeps());
        resolved(&first);

        let mut after = alns.clone();
        for p in &first.plans {
            let a = after.iter_mut().find(|a| a.id == p.id).unwrap();
            if p.clip_front + p.clip_back > 0 {
                let (c, pos) = reclip(&a.cigar, a.pos, p.clip_front, p.clip_back);
                a.cigar = c;
                a.pos = pos;
            }
        }
        let second = plan(&after, &r1_keeps());
        assert_eq!(second.verdict, Verdict::NoOverlap);
        assert!(second.plans.iter().all(|p| p.is_empty()));
    }

    // ---- statistics --------------------------------------------------------

    #[test]
    fn stats_accumulate_and_render_as_tidy_tsv() {
        let mut st = Stats::default();
        let mol = molecule(&[seg(0, 1000, true, A80)]);
        st.add(&plan(&sequence(&mol, 60, 60), &r1_keeps()));
        let far = molecule(&[seg(0, 1000, true, A80), seg(0, 9000, true, B80)]);
        st.add(&plan(&sequence(&far, 40, 40), &r1_keeps()));

        assert_eq!(st.templates, 2);
        assert_eq!(st.resolved, 1);
        assert_eq!(st.no_overlap, 1);
        assert_eq!(st.totals.bases_clipped, 42);

        let tsv = st.to_tsv();
        let lines: Vec<&str> = tsv.lines().collect();
        assert_eq!(lines[0], "section\tkey\tvalue");
        assert!(lines.iter().all(|l| l.split('\t').count() == 3), "{tsv}");
        assert!(tsv.contains("counts\ttemplates\t2"), "{tsv}");
        assert!(tsv.contains("counts\tbases_clipped\t42"), "{tsv}");
    }
}

#[cfg(test)]
mod fuzz {
    use super::tests_support::*;
    use super::*;

    /// A small deterministic generator, so a failure is reproducible from its
    /// seed and the suite needs no dependency.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
    }

    /// A random molecule of one to three segments, and read lengths for it.
    fn random_case(rng: &mut Rng) -> (Vec<(i32, i64, bool, usize)>, Vec<Site>, usize, usize) {
        let nseg = 1 + rng.below(3);
        let segs: Vec<(i32, i64, bool, usize)> = (0..nseg)
            .map(|_| {
                (
                    rng.below(3) as i32,
                    1000 + 500 * rng.below(20) as i64,
                    rng.below(2) == 0,
                    15 + rng.below(45),
                )
            })
            .collect();
        let mol = random_molecule(&segs, &mut || rng.below(4));
        let l = mol.len();
        let (len1, len2) = (20 + rng.below(l.max(2)), 20 + rng.below(l.max(2)));
        (segs, mol, len1, len2)
    }

    /// Sequence a few thousand random molecules, each visiting every locus
    /// once, and insist the clip starts exactly at the copy of R1's last base.
    #[test]
    fn random_molecules_are_clipped_exactly() {
        let mut rng = Rng(0x5EED_1234_ABCD_0001);
        let mut overlapping = 0usize;
        for _ in 0..3000 {
            let (segs, mol, len1, len2) = random_case(&mut rng);
            let mut loci: Vec<(i32, i64)> = segs.iter().map(|s| (s.0, s.1)).collect();
            loci.sort_unstable();
            loci.dedup();
            if loci.len() < segs.len() {
                continue; // a locus read twice: see the known limits
            }
            let alns = sequence(&mol, len1, len2);
            if alns.iter().all(|a| a.is_r1) || alns.iter().all(|a| !a.is_r1) {
                continue;
            }
            let l = mol.len();
            let out = plan(&alns, &Options::default());
            if len1.min(l) + len2.min(l) > l {
                overlapping += 1;
                let r = match out.verdict {
                    Verdict::Resolved(r) => r,
                    ref v => panic!("an overlap was missed: {v:?} for {segs:?} at {len1}/{len2}"),
                };
                assert_eq!(r.l, l, "wrong fragment length for {segs:?} at {len1}/{len2}");
                assert_eq!(r.overlap, len2 - l.saturating_sub(len1), "wrong clip for {segs:?}");
            } else {
                assert_eq!(out.verdict, Verdict::NoOverlap, "an overlap was invented: {segs:?}");
            }
        }
        assert!(overlapping > 300, "the generator produced too few overlaps: {overlapping}");
    }

    /// Whatever else happens, the tool may not leave a fragment base counted
    /// twice. This one includes molecules that read a locus twice.
    #[test]
    fn no_molecule_base_survives_twice() {
        let mut rng = Rng(0xC0FF_EE00_1357_9BDF);
        for _ in 0..1500 {
            let (segs, mol, len1, len2) = random_case(&mut rng);
            let alns = sequence(&mol, len1, len2);
            if alns.iter().all(|a| a.is_r1) || alns.iter().all(|a| !a.is_r1) {
                continue;
            }
            let l = mol.len();
            let out = plan(&alns, &Options::default());

            // Apply the clips, then ask how many aligned bases each fragment
            // index still has.
            let mut seen = vec![0u8; l];
            for a in &alns {
                let p = out.plans.iter().find(|p| p.id == a.id).unwrap();
                if p.drop {
                    continue;
                }
                let (cig, _) = reclip(&a.cigar, a.pos, p.clip_front, p.clip_back);
                let survivor = Aln { cigar: cig, ..a.clone() };
                for (s, (aligned, _)) in survivor.seq_map().into_iter().enumerate() {
                    if !aligned {
                        continue;
                    }
                    let e = survivor.end_index(s);
                    let f = if a.is_r1 { e } else { l.wrapping_sub(1).wrapping_sub(e) };
                    if f < l {
                        seen[f] += 1;
                    }
                }
            }
            for (f, n) in seen.iter().enumerate() {
                assert!(*n <= 1, "fragment index {f} survived {n} times for {segs:?}");
            }
        }
    }
}

#[cfg(test)]
mod terminology_check {
    use super::tests_support::*;
    use super::*;

    /// Pin down exactly what `q` and `h` count, in both orientations.
    #[test]
    fn q_indexes_seq_in_ascending_reference_order_and_h_clips_the_low_side() {
        let mk = |rev: bool, cigar: &str, n: usize| Aln {
            id: 0, is_r1: true, is_reverse: rev, is_supplementary: true, mapq: 60,
            tid: 0, pos: 500, cigar: cig(cigar), seq: vec![Seq::A; n],
        };
        // Forward: ascending coordinate runs with the read, so the hard clip
        // sits before the read's 5' end and q counts forward from there.
        let f = mk(false, "70H80M", 80);
        assert_eq!(f.read_length(), 150);
        assert_eq!(f.end_index(0), 70, "q=0 is the read's 71st base");
        assert_eq!(f.end_index(79), 149, "q=79 is the read's last base");
        // Reverse: ascending coordinate runs against the read, so the same
        // leading hard clip sits at the read's 3' end and q counts backwards.
        let r = mk(true, "70H80M", 80);
        assert_eq!(r.end_index(0), 79, "q=0 is the lowest-coordinate base = read's 80th");
        assert_eq!(r.end_index(79), 0, "q=79 is the read's first base");
    }
}
