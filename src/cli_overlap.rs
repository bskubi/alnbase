//! Parse the arguments of the `overlap` subcommand. This module does nothing
//! else.
//!
//! Shares nothing with the scan CLI. The two are independent tools that
//! happen to ship in one binary: this one is a BAM-to-BAM filter meant to run
//! upstream of *any* caller, including callers that are not this one.
//!
//! The defaults are the conservative ones: the discarded copy is soft-clipped
//! rather than destroyed.

use std::path::PathBuf;

use clap::{Args, ValueEnum};

use crate::overlap::{Keep, Options};

/// Which end keeps its copy of the overlap.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum KeepArg {
    R1,
    R2,
}

/// How the discarded copy is removed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ClipMode {
    /// Convert to soft clip. MethylDackel, biscuit and mpileup all ignore
    /// soft-clipped bases, so this is enough to keep them out of a call, and
    /// unlike a hard clip it can be undone.
    Soft,
    /// Convert to hard clip, discarding the bases.
    Hard,
}

/// What to do with a read whose every aligned base lies inside the stretch its mate keeps.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum ContainedMode {
    /// Keep its records exactly as aligned, set the QC-fail flag (0x200) on each, and tag them
    /// (see --contained-tag). Its alignment stays visible, so a contact caller can still see
    /// that both mates read one fragment. Its bases duplicate the mate's, so a base-level count
    /// (e.g. methylation) should leave QC-fail records out: upstream with `samtools view -F
    /// 0x200`, or downstream by extracting `is_qc_fail` with `alnbase query -F` and filtering on
    /// it. A run that also calls contacts filters downstream, since contacts use these records.
    Flag,
    /// Write it as SAM describes an unmapped read: no alignment, MAPQ 0, alignment tags gone.
    /// Indistinguishable downstream from a mate that never aligned.
    Unmap,
}

/// What to do about stale alignment tags.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum StaleTags {
    /// Recompute NM and MD from the reference; drop AS, which cannot be.
    Recompute,
    /// Drop NM, MD and AS. Absent beats wrong.
    Strip,
}

/// Resolve mate overlap within a sequenced fragment
#[derive(Args, Debug)]
pub struct OverlapArgs {
    /// Input BAM, or '-' for standard input.
    ///
    /// Must be grouped by name: either sorted (`samtools sort -n`) or collated
    /// (`samtools collate -O`, which is cheaper and enough). Anything else is
    /// rejected rather than warned about -- every alignment of a template has to
    /// be visible together, and ungrouped input would resolve the few that
    /// happen to be adjacent and miss the rest, which is a near-no-op that looks
    /// like success.
    ///
    ///     samtools collate -O in.bam | alnbase overlap - - | alnbase query --query-file q.toml - ...
    ///
    /// Which bases overlap is decided from the alignments: see the `overlap`
    /// module for the rule and its known limits.
    pub input: PathBuf,

    /// Output BAM, or '-' for standard output. Same order as the input.
    pub output: PathBuf,

    /// Reference index. Needed only by `--stale-tags recompute`, since NM and
    /// MD are defined against the reference and clipping invalidates them.
    #[arg(long, value_name = "FILE")]
    pub refr: Option<PathBuf>,

    /// Permitted disagreement between one read's records about its length.
    #[arg(long, value_name = "N", default_value_t = 0, help_heading = "Resolution")]
    pub length_tolerance: usize,

    // -- resolution --------------------------------------------------------
    /// Which end keeps its copy of the overlap. The other loses it.
    #[arg(long, value_enum, default_value = "r1", help_heading = "Resolution")]
    pub keep: KeepArg,

    /// How the discarded copy is removed.
    #[arg(long, value_enum, default_value = "soft", help_heading = "Resolution")]
    pub clip_mode: ClipMode,

    /// Treat a secondary record that has an SA tag as a supplementary: a piece of a split
    /// read.
    ///
    /// The SAM specification calls the pieces of a split (chimeric) read supplementary, but
    /// bwa's -M, which bwameth always passes, labels them secondary. A secondary is otherwise
    /// left out of resolution, because it is an alternative placement of the same bases. So
    /// without this, an overlap between mates that crosses a ligation junction is not
    /// resolved, and its bases are counted from both mates. A secondary without an SA tag is
    /// still left out. The pieces are written back as secondary.
    #[arg(long, help_heading = "Resolution")]
    pub split_secondary: bool,

    /// What to do with a read that has nothing left once the overlap is resolved: every aligned
    /// base lies inside the stretch its mate keeps (a fragment no longer than the read).
    #[arg(long, value_enum, default_value = "flag", help_heading = "Resolution")]
    pub contained: ContainedMode,

    // -- output ------------------------------------------------------------
    /// Handling of NM, MD and AS, which describe the pre-clip alignment.
    #[arg(long, value_enum, default_value = "strip", help_heading = "Output")]
    pub stale_tags: StaleTags,

    /// Tag to carry the fragment length implied by the overlap.
    ///
    /// Written on every record of a template whose mates overlap, and only
    /// then. It is the clipped mate's first clipped base and its partner on the
    /// kept mate read as one fragment base, so it is the true length whenever
    /// the clip starts in the right place.
    #[arg(long, value_name = "TAG", default_value = "XL", help_heading = "Output")]
    pub length_tag: String,

    /// First character of the tags this step uses besides the length tag:
    /// the contained tag (`oD` by default) and a marker it removes again before
    /// writing (`o2`).
    ///
    /// The default is lower case deliberately: `XM` and `XG` are Bismark's
    /// methylation-call string and genome-conversion tag, and this is a methyl
    /// pipeline, so writing there would corrupt the very thing downstream is
    /// about to read.
    #[arg(long, value_name = "C", default_value = "o", help_heading = "Output")]
    pub tag_prefix: String,

    /// Tag marking a record kept under `--contained flag`: its bases are all duplicated by its
    /// mate. The value is the mate that holds them ('1' or '2'). Defaults to the tag prefix
    /// followed by D (`oD`). Written even with --no-tag, because it explains a flag that changes
    /// how the record must be counted.
    #[arg(long, value_name = "TAG", help_heading = "Output")]
    pub contained_tag: Option<String>,

    /// Do not write the length tag.
    ///
    /// Tags that describe an alignment this step changed are still kept
    /// correct, because leaving them stale would make the record wrong: NM, MD,
    /// AS and XA of a clipped record (see --stale-tags), SA of a read whose
    /// alignments changed, and MC/MQ of a template whose mate fields changed.
    #[arg(long, help_heading = "Output")]
    pub no_tag: bool,

    /// Write per-run statistics to this file, or '-' for standard error.
    ///
    /// A tidy three-column TSV: `section`, `key`, `value`: how many templates
    /// overlapped, and how many bases and records were clipped or dropped.
    #[arg(long, value_name = "FILE", help_heading = "Output")]
    pub stats: Option<PathBuf>,

    /// Compression threads for reading and writing the BAM.
    #[arg(short = '@', long, default_value_t = 1, help_heading = "Output")]
    pub threads: usize,

    /// BGZF compression level of the output, 0 (uncompressed) to 9.
    #[arg(long, value_name = "N", default_value_t = 3, help_heading = "Output")]
    pub compression_level: i32,
}

impl OverlapArgs {
    pub fn options(&self) -> Options {
        Options {
            length_tolerance: self.length_tolerance,
            keep: match self.keep {
                KeepArg::R1 => Keep::R1,
                KeepArg::R2 => Keep::R2,
            },
            hard_clip: self.clip_mode == ClipMode::Hard,
        }
    }

    /// The two-character tag for a one-character suffix.
    pub fn tag(&self, suffix: char) -> [u8; 2] {
        [self.tag_prefix.as_bytes()[0], suffix as u8]
    }

    /// The tag marking a read whose bases are all duplicated by its mate.
    pub fn contained_tag(&self) -> [u8; 2] {
        match &self.contained_tag {
            Some(t) => {
                let b = t.as_bytes();
                [b[0], b[1]]
            }
            None => self.tag('D'),
        }
    }

    /// The tag carrying the inferred fragment length.
    pub fn length_tag(&self) -> [u8; 2] {
        let b = self.length_tag.as_bytes();
        [b[0], b[1]]
    }

    pub fn validate(&self) -> Result<(), String> {
        if self.stale_tags == StaleTags::Recompute && self.refr.is_none() {
            return Err(
                "--stale-tags recompute needs --refr: NM and MD are defined against the \
                 reference. AS is stripped either way, because it is the aligner's own \
                 score and cannot be honestly regenerated."
                    .to_string(),
            );
        }
        if self.tag_prefix.len() != 1 || !self.tag_prefix.as_bytes()[0].is_ascii_alphabetic() {
            return Err(format!(
                "--tag-prefix must be a single letter, not {:?}",
                self.tag_prefix
            ));
        }
        // X, Y and Z are the SAM local-use space, but a methyl pipeline has
        // Bismark's XM/XR/XG in it and colliding with the methylation call
        // string would be a silent, total corruption of the output.
        if self.tag_prefix.eq_ignore_ascii_case("x") && !self.no_tag {
            return Err(
                "--tag-prefix x collides with Bismark's XM, XR and XG tags, which carry \
                 the methylation call string. Use a lower-case prefix such as the \
                 default 'o', or pass --no-tag."
                    .to_string(),
            );
        }
        // Reserved by the SAM spec for tools to define locally, but a few
        // two-letter names are spoken for by convention and one of them would
        // be a silent corruption rather than a mere collision.
        let t = self.length_tag.as_bytes();
        if t.len() != 2 || !t[0].is_ascii_alphabetic() || !t[1].is_ascii_alphanumeric() {
            return Err(format!(
                "--length-tag must be two characters, a letter then a letter or digit, \
                 not {:?}",
                self.length_tag
            ));
        }
        for (taken, whose) in [
            ("XM", "Bismark's methylation call string"),
            ("XR", "Bismark's read-conversion tag"),
            ("XG", "Bismark's genome-conversion tag"),
            ("NM", "the edit distance"),
            ("MD", "the mismatch string"),
            ("AS", "the aligner's score"),
            ("SA", "the supplementary alignment list"),
        ] {
            if self.length_tag.eq_ignore_ascii_case(taken) {
                return Err(format!(
                    "--length-tag {taken} is {whose}. Choose another two-letter tag; \
                     the default XL is free."
                ));
            }
        }
        if !self.no_tag && self.length_tag.as_bytes()[0] == self.tag_prefix.as_bytes()[0] {
            return Err(format!(
                "--length-tag {} shares its first letter with --tag-prefix {}, so it \
                 could collide with the diagnostic tags. Choose one or the other.",
                self.length_tag, self.tag_prefix
            ));
        }
        if let Some(t) = &self.contained_tag {
            let b = t.as_bytes();
            if b.len() != 2 || !b[0].is_ascii_alphabetic() || !b[1].is_ascii_alphanumeric() {
                return Err(format!(
                    "--contained-tag must be two characters, a letter then a letter or digit, \
                     not {t:?}"
                ));
            }
            let mut taken: Vec<String> = ["XM", "XR", "XG", "NM", "MD", "AS", "SA", "MC", "MQ"]
                .iter()
                .map(|s| s.to_string())
                .collect();
            taken.push(self.length_tag.clone());
            taken.push(String::from_utf8_lossy(&self.tag('2')).into_owned());
            if taken.iter().any(|x| x == t) {
                return Err(format!(
                    "--contained-tag {t} is already written by this step or means something \
                     else by convention; choose another"
                ));
            }
        }
        if !(0..=9).contains(&self.compression_level) {
            return Err(format!(
                "--compression-level must be 0 (uncompressed) to 9, not {}",
                self.compression_level
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::{CommandFactory, Parser};

    #[derive(Parser, Debug)]
    struct Harness {
        #[command(flatten)]
        args: OverlapArgs,
    }

    fn parse(extra: &[&str]) -> OverlapArgs {
        let mut argv = vec!["overlap"];
        argv.extend_from_slice(extra);
        argv.extend(["in.bam", "out.bam"]);
        Harness::try_parse_from(argv).expect("parse").args
    }

    #[test]
    fn args_are_well_formed() {
        Harness::command().debug_assert();
    }

    #[test]
    fn the_defaults_are_the_conservative_ones() {
        let a = parse(&[]);
        let o = a.options();
        assert!(!o.hard_clip, "reversible beats irreversible");
        assert_eq!(o.keep, Keep::R1);
        assert_eq!(a.stale_tags, StaleTags::Strip);
        assert!(a.validate().is_ok());
    }

    #[test]
    fn recomputing_tags_needs_a_reference() {
        let e = parse(&["--stale-tags", "recompute"]).validate().unwrap_err();
        assert!(e.contains("--refr"), "{e}");
        assert!(parse(&["--stale-tags", "recompute", "--refr", "r.mm"]).validate().is_ok());
    }

    #[test]
    fn the_bismark_tag_space_is_refused() {
        // XM is the methylation call string. Writing a mismatch count there
        // would not be a collision so much as a silent corruption of the one
        // field the rest of the pipeline exists to read.
        let e = parse(&["--tag-prefix", "X"]).validate().unwrap_err();
        assert!(e.contains("Bismark"), "{e}");
        assert!(e.contains("XM"), "the message should name the tag: {e}");
        // Unless no tags are written at all.
        assert!(parse(&["--tag-prefix", "X", "--no-tag"]).validate().is_ok());
        assert!(parse(&[]).validate().is_ok());
    }

    #[test]
    fn the_fragment_length_gets_a_tag_of_its_own() {
        // It is the one number another tool is likely to read, so it does not
        // share the diagnostic prefix and can be pointed anywhere.
        assert_eq!(&parse(&[]).length_tag(), b"XL");
        assert_eq!(&parse(&["--length-tag", "ZF"]).length_tag(), b"ZF");
        assert!(parse(&["--length-tag", "ZF"]).validate().is_ok());
    }

    #[test]
    fn a_length_tag_that_is_spoken_for_is_refused() {
        // XM is Bismark's methylation call string. Writing a fragment length
        // there would replace the field a methyl pipeline exists to read.
        let e = parse(&["--length-tag", "XM"]).validate().unwrap_err();
        assert!(e.contains("Bismark"), "{e}");
        for taken in ["NM", "MD", "AS", "SA", "xm"] {
            assert!(
                parse(&["--length-tag", taken]).validate().is_err(),
                "{taken} should be refused"
            );
        }
        // Malformed names are refused too.
        for bad in ["X", "XLL", "1L"] {
            assert!(parse(&["--length-tag", bad]).validate().is_err(), "{bad}");
        }
    }

    #[test]
    fn the_length_tag_may_not_collide_with_the_diagnostic_prefix() {
        let e = parse(&["--length-tag", "oL"]).validate().unwrap_err();
        assert!(e.contains("--tag-prefix"), "{e}");
        // Unless the diagnostic tags are not being written at all.
        assert!(parse(&["--length-tag", "oL", "--no-tag"]).validate().is_ok());
    }

    #[test]
    fn the_contained_tag_defaults_to_the_prefix_and_refuses_a_taken_name() {
        assert_eq!(&parse(&[]).contained_tag(), b"oD");
        assert_eq!(&parse(&["--tag-prefix", "q"]).contained_tag(), b"qD");
        assert_eq!(&parse(&["--contained-tag", "ZD"]).contained_tag(), b"ZD");
        assert!(parse(&["--contained-tag", "XL"]).validate().is_err(), "the length tag");
        assert!(parse(&["--contained-tag", "o2"]).validate().is_err(), "the marker tag");
        assert!(parse(&["--contained-tag", "D"]).validate().is_err(), "one character");
        assert!(parse(&["--contained-tag", "ZD"]).validate().is_ok());
    }

    #[test]
    fn tags_are_built_from_the_prefix() {
        assert_eq!(&parse(&[]).tag('L'), b"oL");
        assert_eq!(&parse(&["--tag-prefix", "q"]).tag('V'), b"qV");
    }

    #[test]
    fn nonsense_thresholds_are_refused() {
        assert!(parse(&["--compression-level", "10"]).validate().is_err());
        assert!(parse(&["--tag-prefix", "ov"]).validate().is_err());
    }

    #[test]
    fn a_dash_is_accepted_for_either_end() {
        let a = Harness::try_parse_from(["overlap", "-", "-"]).unwrap().args;
        assert_eq!(a.input.as_os_str(), "-");
        assert_eq!(a.output.as_os_str(), "-");
        assert!(a.validate().is_ok());
    }

    #[test]
    fn stats_are_off_unless_asked_for() {
        assert!(parse(&[]).stats.is_none());
        // Stderr, so a stats file does not collide with a BAM on stdout.
        assert_eq!(parse(&["--stats", "-"]).stats.unwrap().as_os_str(), "-");
    }

    #[test]
    fn policies_map_through() {
        assert_eq!(parse(&["--keep", "r2"]).options().keep, Keep::R2);
        assert!(parse(&["--clip-mode", "hard"]).options().hard_clip);
        assert_eq!(parse(&["--length-tolerance", "2"]).options().length_tolerance, 2);
    }

}