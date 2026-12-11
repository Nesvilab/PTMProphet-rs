// SPDX-License-Identifier: LGPL-3.0-or-later
// SPDX-FileCopyrightText: 2026 The Regents of the University of Michigan

//! The enzyme of a search, the ends of a peptide the enzyme made by cutting at one of the peptide's
//! own residues, and the modifications that leave a residue cleavable.
//!
//! Two rules follow, both PTMProphet-rs's own:
//! * At an end the enzyme cut at one of the peptide's residues (the C-terminal K of a tryptic
//!   peptide, the N-terminal D of an Asp-N one), the length-1 ions of that side (y1, z1 and x1, or b1
//!   and c1) are not matched. They tell only whether that residue is modified, and the unmodified
//!   y1 of K (147.11) can sit under the scan range while a modification's own fragment ions mimic
//!   the modified one.
//! * A modification that blocks the enzyme is not placed on the residue the enzyme cut at, as
//!   `--cleavage-block` says. A modification keeps a residue cleavable when it is a label put on
//!   before digestion that the enzyme still cuts after ([`keeps_cleavage`]).

/// The 20 standard amino acids. A specificity that cuts at all of them cuts anywhere.
const STANDARD_AAS: &str = "ACDEFGHIKLMNPQRSTVWY";

/// One specificity of a search's enzyme: the residues it cuts at (`cut`), the residues that stop it
/// (`no_cut`: after the cut residue for sense C, before it for sense N), and whether it cuts after
/// its residue (`sense` C, trypsin) or before it (`sense` N, Asp-N).
#[derive(Debug, Clone, PartialEq)]
pub struct Specificity {
    pub cut: Vec<char>,
    pub no_cut: Vec<char>,
    pub c_term: bool,
}

impl Specificity {
    /// The specificity of `cut`, `no_cut` and `sense` as a pepXML writes them (`KR`, `P`, `C`):
    /// letters only, in upper case, and sense C unless `sense` is N. `None` when `cut` has no residue
    /// (MSFragger's nonspecific `@`, its `nocleavage`) or holds every standard residue: such an
    /// enzyme cuts anywhere or nowhere, so no end of a peptide says it cut there.
    pub fn new(cut: &str, no_cut: &str, sense: &str) -> Option<Specificity> {
        let letters = |s: &str| s.chars().filter(char::is_ascii_alphabetic).map(|c| c.to_ascii_uppercase()).collect::<Vec<char>>();
        let s = Specificity { cut: letters(cut), no_cut: letters(no_cut), c_term: !sense.trim().eq_ignore_ascii_case("N") };
        (!s.cut.is_empty() && !STANDARD_AAS.chars().all(|aa| s.cut.contains(&aa))).then_some(s)
    }

    /// Whether this specificity cleaves between `pre` and `post`.
    fn cleaves(&self, pre: char, post: char) -> bool {
        if self.c_term {
            self.cut.contains(&pre) && !self.no_cut.contains(&post)
        } else {
            self.cut.contains(&post) && !self.no_cut.contains(&pre)
        }
    }
}

/// The ends of a PSM's peptide the enzyme made by cutting at one of the peptide's own residues: `c`
/// after its last residue (a sense-C enzyme), `n` before its first (a sense-N enzyme).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CutEnds {
    pub n: bool,
    pub c: bool,
}

/// [`CutEnds`] of the peptide `seq` under `enzyme` (empty: a nonspecific digestion, no end is cut).
/// `prev` and `next` hold the residue before and after the peptide in each protein it maps to
/// (`peptide_prev_aa`/`peptide_next_aa` of the hit and its `<alternative_protein>`s), `-` at a
/// protein's terminus and `None` where the pepXML does not give it.
pub fn cut_ends(enzyme: &[Specificity], seq: &str, prev: &[Option<char>], next: &[Option<char>]) -> CutEnds {
    let mut residues = seq.chars().map(|c| c.to_ascii_uppercase());
    let first = residues.next();
    let last = residues.next_back().or(first);
    CutEnds {
        n: first.is_some_and(|first| cut_before_start(enzyme, first, prev)),
        c: last.is_some_and(|last| cut_after_end(enzyme, last, next)),
    }
}

/// Whether a peptide ending in `last` was made by the enzyme cutting after that residue in every
/// protein it maps to: `next` holds the residue after the peptide in each. True when every `next` is
/// a residue that a sense-C specificity cleaves before, after `last`, and that no sense-N specificity
/// cleaves before (that would have made the end whatever `last` carries). False at a protein's
/// C-terminus (nothing was cut), before a no-cut residue, with any `next` unknown, and under an
/// enzyme that cuts after nothing.
pub fn cut_after_end(enzyme: &[Specificity], last: char, next: &[Option<char>]) -> bool {
    !next.is_empty()
        && next.iter().all(|&post| {
            post.is_some_and(|post| {
                post != '-'
                    && enzyme.iter().any(|s| s.c_term && s.cleaves(last, post))
                    && !enzyme.iter().any(|s| !s.c_term && s.cleaves(last, post))
            })
        })
}

/// [`cut_after_end`] mirrored: whether a peptide starting with `first` was made by the enzyme
/// cutting before that residue in every protein it maps to, `prev` holding the residue before the
/// peptide in each. True when every `prev` is a residue that a sense-N specificity cleaves after,
/// before `first`, and that no sense-C specificity cleaves after. False at a protein's N-terminus,
/// after a no-cut residue, with any `prev` unknown, and under an enzyme that cuts before nothing.
pub fn cut_before_start(enzyme: &[Specificity], first: char, prev: &[Option<char>]) -> bool {
    !prev.is_empty()
        && prev.iter().all(|&pre| {
            pre.is_some_and(|pre| {
                pre != '-'
                    && enzyme.iter().any(|s| !s.c_term && s.cleaves(pre, first))
                    && !enzyme.iter().any(|s| s.c_term && s.cleaves(pre, first))
            })
        })
}

/// Modifications of K that leave it cleavable, in Da: labels put on before digestion that trypsin
/// still cuts after. SILAC Lys4, Lys6, Lys8; mTRAQ Δ0, Δ4, Δ8; iTRAQ 4-plex 115, 116/117, 114;
/// iTRAQ 8-plex; TMTzero, TMTduplex, TMT 6/10/11-plex, super-heavy TMT; TMTproZero, TMTpro,
/// deuterated TMTpro, super-heavy TMTpro; Lys8 with TMT 6/10/11-plex and with TMTpro. MSFragger's
/// default list. Dimethyl labels and the GlyGly remnant (+114.042927) are left out, so they block.
const CLEAVABLE_K: [f64; 20] = [
    4.025107, 6.020129, 8.014199, 140.094963, 144.099599, 144.102063, 144.105918, 148.109162, 224.152478, 225.155833,
    229.162932, 235.176741, 237.177131, 295.189592, 304.199040, 304.205360, 304.207146, 304.210068, 312.221344,
    313.231019,
];

/// Modifications of R that leave it cleavable, in Da: SILAC Arg4, Arg6, Arg10, and monomethylation,
/// after which trypsin still cuts in part. MSFragger's default list. Citrullination (+0.984016) and
/// dimethylation (+28.031300) are left out, so they block.
const CLEAVABLE_R: [f64; 4] = [3.988140, 6.020129, 10.008269, 14.015650];

/// How close, in Da, a modification's mass must be to a listed one, and modifications that add up
/// to nothing must come to zero.
const CLEAVABLE_TOL: f64 = 0.001;

/// Whether `residue` carrying the modifications `shifts` (in Da; every modification on it, fixed or
/// variable) stays cleavable: when they add up to nothing (a residue with shifts that cancel is
/// unmodified), or when each one is on that residue's list ([`CLEAVABLE_K`], [`CLEAVABLE_R`]). A
/// shift under [`CLEAVABLE_TOL`] counts as none. Any other residue, or any modification not listed,
/// blocks the enzyme, so fixed TMT with Lys8 on K keeps it cleavable, and fixed TMT with acetyl
/// (−187.15237) does not.
pub fn keeps_cleavage(residue: char, shifts: &[f64]) -> bool {
    let shifts: Vec<f64> = shifts.iter().copied().filter(|s| s.abs() >= CLEAVABLE_TOL).collect();
    if shifts.iter().sum::<f64>().abs() < CLEAVABLE_TOL {
        return true;
    }
    let listed: &[f64] = match residue.to_ascii_uppercase() {
        'K' => &CLEAVABLE_K,
        'R' => &CLEAVABLE_R,
        _ => &[],
    };
    shifts.iter().all(|s| listed.iter().any(|l| (l - s).abs() <= CLEAVABLE_TOL))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(cut: &str, no_cut: &str, c_term: bool) -> Specificity {
        Specificity { cut: cut.chars().collect(), no_cut: no_cut.chars().collect(), c_term }
    }

    fn aas(s: &str) -> Vec<Option<char>> {
        s.chars().map(Some).collect()
    }

    #[test]
    fn a_specificity_needs_a_residue_and_must_not_cut_everywhere() {
        assert_eq!(Specificity::new("KR", "P", "C"), Some(spec("KR", "P", true)));
        assert_eq!(Specificity::new("d", "", "N"), Some(spec("D", "", false)));
        assert_eq!(Specificity::new("KR", "", ""), Some(spec("KR", "", true)), "sense C unless N");
        for nowhere in ["", "@", "-", "ACDEFGHIKLMNPQRSTVWY"] {
            assert_eq!(Specificity::new(nowhere, "", "C"), None, "{nowhere:?}");
        }
    }

    #[test]
    fn a_cut_after_end_is_one_only_a_cut_after_the_last_residue_made() {
        let strict = [spec("KR", "", true)];
        // Cut after K or R, in every protein the peptide maps to.
        assert!(cut_after_end(&strict, 'K', &aas("A")));
        assert!(cut_after_end(&strict, 'R', &aas("GP")));
        // A protein's C-terminus in any of them, no next residue given, a last residue not cut after.
        assert!(!cut_after_end(&strict, 'K', &aas("A-")));
        assert!(!cut_after_end(&strict, 'K', &[]));
        assert!(!cut_after_end(&strict, 'S', &aas("A")));
        // A protein whose next residue is unknown: the end may not be a cut.
        assert!(!cut_after_end(&strict, 'K', &[Some('A'), None]));
        assert!(!cut_after_end(&strict, 'K', &[None]));
        // Trypsin that does not cut before P; an enzyme that cuts before its residue; none at all.
        let trypsin = [spec("KR", "P", true)];
        assert!(!cut_after_end(&trypsin, 'K', &aas("P")) && cut_after_end(&trypsin, 'K', &aas("A")));
        assert!(!cut_after_end(&[spec("K", "", false)], 'K', &aas("K")));
        assert!(!cut_after_end(&[], 'K', &aas("A")));
        // Trypsin with Asp-N: before a D either could have made the end.
        let two = [spec("KR", "", true), spec("D", "", false)];
        assert!(!cut_after_end(&two, 'K', &aas("D")) && cut_after_end(&two, 'K', &aas("E")));
    }

    #[test]
    fn a_cut_before_start_mirrors_a_cut_after_end() {
        let aspn = [spec("D", "", false)];
        assert!(cut_before_start(&aspn, 'D', &aas("A")));
        assert!(cut_before_start(&aspn, 'D', &aas("GK")));
        // A protein's N-terminus in any of them, no previous residue given, a first residue not cut before.
        assert!(!cut_before_start(&aspn, 'D', &aas("A-")));
        assert!(!cut_before_start(&aspn, 'D', &[]));
        assert!(!cut_before_start(&aspn, 'D', &[Some('A'), None]));
        assert!(!cut_before_start(&aspn, 'E', &aas("A")));
        // A no-cut residue before it; a sense-C enzyme; none at all.
        assert!(!cut_before_start(&[spec("K", "P", false)], 'K', &aas("P")));
        assert!(cut_before_start(&[spec("K", "P", false)], 'K', &aas("A")));
        assert!(!cut_before_start(&[spec("KR", "", true)], 'A', &aas("K")));
        assert!(!cut_before_start(&[], 'D', &aas("A")));
        // Trypsin with Asp-N: after a K either could have made the start.
        let two = [spec("KR", "", true), spec("D", "", false)];
        assert!(!cut_before_start(&two, 'D', &aas("K")) && cut_before_start(&two, 'D', &aas("E")));
    }

    #[test]
    fn cut_ends_judges_both_ends_of_the_peptide() {
        let trypsin = [spec("KR", "P", true)];
        assert_eq!(cut_ends(&trypsin, "PEPTIDEK", &aas("R"), &aas("A")), CutEnds { n: false, c: true });
        // Semi-tryptic: the end not cut at K or R is no cut end.
        assert_eq!(cut_ends(&trypsin, "PEPTIDEL", &aas("R"), &aas("A")), CutEnds::default());
        // A protein's C-terminal peptide.
        assert_eq!(cut_ends(&trypsin, "PEPTIDEK", &aas("R"), &aas("-")), CutEnds::default());
        let aspn = [spec("D", "", false)];
        assert_eq!(cut_ends(&aspn, "DPEPTIDE", &aas("A"), &aas("D")), CutEnds { n: true, c: false });
        // Both senses: each end judged by its own.
        let both = [spec("KR", "", true), spec("D", "", false)];
        assert_eq!(cut_ends(&both, "DPEPTIK", &aas("A"), &aas("A")), CutEnds { n: true, c: true });
        // Nonspecific, and a one-residue peptide.
        assert_eq!(cut_ends(&[], "PEPTIDEK", &aas("R"), &aas("A")), CutEnds::default());
        assert_eq!(cut_ends(&trypsin, "K", &aas("R"), &aas("A")), CutEnds { n: false, c: true });
        assert_eq!(cut_ends(&trypsin, "", &aas("R"), &aas("A")), CutEnds::default());
    }

    /// The defaults of the K and R lists, matched within 0.001 Da; every modification on the residue
    /// must be listed, unless they add up to nothing.
    #[test]
    fn labels_put_on_before_digestion_keep_the_residue_cleavable() {
        // Listed labels, alone and as FragPipe writes them in --mods (float precision).
        for k in [229.16293, 304.20715, 8.014199, 237.177131, 144.1021] {
            assert!(keeps_cleavage('K', &[k]), "K {k}");
        }
        for r in [10.008269, 14.01565, 3.98814] {
            assert!(keeps_cleavage('R', &[r]), "R {r}");
        }
        // Not listed: acetyl, GlyGly, dimethyl K; dimethyl and citrullinated R.
        for k in [42.010565, 114.042927, 28.0313] {
            assert!(!keeps_cleavage('K', &[k]), "K {k}");
        }
        for r in [28.0313, 0.984016] {
            assert!(!keeps_cleavage('R', &[r]), "R {r}");
        }
        // Within 0.001 Da, not beyond.
        assert!(keeps_cleavage('K', &[229.1639]) && !keeps_cleavage('K', &[229.1645]));
        // Several on one residue: fixed TMT with Lys8 stays cleavable; with acetyl or K-GG without TMT
        // it blocks; shifts that cancel are no modification.
        assert!(keeps_cleavage('K', &[229.162932, 8.014199]));
        assert!(!keeps_cleavage('K', &[229.162932, -187.15237]));
        assert!(!keeps_cleavage('K', &[229.162932, -115.12]));
        assert!(keeps_cleavage('K', &[229.162932, -229.162932]));
        assert!(keeps_cleavage('K', &[0.0, 229.16293]), "a zero shift is no modification");
        // Other residues keep no label.
        assert!(!keeps_cleavage('D', &[14.01565]) && !keeps_cleavage('E', &[229.16293]));
        assert!(keeps_cleavage('D', &[]));
    }
}
