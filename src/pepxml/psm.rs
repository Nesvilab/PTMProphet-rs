// SPDX-License-Identifier: LGPL-3.0-or-later
// SPDX-FileCopyrightText: 2026 The Regents of the University of Michigan
// SPDX-FileCopyrightText: 2011 David Shteynberg
// Translated into Rust from TPP 6.3.2 src/Validation/PTMProphetParser/PTMProphetParser.cpp
// (LGPL-2.1-or-later); modified by the University of Michigan, 2026.

//! Streaming PSM reader — shared by the EM read pass and the localizing write pass.
//!
//! Walks the pepXML linearly and yields one [`PsmRecord`] per `spectrum_query` whose rank-1
//! `search_hit` carries a `<modification_info>`. Each record carries everything needed to build an
//! [`crate::mpx::Mpx`]: the stripped peptide, the position→absolute-mass map (`pep_mods_hash`
//! convention: key 0 = N-term, `len+1` = C-term, 1..len = residues), charge, calc neutral mass,
//! scan number, and the probability-hash key. The mzML path is assigned later from the `--filelist`,
//! never read from the pepXML.

use std::collections::BTreeMap;

use crate::pepxml::index::{atof, atoi, for_each_tag};
use crate::pepxml::tag::Tag;

/// One PSM (rank-1 hit) ready for localization.
#[derive(Debug, Clone, Default)]
pub struct PsmRecord {
    pub exp_label: String,
    pub spectrum: String,
    pub scan: i64,
    /// The spectrum's native ID (`spectrumNativeID`, XML entities decoded); empty if absent.
    pub native_id: String,
    pub charge: i32,
    pub calc_neut_mass: f64,
    pub pep_seq: String,
    /// position → absolute residue+mod mass (0 = N-term, len+1 = C-term).
    pub pep_mods: BTreeMap<usize, f64>,
    /// mzML path for this PSM, assigned from the `--filelist` (never read from the pepXML).
    pub data_file: String,
    /// The residue after the peptide in each protein it maps to (`peptide_next_aa` of the rank-1
    /// hit and of its `<alternative_protein>`s), `-` at a protein's C-terminus, `None` for a protein
    /// whose `peptide_next_aa` is not given.
    pub next_aa: Vec<Option<char>>,
    /// The residue before the peptide in each protein it maps to (`peptide_prev_aa`), as
    /// [`PsmRecord::next_aa`] holds the one after it.
    pub prev_aa: Vec<Option<char>>,
}

impl PsmRecord {
    /// The `spec_prob` hash key (`experiment_label + spectrum`).
    pub fn prob_key(&self) -> String {
        format!("{}{}", self.exp_label, self.spectrum)
    }
}

/// Iterate every rank-1, modified PSM in `content`, calling `f` for each.
pub fn for_each_psm(content: &str, mut f: impl FnMut(&PsmRecord)) {
    let mut cur = PsmRecord::default();
    let mut in_query = false;
    let mut hit_rank = 0i64;
    let mut sh_go = false; // inside the rank-1 search_hit
    let mut in_mod = false;
    let mut has_mod = false;

    for_each_tag(content, |tag| {
        let name = tag.name.as_str();
        match name {
            "spectrum_query" if tag.start => {
                cur = PsmRecord::default();
                cur.exp_label = tag.get("experiment_label").unwrap_or("").to_string();
                cur.spectrum = tag.get("spectrum").unwrap_or("").to_string();
                cur.charge = tag.get("assumed_charge").map(atoi).unwrap_or(0) as i32;
                cur.scan = tag.get("start_scan").map(atoi).unwrap_or(0);
                cur.native_id = tag.get("spectrumNativeID").map(xml_unescape).unwrap_or_default();
                in_query = true;
                hit_rank = 0;
                sh_go = false;
                in_mod = false;
                has_mod = false;
            }
            "search_hit" if tag.start => {
                hit_rank = tag.get("hit_rank").map(atoi).unwrap_or(1);
                if hit_rank == 1 {
                    sh_go = true;
                    cur.pep_seq = tag.get("peptide").unwrap_or("").to_string();
                    cur.calc_neut_mass = tag.get("calc_neutral_pep_mass").map(atof).unwrap_or(0.0);
                    cur.pep_mods.clear();
                    cur.next_aa.clear();
                    cur.next_aa.push(flanking_aa(tag, "peptide_next_aa"));
                    cur.prev_aa.clear();
                    cur.prev_aa.push(flanking_aa(tag, "peptide_prev_aa"));
                } else {
                    sh_go = false;
                }
            }
            "alternative_protein" if tag.start && sh_go => {
                cur.next_aa.push(flanking_aa(tag, "peptide_next_aa"));
                cur.prev_aa.push(flanking_aa(tag, "peptide_prev_aa"));
            }
            "modification_info" if tag.start && sh_go => {
                in_mod = true;
                has_mod = true;
                let len = cur.pep_seq.chars().count();
                if let Some(m) = tag.get("mod_nterm_mass") {
                    cur.pep_mods.insert(0, atof(m));
                }
                if let Some(m) = tag.get("mod_cterm_mass") {
                    cur.pep_mods.insert(len + 1, atof(m));
                }
            }
            "mod_aminoacid_mass" if in_mod && sh_go => {
                if let (Some(p), Some(m)) = (tag.get("position"), tag.get("mass")) {
                    cur.pep_mods.insert(atoi(p) as usize, atof(m));
                }
            }
            "modification_info" if tag.end && !tag.start => {
                in_mod = false;
            }
            "spectrum_query" if tag.end && !tag.start => {
                if in_query && has_mod && !cur.pep_seq.is_empty() {
                    f(&cur);
                }
                in_query = false;
            }
            _ => {}
        }
    });
}

/// A `<search_hit>`'s or `<alternative_protein>`'s `peptide_next_aa` or `peptide_prev_aa`
/// (`attribute`), upper case; `None` if absent.
fn flanking_aa(tag: &Tag, attribute: &str) -> Option<char> {
    tag.get(attribute).and_then(|s| s.chars().next()).map(|c| c.to_ascii_uppercase())
}

/// Decode the five predefined XML entities in an attribute value, as the mzML reader does for the
/// native IDs in its index, so the two compare equal.
fn xml_unescape(value: &str) -> String {
    if !value.contains('&') {
        return value.to_string();
    }
    value
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&amp;", "&")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    #[test]
    fn flanking_residues_come_from_the_hit_and_its_alternative_proteins() {
        let xml = concat!(
            "<spectrum_query spectrum=\"a.7.7.2\" start_scan=\"7\" assumed_charge=\"2\">\n",
            "<search_hit hit_rank=\"1\" peptide=\"PEPKATK\" peptide_next_aa=\"A\" peptide_prev_aa=\"r\" calc_neutral_pep_mass=\"600.0\">\n",
            "<alternative_protein protein=\"p2\" peptide_next_aa=\"-\" peptide_prev_aa=\"-\"/>\n",
            "<alternative_protein protein=\"p3\"></alternative_protein>\n",
            "<modification_info><mod_aminoacid_mass position=\"4\" mass=\"550.257\"/></modification_info>\n",
            "</search_hit>\n",
            "<search_hit hit_rank=\"2\" peptide=\"PEPKATR\" peptide_next_aa=\"G\" peptide_prev_aa=\"K\" calc_neutral_pep_mass=\"600.0\">\n",
            "<alternative_protein protein=\"p4\" peptide_next_aa=\"L\" peptide_prev_aa=\"K\"/>\n",
            "</search_hit>\n</spectrum_query>\n",
        );
        let mut got = Vec::new();
        for_each_psm(xml, |p| got.push((p.prev_aa.clone(), p.next_aa.clone())));
        // p3 gives no flanking residue: unknown, once (its end tag adds nothing).
        assert_eq!(
            got,
            vec![(vec![Some('R'), Some('-'), None], vec![Some('A'), Some('-'), None])],
            "the rank-1 hit's proteins only"
        );
    }

    #[test]
    fn native_id_is_read_and_unescaped() {
        let xml = concat!(
            "<spectrum_query spectrum=\"a.7.7.2\" start_scan=\"7\" spectrumNativeID=\"frame=7\" assumed_charge=\"2\">\n",
            "<search_hit hit_rank=\"1\" peptide=\"PEPMK\" calc_neutral_pep_mass=\"600.0\">\n",
            "<modification_info><mod_aminoacid_mass position=\"4\" mass=\"147.0354\"/></modification_info>\n",
            "</search_hit>\n</spectrum_query>\n",
            "<spectrum_query spectrum=\"a.8.8.2\" start_scan=\"8\" spectrumNativeID=\"id=&quot;8&quot; &amp;amp; more\" assumed_charge=\"2\">\n",
            "<search_hit hit_rank=\"1\" peptide=\"PEPMK\" calc_neutral_pep_mass=\"600.0\">\n",
            "<modification_info><mod_aminoacid_mass position=\"4\" mass=\"147.0354\"/></modification_info>\n",
            "</search_hit>\n</spectrum_query>\n",
            "<spectrum_query spectrum=\"a.9.9.2\" start_scan=\"9\" assumed_charge=\"2\">\n",
            "<search_hit hit_rank=\"1\" peptide=\"PEPMK\" calc_neutral_pep_mass=\"600.0\">\n",
            "<modification_info><mod_aminoacid_mass position=\"4\" mass=\"147.0354\"/></modification_info>\n",
            "</search_hit>\n</spectrum_query>\n",
        );
        let mut got = Vec::new();
        for_each_psm(xml, |p| got.push((p.scan, p.native_id.clone())));
        assert_eq!(
            got,
            vec![(7, "frame=7".to_string()), (8, "id=\"8\" &amp; more".to_string()), (9, String::new())],
            "entities are decoded once; a missing spectrumNativeID gives an empty ID"
        );
    }

    #[test]
    fn psm_stream_real_f05() {
        let path = Path::new("I:/test_ptmprophet_rs/ccrcc_phospho/ptmprophet/01CPTAC_CCRCC_Phosphoproteome_JHU_20171106/interact-01CPTAC_CCRCC_P_JHU_20171106_LUMOS_f05.pep.xml");
        if !path.exists() {
            eprintln!("[skip] test data not present");
            return;
        }
        let content = std::fs::read_to_string(path).unwrap();
        let mut count = 0usize;
        let mut scan3185: Option<PsmRecord> = None;
        for_each_psm(&content, |psm| {
            count += 1;
            if psm.scan == 3185 {
                scan3185 = Some(psm.clone());
            }
        });
        assert!(count > 1000, "modified PSMs = {count}");
        let p = scan3185.expect("scan 3185");
        assert_eq!(p.pep_seq, "ALRASESGI");
        assert_eq!(p.charge, 2);
        assert!((p.pep_mods[&0] - 230.17076).abs() < 1e-4); // n-term TMT
        assert!((p.pep_mods[&5] - 166.99835).abs() < 1e-4); // S5 phospho
        assert!(p.data_file.is_empty(), "data_file is assigned from the file-list, not the pepXML: {}", p.data_file);
        eprintln!("[ok] {count} modified PSMs; scan3185 = {} z{}", p.pep_seq, p.charge);
    }
}
