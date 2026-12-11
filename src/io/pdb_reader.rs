//! PDB reader: parses ATOM/HETATM records (multi-model aware), infers the amino-acid sequence
//! from residue names, and maps coordinates onto a FOLDX-MD topology by residue order and atom
//! name. This allows restarting from any frame of a FOLDX-MD trajectory, or importing capped
//! peptides produced by other programs (extra atoms such as non-polar hydrogens are ignored).

use std::path::Path;

use crate::chem::amino_acids;
use crate::chem::polypeptide::Topology;
use crate::math::Vec3;
use crate::FoldxError;

/// One ATOM/HETATM record.
#[derive(Clone, Debug, PartialEq)]
pub struct PdbAtomRecord {
    pub serial: i64,
    pub name: String,
    pub res_name: String,
    pub chain: char,
    pub res_seq: i64,
    pub insertion: char,
    pub pos: Vec3,
}

/// One MODEL (or the whole file when no MODEL records are present).
#[derive(Clone, Debug, Default)]
pub struct PdbModel {
    pub atoms: Vec<PdbAtomRecord>,
}

/// A residue of a parsed model: name and atom records in file order.
#[derive(Clone, Debug)]
pub struct PdbResidue<'a> {
    pub res_name: &'a str,
    pub atoms: Vec<&'a PdbAtomRecord>,
}

impl PdbModel {
    /// Group atoms into residues (a new residue starts when chain, number or insertion code change).
    pub fn residues(&self) -> Vec<PdbResidue<'_>> {
        let mut out: Vec<PdbResidue> = Vec::new();
        let mut key: Option<(char, i64, char)> = None;
        for a in &self.atoms {
            let k = (a.chain, a.res_seq, a.insertion);
            if key != Some(k) {
                out.push(PdbResidue {
                    res_name: &a.res_name,
                    atoms: Vec::new(),
                });
                key = Some(k);
            }
            out.last_mut().unwrap().atoms.push(a);
        }
        out
    }
}

fn field(line: &str, a: usize, b: usize) -> &str {
    let b = b.min(line.len());
    if a >= b {
        ""
    } else {
        line.get(a..b).unwrap_or("").trim()
    }
}

fn parse_f64(line: &str, a: usize, b: usize, lineno: usize) -> Result<f64, FoldxError> {
    field(line, a, b).parse().map_err(|_| {
        FoldxError::new(format!(
            "line {lineno}: invalid coordinate field '{}'",
            field(line, a, b)
        ))
    })
}

/// Parse PDB text into models.
pub fn parse_pdb(text: &str) -> Result<Vec<PdbModel>, FoldxError> {
    let mut models: Vec<PdbModel> = Vec::new();
    let mut current: Option<PdbModel> = None;
    let mut loose = PdbModel::default();
    for (k, line) in text.lines().enumerate() {
        let lineno = k + 1;
        let rec = field(line, 0, 6);
        match rec {
            "MODEL" => current = Some(PdbModel::default()),
            "ENDMDL" => {
                if let Some(m) = current.take() {
                    models.push(m);
                }
            }
            "ATOM" | "HETATM" => {
                if line.len() < 54 {
                    return Err(FoldxError::new(format!(
                        "line {lineno}: truncated {rec} record"
                    )));
                }
                let atom = PdbAtomRecord {
                    serial: field(line, 6, 11).parse().unwrap_or(0),
                    name: field(line, 12, 16).to_string(),
                    res_name: field(line, 17, 20).to_string(),
                    chain: line.chars().nth(21).unwrap_or(' '),
                    res_seq: field(line, 22, 26).parse().map_err(|_| {
                        FoldxError::new(format!("line {lineno}: invalid residue number"))
                    })?,
                    insertion: line.chars().nth(26).unwrap_or(' '),
                    pos: Vec3::new(
                        parse_f64(line, 30, 38, lineno)?,
                        parse_f64(line, 38, 46, lineno)?,
                        parse_f64(line, 46, 54, lineno)?,
                    ),
                };
                match current.as_mut() {
                    Some(m) => m.atoms.push(atom),
                    None => loose.atoms.push(atom),
                }
            }
            _ => {}
        }
    }
    if let Some(m) = current.take() {
        models.push(m);
    }
    if models.is_empty() && !loose.atoms.is_empty() {
        models.push(loose);
    }
    if models.is_empty() {
        return Err(FoldxError::new("no ATOM/HETATM records found"));
    }
    Ok(models)
}

/// Read and parse a PDB file.
pub fn read_pdb_file<P: AsRef<Path>>(path: P) -> Result<Vec<PdbModel>, FoldxError> {
    let p = path.as_ref();
    let text = std::fs::read_to_string(p)
        .map_err(|e| FoldxError::new(format!("cannot read {}: {e}", p.display())))?;
    parse_pdb(&text)
}

/// One-letter sequence of the amino-acid residues of a model (ACE/NME caps, water and ions are
/// skipped; HIS variants HID/HIE/HIP/HSD/HSE/HSP map to H, CYX to C).
pub fn sequence_from_model(model: &PdbModel) -> Result<String, FoldxError> {
    let mut seq = String::new();
    for r in model.residues() {
        let name = r.res_name.to_ascii_uppercase();
        let name = match name.as_str() {
            "ACE" | "NME" | "NMA" | "HOH" | "WAT" | "NA" | "CL" | "K" => continue,
            "HID" | "HIE" | "HIP" | "HSD" | "HSE" | "HSP" => "HIS".to_string(),
            "CYX" | "CYM" => "CYS".to_string(),
            _ => name,
        };
        let aa = amino_acids::by_name3(&name).ok_or_else(|| {
            FoldxError::new(format!("unsupported residue '{}' in PDB", r.res_name))
        })?;
        seq.push(aa.code);
    }
    if seq.is_empty() {
        return Err(FoldxError::new("PDB model contains no amino-acid residues"));
    }
    Ok(seq)
}

/// Accepted alternative names for an atom of the FOLDX-MD topology.
fn aliases(res_name: &str, atom: &str) -> &'static [&'static str] {
    match (res_name, atom) {
        (_, "H") => &["H", "HN", "H1"],
        ("NME", "CH3") => &["CH3", "C", "CA"],
        ("ACE", "CH3") => &["CH3", "CA"],
        ("ILE", "CD1") => &["CD1", "CD"],
        _ => &[],
    }
}

/// Coordinates for every atom of `top`, taken from `model` by residue order and atom name.
/// The model must contain the ACE and NME caps (as FOLDX-MD trajectories do).
pub fn coordinates_for_topology(model: &PdbModel, top: &Topology) -> Result<Vec<Vec3>, FoldxError> {
    let residues: Vec<PdbResidue> = model
        .residues()
        .into_iter()
        .filter(|r| !matches!(r.res_name, "HOH" | "WAT" | "NA" | "CL" | "K"))
        .collect();
    if residues.len() != top.residues.len() {
        return Err(FoldxError::new(format!(
            "PDB has {} residues but the topology ACE-{}-NME has {} (caps are required)",
            residues.len(),
            top.sequence(),
            top.residues.len()
        )));
    }
    let mut pos = vec![Vec3::ZERO; top.n_atoms()];
    let mut missing: Vec<String> = Vec::new();
    for (ri, (tres, pres)) in top.residues.iter().zip(&residues).enumerate() {
        for i in tres.atom_range() {
            let name = top.atoms[i].name;
            let alts = aliases(tres.name3, name);
            let found = if alts.is_empty() {
                pres.atoms.iter().find(|a| a.name == name)
            } else {
                alts.iter()
                    .find_map(|alt| pres.atoms.iter().find(|a| a.name == *alt))
            };
            match found {
                Some(a) => pos[i] = a.pos,
                None => missing.push(format!("{}{}:{}", tres.name3, ri + 1, name)),
            }
        }
    }
    if !missing.is_empty() {
        let shown: Vec<&str> = missing.iter().take(10).map(|s| s.as_str()).collect();
        return Err(FoldxError::new(format!(
            "{} atom(s) missing from PDB: {}{}",
            missing.len(),
            shown.join(", "),
            if missing.len() > 10 { ", ..." } else { "" }
        )));
    }
    Ok(pos)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::polypeptide::{Conformation, Peptide};
    use crate::io::pdb_writer::PdbTrajectoryWriter;

    #[test]
    fn roundtrip_through_writer() {
        let p = Peptide::build("ACDEFGHIKLMNPQRSTVWY", &Conformation::AlphaHelix).unwrap();
        let mut w = PdbTrajectoryWriter::new(Vec::new(), &p.topology, "rt").unwrap();
        let mut shifted = p.positions.clone();
        w.write_model(&p.topology, &p.positions, &[]).unwrap();
        shifted.iter_mut().for_each(|x| x.x += 1.0);
        w.write_model(&p.topology, &shifted, &[]).unwrap();
        let text = String::from_utf8(w.finish(&p.topology).unwrap()).unwrap();
        let models = parse_pdb(&text).unwrap();
        assert_eq!(models.len(), 2);
        assert_eq!(
            sequence_from_model(&models[1]).unwrap(),
            "ACDEFGHIKLMNPQRSTVWY"
        );
        let pos = coordinates_for_topology(&models[1], &p.topology).unwrap();
        for (a, b) in pos.iter().zip(&shifted) {
            assert!(a.distance(*b) < 1e-3, "PDB precision is 1e-3 Å");
        }
    }

    #[test]
    fn missing_atoms_are_reported() {
        let p = Peptide::build("AA", &Conformation::Extended).unwrap();
        let mut w = PdbTrajectoryWriter::new(Vec::new(), &p.topology, "x").unwrap();
        w.write_model(&p.topology, &p.positions, &[]).unwrap();
        let text = String::from_utf8(w.finish(&p.topology).unwrap()).unwrap();
        let filtered: String = text
            .lines()
            .filter(|l| !(l.starts_with("ATOM") && &l[12..16] == " CB "))
            .map(|l| format!("{l}\n"))
            .collect();
        let m = &parse_pdb(&filtered).unwrap()[0];
        let err = coordinates_for_topology(m, &p.topology).unwrap_err();
        assert!(err.0.contains("2 atom(s) missing"), "{err}");
    }

    #[test]
    fn plain_file_without_model_records() {
        let text =
            "ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00  0.00           N\n";
        let m = parse_pdb(text).unwrap();
        assert_eq!(m.len(), 1);
        assert_eq!(m[0].atoms[0].name, "N");
        assert!((m[0].atoms[0].pos.z + 6.504).abs() < 1e-12);
    }
}
