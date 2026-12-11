//! Multi-model PDB trajectory writer (HEADER / REMARK / MODEL / ATOM / TER / ENDMDL / CONECT /
//! END, PDB v3.3 fixed columns) and a CSV writer for thermodynamic telemetry.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::chem::polypeptide::Topology;
use crate::forcefield::EnergyTerms;
use crate::math::Vec3;

/// Format the 4-character PDB atom-name field: names shorter than four characters with a
/// one-letter element start in column 14 (e.g. " CA "), four-character names start in column 13.
pub fn format_atom_name(name: &str) -> String {
    if name.len() >= 4 {
        format!("{:<4}", &name[..4])
    } else {
        format!(" {:<3}", name)
    }
}

/// One fixed-column ATOM record (80 characters, no trailing newline).
pub fn format_atom_record(
    serial: usize,
    name: &str,
    res_name: &str,
    chain: char,
    res_seq: usize,
    pos: Vec3,
    occupancy: f64,
    b_factor: f64,
    element: &str,
) -> String {
    format!(
        "ATOM  {:>5} {}{}{:>3} {}{:>4}{}   {:>8.3}{:>8.3}{:>8.3}{:>6.2}{:>6.2}          {:>2}  ",
        serial % 100_000,
        format_atom_name(name),
        ' ',
        res_name,
        chain,
        res_seq % 10_000,
        ' ',
        pos.x,
        pos.y,
        pos.z,
        occupancy,
        b_factor,
        element
    )
}

/// Streaming multi-model PDB writer.
pub struct PdbTrajectoryWriter<W: Write> {
    out: W,
    models: usize,
}

impl PdbTrajectoryWriter<BufWriter<File>> {
    /// Create a trajectory file and write the header.
    pub fn create<P: AsRef<Path>>(path: P, top: &Topology, title: &str) -> io::Result<Self> {
        let f = File::create(path)?;
        Self::new(BufWriter::new(f), top, title)
    }
}

impl<W: Write> PdbTrajectoryWriter<W> {
    pub fn new(mut out: W, top: &Topology, title: &str) -> io::Result<Self> {
        writeln!(
            out,
            "{:<80}",
            "HEADER    DE NOVO PROTEIN FOLDING TRAJECTORY      FOLDX-MD"
        )?;
        writeln!(out, "{:<80}", format!("TITLE     {}", title))?;
        writeln!(
            out,
            "{:<80}",
            format!("REMARK   1 SEQUENCE ACE-{}-NME", top.sequence())
        )?;
        writeln!(
            out,
            "{:<80}",
            "REMARK   1 POLAR-HYDROGEN UNITED-ATOM MODEL; ENERGIES IN KCAL/MOL"
        )?;
        Ok(Self { out, models: 0 })
    }

    pub fn models_written(&self) -> usize {
        self.models
    }

    /// Write one MODEL … ENDMDL block. `remarks` are emitted as REMARK 250 lines inside the model.
    pub fn write_model(
        &mut self,
        top: &Topology,
        pos: &[Vec3],
        remarks: &[String],
    ) -> io::Result<()> {
        self.models += 1;
        writeln!(self.out, "{:<80}", format!("MODEL     {:>4}", self.models))?;
        for r in remarks {
            writeln!(self.out, "{:<80}", format!("REMARK 250 {}", r))?;
        }
        let mut last_res = 0;
        for (i, a) in top.atoms.iter().enumerate() {
            let res = &top.residues[a.residue];
            last_res = a.residue + 1;
            writeln!(
                self.out,
                "{}",
                format_atom_record(
                    i + 1,
                    a.name,
                    res.name3,
                    'A',
                    a.residue + 1,
                    pos[i],
                    1.0,
                    0.0,
                    a.ty.element().symbol()
                )
            )?;
        }
        let last_name = top.residues.last().map(|r| r.name3).unwrap_or("UNK");
        writeln!(
            self.out,
            "{:<80}",
            format!(
                "TER   {:>5}      {:>3} A{:>4}",
                top.atoms.len() + 1,
                last_name,
                last_res
            )
        )?;
        writeln!(self.out, "{:<80}", "ENDMDL")?;
        Ok(())
    }

    /// Write CONECT records for every covalent bond and the END record; returns the sink.
    pub fn finish(mut self, top: &Topology) -> io::Result<W> {
        for (i, nb) in top.adjacency.iter().enumerate() {
            for chunk in nb.chunks(4) {
                let mut line = format!("CONECT{:>5}", i + 1);
                for &j in chunk {
                    line.push_str(&format!("{:>5}", j + 1));
                }
                writeln!(self.out, "{:<80}", line)?;
            }
        }
        writeln!(self.out, "{:<80}", "END")?;
        self.out.flush()?;
        Ok(self.out)
    }
}

/// Write a single-model PDB file.
pub fn write_pdb<P: AsRef<Path>>(
    path: P,
    top: &Topology,
    pos: &[Vec3],
    title: &str,
) -> io::Result<()> {
    let mut w = PdbTrajectoryWriter::create(path, top, title)?;
    w.write_model(top, pos, &[])?;
    w.finish(top)?;
    Ok(())
}

/// One row of thermodynamic / structural telemetry.
#[derive(Clone, Copy, Debug)]
pub struct MetricsRow {
    pub phase: &'static str,
    pub step: u64,
    pub time_ps: f64,
    pub temperature: f64,
    pub kinetic: f64,
    pub terms: EnergyTerms,
    pub rg: f64,
    pub rmsd_helix: f64,
    pub helix_fraction: f64,
    pub hbonds_i_i4: usize,
}

/// CSV telemetry writer.
pub struct CsvMetricsWriter<W: Write> {
    out: W,
}

impl CsvMetricsWriter<BufWriter<File>> {
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Self::new(BufWriter::new(File::create(path)?))
    }
}

impl<W: Write> CsvMetricsWriter<W> {
    pub const HEADER: &'static str = "phase,step,time_ps,temperature_K,E_potential,E_kinetic,E_total,E_bond,E_angle,E_dihedral,E_improper,E_vdw,E_elec,E_vdw14,E_elec14,E_hbond,E_gb_polar,E_gb_nonpolar,Rg_A,RMSD_helix_A,helix_fraction,hbonds_i_i4";

    pub fn new(mut out: W) -> io::Result<Self> {
        writeln!(out, "{}", Self::HEADER)?;
        Ok(Self { out })
    }

    pub fn write_row(&mut self, r: &MetricsRow) -> io::Result<()> {
        let t = &r.terms;
        let ep = t.total();
        writeln!(
            self.out,
            "{},{},{:.4},{:.2},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.4},{:.4},{:.4},{}",
            r.phase,
            r.step,
            r.time_ps,
            r.temperature,
            ep,
            r.kinetic,
            ep + r.kinetic,
            t.bond,
            t.angle,
            t.dihedral,
            t.improper,
            t.vdw,
            t.elec,
            t.vdw14,
            t.elec14,
            t.hbond,
            t.gb_polar,
            t.gb_nonpolar,
            r.rg,
            r.rmsd_helix,
            r.helix_fraction,
            r.hbonds_i_i4
        )
    }

    pub fn finish(mut self) -> io::Result<W> {
        self.out.flush()?;
        Ok(self.out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::polypeptide::{Conformation, Peptide};

    #[test]
    fn atom_record_columns() {
        let l = format_atom_record(
            1,
            "CA",
            "ALA",
            'A',
            2,
            Vec3::new(1.0, -2.5, 30.125),
            1.0,
            0.0,
            "C",
        );
        assert_eq!(l.len(), 80);
        assert_eq!(&l[0..6], "ATOM  ");
        assert_eq!(&l[12..16], " CA ");
        assert_eq!(&l[17..20], "ALA");
        assert_eq!(&l[21..22], "A");
        assert_eq!(&l[22..26], "   2");
        assert_eq!(&l[30..38], "   1.000");
        assert_eq!(&l[38..46], "  -2.500");
        assert_eq!(&l[46..54], "  30.125");
        assert_eq!(&l[76..78], " C");
        let l = format_atom_record(7, "HH11", "ARG", 'A', 3, Vec3::ZERO, 1.0, 0.0, "H");
        assert_eq!(&l[12..16], "HH11");
    }

    #[test]
    fn trajectory_structure() {
        let p = Peptide::build("AAA", &Conformation::Extended).unwrap();
        let mut w = PdbTrajectoryWriter::new(Vec::new(), &p.topology, "test").unwrap();
        w.write_model(&p.topology, &p.positions, &["E = 0".into()])
            .unwrap();
        w.write_model(&p.topology, &p.positions, &[]).unwrap();
        let buf = w.finish(&p.topology).unwrap();
        let s = String::from_utf8(buf).unwrap();
        assert_eq!(s.lines().filter(|l| l.starts_with("MODEL")).count(), 2);
        assert_eq!(s.lines().filter(|l| l.starts_with("ENDMDL")).count(), 2);
        assert_eq!(
            s.lines().filter(|l| l.starts_with("ATOM")).count(),
            2 * p.topology.n_atoms()
        );
        assert!(s.lines().any(|l| l.starts_with("CONECT")));
        assert!(s.trim_end().ends_with("END"));
    }
}
