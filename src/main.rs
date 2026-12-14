//! FOLDX-MD command-line driver.
//!
//! Pipeline: build ACE-seq-NME (extended) → FIRE clash removal → replica-exchange torsional MC
//! folding → L-BFGS refinement → Langevin MD → multi-model PDB trajectory + CSV telemetry.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use foldx_md::analysis::{self, ramachandran};
use foldx_md::chem::{assign_secondary_structure, Conformation, Peptide, Topology};
use foldx_md::forcefield::{EnergyTerms, ForceField, ForceFieldSettings};
use foldx_md::integrator::{self, FireSettings, MdSettings, MdSimulation, RemcSettings};
use foldx_md::io::{self as fio, CsvMetricsWriter, MetricsRow, PdbTrajectoryWriter};
use foldx_md::math::Vec3;
use foldx_md::FoldxError;

const USAGE: &str = "\
FOLDX-MD — all-atom molecular dynamics & torsional replica-exchange protein folding engine

USAGE:
    foldx-md (--seq <SEQUENCE> | --fasta <FILE> | --pdb <FILE>) [OPTIONS]

INPUT:
    --seq <SEQ>            One-letter amino-acid sequence (ACE/NME caps are added automatically)
    --fasta <FILE>         FASTA file (first record is used)
    --pdb <FILE>           Start from PDB coordinates (capped peptide, e.g. a FOLDX-MD frame);
                           the sequence is inferred from the residue names
    --model <N>            PDB model to read, 1-based                             [last]
    --start <CONF>         Starting conformation:
                           extended | helix | beta | ppii | hairpin             [extended]

FORCE FIELD:
    --solvent <MODEL>      Implicit solvent: eps4r (ε = 4r, 12 Å cut-off) |
                           gb (Generalized Born OBC2 + ACE surface term)         [eps4r]

FOLDING (replica-exchange torsional Monte Carlo):
    --mc-cycles <N>        Exchange cycles (0 disables folding)                  [300]
    --mc-steps <N>         MC moves per replica per cycle                         [250]
    --replicas <N>         Number of temperature replicas                         [8]
    --tmin <K>             Lowest replica temperature                             [280]
    --tmax <K>             Highest replica temperature                            [450]
    --serial               Run replicas sequentially (no threads)

MOLECULAR DYNAMICS (Velocity Verlet + Langevin):
    --steps <N>            MD steps                                               [20000]
    --dt <FS>              Time step in fs (2.0 enables X-H RATTLE constraints)   [1.0]
    --temp <K>             Thermostat temperature                                 [300]
    --friction <PS^-1>     Langevin friction (0 = NVE)                            [1.0]
    --shake                Constrain X-H bonds even at dt = 1 fs
    --equil <N>            Heating/equilibration steps before production
                           (ramp 50 K → T over 60 %, hold 40 %, γ = 5 ps⁻¹; 0 = off) [5000]

OUTPUT:
    --out <FILE>           Multi-model PDB trajectory                             [trajectory.pdb]
    --metrics <FILE>       CSV energy / structure telemetry                       [energy.csv]
    --frame-every <N>      Write an MD frame every N steps                        [500]
    --seed <N>             PRNG seed (ChaCha8)                                    [2024]
    -h, --help             Show this help
";

struct Options {
    sequence: String,
    pdb: Option<PathBuf>,
    model: Option<usize>,
    gb: bool,
    start: Conformation,
    mc_cycles: usize,
    mc_steps: usize,
    replicas: usize,
    tmin: f64,
    tmax: f64,
    parallel: bool,
    steps: usize,
    dt: f64,
    temp: f64,
    friction: f64,
    shake: bool,
    out: PathBuf,
    metrics: PathBuf,
    frame_every: usize,
    equil: usize,
    seed: u64,
}

fn parse_args() -> Result<Option<Options>, FoldxError> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut o = Options {
        sequence: String::new(),
        pdb: None,
        model: None,
        gb: false,
        start: Conformation::Extended,
        mc_cycles: 300,
        mc_steps: 250,
        replicas: 8,
        tmin: 280.0,
        tmax: 450.0,
        parallel: true,
        steps: 20_000,
        dt: 1.0,
        temp: 300.0,
        friction: 1.0,
        shake: false,
        out: PathBuf::from("trajectory.pdb"),
        metrics: PathBuf::from("energy.csv"),
        frame_every: 500,
        equil: 5000,
        seed: 2024,
    };
    let mut i = 0;
    let value = |i: &mut usize, flag: &str| -> Result<String, FoldxError> {
        *i += 1;
        args.get(*i)
            .cloned()
            .ok_or_else(|| FoldxError::new(format!("missing value for {flag}")))
    };
    fn num<T: std::str::FromStr>(s: &str, flag: &str) -> Result<T, FoldxError> {
        s.parse()
            .map_err(|_| FoldxError::new(format!("invalid value '{s}' for {flag}")))
    }
    while i < args.len() {
        let flag = args[i].as_str();
        match flag {
            "-h" | "--help" => return Ok(None),
            "--seq" => o.sequence = value(&mut i, flag)?,
            "--fasta" => {
                let path = value(&mut i, flag)?;
                let text = std::fs::read_to_string(&path)
                    .map_err(|e| FoldxError::new(format!("cannot read {path}: {e}")))?;
                o.sequence = foldx_md::chem::parse_fasta(&text)?;
            }
            "--pdb" => o.pdb = Some(PathBuf::from(value(&mut i, flag)?)),
            "--model" => o.model = Some(num(&value(&mut i, flag)?, flag)?),
            "--solvent" => {
                o.gb = match value(&mut i, flag)?.as_str() {
                    "eps4r" | "ddd" => false,
                    "gb" | "obc" | "gbsa" => true,
                    s => return Err(FoldxError::new(format!("unknown solvent model '{s}'"))),
                }
            }
            "--start" => {
                o.start = match value(&mut i, flag)?.as_str() {
                    "extended" => Conformation::Extended,
                    "helix" => Conformation::AlphaHelix,
                    "beta" => Conformation::BetaStrand,
                    "ppii" => Conformation::PolyProlineII,
                    "hairpin" => Conformation::BetaHairpin,
                    s => return Err(FoldxError::new(format!("unknown conformation '{s}'"))),
                }
            }
            "--mc-cycles" => o.mc_cycles = num(&value(&mut i, flag)?, flag)?,
            "--mc-steps" => o.mc_steps = num(&value(&mut i, flag)?, flag)?,
            "--replicas" => o.replicas = num(&value(&mut i, flag)?, flag)?,
            "--tmin" => o.tmin = num(&value(&mut i, flag)?, flag)?,
            "--tmax" => o.tmax = num(&value(&mut i, flag)?, flag)?,
            "--serial" => o.parallel = false,
            "--steps" => o.steps = num(&value(&mut i, flag)?, flag)?,
            "--dt" => o.dt = num(&value(&mut i, flag)?, flag)?,
            "--temp" => o.temp = num(&value(&mut i, flag)?, flag)?,
            "--friction" => o.friction = num(&value(&mut i, flag)?, flag)?,
            "--shake" => o.shake = true,
            "--out" => o.out = PathBuf::from(value(&mut i, flag)?),
            "--metrics" => o.metrics = PathBuf::from(value(&mut i, flag)?),
            "--equil" => o.equil = num(&value(&mut i, flag)?, flag)?,
            "--frame-every" => o.frame_every = num::<usize>(&value(&mut i, flag)?, flag)?.max(1),
            "--seed" => o.seed = num(&value(&mut i, flag)?, flag)?,
            other => {
                return Err(FoldxError::new(format!(
                    "unknown argument '{other}' (see --help)"
                )))
            }
        }
        i += 1;
    }
    if o.sequence.is_empty() && o.pdb.is_none() {
        return Err(FoldxError::new(
            "a sequence is required (--seq, --fasta or --pdb)",
        ));
    }
    if o.model == Some(0) {
        return Err(FoldxError::new("--model is 1-based"));
    }
    if o.replicas == 0 || o.tmin <= 0.0 || o.tmax < o.tmin {
        return Err(FoldxError::new("invalid replica temperature ladder"));
    }
    if o.dt <= 0.0 || o.dt > 2.5 {
        return Err(FoldxError::new("time step must be in (0, 2.5] fs"));
    }
    Ok(Some(o))
}

/// Structural observables of one conformation.
struct Observables {
    rg: f64,
    rmsd_helix: f64,
    helix_fraction: f64,
    hbonds_i4: usize,
    dssp: String,
}

fn observe(top: &Topology, pos: &[Vec3], helix_ref: &[Vec3]) -> Observables {
    let ca: Vec<Vec3> = top.ca_indices().iter().map(|&i| pos[i]).collect();
    let ss = assign_secondary_structure(top, pos);
    Observables {
        rg: analysis::radius_of_gyration(&ca, None),
        rmsd_helix: analysis::kabsch_rmsd(&ca, helix_ref),
        helix_fraction: ss.helix_fraction(),
        hbonds_i4: ss.count_hbonds_with_offset(4),
        dssp: ss.to_string_amino(),
    }
}

fn row(
    phase: &'static str,
    step: u64,
    time_ps: f64,
    temperature: f64,
    kinetic: f64,
    terms: EnergyTerms,
    ob: &Observables,
) -> MetricsRow {
    MetricsRow {
        phase,
        step,
        time_ps,
        temperature,
        kinetic,
        terms,
        rg: ob.rg,
        rmsd_helix: ob.rmsd_helix,
        helix_fraction: ob.helix_fraction,
        hbonds_i_i4: ob.hbonds_i4,
    }
}

fn remarks(phase: &str, step: u64, e: f64, ob: &Observables) -> Vec<String> {
    vec![
        format!("PHASE {phase} STEP {step}"),
        format!(
            "EPOT {e:.4} RG {:.3} RMSD_HELIX {:.3}",
            ob.rg, ob.rmsd_helix
        ),
        format!("DSSP {}", ob.dssp),
    ]
}

fn run(o: Options) -> Result<(), FoldxError> {
    let t0 = Instant::now();
    // Optional PDB start: infer / verify the sequence, then map coordinates onto the topology.
    let mut sequence = o.sequence.clone();
    let pdb_model = match &o.pdb {
        Some(path) => {
            let models = fio::read_pdb_file(path)?;
            let idx = o.model.unwrap_or(models.len());
            let model = models.get(idx - 1).cloned().ok_or_else(|| {
                FoldxError::new(format!(
                    "{} has only {} model(s)",
                    path.display(),
                    models.len()
                ))
            })?;
            let pdb_seq = fio::sequence_from_model(&model)?;
            if sequence.is_empty() {
                sequence = pdb_seq;
            } else if foldx_md::chem::parse_fasta(&sequence)? != pdb_seq {
                return Err(FoldxError::new(format!(
                    "--seq {sequence} does not match the PDB sequence {pdb_seq}"
                )));
            }
            Some((path.clone(), idx, model))
        }
        None => None,
    };
    let mut peptide = Peptide::build(&sequence, &o.start)?;
    let top = peptide.topology.clone();
    if let Some((_, _, model)) = &pdb_model {
        peptide.positions = fio::coordinates_for_topology(model, &top)?;
    }
    let settings = if o.gb {
        ForceFieldSettings::gb_obc()
    } else {
        ForceFieldSettings::distance_dependent()
    };
    let ff = ForceField::new(&top, settings);
    let helix_ref: Vec<Vec3> = {
        let h = Peptide::build(&sequence, &Conformation::AlphaHelix)?;
        h.topology
            .ca_indices()
            .iter()
            .map(|&i| h.positions[i])
            .collect()
    };
    println!("FOLDX-MD v{}", env!("CARGO_PKG_VERSION"));
    println!("  system      : {peptide}");
    println!(
        "  solvent     : {}",
        if o.gb {
            "Generalized Born OBC2 (ε_in = 1, ε_out = 78.5) + ACE non-polar, no cut-off"
        } else {
            "distance-dependent dielectric ε = 4r, 12 Å shifted-force cut-off"
        }
    );
    if let Some((path, idx, _)) = &pdb_model {
        println!("  input       : {} (model {idx})", path.display());
    }
    println!(
        "  topology    : {} angles, {} torsion terms, {} impropers, {} 1-4 pairs, {} rotatable torsions",
        top.angles.len(),
        ff.propers.len(),
        ff.impropers.len(),
        top.pairs14.len(),
        top.rotatable.len()
    );

    let mut pdb =
        PdbTrajectoryWriter::create(&o.out, &top, &format!("ACE-{}-NME", top.sequence()))?;
    let mut csv = CsvMetricsWriter::create(&o.metrics)?;
    let mut nl = ff.neighbor_list();

    // ---- Stage 0: initial structure -------------------------------------------------------
    let e_init = ff.energy(&peptide.positions, &mut nl);
    let ob = observe(&top, &peptide.positions, &helix_ref);
    csv.write_row(&row("build", 0, 0.0, 0.0, 0.0, e_init, &ob))?;
    pdb.write_model(
        &top,
        &peptide.positions,
        &remarks("build", 0, e_init.total(), &ob),
    )?;
    println!(
        "\n[1] build        E = {:>12.3} kcal/mol   Rg = {:.2} Å   DSSP {}",
        e_init.total(),
        ob.rg,
        ob.dssp
    );

    // ---- Stage 1b: rotamer packing of built side chains (skipped for PDB input) ------------
    if pdb_model.is_none() {
        let pk = integrator::pack_side_chains(&ff, &top, &mut peptide.positions, 10);
        println!(
            "[2] packing      E = {:>12.3} kcal/mol   ({} rotamer changes in {} sweeps)",
            pk.final_energy, pk.changes, pk.sweeps
        );
    }

    // ---- Stage 1: FIRE clash removal ------------------------------------------------------
    let rep = integrator::fire(
        &ff,
        &mut peptide.positions,
        &mut nl,
        &FireSettings::default(),
    );
    let e = ff.energy(&peptide.positions, &mut nl);
    let ob = observe(&top, &peptide.positions, &helix_ref);
    csv.write_row(&row("fire", rep.iterations as u64, 0.0, 0.0, 0.0, e, &ob))?;
    pdb.write_model(
        &top,
        &peptide.positions,
        &remarks("fire", rep.iterations as u64, e.total(), &ob),
    )?;
    println!(
        "[3] FIRE         E = {:>12.3} kcal/mol   |F|max = {:.3}  ({} steps, converged = {})",
        rep.final_energy, rep.max_force, rep.iterations, rep.converged
    );

    // ---- Stage 2: replica-exchange torsional MC folding -----------------------------------
    if o.mc_cycles > 0 {
        let s = RemcSettings {
            n_replicas: o.replicas,
            t_min: o.tmin,
            t_max: o.tmax,
            cycles: o.mc_cycles,
            steps_per_cycle: o.mc_steps,
            seed: o.seed,
            parallel: o.parallel,
            ..Default::default()
        };
        let frame_cycles = (o.mc_cycles / 20).max(1);
        let tm = Instant::now();
        let mut io_err: Option<std::io::Error> = None;
        let res = integrator::replica_exchange(&ff, &top, &peptide.positions, &s, |p| {
            if (p.cycle + 1) % frame_cycles == 0 || p.cycle + 1 == s.cycles {
                let mut nl2 = ff.neighbor_list();
                let terms = ff.energy(p.lowest_t_positions, &mut nl2);
                let ob = observe(&top, p.lowest_t_positions, &helix_ref);
                let step = ((p.cycle + 1) * s.steps_per_cycle) as u64;
                let r1 = csv.write_row(&row("remc", step, 0.0, p.temperatures[0], 0.0, terms, &ob));
                let r2 = pdb.write_model(
                    &top,
                    p.lowest_t_positions,
                    &remarks("remc", step, terms.total(), &ob),
                );
                if let Err(e) = r1.and(r2) {
                    io_err.get_or_insert(e);
                }
            }
        });
        if let Some(e) = io_err {
            return Err(e.into());
        }
        let total_moves = o.mc_cycles * o.mc_steps * o.replicas;
        println!(
            "[4] REMC         E_best = {:>9.3} kcal/mol   {} replicas {:.0}-{:.0} K, {} moves in {:.2} s",
            res.best_energy,
            res.temperatures.len(),
            o.tmin,
            o.tmax,
            total_moves,
            tm.elapsed().as_secs_f64()
        );
        let acc: Vec<String> = res
            .move_acceptance
            .iter()
            .map(|a| format!("{:.2}", a))
            .collect();
        let exa: Vec<String> = res
            .exchange_acceptance
            .iter()
            .map(|a| format!("{:.2}", a))
            .collect();
        println!("                 move acceptance  [{}]", acc.join(" "));
        println!("                 swap acceptance  [{}]", exa.join(" "));
        peptide.positions = res.best_positions;
    }

    // ---- Stage 3: L-BFGS refinement -------------------------------------------------------
    let rep = integrator::lbfgs(&ff, &mut peptide.positions, &mut nl, 2000, 0.05);
    let e = ff.energy(&peptide.positions, &mut nl);
    let ob = observe(&top, &peptide.positions, &helix_ref);
    csv.write_row(&row("lbfgs", rep.iterations as u64, 0.0, 0.0, 0.0, e, &ob))?;
    pdb.write_model(
        &top,
        &peptide.positions,
        &remarks("lbfgs", rep.iterations as u64, e.total(), &ob),
    )?;
    println!(
        "[5] L-BFGS       E = {:>12.3} kcal/mol   |F|max = {:.4}  ({} steps)   DSSP {}",
        rep.final_energy, rep.max_force, rep.iterations, ob.dssp
    );

    // ---- Stage 4: Langevin molecular dynamics ---------------------------------------------
    if o.steps > 0 {
        let settings = MdSettings {
            timestep: o.dt,
            temperature: o.temp,
            friction: o.friction,
            constrain_h_bonds: o.shake || o.dt > 1.0,
            seed: o.seed,
            ..Default::default()
        };
        let mut md = MdSimulation::new(&ff, &top, peptide.positions.clone(), settings);
        let metrics_every = (o.frame_every / 5).max(1);
        if o.equil > 0 {
            // Heating ramp 50 K → T (60 %) + hold (40 %) with stronger friction.
            let te = Instant::now();
            let mut k = 0u64;
            let mut io_err: Option<std::io::Error> = None;
            let t_hold = md.equilibrate(50.0, o.equil, 5.0, |s| {
                k += 1;
                if k % metrics_every as u64 == 0 {
                    let ob = observe(&top, &s.positions, &helix_ref);
                    let r = row(
                        "equil",
                        k,
                        k as f64 * o.dt * 1e-3,
                        s.temperature(),
                        s.kinetic_energy(),
                        s.terms,
                        &ob,
                    );
                    if let Err(e) = csv.write_row(&r) {
                        io_err.get_or_insert(e);
                    }
                }
            });
            if let Some(e) = io_err {
                return Err(e.into());
            }
            println!(
                "[6] equilibrate  {} steps: heat 50 → {:.0} K, hold <T> = {:.1} K  ({:.2} s)",
                o.equil,
                o.temp,
                t_hold,
                te.elapsed().as_secs_f64()
            );
        } else {
            md.randomize_velocities(o.temp);
        }
        let tmd = Instant::now();
        let mut t_sum = 0.0;
        let mut t_n = 0usize;
        for step in 1..=o.steps {
            md.step();
            if step % metrics_every == 0 || step % o.frame_every == 0 {
                let ob = observe(&top, &md.positions, &helix_ref);
                let r = row(
                    "md",
                    step as u64,
                    md.time_ps(),
                    md.temperature(),
                    md.kinetic_energy(),
                    md.terms,
                    &ob,
                );
                csv.write_row(&r)?;
                t_sum += md.temperature();
                t_n += 1;
                if step % o.frame_every == 0 {
                    pdb.write_model(
                        &top,
                        &md.positions,
                        &remarks("md", step as u64, md.potential_energy(), &ob),
                    )?;
                }
            }
            if !md.potential_energy().is_finite() {
                return Err(FoldxError::new(format!(
                    "MD became unstable at step {step}"
                )));
            }
        }
        let el = tmd.elapsed().as_secs_f64();
        let ns_day = md.time_ps() * 1e-3 / (el / 86400.0);
        println!(
            "[7] Langevin MD  {} steps × {} fs = {:.1} ps at {:.0} K  (<T> = {:.1} K, {:.1} ns/day, {} nlist builds{})",
            o.steps,
            o.dt,
            md.time_ps(),
            o.temp,
            t_sum / t_n.max(1) as f64,
            ns_day,
            md.nlist.builds(),
            if md.constraints.is_empty() { String::new() } else { format!(", {} RATTLE constraints", md.constraints.len()) }
        );
        peptide.positions = md.positions.clone();
    }

    // ---- Final report ----------------------------------------------------------------------
    let e = ff.energy(&peptide.positions, &mut nl);
    let ob = observe(&top, &peptide.positions, &helix_ref);
    let rama = ramachandran::ramachandran(&top, &peptide.positions);
    let rs = ramachandran::summarize(&rama);
    let clashes = analysis::steric_clashes(&top, &peptide.positions, 0.4);
    pdb.finish(&top)?;
    csv.finish()?;
    println!("\nFINAL STRUCTURE");
    println!("  E_potential  : {:.3} kcal/mol (bond {:.2}, angle {:.2}, torsion {:.2}, improper {:.2}, vdW {:.2}, elec {:.2}, 1-4 {:.2}, H-bond {:.2})",
        e.total(), e.bond, e.angle, e.dihedral, e.improper, e.vdw, e.elec, e.vdw14 + e.elec14, e.hbond);
    if ff.gb.is_some() {
        println!(
            "  solvation    : GB polar {:.3}, ACE non-polar {:.3} kcal/mol",
            e.gb_polar, e.gb_nonpolar
        );
    }
    println!("  DSSP         : {}", ob.dssp);
    println!(
        "  helix frac.  : {:.2}   i→i+4 H-bonds: {}",
        ob.helix_fraction, ob.hbonds_i4
    );
    println!(
        "  Cα-RMSD      : {:.3} Å vs ideal α-helix    Rg(Cα) = {:.3} Å",
        ob.rmsd_helix, ob.rg
    );
    println!(
        "  Ramachandran : αR {}/{}  β {}  PPII {}  αL {}  other {}   <φ,ψ>_αR = ({:.1}°, {:.1}°)",
        rs.alpha_right,
        rs.n,
        rs.beta,
        rs.ppii,
        rs.alpha_left,
        rs.other,
        rs.mean_alpha_phi,
        rs.mean_alpha_psi
    );
    println!("  steric clashes (>0.4 Å overlap): {}", clashes.len());
    println!(
        "  trajectory   : {} ({} models)",
        o.out.display(),
        count_models(&o.out)
    );
    println!("  metrics      : {}", o.metrics.display());
    println!("  wall time    : {:.2} s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn count_models(path: &PathBuf) -> usize {
    std::fs::read_to_string(path)
        .map(|s| s.lines().filter(|l| l.starts_with("MODEL")).count())
        .unwrap_or(0)
}

fn main() -> ExitCode {
    match parse_args() {
        Ok(None) => {
            print!("{USAGE}");
            ExitCode::SUCCESS
        }
        Ok(Some(o)) => match run(o) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("error: {e}");
                ExitCode::FAILURE
            }
        },
        Err(e) => {
            eprintln!("error: {e}\n\n{USAGE}");
            ExitCode::FAILURE
        }
    }
}
