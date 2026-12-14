//! Regenerates every figure in `docs/img/` from live FOLDX-MD runs.
//!
//! ```text
//! cargo run --release --example figures            # writes docs/img/*.svg
//! cargo run --release --example figures -- DIR     # writes DIR/*.svg
//! ```
//!
//! All figures are plain hand-written SVG: no plotting, rendering or chemistry crates are used,
//! and every number shown comes from the engine in this repository (seeded, so the output is
//! reproducible). The only exception is `parallel_scaling.svg`, which plots the wall-clock
//! timings documented in `docs/ALGORITHMS.md` §9 (timings are machine-dependent).

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use foldx_md::analysis::{self, classify, superpose, RamaRegion};
use foldx_md::chem::{assign_secondary_structure, Conformation, Element, Peptide, Topology};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{self, FireSettings, MdSettings, MdSimulation, RemcSettings};
use foldx_md::math::{Mat3, Vec3};

// ---------------------------------------------------------------------------------------------
// Palette and typography
// ---------------------------------------------------------------------------------------------

const BG: &str = "#F6F7F8";
const PANEL: &str = "#FFFFFF";
const TEXT: &str = "#18212B";
const MUTED: &str = "#5B6672";
const GRID: &str = "#E3E7EB";
const PRIMARY: &str = "#0868E0";
const ACCENT: &str = "#C66A36";
const PURPLE: &str = "#7B4FC9";
const HBOND: &str = "#E09A00";
const FONT: &str = "Helvetica, Arial, sans-serif";

/// DSSP code → (fill colour, legend label).
fn dssp_color(c: char) -> &'static str {
    match c {
        'H' => "#D6336C",
        'G' => "#F28AB0",
        'I' => "#9C1F4F",
        'E' => "#F0BB24",
        'B' => "#C66A36",
        'T' => "#2BA59B",
        'S' => "#8FC9C1",
        _ => "#DDE2E7",
    }
}

const DSSP_LEGEND: [(char, &str); 5] = [
    ('H', "α-helix"),
    ('G', "3₁₀-helix"),
    ('E', "β-strand"),
    ('T', "turn"),
    ('-', "coil"),
];

fn element_style(e: Element) -> (&'static str, f64) {
    match e {
        Element::C => ("#5A646E", 0.36),
        Element::N => ("#2F5BD8", 0.34),
        Element::O => ("#E03B2E", 0.34),
        Element::S => ("#E8B923", 0.42),
        Element::H => ("#FFFFFF", 0.20),
    }
}

fn hex(c: &str) -> [f64; 3] {
    let v = u32::from_str_radix(c.trim_start_matches('#'), 16).unwrap_or(0);
    [
        ((v >> 16) & 255) as f64,
        ((v >> 8) & 255) as f64,
        (v & 255) as f64,
    ]
}

/// Linear blend of two `#RRGGBB` colours (t = 0 → a, t = 1 → b).
fn mix(a: &str, b: &str, t: f64) -> String {
    let (a, b) = (hex(a), hex(b));
    let c: Vec<u8> = (0..3)
        .map(|k| (a[k] + (b[k] - a[k]) * t).round().clamp(0.0, 255.0) as u8)
        .collect();
    format!("#{:02X}{:02X}{:02X}", c[0], c[1], c[2])
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

// ---------------------------------------------------------------------------------------------
// Minimal SVG writer
// ---------------------------------------------------------------------------------------------

struct Svg {
    w: f64,
    h: f64,
    title: String,
    body: String,
}

impl Svg {
    fn new(w: f64, h: f64, title: &str) -> Self {
        let mut s = Svg {
            w,
            h,
            title: title.to_string(),
            body: String::new(),
        };
        s.raw(format!(
            r##"<rect width="{w}" height="{h}" rx="14" fill="{BG}"/>"##
        ));
        s
    }

    fn raw(&mut self, s: impl AsRef<str>) {
        self.body.push_str(s.as_ref());
        self.body.push('\n');
    }

    #[allow(clippy::too_many_arguments)]
    fn text(&mut self, x: f64, y: f64, size: f64, anchor: &str, weight: &str, fill: &str, t: &str) {
        self.raw(format!(
            r##"<text x="{x:.1}" y="{y:.1}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}" fill="{fill}">{}</text>"##,
            esc(t)
        ));
    }

    fn heading(&mut self, title: &str, subtitle: &str) {
        self.text(28.0, 40.0, 21.0, "start", "700", TEXT, title);
        self.text(28.0, 63.0, 13.5, "start", "400", MUTED, subtitle);
    }

    fn line(&mut self, a: (f64, f64), b: (f64, f64), stroke: &str, width: f64, dash: Option<&str>) {
        let d = dash
            .map(|d| format!(r##" stroke-dasharray="{d}""##))
            .unwrap_or_default();
        self.raw(format!(
            r##"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{stroke}" stroke-width="{width}"{d} stroke-linecap="round"/>"##,
            a.0, a.1, b.0, b.1
        ));
    }

    fn rect(&mut self, x: f64, y: f64, w: f64, h: f64, fill: &str, extra: &str) {
        self.raw(format!(
            r##"<rect x="{x:.1}" y="{y:.1}" width="{w:.1}" height="{h:.1}" fill="{fill}" {extra}/>"##
        ));
    }

    fn polyline(&mut self, pts: &[(f64, f64)], stroke: &str, width: f64, extra: &str) {
        let mut d = String::with_capacity(pts.len() * 12);
        for (x, y) in pts {
            let _ = write!(d, "{x:.1},{y:.1} ");
        }
        self.raw(format!(
            r##"<polyline points="{}" fill="none" stroke="{stroke}" stroke-width="{width}" stroke-linejoin="round" {extra}/>"##,
            d.trim_end()
        ));
    }

    fn save(&self, path: &Path) -> std::io::Result<()> {
        let (w, h) = (self.w, self.h);
        let doc = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" font-family=\"{FONT}\" role=\"img\">\n<title>{}</title>\n{}</svg>\n",
            esc(&self.title),
            self.body
        );
        std::fs::write(path, doc)
    }
}

/// Legend swatches for DSSP codes, laid out horizontally from (x, y).
fn dssp_legend(svg: &mut Svg, x: f64, y: f64) {
    let mut cx = x;
    for (c, label) in DSSP_LEGEND {
        svg.rect(cx, y - 10.0, 12.0, 12.0, dssp_color(c), r##"rx="2""##);
        svg.text(cx + 17.0, y, 12.0, "start", "400", MUTED, label);
        cx += 30.0 + 7.0 * label.chars().count() as f64;
    }
}

/// Row of coloured DSSP squares centred at (cx, y).
fn dssp_row(svg: &mut Svg, codes: &[char], cx: f64, y: f64, cell: f64) {
    let x0 = cx - cell * codes.len() as f64 / 2.0;
    for (k, &c) in codes.iter().enumerate() {
        svg.rect(
            x0 + k as f64 * cell + 0.5,
            y,
            cell - 1.0,
            cell - 1.0,
            dssp_color(c),
            r##"rx="1.5""##,
        );
    }
}

// ---------------------------------------------------------------------------------------------
// Axes
// ---------------------------------------------------------------------------------------------

/// Tick positions with a 1-2-5 step covering [lo, hi].
fn nice_ticks(lo: f64, hi: f64, n: usize) -> (f64, f64, Vec<f64>, f64) {
    let span = (hi - lo).max(1e-12);
    let raw = span / n.max(1) as f64;
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 2.5, 5.0, 10.0]
        .iter()
        .map(|m| m * mag)
        .find(|s| *s >= raw)
        .unwrap_or(10.0 * mag);
    let a = (lo / step).floor() * step;
    let b = (hi / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut t = a;
    while t <= b + step * 1e-6 {
        ticks.push(if t.abs() < step * 1e-9 { 0.0 } else { t });
        t += step;
    }
    (a, b, ticks, step)
}

fn fmt_tick(v: f64, step: f64) -> String {
    let dec = (0..6)
        .find(|&d| {
            let x = step * 10f64.powi(d);
            (x - x.round()).abs() < 1e-6 * x.max(1.0)
        })
        .unwrap_or(6) as usize;
    format!("{v:.dec$}").replace('-', "−")
}

#[derive(Clone, Copy)]
struct Axes {
    x: f64,
    y: f64,
    w: f64,
    h: f64,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}

impl Axes {
    fn px(&self, v: f64) -> f64 {
        self.x + (v - self.x0) / (self.x1 - self.x0) * self.w
    }
    fn py(&self, v: f64) -> f64 {
        self.y + self.h - (v - self.y0) / (self.y1 - self.y0) * self.h
    }
    fn pt(&self, x: f64, y: f64) -> (f64, f64) {
        (self.px(x), self.py(y))
    }

    /// Panel background, grid, ticks and labels.
    #[allow(clippy::too_many_arguments)]
    fn draw(
        &self,
        svg: &mut Svg,
        xticks: &[f64],
        xstep: f64,
        yticks: &[f64],
        ystep: f64,
        xlabel: &str,
        ylabel: &str,
        show_xlabels: bool,
    ) {
        svg.rect(
            self.x,
            self.y,
            self.w,
            self.h,
            PANEL,
            r##"stroke="#CBD2D9""##,
        );
        for &t in yticks {
            let y = self.py(t);
            if (y - self.y).abs() > 0.5 && (y - self.y - self.h).abs() > 0.5 {
                svg.line((self.x, y), (self.x + self.w, y), GRID, 1.0, None);
            }
            svg.text(
                self.x - 8.0,
                y + 4.0,
                11.5,
                "end",
                "400",
                MUTED,
                &fmt_tick(t, ystep),
            );
        }
        for &t in xticks {
            let x = self.px(t);
            if (x - self.x).abs() > 0.5 && (x - self.x - self.w).abs() > 0.5 {
                svg.line((x, self.y), (x, self.y + self.h), GRID, 1.0, None);
            }
            if show_xlabels {
                svg.text(
                    x,
                    self.y + self.h + 17.0,
                    11.5,
                    "middle",
                    "400",
                    MUTED,
                    &fmt_tick(t, xstep),
                );
            }
        }
        if show_xlabels && !xlabel.is_empty() {
            svg.text(
                self.x + self.w / 2.0,
                self.y + self.h + 37.0,
                12.5,
                "middle",
                "400",
                TEXT,
                xlabel,
            );
        }
        if !ylabel.is_empty() {
            let (lx, ly) = (self.x - 50.0, self.y + self.h / 2.0);
            svg.raw(format!(
                r##"<text transform="translate({lx:.1},{ly:.1}) rotate(-90)" font-size="12.5" text-anchor="middle" fill="{TEXT}">{}</text>"##,
                esc(ylabel)
            ));
        }
    }

    fn series(&self, svg: &mut Svg, xs: &[f64], ys: &[f64], stroke: &str, width: f64, extra: &str) {
        let pts: Vec<(f64, f64)> = xs.iter().zip(ys).map(|(&x, &y)| self.pt(x, y)).collect();
        svg.polyline(&pts, stroke, width, extra);
    }
}

fn min_max(v: impl IntoIterator<Item = f64>) -> (f64, f64) {
    v.into_iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
            (a.min(x), b.max(x))
        })
}

// ---------------------------------------------------------------------------------------------
// Molecular rendering (orthographic ball-and-stick with depth fog)
// ---------------------------------------------------------------------------------------------

/// Rotation whose rows are the principal axes of `pts` (largest variance → screen x).
fn principal_rotation(pts: &[Vec3]) -> (Mat3, Vec3) {
    let c = analysis::rmsd::centroid(pts);
    let mut a = [[0.0; 4]; 4];
    for p in pts {
        let d = *p - c;
        let v = [d.x, d.y, d.z];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += v[i] * v[j];
            }
        }
    }
    a[3][3] = -1e12; // decoupled dummy eigenvalue, always the smallest
    let (vals, vecs) = analysis::rmsd::jacobi_eigen4(a);
    let mut idx: Vec<usize> = (0..4).filter(|&k| vals[k] > -1e11).collect();
    idx.sort_by(|&p, &q| vals[q].total_cmp(&vals[p]));
    let axis = |k: usize| Vec3::new(vecs[0][k], vecs[1][k], vecs[2][k]).normalized();
    let e1 = axis(idx[0]);
    let e2 = axis(idx[1]);
    let e3 = e1.cross(e2);
    (Mat3::from_rows(e1, e2, e3), c)
}

/// Superimpose every frame on `reference` (Cα Kabsch fit), then express all of them in the
/// principal-axis frame of the reference.
fn to_view(frames: &[&[Vec3]], reference: &[Vec3], ca: &[usize]) -> Vec<Vec<Vec3>> {
    let ref_ca: Vec<Vec3> = ca.iter().map(|&i| reference[i]).collect();
    let (rot, c) = principal_rotation(&ref_ca);
    frames
        .iter()
        .map(|f| {
            let m: Vec<Vec3> = ca.iter().map(|&i| f[i]).collect();
            let s = superpose(&m, &ref_ca);
            f.iter().map(|&p| rot * (s.apply(p) - c)).collect()
        })
        .collect()
}

/// Drawing order: bonds and atoms interleaved back-to-front.
enum Item {
    Atom(usize),
    Bond(usize, usize),
}

fn depth_order(top: &Topology, pos: &[Vec3]) -> Vec<Item> {
    let mut items: Vec<(f64, Item)> = Vec::new();
    for (i, p) in pos.iter().enumerate() {
        items.push((p.z, Item::Atom(i)));
    }
    for &[i, j] in &top.bonds {
        items.push((pos[i].z.min(pos[j].z) - 0.05, Item::Bond(i, j)));
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0));
    items.into_iter().map(|(_, it)| it).collect()
}

struct MolStyle<'a> {
    scale: f64,
    cx: f64,
    cy: f64,
    /// Optional per-atom carbon colour override (e.g. highlighted side chains).
    tint: Option<&'a dyn Fn(usize) -> Option<&'static str>>,
}

fn atom_color(top: &Topology, i: usize, style: &MolStyle) -> (&'static str, f64) {
    let el = top.atoms[i].ty.element();
    let (mut col, r) = element_style(el);
    if el == Element::C {
        if let Some(t) = style.tint.and_then(|f| f(i)) {
            col = t;
        }
    }
    (col, r)
}

fn fog(col: &str, z: f64, zmin: f64, zmax: f64) -> String {
    let t = if zmax > zmin {
        (zmax - z) / (zmax - zmin)
    } else {
        0.0
    };
    mix(col, BG, 0.5 * t)
}

/// Static molecule. `pos` must already be in view coordinates (Å).
fn draw_molecule(svg: &mut Svg, top: &Topology, pos: &[Vec3], style: &MolStyle) {
    let (zmin, zmax) = min_max(pos.iter().map(|p| p.z));
    let sx = |p: Vec3| (style.cx + p.x * style.scale, style.cy - p.y * style.scale);
    let bw = (0.17 * style.scale).max(1.4);
    for it in depth_order(top, pos) {
        match it {
            Item::Bond(i, j) => {
                let z = pos[i].z.min(pos[j].z);
                svg.line(
                    sx(pos[i]),
                    sx(pos[j]),
                    &fog("#6B7580", z, zmin, zmax),
                    bw,
                    None,
                );
            }
            Item::Atom(i) => {
                let (col, r) = atom_color(top, i, style);
                let fill = fog(col, pos[i].z, zmin, zmax);
                let stroke = mix(&fill, "#000000", 0.35);
                let (x, y) = sx(pos[i]);
                svg.raw(format!(
                    r##"<circle cx="{x:.1}" cy="{y:.1}" r="{:.2}" fill="{fill}" stroke="{stroke}" stroke-width="0.8"/>"##,
                    r * style.scale
                ));
            }
        }
    }
}

/// Scale bar of `len` Å at (x, y).
fn scale_bar(svg: &mut Svg, x: f64, y: f64, scale: f64, len: f64) {
    svg.line((x, y), (x + len * scale, y), MUTED, 2.0, None);
    svg.line((x, y - 4.0), (x, y + 4.0), MUTED, 1.5, None);
    svg.line(
        (x + len * scale, y - 4.0),
        (x + len * scale, y + 4.0),
        MUTED,
        1.5,
        None,
    );
    svg.text(
        x + len * scale / 2.0,
        y - 7.0,
        11.0,
        "middle",
        "400",
        MUTED,
        &format!("{len:.0} Å"),
    );
}

// ---------------------------------------------------------------------------------------------
// Data collection: the Ala12 folding pipeline (same stages and defaults as the CLI)
// ---------------------------------------------------------------------------------------------

#[derive(Clone)]
struct Snapshot {
    pos: Vec<Vec3>,
    energy: f64,
    dssp: Vec<char>,
    rmsd: f64,
    rg: f64,
    helix: f64,
    hb4: usize,
}

struct FoldRun {
    top: Topology,
    build: Snapshot,
    fire: Snapshot,
    /// Lowest-temperature replica after every exchange cycle.
    remc: Vec<Snapshot>,
    best_per_cycle: Vec<f64>,
    lbfgs: Snapshot,
    md: Vec<Snapshot>,
    md_time_ps: Vec<f64>,
    /// (φ, ψ) of every residue in every sampled MD frame.
    md_rama: Vec<(f64, f64)>,
    cycles: usize,
}

fn snapshot(ff: &ForceField, top: &Topology, pos: &[Vec3], helix_ref: &[Vec3]) -> Snapshot {
    let mut nl = ff.neighbor_list();
    let energy = ff.energy(pos, &mut nl).total();
    let ca: Vec<Vec3> = top.ca_indices().iter().map(|&i| pos[i]).collect();
    let ss = assign_secondary_structure(top, pos);
    Snapshot {
        pos: pos.to_vec(),
        energy,
        dssp: ss.to_string_amino().chars().collect(),
        rmsd: analysis::kabsch_rmsd(&ca, helix_ref),
        rg: analysis::radius_of_gyration(&ca, None),
        helix: ss.helix_fraction(),
        hb4: ss.count_hbonds_with_offset(4),
    }
}

fn fold_ala12() -> FoldRun {
    let seq = "AAAAAAAAAAAA";
    let mut p = Peptide::build(seq, &Conformation::Extended).unwrap();
    let top = p.topology.clone();
    let ff = ForceField::new(&top, ForceFieldSettings::distance_dependent());
    let helix_ref: Vec<Vec3> = {
        let h = Peptide::build(seq, &Conformation::AlphaHelix).unwrap();
        h.topology
            .ca_indices()
            .iter()
            .map(|&i| h.positions[i])
            .collect()
    };
    let mut nl = ff.neighbor_list();
    let build = snapshot(&ff, &top, &p.positions, &helix_ref);
    integrator::pack_side_chains(&ff, &top, &mut p.positions, 10);
    integrator::fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
    let fire = snapshot(&ff, &top, &p.positions, &helix_ref);

    let s = RemcSettings {
        n_replicas: 8,
        t_min: 280.0,
        t_max: 450.0,
        cycles: 300,
        steps_per_cycle: 250,
        seed: 2024,
        parallel: true,
        ..Default::default()
    };
    let mut remc = Vec::with_capacity(s.cycles);
    let mut best_per_cycle = Vec::with_capacity(s.cycles);
    let res = integrator::replica_exchange(&ff, &top, &p.positions, &s, |pr| {
        remc.push(snapshot(&ff, &top, pr.lowest_t_positions, &helix_ref));
        best_per_cycle.push(pr.best_energy);
    });
    p.positions = res.best_positions;
    integrator::lbfgs(&ff, &mut p.positions, &mut nl, 2000, 0.05);
    let lbfgs = snapshot(&ff, &top, &p.positions, &helix_ref);

    let settings = MdSettings {
        temperature: 300.0,
        friction: 1.0,
        seed: 2024,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &top, p.positions.clone(), settings);
    md.equilibrate(50.0, 5000, 5.0, |_| {});
    let (mut frames, mut times, mut rama) = (Vec::new(), Vec::new(), Vec::new());
    for step in 1..=20_000 {
        md.step();
        if step % 100 == 0 {
            rama.extend(
                analysis::ramachandran(&top, &md.positions)
                    .iter()
                    .map(|r| (r.phi, r.psi)),
            );
        }
        if step % 1000 == 0 {
            frames.push(snapshot(&ff, &top, &md.positions, &helix_ref));
            times.push(md.time_ps());
        }
    }
    FoldRun {
        top,
        build,
        fire,
        remc,
        best_per_cycle,
        lbfgs,
        md: frames,
        md_time_ps: times,
        md_rama: rama,
        cycles: s.cycles,
    }
}

// ---------------------------------------------------------------------------------------------
// Figure 1: animated folding movie
// ---------------------------------------------------------------------------------------------

fn fig_folding_movie(run: &FoldRun, out: &Path) -> std::io::Result<()> {
    let top = &run.top;
    let ca = top.ca_indices();
    // Key frames with (snapshot, caption, hold seconds).
    let mut keys: Vec<(&Snapshot, String, f64)> = Vec::new();
    keys.push((
        &run.build,
        "Built from sequence: fully extended chain".into(),
        1.6,
    ));
    keys.push((&run.fire, "FIRE clash removal".into(), 0.5));
    // Dense sampling while the helix nucleates and propagates, sparse afterwards.
    for (k, s) in run.remc.iter().enumerate() {
        let c = k + 1;
        if (c <= 30 && c % 2 == 0) || c % 15 == 0 {
            keys.push((
                s,
                format!(
                    "Replica-exchange MC · cycle {}/{} (280 K replica)",
                    k + 1,
                    run.cycles
                ),
                0.0,
            ));
        }
    }
    keys.push((
        &run.lbfgs,
        "L-BFGS refinement of the best REMC structure".into(),
        1.0,
    ));
    for (s, t) in run.md.iter().zip(&run.md_time_ps).step_by(2) {
        keys.push((s, format!("Langevin MD at 300 K · t = {t:.0} ps"), 0.0));
    }
    let last = run.md.last().unwrap_or(&run.lbfgs);
    keys.push((
        last,
        "Folded: stable α-helix (i→i+4 hydrogen bonds)".into(),
        2.4,
    ));

    let reference = &run.lbfgs.pos;
    let raw: Vec<&[Vec3]> = keys.iter().map(|k| k.0.pos.as_slice()).collect();
    let frames = to_view(&raw, reference, &ca);

    // Timeline: each key frame is reached after a transition, then held.
    let trans = 0.2;
    let mut t = 0.0;
    let mut times: Vec<(usize, f64)> = Vec::new();
    for (k, key) in keys.iter().enumerate() {
        if k > 0 {
            t += trans;
        }
        times.push((k, t));
        if key.2 > 0.0 {
            t += key.2;
            times.push((k, t));
        }
    }
    let total = t;
    let key_times: String = times
        .iter()
        .map(|(_, t)| format!("{:.4}", t / total))
        .collect::<Vec<_>>()
        .join(";");

    let (w, h) = (900.0, 452.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD: Ace-Ala12-Nme folding from an extended chain into an α-helix (animated)",
    );
    svg.heading(
        "De novo folding of Ace-(Ala)₁₂-Nme",
        "All-atom polar-hydrogen model · ε = 4r implicit solvent · computed by FOLDX-MD, seed 2024",
    );
    // Fit the largest frame into the viewport.
    let (mut xr, mut yr) = (0.0f64, 0.0f64);
    for f in &frames {
        for p in f {
            xr = xr.max(p.x.abs());
            yr = yr.max(p.y.abs());
        }
    }
    let scale = ((w - 80.0) / (2.0 * xr + 2.0)).min(250.0 / (2.0 * yr + 2.0));
    let (cx, cy) = (w / 2.0, 220.0);
    let dur = format!("{total:.2}s");
    let anim = |attr: &str, vals: &dyn Fn(&[Vec3]) -> f64| -> String {
        let v: Vec<String> = times
            .iter()
            .map(|(k, _)| format!("{:.1}", vals(&frames[*k])))
            .collect();
        format!(
            r##"<animate attributeName="{attr}" values="{}" keyTimes="{key_times}" dur="{dur}" repeatCount="indefinite"/>"##,
            v.join(";")
        )
    };
    let fin = frames.last().unwrap().clone();
    let (zmin, zmax) = min_max(fin.iter().map(|p| p.z));
    let bw = (0.17 * scale).max(1.4);
    let style = MolStyle {
        scale,
        cx,
        cy,
        tint: None,
    };
    for it in depth_order(top, &fin) {
        match it {
            Item::Bond(i, j) => {
                let z = fin[i].z.min(fin[j].z);
                svg.raw(format!(
                    r##"<line x1="{:.1}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{}" stroke-width="{bw:.2}" stroke-linecap="round">{}{}{}{}</line>"##,
                    cx + fin[i].x * scale,
                    cy - fin[i].y * scale,
                    cx + fin[j].x * scale,
                    cy - fin[j].y * scale,
                    fog("#6B7580", z, zmin, zmax),
                    anim("x1", &|f| cx + f[i].x * scale),
                    anim("y1", &|f| cy - f[i].y * scale),
                    anim("x2", &|f| cx + f[j].x * scale),
                    anim("y2", &|f| cy - f[j].y * scale),
                ));
            }
            Item::Atom(i) => {
                let (col, r) = atom_color(top, i, &style);
                let fill = fog(col, fin[i].z, zmin, zmax);
                svg.raw(format!(
                    r##"<circle cx="{:.1}" cy="{:.1}" r="{:.2}" fill="{fill}" stroke="{}" stroke-width="0.8">{}{}</circle>"##,
                    cx + fin[i].x * scale,
                    cy - fin[i].y * scale,
                    r * scale,
                    mix(&fill, "#000000", 0.35),
                    anim("cx", &|f| cx + f[i].x * scale),
                    anim("cy", &|f| cy - f[i].y * scale),
                ));
            }
        }
    }

    // Discrete per-key captions and DSSP strip.
    let visible = |k: usize| -> String {
        // Visible from the arrival at key k until the arrival at key k + 1.
        let start = times
            .iter()
            .find(|(j, _)| *j == k)
            .map(|x| x.1)
            .unwrap_or(0.0)
            / total;
        let end = times.iter().find(|(j, _)| *j == k + 1).map(|x| x.1 / total);
        let (vals, kt) = match (start <= 0.0, end) {
            (true, Some(e)) => ("1;0".to_string(), format!("0;{e:.4}")),
            (true, None) => ("1".to_string(), "0".to_string()),
            (false, Some(e)) => ("0;1;0".to_string(), format!("0;{start:.4};{e:.4}")),
            (false, None) => ("0;1".to_string(), format!("0;{start:.4}")),
        };
        format!(
            r##"<animate attributeName="opacity" values="{vals}" keyTimes="{kt}" calcMode="discrete" dur="{dur}" repeatCount="indefinite"/>"##
        )
    };
    let n_res = run.build.dssp.len();
    let cell = 18.0;
    let strip_x = w / 2.0 - cell * n_res as f64 / 2.0;
    let strip_y = 362.0;
    svg.text(
        strip_x - 10.0,
        strip_y + 13.0,
        12.0,
        "end",
        "600",
        MUTED,
        "DSSP",
    );
    for (r, _) in run.build.dssp.iter().enumerate() {
        let mut vals = Vec::new();
        let mut kts = Vec::new();
        for (k, key) in keys.iter().enumerate() {
            let start = times
                .iter()
                .find(|(j, _)| *j == k)
                .map(|x| x.1)
                .unwrap_or(0.0)
                / total;
            vals.push(dssp_color(key.0.dssp[r]));
            kts.push(format!("{start:.4}"));
        }
        svg.raw(format!(
            r##"<rect x="{:.1}" y="{strip_y}" width="{:.1}" height="{:.1}" rx="2" fill="{}"><animate attributeName="fill" values="{}" keyTimes="{}" calcMode="discrete" dur="{dur}" repeatCount="indefinite"/></rect>"##,
            strip_x + r as f64 * cell + 1.0,
            cell - 2.0,
            cell - 2.0,
            vals[vals.len() - 1],
            vals.join(";"),
            kts.join(";")
        ));
    }
    for (k, key) in keys.iter().enumerate() {
        let s = key.0;
        svg.raw(format!(
            r##"<g opacity="{}">{}<text x="{:.1}" y="102" font-size="14.5" text-anchor="middle" font-weight="600" fill="{TEXT}">{}</text><text x="{:.1}" y="404" font-size="12.5" text-anchor="middle" fill="{MUTED}">{}</text></g>"##,
            u8::from(k + 1 == keys.len()),
            visible(k),
            w / 2.0,
            esc(&key.1),
            w / 2.0,
            esc(&format!(
                "E = {:.1} kcal/mol   ·   Rg = {:.2} Å   ·   Cα-RMSD to ideal helix = {:.2} Å   ·   i→i+4 H-bonds = {}",
                s.energy, s.rg, s.rmsd, s.hb4
            ))
            .replace('-', "−")
            .replace("Cα−RMSD", "Cα-RMSD")
            .replace("i→i+4 H−bonds", "i→i+4 H-bonds")
        ));
    }
    dssp_legend(&mut svg, w / 2.0 - 205.0, h - 16.0);
    svg.save(&out.join("folding.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 2: static stages
// ---------------------------------------------------------------------------------------------

fn fig_stages(run: &FoldRun, out: &Path) -> std::io::Result<()> {
    let top = &run.top;
    let ca = top.ca_indices();
    let mid_idx = run
        .remc
        .iter()
        .position(|s| s.helix >= 0.3)
        .unwrap_or(run.remc.len() / 10)
        .min(run.remc.len() - 1);
    let last = run.md.last().unwrap_or(&run.lbfgs);
    let panels: [(&Snapshot, String); 4] = [
        (&run.build, "① Built: extended chain".to_string()),
        (
            &run.remc[mid_idx],
            format!("② REMC cycle {}: nucleation", mid_idx + 1),
        ),
        (&run.lbfgs, "③ REMC best + L-BFGS".to_string()),
        (
            last,
            format!(
                "④ {:.0} ps Langevin MD, 300 K",
                run.md_time_ps.last().copied().unwrap_or(0.0)
            ),
        ),
    ];
    let (w, h) = (1000.0, 430.0);
    let mut svg = Svg::new(w, h, "FOLDX-MD folding pipeline stages for Ace-Ala12-Nme");
    svg.heading(
        "From sequence to α-helix in four stages",
        "Ace-(Ala)₁₂-Nme, ε = 4r · each panel is auto-scaled (see scale bars) and aligned on its principal axis",
    );
    let pw = (w - 40.0) / 4.0;
    for (k, (snap, title)) in panels.iter().enumerate() {
        let x0 = 20.0 + k as f64 * pw;
        svg.rect(
            x0 + 6.0,
            84.0,
            pw - 12.0,
            326.0,
            PANEL,
            r##"rx="10" stroke="#D5DBE1""##,
        );
        svg.text(x0 + pw / 2.0, 108.0, 13.5, "middle", "700", TEXT, title);
        // Each panel uses its own principal frame.
        let view = to_view(&[snap.pos.as_slice()], &snap.pos, &ca)
            .pop()
            .unwrap();
        let (xr, yr) = view.iter().fold((0.0f64, 0.0f64), |(a, b), p| {
            (a.max(p.x.abs()), b.max(p.y.abs()))
        });
        let scale = ((pw - 40.0) / (2.0 * xr + 2.0))
            .min(170.0 / (2.0 * yr + 2.0))
            .min(16.0);
        let style = MolStyle {
            scale,
            cx: x0 + pw / 2.0,
            cy: 215.0,
            tint: None,
        };
        draw_molecule(&mut svg, top, &view, &style);
        scale_bar(&mut svg, x0 + 22.0, 318.0, scale, 5.0);
        dssp_row(&mut svg, &snap.dssp, x0 + pw / 2.0, 334.0, 15.0);
        let e = format!("E = {:.1} kcal/mol", snap.energy).replace('-', "−");
        svg.text(x0 + pw / 2.0, 372.0, 12.0, "middle", "600", TEXT, &e);
        svg.text(
            x0 + pw / 2.0,
            391.0,
            11.5,
            "middle",
            "400",
            MUTED,
            &format!(
                "Rg {:.1} Å · helix {:.0} % · {} H-bonds",
                snap.rg,
                snap.helix * 100.0,
                snap.hb4
            ),
        );
        if k < 3 {
            let ax = x0 + pw - 2.0;
            svg.raw(format!(
                r##"<path d="M{:.1},209 l8,6 l-8,6 z" fill="{MUTED}"/>"##,
                ax - 4.0
            ));
        }
    }
    dssp_legend(&mut svg, w - 470.0, 40.0);
    svg.save(&out.join("folding_stages.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 3: REMC trace with DSSP timeline
// ---------------------------------------------------------------------------------------------

fn fig_remc_trace(run: &FoldRun, out: &Path) -> std::io::Result<()> {
    let n = run.remc.len();
    let xs: Vec<f64> = (1..=n).map(|c| c as f64).collect();
    let (w, h) = (900.0, 676.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD replica-exchange folding trace for Ace-Ala12-Nme",
    );
    svg.heading(
        "Replica-exchange Monte Carlo folding trajectory",
        "8 replicas, 280–450 K, 250 torsional moves per replica per cycle · lowest-temperature replica shown",
    );
    let (x0, x1, xt, xs_step) = nice_ticks(0.0, n as f64, 6);
    let left = 92.0;
    let pw = w - left - 30.0;

    // Energy panel.
    let es: Vec<f64> = run.remc.iter().map(|s| s.energy).collect();
    let (lo, hi) = min_max(es.iter().copied().chain(run.best_per_cycle.iter().copied()));
    let (y0, y1, yt, ys) = nice_ticks(lo, hi, 4);
    let ax = Axes {
        x: left,
        y: 88.0,
        w: pw,
        h: 150.0,
        x0,
        x1,
        y0,
        y1,
    };
    ax.draw(
        &mut svg,
        &xt,
        xs_step,
        &yt,
        ys,
        "",
        "E_pot (kcal/mol)",
        false,
    );
    ax.series(&mut svg, &xs, &es, PRIMARY, 1.6, "");
    ax.series(
        &mut svg,
        &xs,
        &run.best_per_cycle,
        ACCENT,
        2.2,
        r##"stroke-dasharray="6 4""##,
    );
    svg.line(
        (left + pw - 250.0, 104.0),
        (left + pw - 226.0, 104.0),
        PRIMARY,
        2.0,
        None,
    );
    svg.text(
        left + pw - 220.0,
        108.0,
        12.0,
        "start",
        "400",
        TEXT,
        "280 K replica",
    );
    svg.line(
        (left + pw - 130.0, 104.0),
        (left + pw - 106.0, 104.0),
        ACCENT,
        2.2,
        Some("6 4"),
    );
    svg.text(
        left + pw - 100.0,
        108.0,
        12.0,
        "start",
        "400",
        TEXT,
        "best so far",
    );

    // RMSD panel.
    let rm: Vec<f64> = run.remc.iter().map(|s| s.rmsd).collect();
    let (_, hi) = min_max(rm.iter().copied());
    let (y0, y1, yt, ys) = nice_ticks(0.0, hi, 4);
    let ax = Axes {
        x: left,
        y: 256.0,
        w: pw,
        h: 130.0,
        x0,
        x1,
        y0,
        y1,
    };
    ax.draw(
        &mut svg,
        &xt,
        xs_step,
        &yt,
        ys,
        "",
        "Cα-RMSD to α-helix (Å)",
        false,
    );
    ax.series(&mut svg, &xs, &rm, PURPLE, 1.6, "");

    // DSSP heat map.
    let nres = run.remc[0].dssp.len();
    let ax = Axes {
        x: left,
        y: 404.0,
        w: pw,
        h: 16.0 * nres as f64,
        x0,
        x1,
        y0: 0.5,
        y1: nres as f64 + 0.5,
    };
    svg.rect(
        ax.x,
        ax.y,
        ax.w,
        ax.h,
        dssp_color('-'),
        r##"stroke="#CBD2D9""##,
    );
    let cw = pw / n as f64;
    for r in 0..nres {
        // Merge runs of equal code to keep the file small.
        let mut c0 = 0;
        while c0 < n {
            let code = run.remc[c0].dssp[r];
            let mut c1 = c0 + 1;
            while c1 < n && run.remc[c1].dssp[r] == code {
                c1 += 1;
            }
            if code != '-' {
                svg.rect(
                    left + c0 as f64 * cw,
                    ax.py(r as f64 + 1.5),
                    (c1 - c0) as f64 * cw,
                    16.0 - 1.0,
                    dssp_color(code),
                    "",
                );
            }
            c0 = c1;
        }
        if r % 2 == 0 {
            svg.text(
                left - 8.0,
                ax.py(r as f64 + 1.0) + 4.0,
                11.0,
                "end",
                "400",
                MUTED,
                &format!("Ala{}", r + 1),
            );
        }
    }
    for &t in &xt {
        svg.text(
            ax.px(t),
            ax.y + ax.h + 17.0,
            11.5,
            "middle",
            "400",
            MUTED,
            &fmt_tick(t, xs_step),
        );
    }
    svg.text(
        left + pw / 2.0,
        ax.y + ax.h + 37.0,
        12.5,
        "middle",
        "400",
        TEXT,
        "exchange cycle",
    );
    dssp_legend(&mut svg, left, h - 16.0);
    let first_helix = run.remc.iter().position(|s| s.helix >= 0.5);
    if let Some(c) = first_helix {
        let x = left + (c as f64 + 0.5) * cw;
        svg.line((x, 88.0), (x, ax.y + ax.h), "#18212B", 1.0, Some("3 3"));
        svg.text(
            x + 5.0,
            252.0,
            11.5,
            "start",
            "600",
            TEXT,
            &format!("≥ 50 % helix at cycle {}", c + 1),
        );
    }
    svg.save(&out.join("remc_trace.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 4: Ramachandran map
// ---------------------------------------------------------------------------------------------

fn fig_ramachandran(run: &FoldRun, out: &Path) -> std::io::Result<()> {
    let (w, h) = (640.0, 640.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD Ramachandran map of Ace-Ala12-Nme before and after folding",
    );
    svg.heading(
        "Ramachandran map: extended → α-helix",
        "Shading: FOLDX-MD region classifier · dots: 20 ps Langevin MD at 300 K",
    );
    let ticks: Vec<f64> = (-3..=3).map(|k| k as f64 * 60.0).collect();
    let ax = Axes {
        x: 86.0,
        y: 90.0,
        w: 500.0,
        h: 470.0,
        x0: -180.0,
        x1: 180.0,
        y0: -180.0,
        y1: 180.0,
    };
    ax.draw(
        &mut svg,
        &ticks,
        60.0,
        &ticks,
        60.0,
        "φ (degrees)",
        "ψ (degrees)",
        true,
    );
    let region_fill = |r: RamaRegion| match r {
        RamaRegion::AlphaRight => Some("#F7D5E2"),
        RamaRegion::Beta => Some("#FCEBB8"),
        RamaRegion::PolyProII => Some("#D6EEDD"),
        RamaRegion::AlphaLeft => Some("#DCE7F7"),
        RamaRegion::Other => None,
    };
    let step = 5.0;
    let n = (360.0 / step) as usize;
    for j in 0..n {
        let psi = -180.0 + (j as f64 + 0.5) * step;
        let mut i = 0;
        while i < n {
            let phi = -180.0 + (i as f64 + 0.5) * step;
            let reg = classify(phi, psi);
            let mut k = i + 1;
            while k < n && classify(-180.0 + (k as f64 + 0.5) * step, psi) == reg {
                k += 1;
            }
            if let Some(f) = region_fill(reg) {
                let x = ax.px(-180.0 + i as f64 * step);
                let y = ax.py(-180.0 + (j as f64 + 1.0) * step);
                svg.rect(
                    x,
                    y,
                    (k - i) as f64 * step / 360.0 * ax.w + 0.3,
                    step / 360.0 * ax.h + 0.3,
                    f,
                    "",
                );
            }
            i = k;
        }
    }
    for &t in &ticks {
        svg.line(
            (ax.px(t), ax.y),
            (ax.px(t), ax.y + ax.h),
            "#00000014",
            1.0,
            None,
        );
        svg.line(
            (ax.x, ax.py(t)),
            (ax.x + ax.w, ax.py(t)),
            "#00000014",
            1.0,
            None,
        );
    }
    for (label, phi, psi) in [
        ("αR", -150.0, -85.0),
        ("β", -170.0, 165.0),
        ("PPII", -86.0, 165.0),
        ("αL", 25.0, 88.0),
    ] {
        svg.text(
            ax.px(phi),
            ax.py(psi),
            13.0,
            "start",
            "700",
            "#5B6672",
            label,
        );
    }
    for &(phi, psi) in &run.md_rama {
        let (x, y) = ax.pt(phi, psi);
        svg.raw(format!(
            r##"<circle cx="{x:.1}" cy="{y:.1}" r="2.1" fill="{PRIMARY}" fill-opacity="0.28"/>"##
        ));
    }
    let start = analysis::ramachandran(&run.top, &run.build.pos);
    for r in &start {
        let (x, y) = ax.pt(r.phi, r.psi);
        svg.rect(
            x - 5.0,
            y - 5.0,
            10.0,
            10.0,
            TEXT,
            r##"stroke="#FFFFFF" stroke-width="1.2""##,
        );
    }
    let fin = analysis::ramachandran(&run.top, &run.lbfgs.pos);
    for r in &fin {
        let (x, y) = ax.pt(r.phi, r.psi);
        svg.raw(format!(
            r##"<path d="M{x:.1},{:.1} l6,6 l-6,6 l-6,-6 z" fill="{ACCENT}" stroke="#FFFFFF" stroke-width="1.2"/>"##,
            y - 6.0
        ));
    }
    let summary = analysis::summarize(&analysis::ramachandran(
        &run.top,
        &run.md.last().unwrap_or(&run.lbfgs).pos,
    ));
    // Legend.
    let ly = h - 26.0;
    svg.rect(86.0, ly - 10.0, 10.0, 10.0, TEXT, "");
    svg.text(
        102.0,
        ly,
        12.0,
        "start",
        "400",
        TEXT,
        "built (extended, all at 180°/180°)",
    );
    svg.raw(format!(
        r##"<path d="M302,{:.1} l6,6 l-6,6 l-6,-6 z" fill="{ACCENT}"/>"##,
        ly - 11.0
    ));
    svg.text(314.0, ly, 12.0, "start", "400", TEXT, "folded minimum");
    svg.raw(format!(
        r##"<circle cx="436" cy="{:.1}" r="4" fill="{PRIMARY}" fill-opacity="0.5"/>"##,
        ly - 4.0
    ));
    svg.text(
        446.0,
        ly,
        12.0,
        "start",
        "400",
        TEXT,
        &format!("MD (last frame {}/{} αR)", summary.alpha_right, summary.n),
    );
    svg.save(&out.join("ramachandran.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 5: NVE energy conservation
// ---------------------------------------------------------------------------------------------

fn fig_nve(out: &Path) -> std::io::Result<()> {
    let mut p = Peptide::build("AAAAAAAAAAAA", &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
    let mut nl = ff.neighbor_list();
    integrator::lbfgs(&ff, &mut p.positions, &mut nl, 5000, 1e-3);
    let settings = MdSettings {
        timestep: 1.0,
        temperature: 300.0,
        friction: 0.0,
        seed: 7,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.randomize_velocities(300.0);
    let steps = 5000;
    let (mut t, mut et, mut ep, mut ek) = (
        vec![0.0],
        vec![md.total_energy()],
        vec![md.potential_energy()],
        vec![md.kinetic_energy()],
    );
    for _ in 0..steps {
        md.step();
        t.push(md.time_ps());
        et.push(md.total_energy());
        ep.push(md.potential_energy());
        ek.push(md.kinetic_energy());
    }
    let e0 = et[0];
    let k = steps / 10;
    let first = et[..k].iter().sum::<f64>() / k as f64;
    let last = et[et.len() - k..].iter().sum::<f64>() / k as f64;
    let drift = (last - first).abs() / e0.abs();

    let (w, h) = (900.0, 584.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD NVE energy conservation, Velocity Verlet, 5000 steps",
    );
    svg.heading(
        "Symplectic energy conservation (NVE, Velocity Verlet, Δt = 1 fs)",
        "Minimised Ace-(Ala)₁₂-Nme helix, velocities drawn at 300 K, no thermostat, 5 000 steps",
    );
    let left = 96.0;
    let pw = w - left - 30.0;
    let (x0, x1, xt, xs) = nice_ticks(0.0, *t.last().unwrap(), 5);
    let (lo, hi) = min_max(et.iter().chain(&ep).chain(&ek).copied());
    let (y0, y1, yt, ys) = nice_ticks(lo, hi, 5);
    let ax = Axes {
        x: left,
        y: 90.0,
        w: pw,
        h: 210.0,
        x0,
        x1,
        y0,
        y1,
    };
    ax.draw(&mut svg, &xt, xs, &yt, ys, "", "energy (kcal/mol)", false);
    let thin = |v: &[f64]| -> Vec<f64> { v.iter().step_by(5).copied().collect() };
    let tt = thin(&t);
    ax.series(&mut svg, &tt, &thin(&ek), ACCENT, 1.4, "");
    ax.series(&mut svg, &tt, &thin(&ep), PRIMARY, 1.4, "");
    ax.series(&mut svg, &tt, &thin(&et), TEXT, 2.4, "");
    let lx = left + pw - 400.0;
    for (k, (lab, col)) in [
        ("E_total", TEXT),
        ("E_potential", PRIMARY),
        ("E_kinetic", ACCENT),
    ]
    .iter()
    .enumerate()
    {
        let x = lx + k as f64 * 135.0;
        svg.line((x, 108.0), (x + 22.0, 108.0), col, 2.4, None);
        svg.text(x + 28.0, 112.0, 12.0, "start", "400", TEXT, lab);
    }

    // Relative deviation of the total energy.
    // Deviation from the mean of the first 10 % (removes the O(Δt²) shadow-Hamiltonian offset
    // between the initial and the time-averaged total energy, as in tests/test_energy_drift.rs).
    let rel: Vec<f64> = et.iter().map(|e| (e - first) / e0.abs()).collect();
    let maxabs = rel.iter().fold(0.0f64, |a, &b| a.max(b.abs())).max(1e-12);
    let exp = maxabs.log10().floor() as i32;
    let f = 10f64.powi(-exp);
    let rel_s: Vec<f64> = rel.iter().map(|r| r * f).collect();
    let win = 250;
    let running: Vec<f64> = (0..rel_s.len())
        .map(|i| {
            let a = i.saturating_sub(win / 2);
            let b = (i + win / 2).min(rel_s.len() - 1);
            rel_s[a..=b].iter().sum::<f64>() / (b - a + 1) as f64
        })
        .collect();
    let (lo, hi) = min_max(rel_s.iter().copied());
    let (y0, y1, yt, ys) = nice_ticks(lo.min(-hi.abs() * 0.2), hi.max(lo.abs() * 0.2), 4);
    let ax = Axes {
        x: left,
        y: 330.0,
        w: pw,
        h: 160.0,
        x0,
        x1,
        y0,
        y1,
    };
    let sup = superscript(exp);
    ax.draw(
        &mut svg,
        &xt,
        xs,
        &yt,
        ys,
        "time (ps)",
        &format!("(E − ⟨E⟩₀)/|E₀|  (×10{sup})"),
        true,
    );
    ax.series(&mut svg, &tt, &thin(&rel_s), "#8A96A3", 1.0, "");
    ax.series(&mut svg, &tt, &thin(&running), PRIMARY, 2.4, "");
    svg.line(
        (ax.x, ax.py(0.0)),
        (ax.x + ax.w, ax.py(0.0)),
        TEXT,
        1.0,
        Some("4 3"),
    );
    let (mant, ex) = sci(drift);
    let txt = format!(
        "Relative drift |⟨E⟩last 10 % − ⟨E⟩first 10 %| / |E₀| = {mant:.1} × 10{}   ·   test threshold 5 × 10⁻⁴",
        superscript(ex)
    );
    svg.text(w / 2.0, h - 20.0, 13.0, "middle", "600", TEXT, &txt);
    svg.line(
        (left + 14.0, 348.0),
        (left + 36.0, 348.0),
        "#8A96A3",
        1.2,
        None,
    );
    svg.text(left + 42.0, 352.0, 12.0, "start", "400", TEXT, "per step");
    svg.line(
        (left + 120.0, 348.0),
        (left + 142.0, 348.0),
        PRIMARY,
        2.4,
        None,
    );
    svg.text(
        left + 148.0,
        352.0,
        12.0,
        "start",
        "400",
        TEXT,
        "0.25 ps running mean",
    );
    svg.save(&out.join("nve_conservation.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 6: analytical vs finite-difference forces
// ---------------------------------------------------------------------------------------------

fn fig_gradients(out: &Path) -> std::io::Result<()> {
    let seq = "ACDEFGHIKLMNPQRSTVWY";
    let mut p = Peptide::build(seq, &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::gb_obc());
    integrator::pack_side_chains(&ff, &p.topology, &mut p.positions, 4);
    let mut nl = ff.neighbor_list();
    let fs = FireSettings {
        max_steps: 150,
        ..Default::default()
    };
    integrator::fire(&ff, &mut p.positions, &mut nl, &fs);
    let mut forces = vec![Vec3::new(0.0, 0.0, 0.0); p.positions.len()];
    ff.compute(&p.positions, &mut nl, &mut forces);
    let delta = 1e-6;
    let mut pts = Vec::new();
    let mut pos = p.positions.clone();
    for i in 0..pos.len() {
        for axis in 0..3 {
            let x0 = *pos[i].get_mut(axis);
            *pos[i].get_mut(axis) = x0 + delta;
            let ep = ff.energy(&pos, &mut nl).total();
            *pos[i].get_mut(axis) = x0 - delta;
            let em = ff.energy(&pos, &mut nl).total();
            *pos[i].get_mut(axis) = x0;
            let fd = -(ep - em) / (2.0 * delta);
            let an = [forces[i].x, forces[i].y, forces[i].z][axis];
            pts.push((fd, an));
        }
    }
    let max_err = pts.iter().map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);

    let (w, h) = (900.0, 500.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD analytical forces versus central finite differences",
    );
    svg.heading(
        "Analytical forces = −∇U, verified against finite differences",
        &format!(
            "All 20 amino acids (Ace-{seq}-Nme), Generalized Born OBC2 + ACE · δ = 10⁻⁶ Å · {} force components",
            pts.len()
        ),
    );
    let (lo, hi) = min_max(pts.iter().flat_map(|(a, b)| [*a, *b]));
    let lim = lo.abs().max(hi.abs());
    let (a0, a1, ticks, step) = nice_ticks(-lim, lim, 6);
    let ax = Axes {
        x: 92.0,
        y: 92.0,
        w: 330.0,
        h: 330.0,
        x0: a0,
        x1: a1,
        y0: a0,
        y1: a1,
    };
    ax.draw(
        &mut svg,
        &ticks,
        step,
        &ticks,
        step,
        "finite-difference force (kcal mol⁻¹ Å⁻¹)",
        "analytical force (kcal mol⁻¹ Å⁻¹)",
        true,
    );
    svg.line(ax.pt(a0, a0), ax.pt(a1, a1), "#8A96A3", 1.2, Some("5 4"));
    for &(fd, an) in &pts {
        let (x, y) = ax.pt(fd, an);
        svg.raw(format!(
            r##"<circle cx="{x:.1}" cy="{y:.1}" r="2.4" fill="{PRIMARY}" fill-opacity="0.45"/>"##
        ));
    }

    // Histogram of log10 |error|.
    let errs: Vec<f64> = pts
        .iter()
        .map(|(a, b)| (a - b).abs().max(1e-13).log10())
        .collect();
    let (b0, b1) = (-13.0, -5.0);
    let nb = 32;
    let mut counts = vec![0usize; nb];
    for e in &errs {
        let k = (((e - b0) / (b1 - b0)) * nb as f64)
            .floor()
            .clamp(0.0, nb as f64 - 1.0) as usize;
        counts[k] += 1;
    }
    let cmax = *counts.iter().max().unwrap_or(&1) as f64;
    let (y0, y1, yt, ys) = nice_ticks(0.0, cmax, 4);
    let xt: Vec<f64> = (-13..=-5).map(|k| k as f64).collect();
    let ax2 = Axes {
        x: 530.0,
        y: 92.0,
        w: 340.0,
        h: 330.0,
        x0: b0,
        x1: b1,
        y0,
        y1,
    };
    ax2.draw(&mut svg, &[], 1.0, &yt, ys, "", "components", true);
    for &t in &xt {
        let x = ax2.px(t);
        svg.line(
            (x, ax2.y + ax2.h),
            (x, ax2.y + ax2.h + 4.0),
            MUTED,
            1.0,
            None,
        );
        svg.text(
            x,
            ax2.y + ax2.h + 17.0,
            11.5,
            "middle",
            "400",
            MUTED,
            &format!("10{}", superscript(t as i32)),
        );
    }
    svg.text(
        ax2.x + ax2.w / 2.0,
        ax2.y + ax2.h + 37.0,
        12.5,
        "middle",
        "400",
        TEXT,
        "|F_analytical − F_finite-diff| (kcal mol⁻¹ Å⁻¹)",
    );
    let bw = ax2.w / nb as f64;
    for (k, &c) in counts.iter().enumerate() {
        if c > 0 {
            let y = ax2.py(c as f64);
            svg.rect(
                ax2.x + k as f64 * bw + 0.5,
                y,
                bw - 1.0,
                ax2.y + ax2.h - y,
                PRIMARY,
                "",
            );
        }
    }
    let xtol = ax2.px(-6.0);
    svg.line(
        (xtol, ax2.y),
        (xtol, ax2.y + ax2.h),
        ACCENT,
        2.0,
        Some("6 4"),
    );
    svg.text(
        xtol - 6.0,
        ax2.y + 18.0,
        12.0,
        "end",
        "600",
        ACCENT,
        "test tolerance 10⁻⁶",
    );
    svg.text(
        w / 2.0,
        h - 18.0,
        13.0,
        "middle",
        "600",
        TEXT,
        &format!("max |ΔF| = {max_err:.1e} kcal mol⁻¹ Å⁻¹ over every atom and axis (bonds, angles, torsions, LJ, Coulomb, H-bond, GB)"),
    );
    svg.save(&out.join("force_gradients.svg"))
}

/// (mantissa, exponent) with 1 ≤ mantissa < 10.
fn sci(x: f64) -> (f64, i32) {
    let ex = x.abs().max(1e-300).log10().floor() as i32;
    (x / 10f64.powi(ex), ex)
}

fn superscript(n: i32) -> String {
    let digits = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];
    let mut s = String::new();
    if n < 0 {
        s.push('⁻');
    }
    for ch in n.abs().to_string().chars() {
        s.push(digits[ch.to_digit(10).unwrap() as usize]);
    }
    s
}

// ---------------------------------------------------------------------------------------------
// Figure 7: trpzip2 β-hairpin
// ---------------------------------------------------------------------------------------------

fn fig_hairpin(out: &Path) -> std::io::Result<()> {
    let seq = "SWTWENGKWTWK";
    let mut p = Peptide::build(seq, &Conformation::BetaHairpin).unwrap();
    let top = p.topology.clone();
    let ff = ForceField::new(&top, ForceFieldSettings::gb_obc());
    integrator::pack_side_chains(&ff, &top, &mut p.positions, 10);
    let mut nl = ff.neighbor_list();
    integrator::fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
    integrator::lbfgs(&ff, &mut p.positions, &mut nl, 5000, 0.01);
    let ss = assign_secondary_structure(&top, &p.positions);
    let ca = top.ca_indices();
    let ref_ca: Vec<Vec3> = ca.iter().map(|&i| p.positions[i]).collect();

    let settings = MdSettings {
        temperature: 300.0,
        friction: 1.0,
        seed: 1,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &top, p.positions.clone(), settings);
    md.equilibrate(50.0, 3000, 5.0, |_| {});
    let (mut ts, mut rms, mut strand) = (Vec::new(), Vec::new(), Vec::new());
    for k in 1..=10_000 {
        md.step();
        if k % 100 == 0 {
            let cur: Vec<Vec3> = ca.iter().map(|&i| md.positions[i]).collect();
            ts.push(md.time_ps());
            rms.push(analysis::kabsch_rmsd(&cur, &ref_ca));
            strand.push(assign_secondary_structure(&top, &md.positions).strand_fraction());
        }
    }

    let (w, h) = (1000.0, 470.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD trpzip2 beta-hairpin structure and GB molecular dynamics stability",
    );
    svg.heading(
        "Tryptophan zipper (trpzip2, SWTWENGKWTWK) β-hairpin",
        "Template + rotamer packing + L-BFGS, Generalized Born OBC2 · dashed: cross-strand backbone H-bonds",
    );
    let view = to_view(&[p.positions.as_slice()], &p.positions, &ca)
        .pop()
        .unwrap();
    let trp: Vec<bool> = (0..top.atoms.len())
        .map(|i| {
            let r = &top.residues[top.atoms[i].residue];
            r.name3 == "TRP" && !matches!(top.atoms[i].name, "N" | "CA" | "C" | "O" | "H")
        })
        .collect();
    let tint = move |i: usize| if trp[i] { Some("#8F63D2") } else { None };
    let (xr, yr) = view.iter().fold((0.0f64, 0.0f64), |(a, b), q| {
        (a.max(q.x.abs()), b.max(q.y.abs()))
    });
    let scale = (480.0 / (2.0 * xr + 2.0)).min(300.0 / (2.0 * yr + 2.0));
    let style = MolStyle {
        scale,
        cx: 290.0,
        cy: 245.0,
        tint: Some(&tint),
    };
    svg.rect(
        20.0,
        84.0,
        540.0,
        366.0,
        PANEL,
        r##"rx="10" stroke="#D5DBE1""##,
    );
    draw_molecule(&mut svg, &top, &view, &style);
    let sx = |q: Vec3| (290.0 + q.x * scale, 245.0 - q.y * scale);
    let mut n_cross = 0;
    for hb in &ss.hbonds {
        if hb.acceptor_res.abs_diff(hb.donor_res) > 2 {
            if let (Some(o), Some(hh)) = (
                top.residues[hb.acceptor_res].o,
                top.residues[hb.donor_res].h,
            ) {
                svg.line(sx(view[o]), sx(view[hh]), HBOND, 2.4, Some("4 3"));
                n_cross += 1;
            }
        }
    }
    scale_bar(&mut svg, 40.0, 430.0, scale, 5.0);
    dssp_row(
        &mut svg,
        &ss.codes[1..ss.codes.len() - 1],
        400.0,
        418.0,
        15.0,
    );
    svg.text(
        400.0,
        444.0,
        11.5,
        "middle",
        "400",
        MUTED,
        &format!(
            "DSSP {} · {n_cross} cross-strand H-bonds",
            ss.to_string_amino()
        ),
    );
    svg.raw(r##"<circle cx="44" cy="106" r="6" fill="#8F63D2" stroke="#5A3F8A"/>"##);
    svg.text(
        56.0,
        110.0,
        12.0,
        "start",
        "400",
        TEXT,
        "Trp side chains (zipper)",
    );

    let (x0, x1, xt, xs) = nice_ticks(0.0, *ts.last().unwrap(), 5);
    let ax = Axes {
        x: 650.0,
        y: 96.0,
        w: 320.0,
        h: 140.0,
        x0,
        x1,
        y0: 0.0,
        y1: 3.0,
    };
    ax.draw(
        &mut svg,
        &xt,
        xs,
        &[0.0, 1.0, 2.0, 3.0],
        1.0,
        "",
        "Cα-RMSD (Å)",
        false,
    );
    ax.series(&mut svg, &ts, &rms, PURPLE, 1.8, "");
    let ax2 = Axes {
        x: 650.0,
        y: 262.0,
        w: 320.0,
        h: 120.0,
        x0,
        x1,
        y0: 0.0,
        y1: 1.0,
    };
    ax2.draw(
        &mut svg,
        &xt,
        xs,
        &[0.0, 0.5, 1.0],
        0.5,
        "GB Langevin MD at 300 K (ps)",
        "strand fraction",
        true,
    );
    ax2.series(&mut svg, &ts, &strand, "#D19A00", 1.8, "");
    let mean_rmsd = rms.iter().sum::<f64>() / rms.len() as f64;
    let mean_strand = strand.iter().sum::<f64>() / strand.len() as f64;
    svg.text(
        810.0,
        452.0,
        12.0,
        "middle",
        "600",
        TEXT,
        &format!(
            "⟨RMSD⟩ = {mean_rmsd:.2} Å · ⟨strand⟩ = {:.0} %: kinetically stable",
            mean_strand * 100.0
        ),
    );
    svg.save(&out.join("hairpin.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 8: parallel scaling (documented measurements)
// ---------------------------------------------------------------------------------------------

fn fig_scaling(out: &Path) -> std::io::Result<()> {
    // docs/ALGORITHMS.md §9: ms per GB energy + force evaluation, 12-thread desktop.
    let data = [
        (100, 1021, 61.5, 20.0),
        (200, 2036, 211.0, 41.7),
        (300, 3051, 502.0, 96.9),
    ];
    let (w, h) = (900.0, 462.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD deterministic parallel Generalized Born scaling",
    );
    svg.heading(
        "Deterministic parallel Generalized Born kernels",
        "ms per energy + force evaluation, poly-peptides of 100–300 residues · 12-thread desktop (docs/ALGORITHMS.md §9)",
    );
    let (y0, y1, yt, ys) = nice_ticks(0.0, 520.0, 5);
    let ax = Axes {
        x: 96.0,
        y: 96.0,
        w: 760.0,
        h: 270.0,
        x0: 0.0,
        x1: 3.0,
        y0,
        y1,
    };
    ax.draw(
        &mut svg,
        &[],
        1.0,
        &yt,
        ys,
        "",
        "time per evaluation (ms)",
        false,
    );
    let gw = ax.w / 3.0;
    let bw = 70.0;
    for (k, &(res, atoms, ser, par)) in data.iter().enumerate() {
        let cx = ax.x + gw * (k as f64 + 0.5);
        for (j, (v, col)) in [(ser, "#9AA5B1"), (par, PRIMARY)].iter().enumerate() {
            let x = cx - bw - 4.0 + j as f64 * (bw + 8.0);
            let y = ax.py(*v);
            svg.rect(x, y, bw, ax.y + ax.h - y, col, r##"rx="3""##);
            svg.text(
                x + bw / 2.0,
                y - 6.0,
                12.0,
                "middle",
                "600",
                TEXT,
                &format!("{v:.0}"),
            );
        }
        svg.text(
            cx,
            ax.y + ax.h + 20.0,
            12.5,
            "middle",
            "600",
            TEXT,
            &format!("{res} residues"),
        );
        svg.text(
            cx,
            ax.y + ax.h + 37.0,
            11.5,
            "middle",
            "400",
            MUTED,
            &format!("{atoms} atoms · {:.1}× faster", ser / par),
        );
    }
    svg.rect(110.0, 108.0, 14.0, 14.0, "#9AA5B1", r##"rx="2""##);
    svg.text(130.0, 120.0, 12.0, "start", "400", TEXT, "serial");
    svg.rect(190.0, 108.0, 14.0, 14.0, PRIMARY, r##"rx="2""##);
    svg.text(
        210.0,
        120.0,
        12.0,
        "start",
        "400",
        TEXT,
        "12 threads (bit-identical result)",
    );
    svg.text(
        w / 2.0,
        h - 18.0,
        12.0,
        "middle",
        "400",
        MUTED,
        "Fixed 16-chunk decomposition reduced in chunk order → identical energies and forces for any FOLDX_THREADS value",
    );
    svg.save(&out.join("parallel_scaling.svg"))
}

// ---------------------------------------------------------------------------------------------
// Figure 9: helix–coil thermodynamics from REMC + WHAM
// ---------------------------------------------------------------------------------------------

struct Melt {
    prof: Vec<analysis::ThermoPoint>,
    err: Vec<analysis::ThermoPoint>,
    temps: Vec<f64>,
    direct: Vec<f64>,
    t_half: Option<f64>,
}

/// 12-replica REMC (250–800 K) of Ala12 started, like the CLI, from a FIRE-relaxed extended chain.
fn melt(idealize: bool) -> Melt {
    use analysis::thermo::{block_errors, crossing, pooled, profile, Wham};
    let mut p = Peptide::build("AAAAAAAAAAAA", &Conformation::Extended).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::distance_dependent());
    let mut nl = ff.neighbor_list();
    integrator::fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
    let s = RemcSettings {
        n_replicas: 12,
        t_min: 250.0,
        t_max: 800.0,
        cycles: 600,
        seed: 2024,
        idealize_geometry: idealize,
        ..Default::default()
    };
    let (mut e, mut h) = (vec![Vec::new(); 12], vec![Vec::new(); 12]);
    let res = integrator::replica_exchange(&ff, &p.topology, &p.positions, &s, |pr| {
        if pr.cycle >= s.cycles / 5 {
            for (k, r) in pr.replicas.iter().enumerate() {
                e[k].push(r.energy);
                h[k].push(assign_secondary_structure(&p.topology, &r.positions).helix_fraction());
            }
        }
    });
    let w = Wham::new(&res.temperatures, &e).unwrap();
    let prof = profile(&w, &[pooled(&h)], 111);
    let err = block_errors(&res.temperatures, &e, &[h.clone()], 5, 111).unwrap();
    let direct = h
        .iter()
        .map(|v| v.iter().sum::<f64>() / v.len() as f64)
        .collect();
    let t_half = crossing(&prof, 0, 0.5);
    Melt {
        prof,
        err,
        temps: res.temperatures,
        direct,
        t_half,
    }
}

fn band(svg: &mut Svg, ax: &Axes, xs: &[f64], lo: &[f64], hi: &[f64], fill: &str) {
    let mut d = String::new();
    for (x, y) in xs.iter().zip(hi) {
        let (px, py) = ax.pt(*x, *y);
        let _ = write!(d, "{px:.1},{py:.1} ");
    }
    for (x, y) in xs.iter().zip(lo).rev() {
        let (px, py) = ax.pt(*x, *y);
        let _ = write!(d, "{px:.1},{py:.1} ");
    }
    svg.raw(format!(
        r##"<polygon points="{}" fill="{fill}" fill-opacity="0.22" stroke="none"/>"##,
        d.trim_end()
    ));
}

fn fig_melting(out: &Path) -> std::io::Result<()> {
    let m = melt(true);
    let raw = melt(false);
    let (w, h) = (900.0, 500.0);
    let mut svg = Svg::new(
        w,
        h,
        "FOLDX-MD helix-coil transition of Ace-Ala12-Nme from REMC and WHAM",
    );
    svg.heading(
        "Helix–coil transition from replica exchange + WHAM",
        "Ace-(Ala)₁₂-Nme, ε = 4r · 12 replicas 250–800 K, 600 cycles · binless WHAM/MBAR · bands: ±2σ from 5 time blocks",
    );
    let xs: Vec<f64> = m.prof.iter().map(|p| p.temperature).collect();
    let xt: Vec<f64> = (0..=6)
        .map(|k| 200.0 + 100.0 * k as f64)
        .filter(|t| (250.0..=800.0).contains(t))
        .collect();

    // Helix fraction.
    let ax = Axes {
        x: 92.0,
        y: 92.0,
        w: 370.0,
        h: 320.0,
        x0: 250.0,
        x1: 800.0,
        y0: 0.0,
        y1: 1.0,
    };
    let yt = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0];
    ax.draw(
        &mut svg,
        &xt,
        100.0,
        &yt,
        0.2,
        "temperature (K)",
        "α-helix fraction (DSSP)",
        true,
    );
    let hv: Vec<f64> = m.prof.iter().map(|p| p.observables[0]).collect();
    let he: Vec<f64> = m.err.iter().map(|p| 2.0 * p.observables[0]).collect();
    let lo: Vec<f64> = hv.iter().zip(&he).map(|(v, e)| v - e).collect();
    let hi: Vec<f64> = hv.iter().zip(&he).map(|(v, e)| v + e).collect();
    band(&mut svg, &ax, &xs, &lo, &hi, PRIMARY);
    svg.line(
        ax.pt(250.0, 0.5),
        ax.pt(800.0, 0.5),
        "#8A96A3",
        1.0,
        Some("4 4"),
    );
    let rv: Vec<f64> = raw.prof.iter().map(|p| p.observables[0]).collect();
    ax.series(
        &mut svg,
        &xs,
        &rv,
        ACCENT,
        2.0,
        r##"stroke-dasharray="7 5""##,
    );
    ax.series(&mut svg, &xs, &hv, PRIMARY, 2.6, "");
    for (t, v) in m.temps.iter().zip(&m.direct) {
        let (x, y) = ax.pt(*t, *v);
        svg.raw(format!(r##"<circle cx="{x:.1}" cy="{y:.1}" r="4.2" fill="#FFFFFF" stroke="{PRIMARY}" stroke-width="1.8"/>"##));
    }
    if let Some(t) = m.t_half {
        let (x, y) = ax.pt(t, 0.5);
        svg.line((x, y), (x, ax.y + ax.h), PRIMARY, 1.2, Some("3 3"));
        svg.text(
            x + 6.0,
            y - 8.0,
            12.5,
            "start",
            "700",
            PRIMARY,
            &format!("T½ = {t:.0} K"),
        );
    }
    if let Some(t) = raw.t_half {
        let (x, y) = ax.pt(t, 0.5);
        svg.text(
            x - 6.0,
            y + 18.0,
            12.0,
            "end",
            "600",
            ACCENT,
            &format!("T½ = {t:.0} K"),
        );
    }
    // Legend.
    let (lx, ly) = (ax.x + 14.0, ax.y + ax.h - 64.0);
    svg.line((lx, ly), (lx + 24.0, ly), PRIMARY, 2.6, None);
    svg.text(
        lx + 30.0,
        ly + 4.0,
        12.0,
        "start",
        "400",
        TEXT,
        "WHAM, ideal covalent geometry",
    );
    svg.raw(format!(r##"<circle cx="{:.1}" cy="{:.1}" r="4.2" fill="#FFFFFF" stroke="{PRIMARY}" stroke-width="1.8"/>"##, lx + 12.0, ly + 20.0));
    svg.text(
        lx + 30.0,
        ly + 24.0,
        12.0,
        "start",
        "400",
        TEXT,
        "replica averages",
    );
    svg.line(
        (lx, ly + 40.0),
        (lx + 24.0, ly + 40.0),
        ACCENT,
        2.0,
        Some("7 5"),
    );
    svg.text(
        lx + 30.0,
        ly + 44.0,
        12.0,
        "start",
        "400",
        TEXT,
        "FIRE-relaxed geometry (τ biased)",
    );

    // Heat capacity.
    let cv: Vec<f64> = m.prof.iter().map(|p| p.heat_capacity * 1000.0).collect();
    let ce: Vec<f64> = m
        .err
        .iter()
        .map(|p| 2.0 * p.heat_capacity * 1000.0)
        .collect();
    let (_, cmax) = min_max(cv.iter().zip(&ce).flat_map(|(v, e)| [v - e, v + e]));
    let (y0, y1, yt2, ys) = nice_ticks(0.0, cmax, 5);
    let ax2 = Axes {
        x: 560.0,
        y: 92.0,
        w: 310.0,
        h: 320.0,
        x0: 250.0,
        x1: 800.0,
        y0,
        y1,
    };
    ax2.draw(
        &mut svg,
        &xt,
        100.0,
        &yt2,
        ys,
        "temperature (K)",
        "C_v (cal mol⁻¹ K⁻¹)",
        true,
    );
    let lo: Vec<f64> = cv.iter().zip(&ce).map(|(v, e)| v - e).collect();
    let hi: Vec<f64> = cv.iter().zip(&ce).map(|(v, e)| v + e).collect();
    band(&mut svg, &ax2, &xs, &lo, &hi, PURPLE);
    ax2.series(&mut svg, &xs, &cv, PURPLE, 2.6, "");
    let note = match analysis::heat_capacity_peak(&m.prof) {
        Some(t) => format!("broad C_v maximum near {t:.0} K"),
        None => "no interior C_v maximum in the ladder".to_string(),
    };
    svg.text(
        ax2.x + 12.0,
        ax2.y + 20.0,
        12.0,
        "start",
        "600",
        TEXT,
        &note,
    );
    svg.text(
        w / 2.0,
        h - 18.0,
        12.5,
        "middle",
        "400",
        MUTED,
        "A 12-residue helix melts gradually (weak cooperativity); the high midpoint reflects the model’s helix bias.",
    );
    svg.save(&out.join("melting.svg"))
}

// ---------------------------------------------------------------------------------------------

fn main() -> std::io::Result<()> {
    let out = std::env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("docs/img"));
    std::fs::create_dir_all(&out)?;
    let t0 = Instant::now();
    let step =
        |name: &str, t: Instant| println!("  {name:<24} {:>6.1} s", t.elapsed().as_secs_f64());

    println!("FOLDX-MD figure generator → {}", out.display());
    let t = Instant::now();
    let run = fold_ala12();
    step("Ala12 pipeline", t);
    let t = Instant::now();
    fig_folding_movie(&run, &out)?;
    fig_stages(&run, &out)?;
    fig_remc_trace(&run, &out)?;
    fig_ramachandran(&run, &out)?;
    step("Ala12 figures", t);
    let t = Instant::now();
    fig_nve(&out)?;
    step("NVE conservation", t);
    let t = Instant::now();
    fig_gradients(&out)?;
    step("force gradients", t);
    let t = Instant::now();
    fig_hairpin(&out)?;
    step("trpzip2 hairpin", t);
    fig_scaling(&out)?;
    let t = Instant::now();
    fig_melting(&out)?;
    step("helix-coil thermodynamics", t);
    println!("done in {:.1} s", t0.elapsed().as_secs_f64());
    Ok(())
}
