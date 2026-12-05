//! Audit the held-out certificates of `chip::library` more densely than the
//! characterisation does: `cargo run -p chip --release --example audit_tables`.
//!
//! For every combinational arc at the nominal corner (1.2 V, 300 K), the
//! interpolated delay is compared with a transistor-level run at two points
//! inside each grid cell, its geometric and its arithmetic centre. Prints,
//! per cell, the certificate (the worst error at the held-out points of
//! `chip::library::HELD`) and the worst error found here, with the worst
//! error in each grid cell (rows: slew intervals, columns: load intervals).
//! The certificate is a sampled estimate, so the denser sample can exceed
//! it (analysis/chip.md §4).
use chip::library::{self, Corner, LOADS, SLEWS};
use rayon::prelude::*;
use semiconductor::gates::{char_point, CellKind, DeviceModel, Ekv};

fn main() {
    let corner = Corner::NOMINAL;
    let lib = library::at(corner).unwrap();
    let (n, p) = (Ekv::n().at(corner.temp, corner.vdd).unwrap(), Ekv::p().at(corner.temp, corner.vdd).unwrap());
    let mut model = DeviceModel::new(&n, &p);
    model.vdd = corner.vdd;
    let mut points = Vec::new();
    for i in 0..SLEWS.len() - 1 {
        for j in 0..LOADS.len() - 1 {
            points.push(((SLEWS[i] * SLEWS[i + 1]).sqrt(), (LOADS[j] * LOADS[j + 1]).sqrt(), i, j));
            points.push((0.5 * (SLEWS[i] + SLEWS[i + 1]), 0.5 * (LOADS[j] + LOADS[j + 1]), i, j));
        }
    }
    for kind in CellKind::ALL {
        let ct = lib.comb.cell(kind);
        let mut worst = vec![vec![0.0f64; LOADS.len() - 1]; SLEWS.len() - 1];
        let mut cert = 0.0f64;
        for o in 0..kind.n_outputs() {
            for pin in 0..kind.n_inputs() {
                for rise in [true, false] {
                    let tab = if rise { &ct.outs[o][pin].rise } else { &ct.outs[o][pin].fall };
                    cert = cert.max(tab.cert_error);
                    let errs: Vec<(usize, usize, f64)> = points
                        .par_iter()
                        .map(|&(s, l, i, j)| {
                            let d = char_point(&model, kind, pin, o, rise, s, l).delay;
                            (i, j, ((tab.interp(s, l).0 - d) / d).abs())
                        })
                        .collect();
                    for (i, j, e) in errs {
                        worst[i][j] = worst[i][j].max(e);
                    }
                }
            }
        }
        let max = worst.iter().flatten().copied().fold(0.0, f64::max);
        println!("{}: certificate {:.2} %, denser audit {:.2} %", kind.name(), cert * 100.0, max * 100.0);
        for row in &worst {
            println!("   {}", row.iter().map(|e| format!("{:6.2}", e * 100.0)).collect::<Vec<_>>().join(" "));
        }
    }
}
