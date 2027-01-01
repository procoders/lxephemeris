//! Compares packed asteroids with JPL Horizons apparent positions, then measures memory and latency.
//!
//! `asteroid_pack_probe <data_dir> <horizons.json>` where the JSON maps an MPC number to rows of
//! `[jd_tt, apparent_ecliptic_lon_deg, apparent_ecliptic_lat_deg, distance_au]`. An optional third
//! argument receives every signed residual as CSV.

use lxephemeris_core::{BodyId, CalcOptions, Engine, EngineConfig, MpcNumber, TimeInput};
use std::collections::BTreeMap;
use std::error::Error;
use std::io::Write as _;
use std::time::Instant;

fn rss_mb() -> Result<f64, Box<dyn Error>> {
    let pid = std::process::id().to_string();
    let out = std::process::Command::new("ps")
        .args(["-o", "rss=", "-p", &pid])
        .output()?;
    Ok(String::from_utf8(out.stdout)?.trim().parse::<f64>()? / 1024.0)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let usage = "usage: asteroid_pack_probe <data_dir> <horizons.json>";
    let data_dir = args.next().ok_or(usage)?;
    let reference: BTreeMap<u32, Vec<[f64; 4]>> =
        serde_json::from_str(&std::fs::read_to_string(args.next().ok_or(usage)?)?)?;

    let mut csv = args.next().map(std::fs::File::create).transpose()?;

    println!("rss before engine: {:.1} MB", rss_mb()?);
    let t = Instant::now();
    let engine = Engine::from_data_dir(data_dir, EngineConfig::default())?;
    println!("engine open: {:.1} ms, rss {:.1} MB", t.elapsed().as_secs_f64() * 1e3, rss_mb()?);

    let mut first_us = Vec::new();
    let mut next_us = Vec::new();
    let mut errors = Vec::new();
    for (mpc, rows) in &reference {
        for (i, [jd, lon, lat, dist]) in rows.iter().enumerate() {
            let t = Instant::now();
            let got = engine.calc(
                BodyId::MinorPlanet(MpcNumber(*mpc)),
                TimeInput::from_tt_jd(*jd),
                CalcOptions::default(),
            )?;
            let us = t.elapsed().as_secs_f64() * 1e6;
            if i == 0 { &mut first_us } else { &mut next_us }.push(us);
            let dlon = ((got.lon_deg - lon + 540.0).rem_euclid(360.0) - 180.0) * lat.to_radians().cos();
            let arcsec = dlon.hypot(got.lat_deg - lat) * 3600.0;
            errors.push((arcsec, *mpc, *jd, *dist));
            if let Some(csv) = csv.as_mut() {
                writeln!(csv, "{mpc},{jd},{},{},{dist}", dlon * 3600.0, (got.lat_deg - lat) * 3600.0)?;
            }
        }
    }
    println!("rss after {} bodies: {:.1} MB", reference.len(), rss_mb()?);
    for (label, samples) in [("first call per body", &mut first_us), ("later calls", &mut next_us)] {
        samples.sort_by(f64::total_cmp);
        let at = |q: f64| samples.get((q * (samples.len() - 1) as f64) as usize).copied().unwrap_or(0.0);
        println!("{label}: median {:.0} us, p95 {:.0} us, max {:.0} us", at(0.5), at(0.95), at(1.0));
    }
    errors.sort_by(|a, b| b.0.total_cmp(&a.0));
    let median = errors.get(errors.len() / 2).map_or(0.0, |e| e.0);
    println!("vs Horizons: {} positions, median {median:.4} arcsec, worst:", errors.len());
    for (arcsec, mpc, jd, dist) in errors.iter().take(8) {
        println!("  {arcsec:.4} arcsec  MPC {mpc}  JD {jd}  {dist:.4} AU");
    }
    Ok(())
}
