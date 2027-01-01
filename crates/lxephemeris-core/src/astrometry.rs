//! Planetary astrometry (`DE440s` + minor bodies), light-time iteration (`MAX_LT_ITER = 10`),
//! multi-body relativistic gravitational light deflection (`sofars::astro::ld` for Sun, Jupiter,
//! Saturn, and Earth), stellar/diurnal aberration (`sofars::astro::ab`), 4-point 4th-order
//! Cartesian stencil velocities, horizontal coordinates (`azalt` with `sofars::astro::refco`),
//! and rise/set/meridian transit root-finding (`rise_trans` via the Illinois method).

use crate::error::EphemerisError;
use crate::frame::{
    cart_state_to_spherical, cart_to_spherical, mat_transpose, mat_vec, stencil_4pt_derivative,
    vec_add, vec_dot, vec_norm, vec_scale, vec_sub, vec_unit, Vec3,
};
use crate::hypothetical::calc_hypothetical_in_moment;
use crate::lunar::calc_lunar_point_in_moment;
use crate::moment::{EpochContext, Moment, H_MOON_DAYS, H_PLANET_DAYS};
use crate::spk::{spk_chain_covers, SpkSource};
use crate::stars::calc_star_in_moment;
use crate::time::{TimeInput, TimeTable};
use crate::types::{
    AbMode, BodyId, CalcOptions, Equinox, NutationMode, Observer, Origin, Plane, PlanetId,
    TargetKind, Zodiac, AU_KM, MINOR_BODIES_68, SECONDS_PER_DAY,
};
use serde::{Deserialize, Serialize};
use sofars::astro::{ab, ld, pvtob, refco};

/// Speed of light in vacuum in km/s (IAU 2009 / CODATA).
pub const C_KM_S: f64 = 299_792.458;

/// Speed of light in vacuum in AU/day (`~173.14463267424034 AU/day`).
pub const C_AU_DAY: f64 = (C_KM_S * SECONDS_PER_DAY) / AU_KM;

/// Hard iteration limit for light-time fixed-point iteration (`ARCHITECTURE.md` §2.2.1).
pub const MAX_LT_ITER: u32 = 10;

/// Light-time convergence tolerance in days ($10^{-12}\text{ d} \approx 86.4\text{ ns}$).
pub const LT_CONVERGENCE_DAYS: f64 = 1.0e-12;

/// Solar mass in solar mass units.
pub const BM_SUN: f64 = 1.0;

/// Jupiter system mass in solar mass units (IAU / DE440).
pub const BM_JUPITER: f64 = 1.0 / 1_047.348_644;

/// Saturn system mass in solar mass units (IAU / DE440).
pub const BM_SATURN: f64 = 1.0 / 3_497.898;

/// Earth mass in solar mass units (IAU / DE440).
pub const BM_EARTH: f64 = 1.0 / 332_946.048_7;

/// Complete astrometric calculation result with provenance metadata (`ARCHITECTURE.md` §2.2.3).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalcResult {
    /// Requested body identifier.
    pub body: BodyId,
    /// NAIF SPK target ID (`10`, `301`, `199`, `299`, `399`, `4..9`, `2000000 + mpc`, etc.).
    pub target_id: i32,
    /// NAIF SPK origin/center ID (`399` for Geocentric/Topocentric, `10` for Heliocentric, `0` for Barycentric).
    pub center_id: i32,
    /// Physical target kind (`BodyCenter`, `SystemBarycenter`, `AnalyticPoint`, `CatalogStar`).
    pub target_kind: TargetKind,
    /// Terrestrial Time (`TT`) Julian Date.
    pub jd_tt: f64,
    /// Universal Time (`UT1`) Julian Date.
    pub jd_ut1: f64,
    /// Barycentric Dynamical Time (`TDB`) Julian Date.
    pub jd_tdb: f64,
    /// $\Delta T = \text{TT} - \text{UT1}$ in seconds.
    pub delta_t_sec: f64,
    /// `true` if $\Delta T$ was evaluated outside empirical IERS/spline coverage.
    pub time_extrapolated: bool,
    /// Active time table version identifier.
    pub time_table_version: String,
    /// Ecliptic longitude, Right Ascension, or Azimuth in degrees `[0, 360)`.
    pub lon_deg: f64,
    /// Ecliptic latitude, Declination, or Altitude in degrees `[-90, +90]`.
    pub lat_deg: f64,
    /// Radial distance in AU.
    pub dist_au: f64,
    /// Radial distance in kilometers (`dist_au * AU_KM`, `R2.2`).
    pub dist_km: f64,
    /// Longitudinal angular velocity in degrees/day (`0.0` if `include_speed == false`).
    pub lon_speed_deg_day: f64,
    /// Latitudinal angular velocity in degrees/day (`0.0` if `include_speed == false`).
    pub lat_speed_deg_day: f64,
    /// Radial velocity in AU/day (`0.0` if `include_speed == false`).
    pub dist_speed_au_day: f64,
    /// Radial velocity in kilometers/day (`dist_speed_au_day * AU_KM`, `R2.2`).
    pub dist_speed_km_day: f64,
    /// Visual magnitude $V$ (populated for fixed stars `R6.1`, `None` for non-stellar points).
    pub magnitude_v: Option<f64>,
    /// Output frame 3D Cartesian position vector `[x, y, z]` in AU.
    pub cartesian_au: Vec3,
    /// Output frame 3D Cartesian velocity vector `[vx, vy, vz]` in AU/day.
    pub cartesian_vel_au_day: Vec3,
    /// Quality warning codes (e.g., `"NonPositiveParallax"` or `"MissingRadialVelocity"` for catalog stars).
    pub warnings: Vec<String>,
}

/// Resolves `(target_id, target_kind, default_stencil_h_days)` for an SPK-backed [`BodyId`].
pub fn resolve_spk_target(body: BodyId) -> Result<(i32, TargetKind, f64), EphemerisError> {
    match body {
        BodyId::Planet(p) => {
            let h = if p == PlanetId::Moon {
                H_MOON_DAYS
            } else {
                H_PLANET_DAYS
            };
            Ok((p.naif_target_id(), p.target_kind(), h))
        }
        BodyId::MinorPlanet(mpc) => {
            let spec = MINOR_BODIES_68
                .binary_search_by_key(&mpc, |s| s.mpc)
                .map(|idx| MINOR_BODIES_68.get(idx))
                .ok()
                .flatten()
                .ok_or_else(|| EphemerisError::UnsupportedBody {
                    body: format!("{body:?}"),
                })?;
            Ok((spec.mpc.standard_naif_spk_id(), TargetKind::MinorBodyCenter, H_PLANET_DAYS))
        }
        other => Err(EphemerisError::UnsupportedBody {
            body: format!("{other:?}"),
        }),
    }
}

/// Resolves the observer's barycentric ICRF state `(pos_km, vel_km_s)` and `center_id` for `origin`.
fn resolve_origin_bary_state_km(ctx: &EpochContext, origin: Origin) -> (Vec3, Vec3, i32) {
    match origin {
        Origin::Geocentric => (
            ctx.earth_bary_km.pos_km,
            ctx.earth_bary_km.vel_km_s,
            399,
        ),
        Origin::Topocentric(obs) => {
            if ctx.observer == Some(obs) {
                (
                    ctx.observer_bary_km.pos_km,
                    ctx.observer_bary_km.vel_km_s,
                    399,
                )
            } else {
                let lon_rad = obs.longitude_deg.to_radians();
                let lat_rad = obs.latitude_deg.to_radians();
                let mut pv_m = [[0.0_f64; 3]; 2];
                pvtob(
                    lon_rad,
                    lat_rad,
                    obs.altitude_m,
                    0.0,
                    0.0,
                    0.0,
                    ctx.gast_rad,
                    &mut pv_m,
                );
                let pos_true_eq_km = [
                    pv_m[0][0] / 1000.0,
                    pv_m[0][1] / 1000.0,
                    pv_m[0][2] / 1000.0,
                ];
                let vel_true_eq_km_s = [
                    pv_m[1][0] / 1000.0,
                    pv_m[1][1] / 1000.0,
                    pv_m[1][2] / 1000.0,
                ];
                let r_bpn_t = mat_transpose(&ctx.frame.r_bpn);
                let geo_pos_km = mat_vec(&r_bpn_t, &pos_true_eq_km);
                let geo_vel_km_s = mat_vec(&r_bpn_t, &vel_true_eq_km_s);
                (
                    vec_add(&ctx.earth_bary_km.pos_km, &geo_pos_km),
                    vec_add(&ctx.earth_bary_km.vel_km_s, &geo_vel_km_s),
                    399,
                )
            }
        }
        Origin::Heliocentric => (ctx.sun_bary_km.pos_km, ctx.sun_bary_km.vel_km_s, 10),
        Origin::Barycentric => ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0),
    }
}

/// Applies relativistic gravitational light deflection (`sofars::astro::ld`) from a single
/// deflecting body of mass `bm` (in solar units) at position `p_deflector_km`.
fn apply_single_deflector(
    u_unit: Vec3,
    bm: f64,
    p_targ_km: &Vec3,
    p_obs_km: &Vec3,
    p_deflector_km: &Vec3,
) -> Vec3 {
    let q_vec = vec_scale(&vec_sub(p_targ_km, p_deflector_km), 1.0 / AU_KM);
    let e_vec = vec_scale(&vec_sub(p_obs_km, p_deflector_km), 1.0 / AU_KM);
    let em = vec_norm(&e_vec);
    let qm = vec_norm(&q_vec);
    if em <= 1e-12 || qm <= 1e-12 {
        return u_unit;
    }
    let q_unit = vec_scale(&q_vec, 1.0 / qm);
    let e_unit = vec_scale(&e_vec, 1.0 / em);
    let deflected = ld(bm, u_unit, q_unit, e_unit, em, 0.0);
    vec_unit(&deflected)
}

/// Applies relativistic gravitational light deflection and stellar aberration to an ICRF astrometric vector `rho_au`.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn apply_aberration_and_deflection_icrf(
    rho_au: &Vec3,
    p_targ_km: &Vec3,
    p_obs_km: &Vec3,
    v_obs_kms: &Vec3,
    ctx: &EpochContext,
    target_id: i32,
    effective_origin: Origin,
    aberration: AbMode,
    tau_days: f64,
) -> Vec3 {
    let dist_au = vec_norm(rho_au);
    if aberration == AbMode::Astrometric || dist_au <= 1e-15 {
        return *rho_au;
    }
    let mut u_unit = vec_scale(rho_au, 1.0 / dist_au);
    let is_earth_based = matches!(effective_origin, Origin::Geocentric | Origin::Topocentric(_));

    if is_earth_based {
        let apply_deflection = matches!(aberration, AbMode::Apparent | AbMode::NoAberration);
        let apply_aberration = matches!(aberration, AbMode::Apparent | AbMode::NoDeflection);

        // 1. Multi-body relativistic gravitational light deflection (Sun, Jupiter, Saturn, +Earth)
        if apply_deflection && target_id != 10 && target_id != 301 {
            let u_initial = u_unit;
            let closest_approach_tau = |p_def_0_km: &Vec3| -> f64 {
                let d_vec_au = vec_scale(&vec_sub(p_def_0_km, p_obs_km), 1.0 / AU_KM);
                let proj_au = vec_dot(&d_vec_au, &u_initial);
                (proj_au / C_AU_DAY).clamp(0.0, tau_days)
            };

            // Sun (NAIF 10) at closest-approach retarded epoch
            let tau_sun = closest_approach_tau(&ctx.sun_bary_km.pos_km);
            let p_sun_ret = vec_sub(
                &ctx.sun_bary_km.pos_km,
                &vec_scale(&ctx.sun_bary_km.vel_km_s, tau_sun * SECONDS_PER_DAY),
            );
            u_unit = apply_single_deflector(u_unit, BM_SUN, p_targ_km, p_obs_km, &p_sun_ret);

            // Jupiter (NAIF 5) at closest-approach retarded epoch
            if target_id != 5 {
                let tau_jup = closest_approach_tau(&ctx.jup_bary_km.pos_km);
                let p_jup_ret = vec_sub(
                    &ctx.jup_bary_km.pos_km,
                    &vec_scale(&ctx.jup_bary_km.vel_km_s, tau_jup * SECONDS_PER_DAY),
                );
                u_unit = apply_single_deflector(u_unit, BM_JUPITER, p_targ_km, p_obs_km, &p_jup_ret);
            }

            // Saturn (NAIF 6) at closest-approach retarded epoch
            if target_id != 6 {
                let tau_sat = closest_approach_tau(&ctx.sat_bary_km.pos_km);
                let p_sat_ret = vec_sub(
                    &ctx.sat_bary_km.pos_km,
                    &vec_scale(&ctx.sat_bary_km.vel_km_s, tau_sat * SECONDS_PER_DAY),
                );
                u_unit = apply_single_deflector(u_unit, BM_SATURN, p_targ_km, p_obs_km, &p_sat_ret);
            }

            // Earth (NAIF 399) when topocentric
            if matches!(effective_origin, Origin::Topocentric(_)) && target_id != 399 {
                u_unit = apply_single_deflector(
                    u_unit,
                    BM_EARTH,
                    p_targ_km,
                    p_obs_km,
                    &ctx.earth_bary_km.pos_km,
                );
            }
        }

        // 2. Relativistic annual + diurnal aberration via sofars::astro::ab
        if apply_aberration {
            let v2_c2 = (vec_dot(v_obs_kms, v_obs_kms) / (C_KM_S * C_KM_S)).min(0.999_999);
            let bm1 = (1.0 - v2_c2).sqrt();
            let v_ab = vec_scale(v_obs_kms, 1.0 / C_KM_S);
            let s_dist_au = vec_norm(&vec_scale(
                &vec_sub(p_obs_km, &ctx.sun_bary_km.pos_km),
                1.0 / AU_KM,
            ));
            u_unit = ab(&u_unit, &v_ab, s_dist_au, bm1);
        }
    }

    vec_scale(&u_unit, dist_au)
}

/// Evaluates the 3D position vector `[x, y, z]` (in AU) of `target_id` in the output coordinate
/// frame specified by `options` at a single [`EpochContext`].
pub fn eval_spk_target_vector_au(
    spk: &dyn SpkSource,
    ctx: &EpochContext,
    target_id: i32,
    options: &CalcOptions,
) -> Result<Vec3, EphemerisError> {
    eval_spk_target_vector_au_seeded(spk, ctx, target_id, options, None).map(|(v, _)| v)
}

/// Evaluates the 3D position vector `[x, y, z]` (in AU) and converged light-time `tau_days` of
/// `target_id` at a single [`EpochContext`], optionally seeded with `seed_tau_days` from a nearby
/// stencil center to avoid a redundant `tau = 0` SPK lookup.
pub fn eval_spk_target_vector_au_seeded(
    spk: &dyn SpkSource,
    ctx: &EpochContext,
    target_id: i32,
    options: &CalcOptions,
    seed_tau_days: Option<f64>,
) -> Result<(Vec3, f64), EphemerisError> {
    let effective_origin = if options.plane == Plane::Horizontal
        && matches!(options.origin, Origin::Geocentric)
    {
        ctx.observer.map_or(Origin::Geocentric, Origin::Topocentric)
    } else {
        options.origin
    };
    let (p_obs_km, v_obs_kms, center_id) = resolve_origin_bary_state_km(ctx, effective_origin);
    if target_id == center_id && !matches!(effective_origin, Origin::Topocentric(_)) {
        return Ok(([0.0, 0.0, 0.0], 0.0));
    }

    let tdb_0 = ctx.tdb.0;
    let cached_st_0 = match target_id {
        10 => Some(ctx.sun_bary_km),
        5 => Some(ctx.jup_bary_km),
        6 => Some(ctx.sat_bary_km),
        399 => Some(ctx.earth_bary_km),
        _ => None,
    };

    let mut converged_tau_days = 0.0_f64;
    let vec_icrf_au = match options.aberration {
        AbMode::Geometric => {
            let st_targ = match cached_st_0 {
                Some(st) => st,
                None => spk.state_icrf_km_split(target_id, 0, tdb_0.jd1, tdb_0.jd2)?,
            };
            vec_scale(&vec_sub(&st_targ.pos_km, &p_obs_km), 1.0 / AU_KM)
        }
        AbMode::Astrometric | AbMode::NoAberration | AbMode::NoDeflection | AbMode::Apparent => {
            // Seed light-time from seed_tau_days (when available) or from tdb_0 state + velocity predictor
            let mut tau_days = if let Some(seed_tau) = seed_tau_days {
                seed_tau
            } else {
                let st_0 = match cached_st_0 {
                    Some(st) => st,
                    None => spk.state_icrf_km_split(target_id, 0, tdb_0.jd1, tdb_0.jd2)?,
                };
                let rho_0_au = vec_scale(&vec_sub(&st_0.pos_km, &p_obs_km), 1.0 / AU_KM);
                let tau_0_days = vec_norm(&rho_0_au) / C_AU_DAY;
                let p_pred_km = vec_sub(
                    &st_0.pos_km,
                    &vec_scale(&st_0.vel_km_s, tau_0_days * SECONDS_PER_DAY),
                );
                vec_norm(&vec_scale(&vec_sub(&p_pred_km, &p_obs_km), 1.0 / AU_KM)) / C_AU_DAY
            };

            // Fixed-point light-time iteration with hard MAX_LT_ITER = 10 limit
            let mut converged = false;
            let mut p_targ_km = [0.0_f64; 3];
            let mut rho_au = [0.0_f64; 3];

            let mut last_residual = 0.0_f64;
            for _ in 0..MAX_LT_ITER {
                let st_targ =
                    spk.state_icrf_km_split(target_id, 0, tdb_0.jd1, tdb_0.jd2 - tau_days)?;
                p_targ_km = st_targ.pos_km;
                rho_au = vec_scale(&vec_sub(&p_targ_km, &p_obs_km), 1.0 / AU_KM);
                let dist_au = vec_norm(&rho_au);
                let new_tau = dist_au / C_AU_DAY;
                let dtau = new_tau - tau_days;
                last_residual = dtau.abs();
                if last_residual < LT_CONVERGENCE_DAYS {
                    tau_days = new_tau;
                    converged = true;
                    break;
                }
                // Apply first-order velocity correction for remaining sub-millisecond dtau
                let p_corr_km = vec_sub(
                    &st_targ.pos_km,
                    &vec_scale(&st_targ.vel_km_s, dtau * SECONDS_PER_DAY),
                );
                let rho_corr_au = vec_scale(&vec_sub(&p_corr_km, &p_obs_km), 1.0 / AU_KM);
                let dist_corr_au = vec_norm(&rho_corr_au);
                let tau_corr = dist_corr_au / C_AU_DAY;
                if (tau_corr - new_tau).abs() < LT_CONVERGENCE_DAYS {
                    p_targ_km = p_corr_km;
                    rho_au = rho_corr_au;
                    tau_days = tau_corr;
                    converged = true;
                    break;
                }
                tau_days = tau_corr;
            }
            converged_tau_days = tau_days;

            if !converged {
                return Err(EphemerisError::NonConvergence {
                    solver: "light_time_iteration".to_owned(),
                    iterations: MAX_LT_ITER,
                    residual: last_residual,
                });
            }

            apply_aberration_and_deflection_icrf(
                &rho_au,
                &p_targ_km,
                &p_obs_km,
                &v_obs_kms,
                ctx,
                target_id,
                effective_origin,
                options.aberration,
                tau_days,
            )
        }
    };

    let r_mat = ctx
        .frame
        .icrf_to_frame_matrix(options.plane, options.equinox, options.nutation);
    let vec_frame_au = mat_vec(&r_mat, &vec_icrf_au);
    if options.plane == Plane::Horizontal {
        let obs = match options.origin {
            Origin::Topocentric(o) => o,
            _ => ctx.observer.ok_or_else(|| EphemerisError::InvalidInput {
                message: "Plane::Horizontal requires a topocentric Observer".to_owned(),
            })?,
        };
        Ok((
            equatorial_to_horizontal_vector_au(
                obs,
                ctx.gast_rad,
                &vec_frame_au,
                AtmosphereParams::default(),
            ),
            converged_tau_days,
        ))
    } else {
        Ok((vec_frame_au, converged_tau_days))
    }
}

/// Transforms a 3D vector in True Equatorial of Date (`pos_eq_au`) into a 3D Horizontal vector
/// `[x_north, y_east, z_up]` (in AU) whose spherical coordinates are `(azimuth_deg, altitude_apparent_deg, dist_au)`.
#[must_use]
pub fn equatorial_to_horizontal_vector_au(
    observer: Observer,
    gast_rad: f64,
    pos_eq_au: &Vec3,
    atmosphere: AtmosphereParams,
) -> Vec3 {
    let sph = cart_to_spherical(pos_eq_au);
    let hz = azalt(
        observer,
        gast_rad,
        sph.lon_deg,
        sph.lat_deg,
        atmosphere,
    );
    let az_rad = hz.azimuth_deg.to_radians();
    let alt_rad = hz.altitude_apparent_deg.to_radians();
    let (sin_az, cos_az) = az_rad.sin_cos();
    let (sin_alt, cos_alt) = alt_rad.sin_cos();
    [
        sph.dist * cos_alt * cos_az,
        sph.dist * cos_alt * sin_az,
        sph.dist * sin_alt,
    ]
}

/// Evaluates an SPK-backed body (`Planet` or `MinorPlanet`) inside a [`Moment`], using the
/// 4-point 4th-order Cartesian stencil when `options.include_speed` is `true`.
pub fn calc_spk_body_in_moment(
    moment: &Moment<'_>,
    body: BodyId,
    options: &CalcOptions,
) -> Result<CalcResult, EphemerisError> {
    let (target_id, target_kind, h_days) = resolve_spk_target(body)?;
    let center = moment.center();
    let (p_obs_km, _, center_id) = resolve_origin_bary_state_km(center, options.origin);

    let (pos_0, tau_0) =
        eval_spk_target_vector_au_seeded(moment.spk(), center, target_id, options, None)?;

    let (vel_0, mut sph) = if options.include_speed {
        let stencil = if (h_days - H_MOON_DAYS).abs() < 1e-12 {
            moment.moon_stencil_contexts()?
        } else {
            moment.planet_stencil_contexts()?
        };
        let mut stencil_opts = *options;
        if options.plane == Plane::Ecliptic && matches!(options.zodiac, Zodiac::Sidereal(_)) {
            stencil_opts.nutation = NutationMode::Mean;
        }
        let seed = (tau_0 > 0.0).then_some(tau_0);
        let (pos_m2, _) = eval_spk_target_vector_au_seeded(
            moment.spk(),
            &stencil[0],
            target_id,
            &stencil_opts,
            seed,
        )?;
        let (pos_m1, _) = eval_spk_target_vector_au_seeded(
            moment.spk(),
            &stencil[1],
            target_id,
            &stencil_opts,
            seed,
        )?;
        let (pos_p1, _) = eval_spk_target_vector_au_seeded(
            moment.spk(),
            &stencil[2],
            target_id,
            &stencil_opts,
            seed,
        )?;
        let (pos_p2, _) = eval_spk_target_vector_au_seeded(
            moment.spk(),
            &stencil[3],
            target_id,
            &stencil_opts,
            seed,
        )?;
        let v0 = stencil_4pt_derivative(&pos_m2, &pos_m1, &pos_p1, &pos_p2, h_days);
        let pos_for_rate = if stencil_opts.nutation != options.nutation {
            eval_spk_target_vector_au_seeded(moment.spk(), center, target_id, &stencil_opts, seed)?
                .0
        } else {
            pos_0
        };
        let mut s = cart_state_to_spherical(&pos_for_rate, &v0);
        if stencil_opts.nutation != options.nutation {
            let c0 = cart_to_spherical(&pos_0);
            s.lon_deg = c0.lon_deg;
            s.lat_deg = c0.lat_deg;
            s.dist_au = c0.dist;
        }
        (v0, s)
    } else {
        let c = cart_to_spherical(&pos_0);
        (
            [0.0, 0.0, 0.0],
            crate::frame::SphericalState {
                lon_deg: c.lon_deg,
                lat_deg: c.lat_deg,
                dist_au: c.dist,
                lon_speed_deg_day: 0.0,
                lat_speed_deg_day: 0.0,
                dist_speed_au_day: 0.0,
            },
        )
    };

    let mut cart_pos = pos_0;
    let mut cart_vel = vel_0;
    if let Some((aya_deg, aya_rate_deg_day)) = moment.sidereal_offset_and_rate(options)? {
        sph.lon_deg = (sph.lon_deg - aya_deg).rem_euclid(360.0);
        if options.include_speed {
            sph.lon_speed_deg_day -= aya_rate_deg_day;
        }
        let (p_sid, v_sid) = crate::frame::spherical_state_to_cart(&sph, options.include_speed);
        cart_pos = p_sid;
        cart_vel = v_sid;
    }

    let magnitude_v = if let Ok(st_t) = moment.spk().state_icrf_km_split(
        target_id,
        0,
        center.tdb.0.jd1,
        center.tdb.0.jd2 - tau_0,
    ) {
        let r_helio_au = vec_scale(
            &vec_sub(&st_t.pos_km, &center.sun_bary_km.pos_km),
            1.0 / AU_KM,
        );
        let delta_obs_au = vec_scale(&vec_sub(&st_t.pos_km, &p_obs_km), 1.0 / AU_KM);
        let r_obs_sun_au = vec_scale(&vec_sub(&center.sun_bary_km.pos_km, &p_obs_km), 1.0 / AU_KM);
        crate::phenomena::compute_apparent_magnitude_v(
            body,
            &r_helio_au,
            &delta_obs_au,
            &r_obs_sun_au,
        )
    } else {
        None
    };

    Ok(CalcResult {
        body,
        target_id,
        center_id,
        target_kind,
        jd_tt: center.tt.jd_f64(),
        jd_ut1: center.ut1.jd_f64(),
        jd_tdb: center.tdb.jd_f64(),
        delta_t_sec: center.delta_t_info.delta_t_sec,
        time_extrapolated: center.delta_t_info.time_extrapolated,
        time_table_version: center.delta_t_info.time_table_version.clone(),
        lon_deg: sph.lon_deg,
        lat_deg: sph.lat_deg,
        dist_au: sph.dist_au,
        dist_km: sph.dist_au * AU_KM,
        lon_speed_deg_day: sph.lon_speed_deg_day,
        lat_speed_deg_day: sph.lat_speed_deg_day,
        dist_speed_au_day: sph.dist_speed_au_day,
        dist_speed_km_day: sph.dist_speed_au_day * AU_KM,
        magnitude_v,
        cartesian_au: cart_pos,
        cartesian_vel_au_day: cart_vel,
        warnings: Vec::new(),
    })
}

/// Evaluates `(lon_deg, lat_deg, dist_au)` of `body` inside `moment` with bit-for-bit parity to
/// [`calc_body_in_moment`], skipping the unused visual-magnitude SPK lookup and `CalcResult`
/// string allocations when `options.include_speed == false` and `options.zodiac == Zodiac::Tropical`.
pub(crate) fn calc_equatorial_pos_in_moment(
    moment: &Moment<'_>,
    body: BodyId,
    options: &CalcOptions,
) -> Result<(f64, f64, f64), EphemerisError> {
    if !options.include_speed
        && options.zodiac == Zodiac::Tropical
        && matches!(body, BodyId::Planet(_) | BodyId::MinorPlanet(_))
    {
        let (target_id, _, _) = resolve_spk_target(body)?;
        let (pos_0, _) = eval_spk_target_vector_au_seeded(
            moment.spk(),
            moment.center(),
            target_id,
            options,
            None,
        )?;
        let c = cart_to_spherical(&pos_0);
        return Ok((c.lon_deg, c.lat_deg, c.dist));
    }
    let res = calc_body_in_moment(moment, body, options)?;
    Ok((res.lon_deg, res.lat_deg, res.dist_au))
}

/// Evaluates any [`BodyId`] (`Planet`, `MinorPlanet`, `LunarPoint`, `Hypothetical`, `FixedStar`, or `EclNut`)
/// inside a [`Moment`].
pub fn calc_body_in_moment(
    moment: &Moment<'_>,
    body: BodyId,
    options: &CalcOptions,
) -> Result<CalcResult, EphemerisError> {
    match body {
        BodyId::Planet(_) | BodyId::MinorPlanet(_) => calc_spk_body_in_moment(moment, body, options),
        BodyId::LunarPoint(lp) => {
            let sid = moment.sidereal_offset_and_rate(options)?;
            calc_lunar_point_in_moment(moment, lp, options, sid)
        }
        BodyId::Hypothetical(h) => {
            let sid = moment.sidereal_offset_and_rate(options)?;
            calc_hypothetical_in_moment(moment, h, options, sid)
        }
        BodyId::FixedStar(hip) => {
            let sid = moment.sidereal_offset_and_rate(options)?;
            calc_star_in_moment(moment, hip, options, sid)
        }
        BodyId::EclNut => {
            let center = moment.center();
            let info = center.frame.ecl_nut_info();
            Ok(CalcResult {
                body: BodyId::EclNut,
                target_id: -1,
                center_id: 399,
                target_kind: TargetKind::SyntheticPoint,
                jd_tt: center.tt.jd_f64(),
                jd_ut1: center.ut1.jd_f64(),
                jd_tdb: center.tdb.jd_f64(),
                delta_t_sec: center.delta_t_info.delta_t_sec,
                time_extrapolated: center.delta_t_info.time_extrapolated,
                time_table_version: center.delta_t_info.time_table_version.clone(),
                lon_deg: info.true_obliquity_deg,
                lat_deg: info.mean_obliquity_deg,
                dist_au: info.nutation_lon_deg,
                dist_km: 0.0,
                lon_speed_deg_day: info.nutation_obl_deg,
                lat_speed_deg_day: 0.0,
                dist_speed_au_day: 0.0,
                dist_speed_km_day: 0.0,
                magnitude_v: None,
                cartesian_au: [
                    info.true_obliquity_deg,
                    info.mean_obliquity_deg,
                    info.nutation_lon_deg,
                ],
                cartesian_vel_au_day: [info.nutation_obl_deg, 0.0, 0.0],
                warnings: Vec::new(),
            })
        }
    }
}

/// Atmospheric parameters for `sofars::astro::refco` optical refraction.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AtmosphereParams {
    /// Ambient atmospheric pressure at observer in hPa / mbar (`0.0` disables refraction).
    pub pressure_hpa: f64,
    /// Ambient temperature at observer in degrees Celsius.
    pub temperature_c: f64,
    /// Relative humidity in `[0.0, 1.0]`.
    pub relative_humidity: f64,
    /// Effective optical wavelength in micrometers (`0.55` µm standard visual).
    pub wavelength_um: f64,
}

impl Default for AtmosphereParams {
    fn default() -> Self {
        Self {
            pressure_hpa: 1013.25,
            temperature_c: 15.0,
            relative_humidity: 0.5,
            wavelength_um: 0.55,
        }
    }
}

impl AtmosphereParams {
    /// Airless (unrefracted geometric horizon) atmospheric parameters.
    #[must_use]
    pub const fn airless() -> Self {
        Self {
            pressure_hpa: 0.0,
            temperature_c: 15.0,
            relative_humidity: 0.0,
            wavelength_um: 0.55,
        }
    }
}

/// Topocentric horizontal coordinates (Azimuth East of North `[0, 360)`, true and apparent Altitude).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HorizontalCoords {
    /// Azimuth in degrees `[0, 360)` measured East from North (`0° = N, 90° = E, 180° = S, 270° = W`).
    pub azimuth_deg: f64,
    /// Geometric (airless) altitude above the horizon in degrees `[-90, +90]`.
    pub altitude_true_deg: f64,
    /// Apparent (refracted) altitude above the horizon in degrees `[-90, +90]`.
    pub altitude_apparent_deg: f64,
    /// Local Hour Angle $H$ in degrees `[-180, +180)`.
    pub hour_angle_deg: f64,
    /// `true` if `|altitude_true_deg| < 5.0°` (sect boundary proximity flag `R7.3`).
    pub near_horizon: bool,
}

/// Transforms apparent topocentric True Equatorial of Date `(ra_deg, dec_deg)` into
/// [`HorizontalCoords`] at `gast_rad` for `observer`, applying IAU SOFA refraction (`refco`).
#[must_use]
pub fn azalt(
    observer: Observer,
    gast_rad: f64,
    ra_deg: f64,
    dec_deg: f64,
    atmosphere: AtmosphereParams,
) -> HorizontalCoords {
    let lon_rad = observer.longitude_deg.to_radians();
    let phi = observer.latitude_deg.to_radians();
    let ra_rad = ra_deg.to_radians();
    let dec_rad = dec_deg.to_radians();

    let last_rad = gast_rad + lon_rad;
    let h_rad = (last_rad - ra_rad + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
        - std::f64::consts::PI;

    let (sin_phi, cos_phi) = phi.sin_cos();
    let (sin_dec, cos_dec) = dec_rad.sin_cos();
    let (sin_h, cos_h) = h_rad.sin_cos();

    let sin_alt = (sin_phi * sin_dec + cos_phi * cos_dec * cos_h).clamp(-1.0, 1.0);
    let alt_true_rad = sin_alt.asin();

    let y = -cos_dec * sin_h;
    let x = cos_phi * sin_dec - sin_phi * cos_dec * cos_h;
    let az_deg = y.atan2(x).to_degrees().rem_euclid(360.0);

    let altitude_true_deg = alt_true_rad.to_degrees();
    let alt_app_rad = if atmosphere.pressure_hpa > 0.0 && altitude_true_deg > -5.0 {
        let (refa, refb) = refco(
            atmosphere.pressure_hpa,
            atmosphere.temperature_c,
            atmosphere.relative_humidity,
            atmosphere.wavelength_um,
        );
        // For alt >= 15° (z <= 75°), use IAU SOFA refco tan(z) + tan^3(z);
        // for low altitudes (-5° < alt < 15°), blend smoothly with Saemundsson (1986) / Bennett (1982)
        // low-altitude refraction so horizon refraction is ~29'–34' instead of breaking down at tan^3(z).
        let z_clamped = (std::f64::consts::FRAC_PI_2 - alt_true_rad)
            .clamp(0.0, 75.0_f64.to_radians());
        let tz = z_clamped.tan();
        let dz_sofa = refa * tz + refb * tz * tz * tz;

        let dz = if altitude_true_deg >= 15.0 {
            dz_sofa
        } else {
            let h_deg = altitude_true_deg.max(-4.5);
            let arg_rad = (h_deg + 10.3 / (h_deg + 5.11)).to_radians();
            let p_scale = atmosphere.pressure_hpa / 1010.0;
            let t_scale = 283.15 / (273.15 + atmosphere.temperature_c).max(100.0);
            let dz_low = ((1.02 / arg_rad.tan()) * p_scale * t_scale / 60.0).to_radians();
            if altitude_true_deg <= 10.0 {
                dz_low
            } else {
                // Smooth linear blend on [10°, 15°]
                let w = (altitude_true_deg - 10.0) / 5.0;
                (1.0 - w) * dz_low + w * dz_sofa
            }
        };
        (alt_true_rad + dz).min(std::f64::consts::FRAC_PI_2)
    } else {
        alt_true_rad
    };

    HorizontalCoords {
        azimuth_deg: az_deg,
        altitude_true_deg,
        altitude_apparent_deg: alt_app_rad.to_degrees(),
        hour_angle_deg: h_rad.to_degrees(),
        near_horizon: altitude_true_deg.abs() < 5.0,
    }
}

/// Transforms apparent topocentric True Ecliptic of Date `(ecl_lon_deg, ecl_lat_deg)` into
/// [`HorizontalCoords`] at `gast_rad` and `true_obliquity_rad` for `observer` (`R2.6 & R7.3`).
#[must_use]
pub fn azalt_from_ecliptic(
    observer: Observer,
    gast_rad: f64,
    true_obliquity_rad: f64,
    ecl_lon_deg: f64,
    ecl_lat_deg: f64,
    atmosphere: AtmosphereParams,
) -> HorizontalCoords {
    let (sin_l, cos_l) = ecl_lon_deg.to_radians().sin_cos();
    let (sin_b, cos_b) = ecl_lat_deg.to_radians().sin_cos();
    let (sin_e, cos_e) = true_obliquity_rad.sin_cos();
    let u_ecl = [cos_b * cos_l, cos_b * sin_l, sin_b];
    let u_eq = [
        u_ecl[0],
        u_ecl[1] * cos_e - u_ecl[2] * sin_e,
        u_ecl[1] * sin_e + u_ecl[2] * cos_e,
    ];
    let sph_eq = cart_to_spherical(&u_eq);
    azalt(
        observer,
        gast_rad,
        sph_eq.lon_deg,
        sph_eq.lat_deg,
        atmosphere,
    )
}

/// Inverse horizontal coordinate transformation (`swe_azalt_rev`): converts geometric
/// (`airless`) topocentric `(azimuth_north_east_deg, altitude_true_deg)` back into True Equatorial
/// `(ra_deg, dec_deg)` (`target_plane == Plane::Equatorial`) or True Ecliptic `(lon_deg, lat_deg)`
/// (`target_plane == Plane::Ecliptic`) at `gast_rad` and `true_obliquity_rad` for `observer`.
#[must_use]
pub fn azalt_rev(
    observer: Observer,
    gast_rad: f64,
    true_obliquity_rad: f64,
    azimuth_north_east_deg: f64,
    altitude_true_deg: f64,
    target_plane: Plane,
) -> [f64; 2] {
    let phi = observer.latitude_deg.to_radians();
    let lon_rad = observer.longitude_deg.to_radians();
    let az_rad = azimuth_north_east_deg.to_radians();
    let alt_rad = altitude_true_deg.clamp(-90.0, 90.0).to_radians();

    let (sin_phi, cos_phi) = phi.sin_cos();
    let (sin_az, cos_az) = az_rad.sin_cos();
    let (sin_alt, cos_alt) = alt_rad.sin_cos();

    let sin_dec = (sin_phi * sin_alt + cos_phi * cos_alt * cos_az).clamp(-1.0, 1.0);
    let dec_rad = sin_dec.asin();

    let sin_h = -cos_alt * sin_az;
    let cos_h = cos_phi * sin_alt - sin_phi * cos_alt * cos_az;
    let h_rad = sin_h.atan2(cos_h);

    let last_rad = gast_rad + lon_rad;
    let ra_rad = (last_rad - h_rad).rem_euclid(std::f64::consts::TAU);

    if target_plane == Plane::Equatorial {
        return [ra_rad.to_degrees().rem_euclid(360.0), dec_rad.to_degrees()];
    }

    let (sin_ra, cos_ra) = ra_rad.sin_cos();
    let cos_dec = dec_rad.cos();
    let u_eq = [cos_dec * cos_ra, cos_dec * sin_ra, sin_dec];
    let (sin_e, cos_e) = true_obliquity_rad.sin_cos();
    let u_ecl = [
        u_eq[0],
        u_eq[1] * cos_e + u_eq[2] * sin_e,
        -u_eq[1] * sin_e + u_eq[2] * cos_e,
    ];
    let sph_ecl = cart_to_spherical(&u_ecl);
    [sph_ecl.lon_deg, sph_ecl.lat_deg]
}

/// Evaluates the Equation of Time ($E = \text{Apparent Solar Time} - \text{Mean Solar Time}$)
/// in **days** (`[-0.02, +0.02]`), matching `swe_time_equ` (Meeus 1998 Ch. 28).
pub fn time_equation_days(moment: &Moment<'_>) -> Result<f64, EphemerisError> {
    let sun_eq_opts = CalcOptions {
        origin: Origin::Geocentric,
        plane: Plane::Equatorial,
        equinox: Equinox::OfDate,
        nutation: NutationMode::True,
        aberration: AbMode::Apparent,
        zodiac: Zodiac::Tropical,
        include_speed: false,
    };
    let sun_eq = calc_body_in_moment(moment, BodyId::Planet(PlanetId::Sun), &sun_eq_opts)?;
    let alpha_app_deg = sun_eq.lon_deg;

    let center = moment.center();
    let jd_tt = center.tt.jd_f64();
    let tau = (jd_tt - crate::types::JD_J2000) / 365_250.0;
    // Sun's mean longitude L0 (Simon et al. 1994 / Meeus Eq. 28.2, tau in Julian millennia)
    let l0_deg = (280.466_456_7
        + 360_007.698_277_9 * tau
        + 0.030_320_28 * tau * tau
        + (tau * tau * tau) / 49_931.0
        - (tau * tau * tau * tau) / 15_300.0
        - (tau * tau * tau * tau * tau) / 2_000_000.0)
        .rem_euclid(360.0);
    let dpsi_deg = center.frame.dpsi_rad.to_degrees();
    let cos_eps = center.frame.true_eps_rad.cos();
    let alpha_mean_deg = (l0_deg - 0.005_718_3 + dpsi_deg * cos_eps).rem_euclid(360.0);

    let diff_deg = (alpha_mean_deg - alpha_app_deg + 180.0).rem_euclid(360.0) - 180.0;
    Ok(diff_deg / 360.0)
}

/// Solar/Lunar/Planetary disc reference point for horizon crossings (`R6.2 & R7.1`).
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub enum DiscMode {
    /// Upper limb of Sun/Moon (`-16'` semi-diameter offset), geometric center for point sources (default).
    #[default]
    UpperLimb,
    /// Geometric center of the body's disc (`0'` semi-diameter offset; used for astrological parans `R6.2`).
    Center,
    /// Bottom/lower limb of Sun/Moon (`+16'` semi-diameter offset).
    BottomLimb,
}

/// Horizon event type for [`rise_trans`] and [`rise_trans_in_range`].
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum RiseTransEvent {
    /// Upper limb or center rises across the horizon ($\dot{a} > 0$).
    Rise,
    /// Upper limb or center sets across the horizon ($\dot{a} < 0$).
    Set,
    /// Upper meridian culmination ($H = 0$).
    UpperTransit,
    /// Lower meridian culmination ($H = \pm 180^\circ$).
    LowerTransit,
}

impl RiseTransEvent {
    /// Returns the canonical snake_case name of this horizon/meridian event.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Rise => "rise",
            Self::Set => "set",
            Self::UpperTransit => "upper_transit",
            Self::LowerTransit => "lower_transit",
        }
    }
}

impl std::str::FromStr for RiseTransEvent {
    type Err = EphemerisError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "rise" => Ok(Self::Rise),
            "set" => Ok(Self::Set),
            "upper" | "upper_transit" | "culmination" => Ok(Self::UpperTransit),
            "lower" | "lower_transit" | "anti_culmination" => Ok(Self::LowerTransit),
            other => Err(EphemerisError::InvalidInput {
                message: format!("Unknown transit event '{other}'"),
            }),
        }
    }
}

/// A single horizon or meridian crossing returned by [`rise_trans_in_range`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RiseTransOccurrence {
    /// Event kind (`Rise`, `Set`, `UpperTransit`, or `LowerTransit`).
    pub event: RiseTransEvent,
    /// Exact event instant in `JD_UT1`.
    pub jd_ut1: f64,
}

/// Options for [`rise_trans`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RiseTransOptions {
    /// Maximum search window in days (default `2.0` days).
    pub max_search_days: f64,
    /// Target true (airless) horizon altitude in degrees for `Rise`/`Set`
    /// (`None` computes horizon altitude from `disc_mode`, `pressure_hpa`, and `temperature_c`).
    pub custom_horizon_alt_deg: Option<f64>,
    /// Disc reference mode (`UpperLimb` default for Sun/Moon, `Center` for parans `R6.2`).
    pub disc_mode: DiscMode,
    /// Atmospheric pressure at observer in hPa (`1013.25` default for `-34'` refraction, `0.0` disables refraction).
    pub pressure_hpa: f64,
    /// Ambient temperature at observer in degrees Celsius (`15.0` default).
    pub temperature_c: f64,
}

impl Default for RiseTransOptions {
    fn default() -> Self {
        Self::almanac_upper_limb()
    }
}

impl RiseTransOptions {
    /// Standard almanac preset (`R7.1`): `UpperLimb` disc reference (true distance-dependent
    /// apparent semi-diameter for Sun/Moon) with standard atmospheric horizon refraction
    /// (`1013.25 hPa`, `15.0 °C` $\implies -0^\circ 34'$ refraction).
    #[must_use]
    pub const fn almanac_upper_limb() -> Self {
        Self {
            max_search_days: 2.0,
            custom_horizon_alt_deg: None,
            disc_mode: DiscMode::UpperLimb,
            pressure_hpa: 1013.25,
            temperature_c: 15.0,
        }
    }

    /// Geometric center preset (`R6.2` Brady diurnal parans): airless (`0.0 hPa`) geometric
    /// center crossing (`DiscMode::Center`) at $0^\circ$ true altitude.
    #[must_use]
    pub const fn geometric_center() -> Self {
        Self {
            max_search_days: 2.0,
            custom_horizon_alt_deg: None,
            disc_mode: DiscMode::Center,
            pressure_hpa: 0.0,
            temperature_c: 15.0,
        }
    }
}

fn spk_covers_rise_trans_window(
    spk: &dyn SpkSource,
    time_table: &TimeTable,
    body: BodyId,
    jd_ut1_start: f64,
    span_days: f64,
) -> bool {
    if !jd_ut1_start.is_finite() || !span_days.is_finite() || span_days < 0.0 {
        return false;
    }
    let (_, _, tdb_start, _) =
        time_table.resolve_scales(TimeInput::from_ut1_jd(jd_ut1_start), None);
    let (_, _, tdb_end, _) =
        time_table.resolve_scales(TimeInput::from_ut1_jd(jd_ut1_start + span_days), None);
    let pad_days = if matches!(body, BodyId::MinorPlanet(_)) {
        20.0
    } else {
        0.5
    };
    let min_tdb = tdb_start.jd_f64() - pad_days;
    let max_tdb = tdb_end.jd_f64() + pad_days;
    let covers = |naif_id: i32| -> bool { spk_chain_covers(spk, naif_id, min_tdb, max_tdb) };
    if !(covers(399) && covers(10) && covers(5) && covers(6)) {
        return false;
    }
    match body {
        BodyId::Planet(p) => covers(p.naif_target_id()),
        BodyId::MinorPlanet(mpc) => covers(mpc.standard_naif_spk_id()),
        BodyId::FixedStar(_) => true,
        _ => false,
    }
}

/// Finds the next occurrence (`JD_UT1`) of `event` (`Rise`, `Set`, `UpperTransit`, `LowerTransit`)
/// after `jd_ut1_start` for `body` at `observer`, refining the root with the Illinois method to
/// $< 10^{-8}\text{ d}$ ($\approx 0.86\text{ ms}$). Returns `Ok(None)` if the body is circumpolar
/// (does not rise or set within `options.max_search_days`).
pub fn rise_trans(
    spk: &dyn SpkSource,
    time_table: &TimeTable,
    body: BodyId,
    observer: Observer,
    jd_ut1_start: f64,
    event: RiseTransEvent,
    options: RiseTransOptions,
) -> Result<Option<f64>, EphemerisError> {
    rise_trans_inner(
        spk,
        time_table,
        body,
        observer,
        jd_ut1_start,
        event,
        options,
        false,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
fn rise_trans_inner(
    spk: &dyn SpkSource,
    time_table: &TimeTable,
    body: BodyId,
    observer: Observer,
    jd_ut1_start: f64,
    event: RiseTransEvent,
    options: RiseTransOptions,
    allow_short_span: bool,
    include_exact_start: bool,
) -> Result<Option<f64>, EphemerisError> {
    let valid_span = if allow_short_span {
        options.max_search_days > 0.0 && options.max_search_days <= 36_525.0
    } else {
        (0.01..=36_525.0).contains(&options.max_search_days)
    };
    if !jd_ut1_start.is_finite()
        || !options.max_search_days.is_finite()
        || !valid_span
        || !options.pressure_hpa.is_finite()
        || !options.temperature_c.is_finite()
        || options
            .custom_horizon_alt_deg
            .is_some_and(|a| !a.is_finite() || !(-90.0..=90.0).contains(&a))
    {
        return Err(EphemerisError::InvalidInput {
            message: format!(
                "Invalid rise_trans options: jd_ut1_start={jd_ut1_start}, max_search_days={}",
                options.max_search_days
            ),
        });
    }
    let ref_deg = if options.pressure_hpa <= 0.0 {
        0.0
    } else {
        let p_factor = options.pressure_hpa / 1013.25;
        let t_factor = 288.15 / (273.15 + options.temperature_c).max(100.0);
        (34.0 / 60.0) * p_factor * t_factor
    };

    let calc_opts = CalcOptions {
        origin: Origin::Topocentric(observer),
        plane: Plane::Equatorial,
        equinox: Equinox::OfDate,
        nutation: NutationMode::True,
        aberration: AbMode::Apparent,
        zodiac: crate::types::Zodiac::Tropical,
        include_speed: false,
    };

    let in_full_cov =
        spk_covers_rise_trans_window(spk, time_table, body, jd_ut1_start, options.max_search_days);
    let skip_giants = in_full_cov
        && matches!(
            body,
            BodyId::Planet(PlanetId::Sun | PlanetId::Moon) | BodyId::FixedStar(_)
        );

    let eval_detailed_at_ut1 = |jd_ut1: f64| -> Result<(f64, f64, f64, f64), EphemerisError> {
        let m = Moment::new_for_horizon(
            spk,
            time_table,
            TimeInput::from_ut1_jd(jd_ut1),
            Some(observer),
            skip_giants,
        )?;
        let (lon_deg, lat_deg, dist_au) = calc_equatorial_pos_in_moment(&m, body, &calc_opts)?;
        let target_alt_deg = options.custom_horizon_alt_deg.unwrap_or_else(|| {
            // Compute true distance-dependent apparent semi-diameter from topocentric distance dist_au
            let dist_km = (dist_au * AU_KM).max(1_000.0);
            let sd_deg = match body {
                BodyId::Planet(PlanetId::Sun) => {
                    let s_deg = (695_700.0_f64 / dist_km).clamp(0.0, 1.0).asin().to_degrees();
                    match options.disc_mode {
                        DiscMode::UpperLimb => s_deg,
                        DiscMode::Center => 0.0,
                        DiscMode::BottomLimb => -s_deg,
                    }
                }
                BodyId::Planet(PlanetId::Moon) => {
                    let s_deg = (1_737.4_f64 / dist_km).clamp(0.0, 1.0).asin().to_degrees();
                    match options.disc_mode {
                        DiscMode::UpperLimb => s_deg,
                        DiscMode::Center => 0.0,
                        DiscMode::BottomLimb => -s_deg,
                    }
                }
                _ => 0.0,
            };
            -(ref_deg + sd_deg)
        });
        let hz = azalt(
            observer,
            m.center().gast_rad,
            lon_deg,
            lat_deg,
            AtmosphereParams::airless(),
        );
        Ok((
            hz.altitude_true_deg - target_alt_deg,
            hz.hour_angle_deg,
            lat_deg,
            target_alt_deg,
        ))
    };

    let eval_at_ut1 = |jd_ut1: f64| -> Result<(f64, f64), EphemerisError> {
        let (alt_diff, ha, _, _) = eval_detailed_at_ut1(jd_ut1)?;
        Ok((alt_diff, ha))
    };

    let is_bracket = |alt_prev: f64, ha_prev: f64, alt_curr: f64, ha_curr: f64| -> bool {
        match event {
            RiseTransEvent::Rise => alt_prev < 0.0 && alt_curr >= 0.0,
            RiseTransEvent::Set => alt_prev > 0.0 && alt_curr <= 0.0,
            RiseTransEvent::UpperTransit => {
                ha_prev < 0.0 && ha_curr >= 0.0 && (ha_curr - ha_prev).abs() < 90.0
            }
            RiseTransEvent::LowerTransit => {
                let l_prev = (ha_prev + 360.0).rem_euclid(360.0) - 180.0;
                let l_curr = (ha_curr + 360.0).rem_euclid(360.0) - 180.0;
                l_prev < 0.0 && l_curr >= 0.0 && (l_curr - l_prev).abs() < 90.0
            }
        }
    };

    let scalar_of = |alt_diff: f64, ha: f64| -> f64 {
        match event {
            RiseTransEvent::Rise | RiseTransEvent::Set => alt_diff,
            RiseTransEvent::UpperTransit => ha,
            RiseTransEvent::LowerTransit => (ha + 360.0).rem_euclid(360.0) - 180.0,
        }
    };

    let refine_bracket = |t_prev: f64,
                          alt_prev: f64,
                          ha_prev: f64,
                          t_curr: f64,
                          alt_curr: f64,
                          ha_curr: f64|
     -> Result<f64, EphemerisError> {
        let mut a = t_prev;
        let mut b = t_curr;
        let mut fa = scalar_of(alt_prev, ha_prev);
        let mut fb = scalar_of(alt_curr, ha_curr);
        let mut side = 0i8;

        for _ in 0..50 {
            if (b - a).abs() < 1e-8 || fb.abs() < 1e-9 {
                return Ok(b);
            }
            let denom = fb - fa;
            let mut c = if denom.abs() > 1e-15 {
                (a * fb - b * fa) / denom
            } else {
                0.5 * (a + b)
            };
            if allow_short_span {
                let range_end = jd_ut1_start + options.max_search_days;
                c = c.clamp(jd_ut1_start, range_end);
            }
            let (alt_c, ha_c) = eval_at_ut1(c)?;
            let fc = scalar_of(alt_c, ha_c);
            if fc.abs() < 1e-9 {
                return Ok(c);
            }
            if (fc > 0.0) == (fb > 0.0) {
                b = c;
                fb = fc;
                if side == -1 {
                    fa *= 0.5;
                }
                side = -1;
            } else {
                a = c;
                fa = fc;
                if side == 1 {
                    fb *= 0.5;
                }
                side = 1;
            }
        }

        Err(EphemerisError::NonConvergence {
            solver: "rise_trans_illinois".to_owned(),
            iterations: 50,
            residual: (b - a).abs(),
        })
    };

    // Time-precision bracket refiner for shallow grazing flanks (where the entire visibility
    // peak may be `< 1e-9°` tall, e.g. polar solstice, so an angular `|f| < 1e-9` cutoff would
    // stop at the peak instead of resolving the actual crossing). Never called for ordinary
    // non-grazing crossings, keeping those 0-ULP bit-identical to single `rise_trans`.
    let refine_bracket_by_time = |t_prev: f64,
                                  alt_prev: f64,
                                  ha_prev: f64,
                                  t_curr: f64,
                                  alt_curr: f64,
                                  ha_curr: f64|
     -> Result<f64, EphemerisError> {
        let mut a = t_prev;
        let mut b = t_curr;
        let mut fa = scalar_of(alt_prev, ha_prev);
        let mut fb = scalar_of(alt_curr, ha_curr);
        let mut side = 0i8;
        let range_end = jd_ut1_start + options.max_search_days;

        for iter in 0..96 {
            if (b - a).abs() < 1e-8 || fb == 0.0 {
                return Ok(b);
            }
            let denom = fb - fa;
            let mut c = if iter % 4 != 3 && denom.abs() > 1e-30 {
                (a * fb - b * fa) / denom
            } else {
                0.5 * (a + b)
            };
            let lo = a.min(b);
            let hi = a.max(b);
            if !(c > lo && c < hi) {
                c = 0.5 * (a + b);
            }
            c = c.clamp(jd_ut1_start, range_end);
            let (alt_c, ha_c) = eval_at_ut1(c)?;
            let fc = scalar_of(alt_c, ha_c);
            if fc == 0.0 {
                return Ok(c);
            }
            if (fc > 0.0) == (fb > 0.0) {
                b = c;
                fb = fc;
                if side == -1 {
                    fa *= 0.5;
                }
                side = -1;
            } else {
                a = c;
                fa = fc;
                if side == 1 {
                    fb *= 0.5;
                }
                side = 1;
            }
        }
        Ok(0.5 * (a + b))
    };

    // Coarse step of 0.5 hours (1/48 day) across max_search_days.
    // For sub-0.01d tail ranges in `rise_trans_in_range`, subdivide into 8 interior substeps
    // so grazing rise+set peaks inside a short window are never missed and no sample exceeds
    // `jd_ut1_start + options.max_search_days`.
    let (step_days, total_steps) = if allow_short_span && options.max_search_days < 0.01 {
        (options.max_search_days / 8.0, 8_usize)
    } else {
        let s = 1.0 / 48.0;
        (s, ((options.max_search_days / s).ceil() as usize).max(2))
    };
    let grid_t = |step: usize| -> f64 {
        if step == 0 {
            jd_ut1_start
        } else {
            (jd_ut1_start + (step as f64) * step_days).min(jd_ut1_start + options.max_search_days)
        }
    };

    let t0 = jd_ut1_start;
    let (alt0, ha0, dec0_deg, target_alt0_deg) = eval_detailed_at_ut1(t0)?;

    // For inclusive lower-bound range searches (`rise_trans_in_range`), detect a crossing that
    // lies at `jd_ut1_start` within the Illinois solver's time tolerance (`<= 2e-8` days) or
    // angular tolerance (`< 1e-9` deg) in the requested crossing direction, so timestamps
    // returned by `rise_trans` can be reused directly as inclusive range bounds.
    let is_earth_interior = matches!(
        body,
        BodyId::Planet(PlanetId::Earth | PlanetId::EarthMoonBarycenter)
    );
    let boundary_angular_gate = if is_earth_interior { 85.0 } else { 1.0e-3 };

    // Adaptive local derivative check at an inclusive range boundary: starts at `5e-8` days
    // (`4.3 ms`, or `5e-9` days for Earth-interior singularities) so even sub-second grazing
    // peaks are never stepped over, and widens only if the local residual change is below
    // `1e-12°` (e.g. a polar star changing solely by nutation/precession). Uses `tan(HA)` for
    // meridian transits so linear time-domain extrapolation stays exact even right through
    // near-singular Earth-interior passes where `HA` is tens of degrees within `1e-8` days.
    let boundary_matches_time_tol =
        |t_edge: f64, f_edge: f64, forward: bool, is_expected_side: bool| -> Result<bool, EphemerisError> {
            if !is_expected_side || f_edge.abs() >= boundary_angular_gate {
                return Ok(false);
            }
            let max_span = if forward {
                options.max_search_days
            } else {
                t_edge - t0
            };
            if max_span <= 0.0 {
                return Ok(false);
            }
            let is_transit = matches!(
                event,
                RiseTransEvent::UpperTransit | RiseTransEvent::LowerTransit
            );
            let mut dt_try = if is_earth_interior { 5.0e-9_f64 } else { 5.0e-8_f64 };
            for _ in 0..6 {
                let dt = dt_try.min(max_span);
                let t_probe = if forward {
                    (t_edge + dt).min(t0 + options.max_search_days)
                } else {
                    (t_edge - dt).max(t0)
                };
                let dt_actual = if forward {
                    t_probe - t_edge
                } else {
                    t_edge - t_probe
                };
                if dt_actual <= 0.0 {
                    return Ok(false);
                }
                let (alt_p, ha_p) = eval_at_ut1(t_probe)?;
                let fp = scalar_of(alt_p, ha_p);
                let raw_df = if forward { fp - f_edge } else { f_edge - fp };
                let df = if is_transit {
                    (raw_df + 540.0).rem_euclid(360.0) - 180.0
                } else {
                    raw_df
                };
                if df.abs() < 1.0e-12 && dt < max_span {
                    dt_try *= 10.0;
                    continue;
                }
                let right_dir = match event {
                    RiseTransEvent::Rise => df > 0.0,
                    RiseTransEvent::Set => df < 0.0,
                    RiseTransEvent::UpperTransit | RiseTransEvent::LowerTransit => {
                        df > 0.0 && df.abs() < 90.0
                    }
                };
                if !right_dir {
                    return Ok(false);
                }
                if f_edge == 0.0 {
                    return Ok(true);
                }
                if is_transit && fp.abs() < 89.0 {
                    let u_edge = f_edge.to_radians().tan();
                    let u_p = fp.to_radians().tan();
                    let du = if forward { u_p - u_edge } else { u_edge - u_p };
                    if du > 0.0 {
                        let slope_u = du / dt_actual;
                        return Ok((-u_edge / slope_u).abs() <= 2.0e-8);
                    }
                }
                let slope = df / dt_actual;
                return Ok((-f_edge / slope).abs() <= 2.0e-8);
            }
            Ok(false)
        };

    if include_exact_start {
        let f0 = scalar_of(alt0, ha0);
        let is_post_or_zero = match event {
            RiseTransEvent::Rise
            | RiseTransEvent::UpperTransit
            | RiseTransEvent::LowerTransit => f0 >= 0.0,
            RiseTransEvent::Set => f0 <= 0.0,
        };
        if boundary_matches_time_tol(t0, f0, true, is_post_or_zero)? {
            return Ok(Some(t0));
        }
    }

    // Track where the fallback linear scan should resume if the fast path already checked prefix steps.
    let mut resume_step = 1_usize;
    let mut resume_state = (t0, alt0, ha0, target_alt0_deg);

    // Analytical grid-jump fast path: predicts the exact 30-minute bracket `[k, k+1]` on the
    // `jd_ut1_start + step / 48` grid and verifies sign change directly, preserving bit-for-bit
    // identical Illinois brackets while avoiding ~24 coarse evaluations per call.
    // Explicitly limited to Sun, major planets (Mercury..Pluto), and FixedStars; excludes Moon,
    // Earth, EarthMoonBarycenter (large topocentric parallax), MinorPlanets (fast NEAs), etc.
    let body_fast_eligible = matches!(
        body,
        BodyId::Planet(
            PlanetId::Sun
                | PlanetId::Mercury
                | PlanetId::Venus
                | PlanetId::Mars
                | PlanetId::Jupiter
                | PlanetId::Saturn
                | PlanetId::Uranus
                | PlanetId::Neptune
                | PlanetId::Pluto
        ) | BodyId::FixedStar(_)
    );

    if body_fast_eligible && !(allow_short_span && options.max_search_days < 0.01) && total_steps > 4 {
        let target_ha_opt: Option<f64> = match event {
            RiseTransEvent::UpperTransit => Some(0.0),
            RiseTransEvent::LowerTransit => Some(180.0),
            RiseTransEvent::Rise | RiseTransEvent::Set => {
                if options.custom_horizon_alt_deg.is_none() && observer.latitude_deg.abs() <= 62.0 {
                    let phi_rad = observer.latitude_deg.to_radians();
                    let dec_rad = dec0_deg.to_radians();
                    let denom = phi_rad.cos() * dec_rad.cos();
                    if denom >= 1.0e-6 {
                        let cos_h = (target_alt0_deg.to_radians().sin()
                            - phi_rad.sin() * dec_rad.sin())
                            / denom;
                        if cos_h.abs() <= 0.96 {
                            let h_deg = cos_h.acos().to_degrees();
                            Some(if event == RiseTransEvent::Rise {
                                -h_deg
                            } else {
                                h_deg
                            })
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            }
        };

        if let Some(target_ha_deg) = target_ha_opt {
            let dha_deg = (target_ha_deg - ha0).rem_euclid(360.0);
            let rate_deg_day = if body == BodyId::Planet(PlanetId::Sun) {
                360.0
            } else {
                360.985_647_366_29
            };
            let dt_est_days = dha_deg / rate_deg_day;

            let probe_around = |dt_days: f64,
                                min_left_step: usize|
             -> Result<Option<f64>, EphemerisError> {
                if dt_days > options.max_search_days + 2.0 * step_days {
                    return Ok(None);
                }
                let k_raw = (dt_days / step_days).floor();
                if !(k_raw >= 1.0 && k_raw.is_finite()) {
                    return Ok(None);
                }
                let k0 = (k_raw as usize).min(total_steps - 1);
                if k0 < min_left_step {
                    return Ok(None);
                }

                let t_a = grid_t(k0);
                let (alt_a, ha_a) = eval_at_ut1(t_a)?;
                let t_b = grid_t(k0 + 1);
                let (alt_b, ha_b) = eval_at_ut1(t_b)?;
                if is_bracket(alt_a, ha_a, alt_b, ha_b) {
                    return refine_bracket(t_a, alt_a, ha_a, t_b, alt_b, ha_b).map(Some);
                }

                let overshot = match event {
                    RiseTransEvent::Rise => alt_a >= 0.0,
                    RiseTransEvent::Set => alt_a <= 0.0,
                    RiseTransEvent::UpperTransit => (0.0..90.0).contains(&ha_a),
                    RiseTransEvent::LowerTransit => {
                        let la = (ha_a + 360.0).rem_euclid(360.0) - 180.0;
                        (0.0..90.0).contains(&la)
                    }
                };

                if overshot {
                    let mut right = (t_a, alt_a, ha_a);
                    for shift in 1..=3_usize {
                        if k0 < shift {
                            break;
                        }
                        let kl = k0 - shift;
                        if kl < min_left_step {
                            break;
                        }
                        let left = if kl == 0 {
                            (t0, alt0, ha0)
                        } else {
                            let tl = grid_t(kl);
                            let (al, hl) = eval_at_ut1(tl)?;
                            (tl, al, hl)
                        };
                        if is_bracket(left.1, left.2, right.1, right.2) {
                            return refine_bracket(
                                left.0, left.1, left.2, right.0, right.1, right.2,
                            )
                            .map(Some);
                        }
                        right = left;
                    }
                } else {
                    let mut left = (t_b, alt_b, ha_b);
                    for shift in 2..=4_usize {
                        let kr = k0 + shift;
                        if kr > total_steps {
                            break;
                        }
                        let tr = grid_t(kr);
                        let (ar, hr) = eval_at_ut1(tr)?;
                        if is_bracket(left.1, left.2, ar, hr) {
                            return refine_bracket(left.0, left.1, left.2, tr, ar, hr).map(Some);
                        }
                        left = (tr, ar, hr);
                    }
                }
                Ok(None)
            };

            let near_start_or_wrap =
                dt_est_days < 2.0 * step_days || dt_est_days > 44.0 * step_days;
            if near_start_or_wrap {
                // Check prefix steps sequentially first:
                // - When `dt_est_days < 2/48` (0..1h), scan steps 1..=4 (0..2h) so an event
                //   estimated just under 1h but actually just over 1h (e.g., bracket `[2, 3]`)
                //   is found before jumping to the next rotation (~24h).
                // - When `dt_est_days > 44/48` (22..24h), scan steps 1..=3 (0..1.5h) so a
                //   wrapped estimate cannot skip an event right after `jd_ut1_start`.
                let prefix_steps = if dt_est_days < 2.0 * step_days {
                    4_usize.min(total_steps)
                } else {
                    3_usize.min(total_steps)
                };
                let (mut tp, mut ap, mut hp, mut targ_p) = (t0, alt0, ha0, target_alt0_deg);
                for step in 1..=prefix_steps {
                    let tc = grid_t(step);
                    let (ac, hc, _, targ_c) = eval_detailed_at_ut1(tc)?;
                    if is_bracket(ap, hp, ac, hc) {
                        return refine_bracket(tp, ap, hp, tc, ac, hc).map(Some);
                    }
                    tp = tc;
                    ap = ac;
                    hp = hc;
                    targ_p = targ_c;
                }
                resume_step = prefix_steps + 1;
                resume_state = (tp, ap, hp, targ_p);

                let dt_next = if dt_est_days < 2.0 * step_days {
                    (dha_deg + 360.0) / rate_deg_day
                } else {
                    dt_est_days
                };
                let probe_span = (dt_next + 4.0 * step_days).min(options.max_search_days);
                if spk_covers_rise_trans_window(spk, time_table, body, jd_ut1_start, probe_span) {
                    if let Some(t_found) = probe_around(dt_next, prefix_steps)? {
                        return Ok(Some(t_found));
                    }
                }
            } else if dt_est_days > options.max_search_days + 3.0 * step_days {
                if in_full_cov {
                    return Ok(None);
                }
            } else {
                let probe_span = (dt_est_days + 4.0 * step_days).min(options.max_search_days);
                if spk_covers_rise_trans_window(spk, time_table, body, jd_ut1_start, probe_span) {
                    if let Some(t_found) = probe_around(dt_est_days, 0)? {
                        return Ok(Some(t_found));
                    }
                }
            }
        }
    }

    // Interior altitude-extremum detector for range searches (`allow_short_span == true`):
    // catches grazing Rise+Set pairs (brief visibility peaks, midnight-sun dips, or near-zenith
    // custom-horizon passes) whose turning point falls strictly between two same-sign samples.
    // Bounds `sin(alt_true) - sin(target_alt)` rather than raw `alt_diff`, because `|(sin h)''|`
    // is uniformly bounded by `ω² ≈ 39.48 / day²` everywhere on the sphere (including ±90°),
    // and disables curvature pruning for Earth-interior targets (`Earth`, `EarthMoonBarycenter`)
    // where topocentric parallax curvature can exceed diurnal bounds.
    let max_sin_curv_opt: Option<f64> = match body {
        BodyId::Planet(PlanetId::Earth | PlanetId::EarthMoonBarycenter) => None,
        BodyId::MinorPlanet(_) => Some(1_000.0),
        _ => Some(200.0),
    };

    let sin_diff_of = |alt_diff_deg: f64, target_alt_deg: f64| -> f64 {
        let half_diff_rad = 0.5 * alt_diff_deg.to_radians();
        let half_sum_rad = (target_alt_deg + 0.5 * alt_diff_deg).to_radians();
        2.0 * half_diff_rad.sin() * half_sum_rad.cos()
    };

    let find_grazing_crossing = |t_a: f64,
                                 alt_a: f64,
                                 ha_a: f64,
                                 target_a: f64,
                                 t_b: f64,
                                 alt_b: f64,
                                 ha_b: f64,
                                 target_b: f64|
     -> Result<Option<f64>, EphemerisError> {
        let same_neg = alt_a <= 0.0 && alt_b <= 0.0 && (alt_a < 0.0 || alt_b < 0.0);
        let same_pos = alt_a >= 0.0 && alt_b >= 0.0 && (alt_a > 0.0 || alt_b > 0.0);
        if !(same_neg || same_pos) {
            return Ok(None);
        }
        let dt = t_b - t_a;
        if dt <= 1.0e-9 {
            return Ok(None);
        }
        let sa = sin_diff_of(alt_a, target_a);
        let sb = sin_diff_of(alt_b, target_b);
        if let Some(max_curv) = max_sin_curv_opt {
            let max_sin_delta = 0.5 * max_curv * dt * dt;
            // Necessary condition by Rolle/Taylor's theorem for an interior extremum to reach 0;
            // valid uniformly up to ±90° zenith/nadir while rejecting normal steep crossings in 0 evals.
            if sa.abs().min(sb.abs()) > max_sin_delta || (sb - sa).abs() > max_sin_delta {
                return Ok(None);
            }
        }

        let seek_max = same_neg;
        let phi_inv = 0.5 * (5.0_f64.sqrt() - 1.0);
        let mut lo = t_a;
        let mut hi = t_b;
        let mut s_lo = sa;
        let mut s_hi = sb;
        let mut c = hi - phi_inv * (hi - lo);
        let mut d = lo + phi_inv * (hi - lo);
        let (mut yc, mut hac, _, mut tc_alt) = eval_detailed_at_ut1(c)?;
        let (mut yd, mut had, _, mut td_alt) = eval_detailed_at_ut1(d)?;
        let mut sc = sin_diff_of(yc, tc_alt);
        let mut sd = sin_diff_of(yd, td_alt);

        // Localize the true interior extremum (highest peak or deepest trough) rather than
        // stopping on the first barely-positive sample, so Rise and Set refinements always
        // stay cleanly separated on opposite flanks of the extremum.
        let mut best: (f64, f64, f64) = if (seek_max && yc >= yd) || (!seek_max && yc <= yd) {
            (c, yc, hac)
        } else {
            (d, yd, had)
        };

        for _ in 0..48 {
            if (seek_max && yc > best.1) || (!seek_max && yc < best.1) {
                best = (c, yc, hac);
            }
            if (seek_max && yd > best.1) || (!seek_max && yd < best.1) {
                best = (d, yd, had);
            }

            let w = hi - lo;
            if w < 1.0e-7 {
                break;
            }
            let has_crossed = (seek_max && best.1 > 0.0) || (!seek_max && best.1 < 0.0);
            if !has_crossed {
                if let Some(max_curv) = max_sin_curv_opt {
                    let margin_sin = 0.25 * max_curv * w * w;
                    if seek_max {
                        let best_s = s_lo.max(s_hi).max(sc).max(sd);
                        if best_s + margin_sin < 0.0 {
                            return Ok(None);
                        }
                    } else {
                        let best_s = s_lo.min(s_hi).min(sc).min(sd);
                        if best_s - margin_sin > 0.0 {
                            return Ok(None);
                        }
                    }
                }
            }

            let keep_left = if seek_max { yc > yd } else { yc < yd };
            if keep_left {
                hi = d;
                s_hi = sd;
                d = c;
                yd = yc;
                had = hac;
                td_alt = tc_alt;
                sd = sc;
                c = hi - phi_inv * (hi - lo);
                let (ac, hc, _, ta) = eval_detailed_at_ut1(c)?;
                yc = ac;
                hac = hc;
                tc_alt = ta;
                sc = sin_diff_of(yc, tc_alt);
            } else {
                lo = c;
                s_lo = sc;
                c = d;
                yc = yd;
                hac = had;
                tc_alt = td_alt;
                sc = sd;
                d = lo + phi_inv * (hi - lo);
                let (ad, hd, _, ta) = eval_detailed_at_ut1(d)?;
                yd = ad;
                had = hd;
                td_alt = ta;
                sd = sin_diff_of(yd, td_alt);
            }
        }

        let (t_ext, alt_ext, ha_ext) = best;
        if (seek_max && alt_ext <= 0.0) || (!seek_max && alt_ext >= 0.0) {
            return Ok(None);
        }

        match (seek_max, event) {
            (true, RiseTransEvent::Rise) if alt_a < 0.0 => {
                refine_bracket_by_time(t_a, alt_a, ha_a, t_ext, alt_ext, ha_ext).map(Some)
            }
            (true, RiseTransEvent::Set) if alt_b <= 0.0 => {
                refine_bracket_by_time(t_ext, alt_ext, ha_ext, t_b, alt_b, ha_b).map(Some)
            }
            (false, RiseTransEvent::Set) if alt_a > 0.0 => {
                refine_bracket_by_time(t_a, alt_a, ha_a, t_ext, alt_ext, ha_ext).map(Some)
            }
            (false, RiseTransEvent::Rise) if alt_b >= 0.0 => {
                refine_bracket_by_time(t_ext, alt_ext, ha_ext, t_b, alt_b, ha_b).map(Some)
            }
            _ => Ok(None),
        }
    };

    let (mut t_prev, mut alt_prev, mut ha_prev, mut target_prev) = resume_state;

    for step in resume_step..=total_steps {
        let t_curr = grid_t(step);
        let (alt_curr, ha_curr, _, target_curr) = eval_detailed_at_ut1(t_curr)?;

        if is_bracket(alt_prev, ha_prev, alt_curr, ha_curr) {
            if allow_short_span && matches!(event, RiseTransEvent::Rise | RiseTransEvent::Set) {
                let mut a_t = t_prev;
                let mut a_alt = alt_prev;
                let mut a_ha = ha_prev;
                let mut a_target = target_prev;
                let mut b_t = t_curr;
                let mut b_alt = alt_curr;
                let mut b_ha = ha_curr;
                let mut grazing_adjusted = false;

                // Guard 1 (lower endpoint): if `a_alt` is near zero and moving AWAY from zero
                // (e.g., grazing Sunrise with `a_alt = +1e-10` reused as `jd_ut1_start` while
                // searching for Sunset), advance `a` into the interior peak/trough so Illinois
                // cannot collapse Sunset onto Sunrise.
                if a_alt.abs() < 1.0e-4 && (b_t - a_t) > 1.0e-9 {
                    let dt_init = (5.0e-8_f64).min(0.25 * (b_t - a_t));
                    let t_fwd = a_t + dt_init;
                    let (alt_f, ha_f, _, target_f) = eval_detailed_at_ut1(t_fwd)?;
                    let moving_away = match event {
                        RiseTransEvent::Set => alt_f > a_alt,
                        RiseTransEvent::Rise => alt_f < a_alt,
                        _ => false,
                    };
                    if moving_away {
                        grazing_adjusted = true;
                        let base_t = a_t;
                        a_t = t_fwd;
                        a_alt = alt_f;
                        a_ha = ha_f;
                        a_target = target_f;
                        let mut dt_step = dt_init * 4.0;
                        for _ in 0..10 {
                            if a_alt.abs() >= 1.0e-5 {
                                break;
                            }
                            let t_next = base_t + dt_step;
                            if t_next >= b_t {
                                break;
                            }
                            let (alt_n, ha_n, _, target_n) = eval_detailed_at_ut1(t_next)?;
                            let crossed = match event {
                                RiseTransEvent::Set => alt_n <= 0.0,
                                RiseTransEvent::Rise => alt_n >= 0.0,
                                _ => false,
                            };
                            if crossed {
                                b_t = t_next;
                                b_alt = alt_n;
                                b_ha = ha_n;
                                break;
                            }
                            let deeper = match event {
                                RiseTransEvent::Set => alt_n > a_alt,
                                RiseTransEvent::Rise => alt_n < a_alt,
                                _ => false,
                            };
                            if deeper {
                                a_t = t_next;
                                a_alt = alt_n;
                                a_ha = ha_n;
                                a_target = target_n;
                                dt_step *= 4.0;
                            } else {
                                break;
                            }
                        }
                    }
                }

                // Guard 2 (upper endpoint): guard against a grazing opposite-direction crossing
                // landing right on `b_t` with near-zero `b_alt` (e.g., Sunset with `b_alt = +1e-10`
                // reused as `jd_ut1_end` while searching for Rise). Only replace `b_t` when the
                // probe confirms an opposite-direction crossing (`alt_b > b_alt` for Rise or
                // `alt_b < b_alt` for Set), preserving exact single-call brackets for ordinary crossings.
                if b_alt.abs() < 1.0e-4 && (b_t - a_t) > 1.0e-9 {
                    let t_back = b_t - (5.0e-8_f64).min(0.25 * (b_t - a_t));
                    let (alt_b, ha_b, _, target_b) = eval_detailed_at_ut1(t_back)?;
                    match event {
                        RiseTransEvent::Rise => {
                            if alt_b > b_alt {
                                return refine_bracket_by_time(
                                    a_t, a_alt, a_ha, t_back, alt_b, ha_b,
                                )
                                .map(Some);
                            }
                            if alt_b < 0.0 {
                                if let Some(t_g) = find_grazing_crossing(
                                    a_t, a_alt, a_ha, a_target, t_back, alt_b, ha_b, target_b,
                                )? {
                                    return Ok(Some(t_g));
                                }
                            }
                        }
                        RiseTransEvent::Set => {
                            if alt_b < b_alt {
                                return refine_bracket_by_time(
                                    a_t, a_alt, a_ha, t_back, alt_b, ha_b,
                                )
                                .map(Some);
                            }
                            if alt_b > 0.0 {
                                if let Some(t_g) = find_grazing_crossing(
                                    a_t, a_alt, a_ha, a_target, t_back, alt_b, ha_b, target_b,
                                )? {
                                    return Ok(Some(t_g));
                                }
                            }
                        }
                        _ => {}
                    }
                }

                let shallow_slope = b_t > a_t && ((b_alt - a_alt) / (b_t - a_t)).abs() < 1.0;
                if grazing_adjusted || shallow_slope {
                    return refine_bracket_by_time(a_t, a_alt, a_ha, b_t, b_alt, b_ha).map(Some);
                }
                return refine_bracket(a_t, a_alt, a_ha, b_t, b_alt, b_ha).map(Some);
            }
            return refine_bracket(t_prev, alt_prev, ha_prev, t_curr, alt_curr, ha_curr).map(Some);
        }

        if allow_short_span && matches!(event, RiseTransEvent::Rise | RiseTransEvent::Set) {
            if let Some(t_grazing) = find_grazing_crossing(
                t_prev,
                alt_prev,
                ha_prev,
                target_prev,
                t_curr,
                alt_curr,
                ha_curr,
                target_curr,
            )? {
                return Ok(Some(t_grazing));
            }
        } else if allow_short_span
            && matches!(
                event,
                RiseTransEvent::UpperTransit | RiseTransEvent::LowerTransit
            )
        {
            // Subdivide ambiguous meridian-crossing intervals where topocentric HA sweeps rapidly
            // (e.g., EarthMoonBarycenter passing inside Earth's radius with |ΔHA| > 90° in 30 min).
            let fa = scalar_of(alt_prev, ha_prev);
            let fb = scalar_of(alt_curr, ha_curr);
            let d_ang = (fb - fa + 540.0).rem_euclid(360.0) - 180.0;
            if d_ang.abs() > 45.0 {
                // LIFO stack pushing right then left guarantees chronological left-to-right DFS.
                let mut stack = vec![(t_prev, alt_prev, ha_prev, t_curr, alt_curr, ha_curr, 0_u8)];
                while let Some((ta, aa, haa, tb, ab, hab, depth)) = stack.pop() {
                    if is_bracket(aa, haa, ab, hab) {
                        return refine_bracket(ta, aa, haa, tb, ab, hab).map(Some);
                    }
                    let s_a = scalar_of(aa, haa);
                    let s_b = scalar_of(ab, hab);
                    let step_ang = (s_b - s_a + 540.0).rem_euclid(360.0) - 180.0;
                    if (tb - ta) <= 1.0e-8 {
                        if s_a < 0.0 && s_b >= 0.0 && step_ang > 0.0 {
                            return Ok(Some(0.5 * (ta + tb)));
                        }
                        continue;
                    }
                    if depth < 24 && (depth == 0 || step_ang.abs() > 45.0) {
                        let tm = 0.5 * (ta + tb);
                        let (am, ham) = eval_at_ut1(tm)?;
                        stack.push((tm, am, ham, tb, ab, hab, depth + 1));
                        stack.push((ta, aa, haa, tm, am, ham, depth + 1));
                    }
                }
            }
        }

        t_prev = t_curr;
        alt_prev = alt_curr;
        ha_prev = ha_curr;
        target_prev = target_curr;
    }

    // Symmetric inclusive upper-bound check for `rise_trans_in_range`: if a returned event
    // timestamp lies slightly before true zero within the solver's time precision and is passed
    // as `jd_ut1_end`, include it at `t_prev == jd_ut1_end`.
    if allow_short_span {
        let f_end = scalar_of(alt_prev, ha_prev);
        let is_pre_or_zero = match event {
            RiseTransEvent::Rise
            | RiseTransEvent::UpperTransit
            | RiseTransEvent::LowerTransit => f_end <= 0.0,
            RiseTransEvent::Set => f_end >= 0.0,
        };
        if boundary_matches_time_tol(t_prev, f_end, false, is_pre_or_zero)? {
            return Ok(Some(t_prev));
        }
    }

    Ok(None)
}

/// Step advance (2 hours = `1/12` day) used between consecutive occurrences of the same event
/// type in [`rise_trans_in_range`].
pub const RISE_TRANS_RANGE_ADVANCE_DAYS: f64 = 1.0 / 12.0;

/// Finds all occurrences (`JD_UT1`) of `events` for `body` at `observer` inside
/// `[jd_ut1_start, jd_ut1_end]`, sorted chronologically.
///
/// Each returned occurrence for a given `event` matches calling [`rise_trans`] with `options`
/// (with `max_search_days = jd_ut1_end - search_start` whenever `remaining >= 0.01`, or a
/// bounded `[search_start, jd_ut1_end]` tail scan when `remaining < 0.01` so no sample exceeds
/// `jd_ut1_end`), plus two range-specific safeguards:
/// - inclusive range endpoints (detecting crossings at `jd_ut1_start` / `jd_ut1_end` within the
///   solver's precision so returned timestamps can be reused directly as bounds), and
/// - interior altitude-extremum refinement for grazing `Rise`/`Set` pairs falling between grid
///   samples.
///
/// Consecutive occurrences of the same `event` advance `search_start` by
/// `RISE_TRANS_RANGE_ADVANCE_DAYS` (`prev_jd_ut1 + 1.0 / 12.0`).
#[allow(clippy::too_many_arguments)]
pub fn rise_trans_in_range(
    spk: &dyn SpkSource,
    time_table: &TimeTable,
    body: BodyId,
    observer: Observer,
    jd_ut1_start: f64,
    jd_ut1_end: f64,
    events: &[RiseTransEvent],
    options: RiseTransOptions,
) -> Result<Vec<RiseTransOccurrence>, EphemerisError> {
    if !jd_ut1_start.is_finite()
        || !jd_ut1_end.is_finite()
        || jd_ut1_end < jd_ut1_start
        || (jd_ut1_end - jd_ut1_start) > 36_525.0
        || !options.pressure_hpa.is_finite()
        || !options.temperature_c.is_finite()
        || options
            .custom_horizon_alt_deg
            .is_some_and(|a| !a.is_finite() || !(-90.0..=90.0).contains(&a))
    {
        return Err(EphemerisError::InvalidInput {
            message: format!(
                "Invalid rise_trans_in_range bounds or options: start={jd_ut1_start}, end={jd_ut1_end}"
            ),
        });
    }
    if events.is_empty() || jd_ut1_end == jd_ut1_start {
        return Ok(Vec::new());
    }

    let mut unique_events: Vec<RiseTransEvent> = Vec::with_capacity(events.len().min(4));
    for &ev in events {
        if !unique_events.contains(&ev) {
            unique_events.push(ev);
        }
    }

    let mut out: Vec<RiseTransOccurrence> = Vec::new();
    for ev in unique_events {
        let mut cursor = jd_ut1_start;
        let mut is_first = true;
        while cursor < jd_ut1_end {
            let remaining = jd_ut1_end - cursor;
            let step_opts = RiseTransOptions {
                max_search_days: remaining,
                ..options
            };
            match rise_trans_inner(
                spk,
                time_table,
                body,
                observer,
                cursor,
                ev,
                step_opts,
                true,
                is_first,
            )? {
                Some(t_ev) if t_ev <= jd_ut1_end + 2.0e-8 => {
                    let t_clamped = t_ev.clamp(jd_ut1_start, jd_ut1_end);
                    out.push(RiseTransOccurrence {
                        event: ev,
                        jd_ut1: t_clamped,
                    });
                    is_first = false;
                    let next_cursor = t_clamped + RISE_TRANS_RANGE_ADVANCE_DAYS;
                    if next_cursor <= cursor {
                        break;
                    }
                    cursor = next_cursor;
                }
                _ => break,
            }
        }
    }

    let event_rank = |e: RiseTransEvent| -> u8 {
        match e {
            RiseTransEvent::Rise => 0,
            RiseTransEvent::UpperTransit => 1,
            RiseTransEvent::Set => 2,
            RiseTransEvent::LowerTransit => 3,
        }
    };
    out.sort_by(|a, b| {
        a.jd_ut1
            .total_cmp(&b.jd_ut1)
            .then_with(|| event_rank(a.event).cmp(&event_rank(b.event)))
    });
    Ok(out)
}
