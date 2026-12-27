//! Integration tests for all 27 house systems, focusing on the 4 additions:
//! - `'J'` Savard-A (verified against Swiss Ephemeris 2.10.03 reference vectors)
//! - `'f'` Whole Sign (from the Lot of Fortune)
//! - `'s'` Whole Sign (from the Sun)
//! - `'m'` Whole Sign (from the Moon)
//!
//! Also covers `HouseContext`, Savard-A 3D `house_pos` and polar inversion, exact topocentric
//! chart sect consistency near sunrise/sunset, batch Moshier fallback, `SweAdapter` ephemeris and
//! aberration flag preservation, exact poles, and zero-width house immunity in `house_of_lon`.

use lxephemeris_core::{
    house_of_lon, house_pos, houses_armc, houses_armc_with_context, is_cusp_ring_monotonic,
    is_ecliptic_lon_above_horizon, julday, lot_of_fortune_lon, whole_signs_from, AbMode,
    AspectPreset, AyanamsaModel, BodyId, CalcOptions, CalendarKind, Engine, EngineConfig,
    EphemerisError, Equinox, HouseContext, HouseOptions, HouseSystem, HouseWarning, NutationMode,
    Observer, Origin, Plane, PlanetId, PolarCategory, PolarPolicy, TimeInput, Zodiac,
};
#[cfg(feature = "swe-compat")]
use lxephemeris_core::{
    SweAdapter, SEFLG_MOSEPH, SEFLG_NOABERR, SEFLG_SIDEREAL, SEFLG_SPEED, SEFLG_SWIEPH,
    SEFLG_TOPOCTR, SE_MOON, SE_SUN,
};
use std::path::Path;
use std::sync::Arc;

fn make_engine() -> Arc<Engine> {
    let data_dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(Path::parent)
        .map(|p| p.join("data"));
    if let Some(dir) = data_dir {
        if dir.join("de440s.bsp").exists() {
            if let Ok(eng) = Engine::from_data_dir_or_moshier(&dir, EngineConfig::default()) {
                return Arc::new(eng);
            }
        }
    }
    Arc::new(Engine::new_moshier(EngineConfig::default()))
}

fn ang_diff_deg(a: f64, b: f64) -> f64 {
    ((a - b + 180.0).rem_euclid(360.0) - 180.0).abs()
}

fn at(slice: &[f64], idx: usize) -> f64 {
    slice.get(idx).copied().expect("valid slice index")
}

#[test]
fn test_house_system_registry_27_case_sensitive() {
    assert_eq!(HouseSystem::ALL.len(), 27);
    for sys in HouseSystem::ALL {
        let parsed = HouseSystem::from_code(sys.code()).expect("round-trip code");
        assert_eq!(parsed, sys);
        assert!(!sys.astra_name().is_empty());
    }
    assert_eq!(
        HouseSystem::from_code('J').expect("J"),
        HouseSystem::SavardA
    );
    assert_eq!(
        HouseSystem::from_code('f').expect("f"),
        HouseSystem::WholeSignFromFortune
    );
    assert_eq!(
        HouseSystem::from_code('s').expect("s"),
        HouseSystem::WholeSignFromSun
    );
    assert_eq!(
        HouseSystem::from_code('m').expect("m"),
        HouseSystem::WholeSignFromMoon
    );
    // Uppercase vs lowercase must remain distinct
    assert_eq!(
        HouseSystem::from_code('F').expect("F"),
        HouseSystem::CarterPoliEquatorial
    );
    assert_eq!(
        HouseSystem::from_code('S').expect("S"),
        HouseSystem::Sripati
    );
    assert_eq!(
        HouseSystem::from_code('M').expect("M"),
        HouseSystem::Morinus
    );
    // Lowercase 'j' is not a valid code
    assert!(matches!(
        HouseSystem::from_code('j'),
        Err(EphemerisError::UnsupportedModel { .. })
    ));

    assert_eq!(HouseSystem::SavardA.polar_category(), PolarCategory::SoftFail);
    assert_eq!(
        HouseSystem::WholeSignFromFortune.polar_category(),
        PolarCategory::PolarSafe
    );
    assert_eq!(
        HouseSystem::WholeSignFromSun.polar_category(),
        PolarCategory::PolarSafe
    );
    assert_eq!(
        HouseSystem::WholeSignFromMoon.polar_category(),
        PolarCategory::PolarSafe
    );
}

#[test]
fn test_savard_a_matches_swiss_ephemeris_reference_vectors() {
    // Reference cusps [2, 3, 11, 12] from Swiss Ephemeris 2.10.03:
    // swe.houses_armc(armc, latitude, 23.44, b"J")
    let vectors: [(f64, f64, [f64; 4]); 5] = [
        (10.0, 50.0, [143.9000999, 161.2401223, 57.2023776, 93.4441762]),
        (123.4, -33.9, [253.7577651, 273.0332092, 159.3586742, 193.3900222]),
        (200.0, 5.0, [305.5824394, 329.0445870, 248.3096576, 268.5223940]),
        (300.0, 64.0, [109.4077801, 113.8271296, 303.7277414, 319.7406517]),
        (45.0, 0.0, [152.5007920, 176.5240918, 92.9269414, 113.6620700]),
    ];

    let opts = HouseOptions {
        system: HouseSystem::SavardA,
        polar_policy: PolarPolicy::Strict,
        zodiac: Zodiac::Tropical,
        nutation: NutationMode::True,
        include_speed: true,
    };

    for (armc, lat, expected_2_3_11_12) in vectors {
        let res = houses_armc(armc, lat, 23.44, 0.0, opts).expect("Savard-A houses_armc");
        assert_eq!(res.requested_house_system, HouseSystem::SavardA);
        assert_eq!(res.effective_house_system, HouseSystem::SavardA);
        assert!(!res.polar_house_fallback);
        assert!(is_cusp_ring_monotonic(&res.cusps_deg));

        // Check cusps 2, 3, 11, 12 against Swiss Ephemeris 2.10.03 to < 1e-6 deg
        let actual = [
            at(&res.cusps_deg, 1),
            at(&res.cusps_deg, 2),
            at(&res.cusps_deg, 10),
            at(&res.cusps_deg, 11),
        ];
        for (a, e) in actual.iter().zip(expected_2_3_11_12.iter()) {
            let diff = ang_diff_deg(*a, *e);
            assert!(
                diff < 1e-6,
                "Savard-A mismatch at armc={armc}, lat={lat}: actual={a}, expected={e}, diff={diff}"
            );
        }

        // ASC opens House 1, MC opens House 10, opposite cusps are 180 deg apart
        assert!(ang_diff_deg(at(&res.cusps_deg, 0), res.angles.asc_deg) < 1e-12);
        assert!(ang_diff_deg(at(&res.cusps_deg, 9), res.angles.mc_deg) < 1e-12);
        for i in 0..6 {
            let opp = (at(&res.cusps_deg, i) + 180.0).rem_euclid(360.0);
            assert!(ang_diff_deg(at(&res.cusps_deg, i + 6), opp) < 1e-12);
        }

        // Speeds must be finite and non-zero
        assert!(res.cusp_speeds_deg_day.iter().all(|v| v.is_finite()));
        assert!(at(&res.cusp_speeds_deg_day, 0).abs() > 1.0);
    }
}

#[test]
fn test_savard_a_3d_house_pos_matches_swiss_ephemeris() {
    // Reference values from Swiss Ephemeris 2.10.03 swe_house_pos(10.0, 50.0, 23.44, 'J', [lon, beta])
    let refs: [(f64, f64, f64); 6] = [
        (142.0, 0.0, 1.895_999_160_067_103_3),
        (142.0, 5.0, 1.733_730_336_762_053),
        (142.0, -5.0, 2.034_133_867_450_838_5),
        (143.9, 0.0, 1.999_994_449_994_315_6),
        (143.9, 5.0, 1.842_827_530_932_364_5),
        (143.9, -5.0, 2.125_084_356_990_740_3),
    ];

    for (lon, beta, expected) in refs {
        let got = house_pos(10.0, 50.0, 23.44, HouseSystem::SavardA, lon, beta)
            .expect("Savard-A 3D house_pos");
        assert!(
            (got - expected).abs() < 1e-12,
            "Savard-A house_pos mismatch at lon={lon}, beta={beta}: got={got}, expected={expected}"
        );
    }

    // Also verify equator and Southern Hemisphere stay strictly finite in [1, 13)
    for lat in [0.0, -33.9, 64.0] {
        let hp = house_pos(123.4, lat, 23.44, HouseSystem::SavardA, 250.0, -4.5)
            .expect("Savard-A house_pos equator/south");
        assert!((1.0..13.0).contains(&hp));
    }

    // Exact cusp 1 boundary snap: passing returned Cusp 1 back into house_pos must yield 1.0 (not 12.999999999999998)
    let j_res = houses_armc(
        104.0,
        50.0,
        23.44,
        0.0,
        HouseOptions {
            system: HouseSystem::SavardA,
            include_speed: false,
            ..HouseOptions::default()
        },
    )
    .expect("Savard-A armc 104");
    let hp_c1 = house_pos(
        104.0,
        50.0,
        23.44,
        HouseSystem::SavardA,
        at(&j_res.cusps_deg, 0),
        0.0,
    )
    .expect("Savard-A cusp 1 house_pos");
    assert_eq!(hp_c1, 1.0);
}

#[test]
fn test_savard_a_polar_soft_fail_and_fallback() {
    // Inside polar circle (Svalbard 78.22°N) at an ARMC where Savard-A cusps invert
    let strict = houses_armc(
        270.0,
        78.22,
        23.44,
        0.0,
        HouseOptions {
            system: HouseSystem::SavardA,
            polar_policy: PolarPolicy::Strict,
            ..HouseOptions::default()
        },
    )
    .expect("SoftFail should succeed in strict mode");
    assert!(strict.warnings.contains(&HouseWarning::PolarUnreliable));

    let fb = houses_armc(
        270.0,
        78.22,
        23.44,
        0.0,
        HouseOptions {
            system: HouseSystem::SavardA,
            polar_policy: PolarPolicy::FallbackToWholeSign,
            ..HouseOptions::default()
        },
    )
    .expect("FallbackToWholeSign");
    assert!(is_cusp_ring_monotonic(&fb.cusps_deg));
    if !is_cusp_ring_monotonic(&strict.cusps_deg) {
        assert_eq!(fb.effective_house_system, HouseSystem::WholeSign);
        assert!(fb.polar_house_fallback);
        assert!(fb.warnings.contains(&HouseWarning::PolarFallbackToWholeSign));
    }
}

#[test]
fn test_whole_sign_anchor_systems_day_night_polar_and_sidereal() {
    let engine = make_engine();

    // Prague day: 1990-06-15 12:30 UTC (14:30 CEST)
    let jd_day = julday(1990, 6, 15, 12.5, CalendarKind::Gregorian).expect("jd_day");
    // Prague night: 1990-06-15 21:00 UTC (23:00 CEST)
    let jd_night = julday(1990, 6, 15, 21.0, CalendarKind::Gregorian).expect("jd_night");
    // Tromso polar: 1979-12-20 08:15 UTC (09:15 CET)
    let jd_polar = julday(1979, 12, 20, 8.25, CalendarKind::Gregorian).expect("jd_polar");

    let prague = Observer::new(50.0755, 14.4378, 0.0).expect("prague");
    let tromso = Observer::new(69.65, 18.96, 0.0).expect("tromso");

    let cases = [
        ("day", TimeInput::from_ut1_jd(jd_day), prague, true),
        ("night", TimeInput::from_ut1_jd(jd_night), prague, false),
        ("polar", TimeInput::from_ut1_jd(jd_polar), tromso, false),
    ];

    let zodiacs = [
        Zodiac::Tropical,
        Zodiac::Sidereal(AyanamsaModel::Lahiri),
        Zodiac::Sidereal(AyanamsaModel::TrueCitra),
    ];

    for (label, t_in, obs, expected_day) in cases {
        for zodiac in zodiacs {
            let body_opts = CalcOptions {
                origin: Origin::Geocentric,
                plane: Plane::Ecliptic,
                equinox: Equinox::OfDate,
                nutation: NutationMode::True,
                aberration: AbMode::Apparent,
                zodiac,
                include_speed: false,
            };
            let sun = engine
                .calc(BodyId::Planet(PlanetId::Sun), t_in, body_opts)
                .expect("sun");
            let moon = engine
                .calc(BodyId::Planet(PlanetId::Moon), t_in, body_opts)
                .expect("moon");

            // 1. Whole Sign from Sun ('s')
            let hs = engine
                .houses(
                    t_in,
                    obs,
                    HouseOptions {
                        system: HouseSystem::WholeSignFromSun,
                        zodiac,
                        ..HouseOptions::default()
                    },
                )
                .expect("houses 's'");
            assert_eq!(hs.cusps_deg, whole_signs_from(sun.lon_deg), "{label}/{zodiac:?}");
            assert_eq!(house_of_lon(sun.lon_deg, &hs.cusps_deg, 1e-9), 1);
            assert_eq!(hs.cusp_speeds_deg_day, [0.0; 12]);
            assert!(hs.angle_speeds.asc_deg.abs() > 1.0);

            // 2. Whole Sign from Moon ('m')
            let hm = engine
                .houses(
                    t_in,
                    obs,
                    HouseOptions {
                        system: HouseSystem::WholeSignFromMoon,
                        zodiac,
                        ..HouseOptions::default()
                    },
                )
                .expect("houses 'm'");
            assert_eq!(hm.cusps_deg, whole_signs_from(moon.lon_deg), "{label}/{zodiac:?}");
            assert_eq!(house_of_lon(moon.lon_deg, &hm.cusps_deg, 1e-9), 1);
            assert_eq!(hm.cusp_speeds_deg_day, [0.0; 12]);

            // 3. Whole Sign from Lot of Fortune ('f')
            let hf = engine
                .houses(
                    t_in,
                    obs,
                    HouseOptions {
                        system: HouseSystem::WholeSignFromFortune,
                        zodiac,
                        ..HouseOptions::default()
                    },
                )
                .expect("houses 'f'");
            let expected_fortune =
                lot_of_fortune_lon(hf.angles.asc_deg, sun.lon_deg, moon.lon_deg, expected_day);
            assert_eq!(
                hf.cusps_deg,
                whole_signs_from(expected_fortune),
                "{label}/{zodiac:?}"
            );
            assert_eq!(house_of_lon(expected_fortune, &hf.cusps_deg, 1e-9), 1);
            assert_eq!(hf.cusp_speeds_deg_day, [0.0; 12]);

            // Verify Ascendant stays true rising degree across all systems
            assert!(ang_diff_deg(hs.angles.asc_deg, hf.angles.asc_deg) < 1e-12);
            assert!(ang_diff_deg(hm.angles.mc_deg, hf.angles.mc_deg) < 1e-12);

            // Verify Hermetic Lots places Fortune in House 1 under 'f'
            let lots = engine
                .calc_lots(
                    t_in,
                    obs,
                    HouseOptions {
                        system: HouseSystem::WholeSignFromFortune,
                        zodiac,
                        ..HouseOptions::default()
                    },
                )
                .expect("calc_lots");
            let fortune_lot = lots.first().expect("fortune lot");
            assert_eq!(fortune_lot.name, "Fortune");
            assert_eq!(fortune_lot.house_number, 1);
        }
    }
}

#[test]
fn test_fortune_house_matches_topocentric_chart_sect_at_horizon() {
    // Near sunrise/sunset in Prague where geocentric beta=0 and topocentric solar altitude differ
    let engine = make_engine();
    let prague = Observer::new(50.0755, 14.4378, 0.0).expect("prague");
    let t_horizon = TimeInput::from_ut1_jd(2_448_057.624_094_115_6);
    let opts = HouseOptions {
        system: HouseSystem::WholeSignFromFortune,
        ..HouseOptions::default()
    };
    let snap = engine
        .chart_snapshot(
            t_horizon,
            prague,
            &[BodyId::Planet(PlanetId::Sun), BodyId::Planet(PlanetId::Moon)],
            opts,
            CalcOptions::default(),
            AspectPreset::Major,
            1.0,
        )
        .expect("horizon snapshot");
    let fortune_lot = snap.lots.first().expect("fortune lot");
    assert_eq!(fortune_lot.name, "Fortune");
    assert_eq!(
        fortune_lot.house_number, 1,
        "Fortune lot must stand in House 1 even within arcseconds of the geometric horizon"
    );
    assert_eq!(snap.houses.cusps_deg, whole_signs_from(fortune_lot.lon_deg));
}

#[test]
fn test_exact_poles_behavior_for_new_systems() {
    let engine = make_engine();
    let t_in = TimeInput::from_ut1_jd(2_451_545.0);
    for lat in [90.0, -90.0] {
        let pole = Observer::new(lat, 0.0, 0.0).expect("pole");
        // 's', 'm', 'N' are horizon-independent and succeed at exact poles
        for sys in [
            HouseSystem::WholeSignAries,
            HouseSystem::WholeSignFromSun,
            HouseSystem::WholeSignFromMoon,
        ] {
            let res = engine
                .houses(
                    t_in,
                    pole,
                    HouseOptions {
                        system: sys,
                        ..HouseOptions::default()
                    },
                )
                .expect("pole-defined system must succeed");
            assert!(res.warnings.contains(&HouseWarning::NearPoleBoundary));
            assert!(is_cusp_ring_monotonic(&res.cusps_deg));
        }
        // 'f' and 'J' depend on the horizon and must return UndefinedHouseSystem at exact poles
        for sys in [HouseSystem::WholeSignFromFortune, HouseSystem::SavardA] {
            let res = engine.houses(
                t_in,
                pole,
                HouseOptions {
                    system: sys,
                    ..HouseOptions::default()
                },
            );
            assert!(
                matches!(res, Err(EphemerisError::UndefinedHouseSystem { .. })),
                "Expected UndefinedHouseSystem for {sys:?} at lat={lat}, got {res:?}"
            );
        }
    }
}

#[test]
fn test_houses_armc_with_context_and_exact_horizon_sect_invariance() {
    // Calling plain houses_armc without anchor context for 'f'/'s'/'m' fails clearly
    for sys in [
        HouseSystem::WholeSignFromFortune,
        HouseSystem::WholeSignFromSun,
        HouseSystem::WholeSignFromMoon,
    ] {
        let res = houses_armc(
            10.0,
            50.0,
            23.44,
            0.0,
            HouseOptions {
                system: sys,
                ..HouseOptions::default()
            },
        );
        assert!(matches!(res, Err(EphemerisError::InvalidInput { .. })));
    }

    // Explicit anchor_lon_deg (e.g. composite midpoint Lot of Fortune = 137.5° -> Leo = 120°)
    let comp_f = houses_armc_with_context(
        10.0,
        50.0,
        23.44,
        HouseContext {
            sidereal_offset_deg: 24.0,
            anchor_lon_deg: Some(137.5),
            ..HouseContext::default()
        },
        HouseOptions {
            system: HouseSystem::WholeSignFromFortune,
            ..HouseOptions::default()
        },
    )
    .expect("composite fortune anchor");
    assert_eq!(at(&comp_f.cusps_deg, 0), 120.0);
    assert_eq!(at(&comp_f.cusps_deg, 1), 150.0);

    // Sun + Moon with explicit day/night override for 'f'
    let day_f = houses_armc_with_context(
        10.0,
        50.0,
        23.44,
        HouseContext {
            sun_lon_deg: Some(10.0),
            moon_lon_deg: Some(140.0),
            is_day_chart: Some(true),
            ..HouseContext::default()
        },
        HouseOptions {
            system: HouseSystem::WholeSignFromFortune,
            ..HouseOptions::default()
        },
    )
    .expect("day fortune");
    let night_f = houses_armc_with_context(
        10.0,
        50.0,
        23.44,
        HouseContext {
            sun_lon_deg: Some(10.0),
            moon_lon_deg: Some(140.0),
            is_day_chart: Some(false),
            ..HouseContext::default()
        },
        HouseOptions {
            system: HouseSystem::WholeSignFromFortune,
            ..HouseOptions::default()
        },
    )
    .expect("night fortune");
    assert_ne!(at(&day_f.cusps_deg, 0), at(&night_f.cusps_deg, 0));

    // Exact-horizon sect boundary must be invariant to ARMC wrapping (270° vs -90°)
    assert!(is_ecliptic_lon_above_horizon(0.0, 270.0, 0.0, 23.44));
    assert!(is_ecliptic_lon_above_horizon(0.0, -90.0, 0.0, 23.44));
    let ctx_eq = HouseContext {
        sun_lon_deg: Some(0.0),
        moon_lon_deg: Some(70.0),
        ..HouseContext::default()
    };
    let opts_f = HouseOptions {
        system: HouseSystem::WholeSignFromFortune,
        ..HouseOptions::default()
    };
    let f_270 = houses_armc_with_context(270.0, 0.0, 23.44, ctx_eq, opts_f).expect("armc 270");
    let f_neg90 = houses_armc_with_context(-90.0, 0.0, 23.44, ctx_eq, opts_f).expect("armc -90");
    assert_eq!(at(&f_270.cusps_deg, 0), 60.0);
    assert_eq!(f_270.cusps_deg, f_neg90.cusps_deg);

    // Equal Sun/Moon longitudes must not lose a ULP and round Fortune into the previous sign
    let f_equal = houses_armc_with_context(
        90.0,
        0.0,
        23.44,
        HouseContext {
            sun_lon_deg: Some(334.8),
            moon_lon_deg: Some(334.8),
            ..HouseContext::default()
        },
        opts_f,
    )
    .expect("equal sun/moon fortune");
    assert_eq!(at(&f_equal.cusps_deg, 0), 180.0);
}

#[test]
fn test_houses_batch_moshier_fallback_and_chart_snapshot_for_new_systems() {
    let engine = make_engine();
    let obs = Observer::new(50.0755, 14.4378, 0.0).expect("prague");
    // Includes 1750-06-15 (outside DE440s 1850..2100 coverage) to verify batch Moshier fallback matches scalar
    let jd_1750 = julday(1750, 6, 15, 12.0, CalendarKind::Gregorian).expect("jd_1750");
    let epochs = [
        TimeInput::from_ut1_jd(2_448_058.020_8),
        TimeInput::from_ut1_jd(2_448_058.5),
        TimeInput::from_ut1_jd(jd_1750),
        TimeInput::from_ut1_jd(2_460_000.5),
    ];

    for sys in [
        HouseSystem::SavardA,
        HouseSystem::WholeSignFromFortune,
        HouseSystem::WholeSignFromSun,
        HouseSystem::WholeSignFromMoon,
    ] {
        let opts = HouseOptions {
            system: sys,
            ..HouseOptions::default()
        };
        let batch = engine
            .houses_batch(&epochs, obs, opts)
            .expect("houses_batch");
        assert_eq!(batch.len(), epochs.len());
        for (ep, b_res) in epochs.iter().zip(batch.iter()) {
            let s_res = engine.houses(*ep, obs, opts).expect("scalar houses");
            assert_eq!(b_res.cusps_deg, s_res.cusps_deg);
            assert_eq!(b_res.angles, s_res.angles);
        }

        // Single-element batch for out-of-coverage epoch must also match scalar
        let single_batch = engine
            .houses_batch(&[TimeInput::from_ut1_jd(jd_1750)], obs, opts)
            .expect("single-item out-of-coverage batch");
        let scalar_1750 = engine
            .houses(TimeInput::from_ut1_jd(jd_1750), obs, opts)
            .expect("scalar 1750");
        assert_eq!(
            single_batch.first().expect("batch[0]").cusps_deg,
            scalar_1750.cusps_deg
        );

        let snap = engine
            .chart_snapshot(
                epochs[0],
                obs,
                &[BodyId::Planet(PlanetId::Sun), BodyId::Planet(PlanetId::Moon)],
                opts,
                CalcOptions::default(),
                AspectPreset::Major,
                1.0,
            )
            .expect("chart_snapshot");
        assert_eq!(snap.houses.effective_house_system, sys);
        if sys == HouseSystem::WholeSignFromSun {
            assert_eq!(snap.bodies.first().expect("sun").house_number, 1);
        } else if sys == HouseSystem::WholeSignFromMoon {
            assert_eq!(snap.bodies.get(1).expect("moon").house_number, 1);
        } else if sys == HouseSystem::WholeSignFromFortune {
            assert_eq!(snap.lots.first().expect("fortune").house_number, 1);
        } else if sys == HouseSystem::SavardA {
            // Moon has non-zero ecliptic latitude, so 3D Savard-A house_pos must match direct house_pos
            let moon_snap = snap.bodies.get(1).expect("moon");
            let expected_3d = house_pos(
                snap.houses.angles.armc_deg,
                obs.latitude_deg,
                engine
                    .ecl_nut(epochs[0])
                    .expect("ecl_nut")
                    .true_obliquity_deg,
                HouseSystem::SavardA,
                moon_snap.calc.lon_deg,
                moon_snap.calc.lat_deg,
            )
            .expect("3d savard moon");
            assert!((moon_snap.house_pos_3d - expected_3d).abs() < 1e-10);
        }
    }
}

#[cfg(feature = "swe-compat")]
#[test]
fn test_swe_adapter_27_systems_flags_polar_and_context() {
    let engine = make_engine();
    let mut swe = SweAdapter::new(engine);
    swe.set_polar_policy(PolarPolicy::Strict);

    assert_eq!(SweAdapter::house_name('J'), "Savard-A");
    assert_eq!(
        SweAdapter::house_name('f'),
        "Whole Sign (from the Lot of Fortune)"
    );
    assert_eq!(SweAdapter::house_name('s'), "Whole Sign (from the Sun)");
    assert_eq!(SweAdapter::house_name('m'), "Whole Sign (from the Moon)");

    // 1. Savard-A polar meridian inversion matches Swiss Ephemeris 2.10.03 (MC=90, IC=270 at ARMC=270, lat=78.22)
    let (pol_cusps, pol_ascmc) = swe
        .houses_armc(270.0, 78.22, 23.44, 'J')
        .expect("Savard-A polar strict");
    assert!(ang_diff_deg(at(&pol_ascmc, 1), 90.0) < 1e-9);
    assert!(ang_diff_deg(at(&pol_cusps, 9), 90.0) < 1e-9);
    assert!(ang_diff_deg(at(&pol_cusps, 3), 270.0) < 1e-9);

    // FallbackToWholeSign must NOT flip MC on fallback WholeSign
    let mut swe_fb = swe.clone();
    swe_fb.set_polar_policy(PolarPolicy::FallbackToWholeSign);
    let (fb_cusps, fb_ascmc) = swe_fb
        .houses_armc(270.0, 78.22, 23.44, 'J')
        .expect("Savard-A polar fallback");
    assert!(ang_diff_deg(at(&fb_ascmc, 1), 270.0) < 1e-9);
    assert_eq!(fb_cusps, whole_signs_from(at(&fb_ascmc, 0)));

    // 2. SEFLG_MOSEPH must be honored for anchor houses even with DE440s loaded
    let jd_mosh_edge = 2_451_546.397_043_466_6;
    let (moon_mosh, _) = swe
        .calc_ut(jd_mosh_edge, SE_MOON, SEFLG_MOSEPH)
        .expect("moon moseph");
    let (cusps_m_mosh, _) = swe
        .houses_ex(jd_mosh_edge, 50.0755, 14.4378, 'm', SEFLG_MOSEPH)
        .expect("houses 'm' moseph");
    assert_eq!(cusps_m_mosh, whole_signs_from(at(&moon_mosh, 0)));
    assert_eq!(house_of_lon(at(&moon_mosh, 0), &cusps_m_mosh, 1e-9), 1);

    // 3. TrueCitra + SEFLG_NOABERR must preserve aberration flag consistently on anchor houses
    swe.set_sid_mode_by_name("true_citra").expect("true_citra");
    let jd_noaberr = 2_451_545.878_574_252;
    let flags_na = SEFLG_SWIEPH | SEFLG_SIDEREAL | SEFLG_NOABERR;
    let (moon_na, _) = swe
        .calc_ut(jd_noaberr, SE_MOON, flags_na)
        .expect("moon noaberr");
    let (cusps_m_na, _) = swe
        .houses_ex(
            jd_noaberr,
            50.0755,
            14.4378,
            'm',
            SEFLG_SIDEREAL | SEFLG_NOABERR,
        )
        .expect("houses 'm' noaberr");
    assert_eq!(cusps_m_na, whole_signs_from(at(&moon_na, 0)));

    // Standard TrueCitra check across 's', 'm', 'f', 'J'
    let jd_day = julday(1990, 6, 15, 12.5, CalendarKind::Gregorian).expect("jd_day");
    let flags = SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_SIDEREAL;
    let (sun_xx, _) = swe.calc_ut(jd_day, SE_SUN, flags).expect("sun");
    let (moon_xx, _) = swe.calc_ut(jd_day, SE_MOON, flags).expect("moon");

    for (code, expected_anchor) in [('s', at(&sun_xx, 0)), ('m', at(&moon_xx, 0))] {
        let (cusps, _) = swe
            .houses_ex(jd_day, 50.0755, 14.4378, code, SEFLG_SIDEREAL)
            .expect("houses_ex");
        assert_eq!(cusps, whole_signs_from(expected_anchor));
        assert_eq!(house_of_lon(expected_anchor, &cusps, 1e-9), 1);
    }

    let (cusps_f, ascmc_f, cspd_f, _) = swe
        .houses_ex2(jd_day, 50.0755, 14.4378, 'f', SEFLG_SIDEREAL)
        .expect("houses_ex2 'f'");
    let expected_f = lot_of_fortune_lon(at(&ascmc_f, 0), at(&sun_xx, 0), at(&moon_xx, 0), true);
    assert_eq!(cusps_f, whole_signs_from(expected_f));
    assert_eq!(cspd_f, [0.0; 12]);

    let (cusps_j, ascmc_j) = swe
        .houses_ex(jd_day, 50.0755, 14.4378, 'J', SEFLG_SIDEREAL)
        .expect("houses_ex 'J'");
    assert!(ang_diff_deg(at(&cusps_j, 0), at(&ascmc_j, 0)) < 1e-12);
    assert!(ang_diff_deg(at(&cusps_j, 9), at(&ascmc_j, 1)) < 1e-12);

    // 4. SweAdapter::houses_armc_with_context respects ctx.sun_declination_deg for 'I' and 'i'
    let (sun_i_ctx, _) = swe
        .houses_armc_with_context(
            120.0,
            51.5,
            23.44,
            'i',
            None,
            HouseContext {
                sun_declination_deg: Some(12.0),
                ..HouseContext::default()
            },
        )
        .expect("Sunshine 'i' with ctx.sun_declination_deg");
    let (sun_i_arg, _) = swe
        .houses_armc_ex(120.0, 51.5, 23.44, 'i', Some(12.0))
        .expect("Sunshine 'i' with sun_decl_deg arg");
    assert_eq!(sun_i_ctx, sun_i_arg);

    let (sun_cap_ctx, _) = swe
        .houses_armc_with_context(
            120.0,
            51.5,
            23.44,
            'I',
            None,
            HouseContext {
                sun_declination_deg: Some(12.0),
                ..HouseContext::default()
            },
        )
        .expect("Sunshine 'I' with ctx.sun_declination_deg");
    let (sun_cap_arg, _) = swe
        .houses_armc_ex(120.0, 51.5, 23.44, 'I', Some(12.0))
        .expect("Sunshine 'I' with sun_decl_deg arg");
    assert_eq!(sun_cap_ctx, sun_cap_arg);

    // Composite 'f' via anchor_lon_deg
    let (comp_cusps, _) = swe
        .houses_armc_with_context(
            10.0,
            50.0,
            23.44,
            'f',
            None,
            HouseContext {
                anchor_lon_deg: Some(215.0),
                ..HouseContext::default()
            },
        )
        .expect("composite 'f'");
    assert_eq!(comp_cusps, whole_signs_from(215.0));

    // 5. SEFLG_TOPOCTR preserved for whole-sign anchors
    swe.set_topo(14.4378, 50.0755, 0.0).expect("set_topo");
    let jd_topo = 2_451_546.387_043_467;
    let (moon_topo, _) = swe
        .calc_ut(jd_topo, SE_MOON, SEFLG_SWIEPH | SEFLG_TOPOCTR)
        .expect("topo moon");
    let (cusps_m_topo, _) = swe
        .houses_ex(jd_topo, 50.0755, 14.4378, 'm', SEFLG_TOPOCTR)
        .expect("houses 'm' topoctr");
    assert_eq!(cusps_m_topo, whole_signs_from(at(&moon_topo, 0)));

    // 6. Light-time coverage boundary near DE440s start retries solar sect on Moshier
    let (cusps_edge_f, _) = swe
        .houses_ex(2_396_752.501, 50.0, 10.0, 'f', 0)
        .expect("DE440s start boundary Fortune must fall back cleanly to Moshier");
    assert_eq!(cusps_edge_f.len(), 12);
}

#[test]
fn test_codex_pass2_snapshot_consistency_regressions() {
    let engine = make_engine();

    // 1. Inverted polar Savard-A snapshot assigns orientation-aware house matching house_pos(beta=0)
    let polar_obs = Observer::new(78.22, -10.0, 0.0).expect("polar obs");
    let snap_inv = engine
        .chart_snapshot(
            TimeInput::from_ut1_jd(2_451_545.0),
            polar_obs,
            &[BodyId::LunarPoint(lxephemeris_core::LunarPointId::MeanNode)],
            HouseOptions {
                system: HouseSystem::SavardA,
                polar_policy: PolarPolicy::Strict,
                ..HouseOptions::default()
            },
            CalcOptions::default(),
            AspectPreset::Major,
            1.0,
        )
        .expect("inverted Savard-A snapshot");
    assert!(snap_inv.houses.warnings.contains(&HouseWarning::PolarUnreliable));
    let mn = snap_inv.bodies.first().expect("mean node");
    assert_eq!(mn.house_number, mn.house_pos_3d.floor() as u8);
    assert_eq!(mn.house_number, 7);

    // 2. Anchored chart snapshot respects calc_options (TrueCitra + NoAberration) so Moon stays in House 1
    let snap_na = engine
        .chart_snapshot(
            TimeInput::from_ut1_jd(2_451_545.878_574_252),
            Observer::new(50.0755, 14.4378, 0.0).expect("prague"),
            &[BodyId::Planet(PlanetId::Moon)],
            HouseOptions {
                system: HouseSystem::WholeSignFromMoon,
                zodiac: Zodiac::Sidereal(AyanamsaModel::TrueCitra),
                ..HouseOptions::default()
            },
            CalcOptions {
                zodiac: Zodiac::Sidereal(AyanamsaModel::TrueCitra),
                aberration: AbMode::NoAberration,
                ..CalcOptions::default()
            },
            AspectPreset::Major,
            1.0,
        )
        .expect("noaberr Moon snapshot");
    let moon_na = snap_na.bodies.first().expect("moon");
    assert_eq!(moon_na.house_number, 1);
    assert_eq!(snap_na.houses.cusps_deg, whole_signs_from(moon_na.calc.lon_deg));

    // 3. Mean obliquity respected in Savard-A snapshot 3D house_pos
    let snap_mean = engine
        .chart_snapshot(
            TimeInput::from_ut1_jd(2_451_545.0),
            Observer::new(50.0, -108.532, 0.0).expect("mean obl obs"),
            &[BodyId::LunarPoint(lxephemeris_core::LunarPointId::MeanNode)],
            HouseOptions {
                system: HouseSystem::SavardA,
                nutation: NutationMode::Mean,
                ..HouseOptions::default()
            },
            CalcOptions {
                nutation: NutationMode::Mean,
                ..CalcOptions::default()
            },
            AspectPreset::Major,
            1.0,
        )
        .expect("mean obliquity Savard-A snapshot");
    let mn_mean = snap_mean.bodies.first().expect("mean node");
    assert_eq!(mn_mean.house_number, mn_mean.house_pos_3d.floor() as u8);
}

#[test]
fn test_house_of_lon_collapsed_vs_narrow_houses() {
    // 1. Exact collapsed 5th house (cusps[4] == cusps[5] == 120.0)
    let cusps = [
        0.0, 30.0, 60.0, 90.0, 120.0, 120.0, 180.0, 210.0, 240.0, 270.0, 300.0, 330.0,
    ];
    assert_eq!(house_of_lon(120.0, &cusps, 1e-9), 6);
    assert_eq!(house_of_lon(120.0 - 5e-10, &cusps, 1e-9), 6);
    assert_eq!(house_of_lon(150.0, &cusps, 1e-9), 6);
    assert_eq!(house_of_lon(119.999, &cusps, 1e-9), 4);

    // 2. Tiny representable negative floating-point noise between collapsed cusps must still be detected as collapsed
    let noisy_cusps = [
        0.0,
        30.0,
        60.0,
        90.0,
        120.0,
        120.0 - 1.0e-13,
        180.0,
        210.0,
        240.0,
        270.0,
        300.0,
        330.0,
    ];
    assert_ne!(at(&noisy_cusps, 4), at(&noisy_cusps, 5));
    assert_eq!(house_of_lon(120.0, &noisy_cusps, 1e-9), 6);
    assert_eq!(house_of_lon(150.0, &noisy_cusps, 1e-9), 6);

    // 3. Narrow non-collapsed house (~0.00464° wide) with larger caller tolerance eps_deg=0.01
    // must NOT be treated as collapsed
    let narrow_res = houses_armc(
        340.82,
        69.65,
        23.44,
        0.0,
        HouseOptions {
            system: HouseSystem::PullenSinusoidalDelta,
            polar_policy: PolarPolicy::Strict,
            include_speed: false,
            ..HouseOptions::default()
        },
    )
    .expect("narrow Pullen SD");
    let c2 = at(&narrow_res.cusps_deg, 1);
    assert_eq!(house_of_lon(c2 - 0.009, &narrow_res.cusps_deg, 0.01), 2);

    // 4. Real-world polar Pullen SD ('L') birth in Tromsø (1979-12-20 08:15 UTC)
    let engine = make_engine();
    let jd_tromso = julday(1979, 12, 20, 8.25, CalendarKind::Gregorian).expect("jd_tromso");
    let tromso = Observer::new(69.65, 18.96, 0.0).expect("tromso");
    let res = engine
        .houses(
            TimeInput::from_ut1_jd(jd_tromso),
            tromso,
            HouseOptions {
                system: HouseSystem::PullenSinusoidalDelta,
                polar_policy: PolarPolicy::Strict,
                ..HouseOptions::default()
            },
        )
        .expect("tromso Pullen SD");
    let v_house = house_of_lon(res.angles.vertex_deg, &res.cusps_deg, 1e-9);
    let idx = (v_house - 1) as usize;
    let span = (at(&res.cusps_deg, (idx + 1) % 12) - at(&res.cusps_deg, idx)).rem_euclid(360.0);
    assert!(
        span > 1e-6,
        "Vertex placed in zero-width house {v_house} (span={span})"
    );
}
