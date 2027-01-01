//! Integration tests for heliacal event filtering, star fast-window & circumpolar optimization,
//! `rise_trans` exact-grid fast path, `rise_trans_in_range`, and small-batch inline execution.

use lxephemeris_core::daf::DafSegmentDescriptor;
use lxephemeris_core::spk::{SpkSource, SpkState, TargetCoverage};
use lxephemeris_core::{
    heliacal_phenomena_with_events, rise_trans, BodyId, CalcOptions, DiscMode, Engine,
    EngineConfig, EphemerisError, HeliacalEvent, HeliacalOptions, HipId, HouseOptions,
    HouseSystem, MpcNumber, Observer, PlanetId, RiseTransEvent, RiseTransOptions, TimeInput,
    RISE_TRANS_RANGE_ADVANCE_DAYS,
};
#[cfg(feature = "swe-compat")]
use lxephemeris_core::{
    SweAdapter, SEFLG_MOSEPH, SEFLG_SWIEPH, SE_EVENING_FIRST, SE_HELIACAL_RISING,
    SE_HELIACAL_SETTING, SE_MORNING_LAST,
};
use std::path::PathBuf;
#[cfg(feature = "swe-compat")]
use std::sync::Arc;

fn load_engine(max_threads: Option<usize>) -> Engine {
    let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data");
    let cfg = EngineConfig {
        max_threads,
        ..EngineConfig::default()
    };
    Engine::from_data_dir_or_moshier(&data_dir, cfg).expect("load engine")
}

#[test]
fn test_heliacal_event_filter_matches_full_bit_for_bit() {
    let eng = load_engine(Some(1));
    let obs = Observer::new(51.5, -0.1, 0.0).expect("observer");
    let opts = HeliacalOptions {
        max_search_days: 400.0,
        ..HeliacalOptions::default()
    };

    let bodies = [
        BodyId::FixedStar(HipId(32349)), // Sirius
        BodyId::FixedStar(HipId(49669)), // Regulus
        BodyId::FixedStar(HipId(65474)), // Spica
        BodyId::Planet(PlanetId::Venus),
        BodyId::Planet(PlanetId::Mars),
        BodyId::Planet(PlanetId::Moon),
    ];

    for body in bodies {
        let jd_start = 2_460_676.5;
        let full = eng
            .heliacal_phenomena(body, jd_start, obs, opts)
            .expect("full heliacal");

        // `None` filter must be bit-identical to `heliacal_phenomena`.
        let none_filter = eng
            .heliacal_phenomena_with_events(body, jd_start, obs, opts, None)
            .expect("none filter");
        assert_eq!(full, none_filter);

        // Empty slice returns all None without error.
        let empty = eng
            .heliacal_phenomena_with_events(body, jd_start, obs, opts, Some(&[]))
            .expect("empty filter");
        assert_eq!(empty.heliacal_rise_jd_ut1, None);
        assert_eq!(empty.morning_set_jd_ut1, None);
        assert_eq!(empty.evening_rise_jd_ut1, None);
        assert_eq!(empty.heliacal_set_jd_ut1, None);

        // Single-event filter matches requested field bit-for-bit and leaves others None.
        for ev in [
            HeliacalEvent::HeliacalRise,
            HeliacalEvent::MorningSet,
            HeliacalEvent::EveningRise,
            HeliacalEvent::HeliacalSet,
        ] {
            let one = eng
                .heliacal_phenomena_with_events(body, jd_start, obs, opts, Some(&[ev]))
                .expect("single event");
            match ev {
                HeliacalEvent::HeliacalRise => {
                    assert_eq!(
                        one.heliacal_rise_jd_ut1.map(f64::to_bits),
                        full.heliacal_rise_jd_ut1.map(f64::to_bits)
                    );
                    assert_eq!(one.morning_set_jd_ut1, None);
                    assert_eq!(one.evening_rise_jd_ut1, None);
                    assert_eq!(one.heliacal_set_jd_ut1, None);
                }
                HeliacalEvent::MorningSet => {
                    assert_eq!(one.heliacal_rise_jd_ut1, None);
                    assert_eq!(
                        one.morning_set_jd_ut1.map(f64::to_bits),
                        full.morning_set_jd_ut1.map(f64::to_bits)
                    );
                    assert_eq!(one.evening_rise_jd_ut1, None);
                    assert_eq!(one.heliacal_set_jd_ut1, None);
                }
                HeliacalEvent::EveningRise => {
                    assert_eq!(one.heliacal_rise_jd_ut1, None);
                    assert_eq!(one.morning_set_jd_ut1, None);
                    assert_eq!(
                        one.evening_rise_jd_ut1.map(f64::to_bits),
                        full.evening_rise_jd_ut1.map(f64::to_bits)
                    );
                    assert_eq!(one.heliacal_set_jd_ut1, None);
                }
                HeliacalEvent::HeliacalSet => {
                    assert_eq!(one.heliacal_rise_jd_ut1, None);
                    assert_eq!(one.morning_set_jd_ut1, None);
                    assert_eq!(one.evening_rise_jd_ut1, None);
                    assert_eq!(
                        one.heliacal_set_jd_ut1.map(f64::to_bits),
                        full.heliacal_set_jd_ut1.map(f64::to_bits)
                    );
                }
                _ => {}
            }
        }
    }
}

#[cfg(feature = "swe-compat")]
#[test]
fn test_heliacal_circumpolar_never_rising_and_boundary_errors() {
    let eng = Arc::new(load_engine(Some(1)));
    let swe = SweAdapter::new(Arc::clone(&eng));

    // Polaris at +55°N (circumpolar) and Canopus at +55°N (never rises)
    for star in ["Polaris", "Canopus", "Vega", "Dubhe"] {
        for ev in [
            SE_HELIACAL_RISING,
            SE_HELIACAL_SETTING,
            SE_EVENING_FIRST,
            SE_MORNING_LAST,
        ] {
            let err = swe
                .heliacal_ut(
                    2_460_676.5,
                    [0.0, 55.0, 0.0],
                    [0.0; 4],
                    [0.0; 6],
                    star,
                    ev,
                    SEFLG_SWIEPH as i32,
                )
                .expect_err("circumpolar/never-rising star must return NonConvergence");
            assert!(
                matches!(err, EphemerisError::NonConvergence { ref solver, iterations: 548, .. } if solver == "heliacal_ut"),
                "unexpected error for {star} ev={ev}: {err:?}"
            );
        }
    }

    // Near DE440s upper coverage boundary (~2650 CE), SweAdapter::heliacal_ut must fall back to
    // Moshier (`SEFLG_MOSEPH`) rather than hiding OutOfCoverage behind a short star window.
    if !eng.is_moshier_mode() {
        let sun_cov = eng
            .coverage(BodyId::Planet(PlanetId::Sun))
            .expect("sun coverage");
        let jd_near_end = sun_cov.raw_end_jd_tdb - 50.0;
        let (dret_spk, retflag_spk) = swe
            .heliacal_ut(
                jd_near_end,
                [0.0, 35.0, 0.0],
                [0.0; 4],
                [0.0; 6],
                "Sirius",
                SE_HELIACAL_RISING,
                SEFLG_SWIEPH as i32,
            )
            .expect("near-edge fallback to Moshier");
        let (dret_mos, retflag_mos) = swe
            .heliacal_ut(
                jd_near_end,
                [0.0, 35.0, 0.0],
                [0.0; 4],
                [0.0; 6],
                "Sirius",
                SE_HELIACAL_RISING,
                SEFLG_MOSEPH as i32,
            )
            .expect("explicit Moshier");
        assert_eq!(retflag_spk, SEFLG_MOSEPH as i32);
        assert_eq!(retflag_mos, SEFLG_MOSEPH as i32);
        for (a, b) in dret_spk.iter().zip(dret_mos.iter()) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    // Invalid HeliacalEvent string parsing
    assert!("invalid_event".parse::<HeliacalEvent>().is_err());
    assert_eq!(
        "heliacal_rise".parse::<HeliacalEvent>().expect("parse"),
        HeliacalEvent::HeliacalRise
    );
    assert_eq!(
        "morning_set".parse::<HeliacalEvent>().expect("parse"),
        HeliacalEvent::MorningSet
    );
    assert_eq!(
        "evening_rise".parse::<HeliacalEvent>().expect("parse"),
        HeliacalEvent::EveningRise
    );
    assert_eq!(
        "heliacal_set".parse::<HeliacalEvent>().expect("parse"),
        HeliacalEvent::HeliacalSet
    );
}

#[test]
fn test_rise_trans_in_range_matches_single_calls_bit_for_bit() {
    let eng = load_engine(Some(1));
    let events = [
        RiseTransEvent::Rise,
        RiseTransEvent::UpperTransit,
        RiseTransEvent::Set,
        RiseTransEvent::LowerTransit,
    ];

    let configs = [
        (
            BodyId::Planet(PlanetId::Sun),
            Observer::new(51.5074, -0.1278, 11.0).expect("london"),
            2_460_676.5,
            2_460_686.5,
            RiseTransOptions::almanac_upper_limb(),
        ),
        (
            BodyId::Planet(PlanetId::Sun),
            Observer::new(69.6492, 18.9553, 0.0).expect("tromso"),
            2_460_690.5, // polar night -> first sunrise transition in Jan
            2_460_705.5,
            RiseTransOptions::almanac_upper_limb(),
        ),
        (
            BodyId::Planet(PlanetId::Moon),
            Observer::new(35.6762, 139.6503, 40.0).expect("tokyo"),
            2_460_676.5,
            2_460_682.5,
            RiseTransOptions::almanac_upper_limb(),
        ),
        (
            BodyId::FixedStar(HipId(32349)), // Sirius
            Observer::new(-33.8688, 151.2093, 0.0).expect("sydney"),
            2_460_676.5,
            2_460_681.5,
            RiseTransOptions::geometric_center(),
        ),
        (
            BodyId::Planet(PlanetId::Sun),
            Observer::new(0.0, 0.0, 0.0).expect("equator"),
            2_460_676.5,
            2_460_681.5,
            RiseTransOptions {
                custom_horizon_alt_deg: Some(-6.0),
                disc_mode: DiscMode::Center,
                pressure_hpa: 0.0,
                ..RiseTransOptions::default()
            },
        ),
    ];

    for (body, obs, jd_start, jd_end, opts) in configs {
        let range_out = eng
            .rise_trans_in_range(
                body,
                obs,
                TimeInput::from_ut1_jd(jd_start),
                TimeInput::from_ut1_jd(jd_end),
                &events,
                opts,
            )
            .expect("rise_trans_in_range");

        // Must be chronologically sorted and strictly within [jd_start, jd_end].
        for w in range_out.windows(2) {
            if let (Some(a), Some(b)) = (w.first(), w.get(1)) {
                assert!(a.jd_ut1 <= b.jd_ut1);
            }
        }
        for occ in &range_out {
            assert!(occ.jd_ut1 >= jd_start && occ.jd_ut1 <= jd_end);
        }

        // Reconstruct each event stream via single `rise_trans` calls with documented cursor rule
        // and verify bit-for-bit equality.
        for &ev in &events {
            let stream_from_range: Vec<f64> = range_out
                .iter()
                .filter(|o| o.event == ev)
                .map(|o| o.jd_ut1)
                .collect();

            let mut expected: Vec<f64> = Vec::new();
            let mut cursor = jd_start;
            while cursor < jd_end {
                let step_opts = RiseTransOptions {
                    max_search_days: (jd_end - cursor).max(0.01),
                    ..opts
                };
                match eng
                    .rise_trans(body, obs, cursor, ev, step_opts)
                    .expect("single rise_trans")
                {
                    Some(t) if t <= jd_end => {
                        expected.push(t);
                        cursor = t + RISE_TRANS_RANGE_ADVANCE_DAYS;
                    }
                    _ => break,
                }
            }

            assert_eq!(stream_from_range.len(), expected.len());
            for (got, exp) in stream_from_range.iter().zip(expected.iter()) {
                assert_eq!(got.to_bits(), exp.to_bits());
            }
        }
    }

    // Deduplication, empty range, empty events, and Moshier range parity
    let obs = Observer::new(51.5, 0.0, 0.0).expect("obs");
    let dup = eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs,
            TimeInput::from_ut1_jd(2_460_676.5),
            TimeInput::from_ut1_jd(2_460_679.5),
            &[RiseTransEvent::Rise, RiseTransEvent::Rise],
            RiseTransOptions::default(),
        )
        .expect("dup events");
    let single_ev = eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs,
            TimeInput::from_ut1_jd(2_460_676.5),
            TimeInput::from_ut1_jd(2_460_679.5),
            &[RiseTransEvent::Rise],
            RiseTransOptions::default(),
        )
        .expect("single ev");
    assert_eq!(dup, single_ev);

    let empty_span = eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs,
            TimeInput::from_ut1_jd(2_460_676.5),
            TimeInput::from_ut1_jd(2_460_676.5),
            &[RiseTransEvent::Rise],
            RiseTransOptions::default(),
        )
        .expect("empty span");
    assert!(empty_span.is_empty());

    assert!(eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs,
            TimeInput::from_ut1_jd(2_460_678.5),
            TimeInput::from_ut1_jd(2_460_676.5),
            &[RiseTransEvent::Rise],
            RiseTransOptions::default(),
        )
        .is_err());

    let moshier_range = eng
        .rise_trans_in_range_moshier(
            BodyId::Planet(PlanetId::Sun),
            obs,
            TimeInput::from_ut1_jd(2_460_676.5),
            TimeInput::from_ut1_jd(2_460_679.5),
            &[RiseTransEvent::Rise, RiseTransEvent::Set],
            RiseTransOptions::default(),
        )
        .expect("moshier range");
    assert_eq!(moshier_range.len(), 6);
}

#[test]
fn test_small_and_large_batch_inline_vs_parallel_bit_exact() {
    let eng_inline = load_engine(Some(1));
    let eng_parallel = load_engine(None);
    let obs = Observer::new(51.5074, -0.1278, 0.0).expect("obs");
    let bodies_one = [BodyId::Planet(PlanetId::Sun)];
    let bodies_many = [
        BodyId::Planet(PlanetId::Sun),
        BodyId::Planet(PlanetId::Moon),
        BodyId::Planet(PlanetId::Mercury),
        BodyId::MinorPlanet(MpcNumber(2060)),
    ];

    for n in [1_usize, 4, 8, 15, 16, 24, 31, 32, 48] {
        let epochs: Vec<TimeInput> = (0..n)
            .map(|i| TimeInput::from_tt_jd(2_460_676.5 + (i as f64) * 0.5))
            .collect();

        let b1_a = eng_inline
            .calc_batch(&bodies_one, &epochs, CalcOptions::default())
            .expect("inline 1");
        let b1_b = eng_parallel
            .calc_batch(&bodies_one, &epochs, CalcOptions::default())
            .expect("parallel 1");
        assert_eq!(b1_a, b1_b);

        let bm_a = eng_inline
            .calc_batch(&bodies_many, &epochs, CalcOptions::default())
            .expect("inline many");
        let bm_b = eng_parallel
            .calc_batch(&bodies_many, &epochs, CalcOptions::default())
            .expect("parallel many");
        assert_eq!(bm_a, bm_b);

        let pi_a = eng_inline
            .calc_batch_per_item(&bodies_one, &epochs, CalcOptions::default())
            .expect("per-item inline");
        let pi_b = eng_parallel
            .calc_batch_per_item(&bodies_one, &epochs, CalcOptions::default())
            .expect("per-item parallel");
        assert_eq!(pi_a, pi_b);

        let h_opts = HouseOptions {
            system: HouseSystem::Placidus,
            ..HouseOptions::default()
        };
        let h_a = eng_inline
            .houses_batch(&epochs, obs, h_opts)
            .expect("houses inline");
        let h_b = eng_parallel
            .houses_batch(&epochs, obs, h_opts)
            .expect("houses parallel");
        assert_eq!(h_a, h_b);
    }
}

/// Wrapper around an [`SpkSource`] that simulates a gap on `gapped_naif_id` (including intermediate
/// center IDs such as `3` for `399 -> 3 -> 0`) by setting `has_gaps = true` and returning
/// `OutOfCoverage` inside `[gap_start_tdb, gap_end_tdb]`.
struct GappedSpk<'a> {
    inner: &'a dyn SpkSource,
    gapped_naif_id: i32,
    gap_start_tdb: f64,
    gap_end_tdb: f64,
    gapped_cov: TargetCoverage,
}

impl<'a> GappedSpk<'a> {
    fn new(
        inner: &'a dyn SpkSource,
        gapped_naif_id: i32,
        gap_start_tdb: f64,
        gap_end_tdb: f64,
    ) -> Self {
        let mut cov = inner
            .target_coverage(gapped_naif_id)
            .expect("target cov")
            .clone();
        cov.has_gaps = true;
        Self {
            inner,
            gapped_naif_id,
            gap_start_tdb,
            gap_end_tdb,
            gapped_cov: cov,
        }
    }
}

impl SpkSource for GappedSpk<'_> {
    fn state_icrf_km_split(
        &self,
        target_naif_id: i32,
        observer_naif_id: i32,
        jd1_tdb: f64,
        jd2_tdb: f64,
    ) -> Result<SpkState, EphemerisError> {
        let jd = jd1_tdb + jd2_tdb;
        if jd >= self.gap_start_tdb && jd <= self.gap_end_tdb {
            return Err(EphemerisError::OutOfCoverage {
                body: format!("NAIF:{target_naif_id}"),
                epoch_jd_tdb: jd,
                start_jd_tdb: self.gapped_cov.start_jd_tdb,
                end_jd_tdb: self.gapped_cov.end_jd_tdb,
            });
        }
        self.inner
            .state_icrf_km_split(target_naif_id, observer_naif_id, jd1_tdb, jd2_tdb)
    }

    fn target_coverage(&self, target_naif_id: i32) -> Result<&TargetCoverage, EphemerisError> {
        if target_naif_id == self.gapped_naif_id {
            return Ok(&self.gapped_cov);
        }
        self.inner.target_coverage(target_naif_id)
    }

    fn segments(&self) -> &[DafSegmentDescriptor] {
        self.inner.segments()
    }
}

#[test]
fn test_codex_pass1_and_pass2_regressions() {
    let eng = load_engine(Some(1));
    let moshier_eng = Engine::new_moshier(EngineConfig {
        max_threads: Some(1),
        ..EngineConfig::default()
    });

    // 1. [Pass 1 P1] Sun upper transit estimated just under 1h while actual crossing is just over
    //    1h (bracket [2, 3]) must NOT skip today's transit (verified on both active & Moshier engines).
    let obs_lon = Observer::new(51.5, -0.1, 0.0).expect("obs");
    let t_start = 2_460_676.961_154_832;
    for test_eng in [&eng, &moshier_eng] {
        let ut = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                t_start,
                RiseTransEvent::UpperTransit,
                RiseTransOptions::default(),
            )
            .expect("sun upper transit")
            .expect("must find today's upper transit");
        // Verify bit-for-bit equality against forced linear scan (via non-overlapping gap guard)
        let lin_spk = GappedSpk::new(test_eng.spk(), 399, -1.0e9, -1.0e8);
        let ut_linear = rise_trans(
            &lin_spk,
            test_eng.time_table(),
            BodyId::Planet(PlanetId::Sun),
            obs_lon,
            t_start,
            RiseTransEvent::UpperTransit,
            RiseTransOptions::default(),
        )
        .expect("linear sun upper transit")
        .expect("linear must find today's upper transit");
        assert_eq!(ut.to_bits(), ut_linear.to_bits());
        assert!(
            (ut - 2_460_677.002_833).abs() < 1.0e-4,
            "skipped today's transit: got {ut}"
        );

        let ut_range = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                TimeInput::from_ut1_jd(t_start),
                TimeInput::from_ut1_jd(t_start + 2.0),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("range upper transits");
        assert_eq!(ut_range.len(), 2);
        assert_eq!(
            ut_range.first().expect("first").jd_ut1.to_bits(),
            ut.to_bits()
        );
    }

    // 2. [Pass 1 P2] Fast near-Earth asteroid (Adonis, MPC 2101) close approach must not be rejected.
    if !eng.is_moshier_mode() {
        let obs_eq = Observer::new(0.0, 0.0, 0.0).expect("eq");
        let adonis = BodyId::MinorPlanet(MpcNumber(2101));
        let t_adonis = 2_428_206.0;
        let r_short = eng
            .rise_trans(
                adonis,
                obs_eq,
                t_adonis,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 0.7,
                    ..RiseTransOptions::default()
                },
            )
            .expect("adonis short");
        let r_day = eng
            .rise_trans(
                adonis,
                obs_eq,
                t_adonis,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 1.0,
                    ..RiseTransOptions::default()
                },
            )
            .expect("adonis day");
        assert!(r_short.is_some(), "Adonis transit missed with 0.7d window");
        assert_eq!(r_short.map(f64::to_bits), r_day.map(f64::to_bits));
    }

    // 3. [Pass 1 P2 + Pass 2 P2] Short range (< 0.01 d) must never sample past jd_ut1_end AND must
    //    detect interior grazing rise+set peaks (both active engine and Moshier).
    let custom_opts = RiseTransOptions {
        custom_horizon_alt_deg: Some(15.533_318_288_209_944),
        ..RiseTransOptions::default()
    };
    let short_start = 2_460_676.997_833_072_7;
    let short_end = 2_460_677.002_833_072_6;
    for test_eng in [&eng, &moshier_eng] {
        let short_hits = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                TimeInput::from_ut1_jd(short_start),
                TimeInput::from_ut1_jd(short_end),
                &[RiseTransEvent::Rise],
                custom_opts,
            )
            .expect("short custom-horizon range");
        assert_eq!(short_hits.len(), 1, "missed crossing inside short range");
        let hit_jd = short_hits.first().expect("hit").jd_ut1;
        assert!(hit_jd >= short_start && hit_jd <= short_end);
        assert!((hit_jd - 2_460_676.999_316).abs() < 1.0e-4);
    }

    // Grazing rise + set both occurring inside a 13-minute short window `[2460676.986, 2460676.995]`.
    let obs_arctic = Observer::new(67.874, 4.5, 0.0).expect("arctic");
    for test_eng in [&eng, &moshier_eng] {
        let grazing = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_arctic,
                TimeInput::from_ut1_jd(2_460_676.986),
                TimeInput::from_ut1_jd(2_460_676.995),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("grazing short range");
        assert_eq!(
            grazing.len(),
            2,
            "grazing rise+set inside short range must both be detected: {grazing:?}"
        );
        assert_eq!(grazing.first().expect("rise").event, RiseTransEvent::Rise);
        assert_eq!(grazing.get(1).expect("set").event, RiseTransEvent::Set);
    }

    // 4. [Pass 2 P2] EarthMoonBarycenter must stay on linear scan (0.08d vs 0.12d must both find
    //    the crossing, and grid-aligned 4/48 vs 6/48 must match bit-for-bit).
    let obs_55 = Observer::new(55.0, 0.0, 0.0).expect("obs55");
    for test_eng in [&eng, &moshier_eng] {
        let emb_08 = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_55,
                2_460_676.99,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 0.08,
                    ..RiseTransOptions::default()
                },
            )
            .expect("emb 0.08")
            .expect("emb 0.08 must find crossing");
        let emb_12 = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_55,
                2_460_676.99,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 0.12,
                    ..RiseTransOptions::default()
                },
            )
            .expect("emb 0.12")
            .expect("emb 0.12 must find crossing");
        assert!(
            (emb_08 - emb_12).abs() < 1.0e-8,
            "emb 0.08 ({emb_08}) vs 0.12 ({emb_12}) diverged"
        );
        let emb_grid_4 = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_55,
                2_460_676.99,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 4.0 / 48.0,
                    ..RiseTransOptions::default()
                },
            )
            .expect("emb 4/48");
        let emb_grid_6 = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_55,
                2_460_676.99,
                RiseTransEvent::UpperTransit,
                RiseTransOptions {
                    max_search_days: 6.0 / 48.0,
                    ..RiseTransOptions::default()
                },
            )
            .expect("emb 6/48");
        assert!(emb_grid_4.is_some());
        assert_eq!(emb_grid_4.map(f64::to_bits), emb_grid_6.map(f64::to_bits));
    }

    // 5. [Pass 2 P2] Filtered planetary heliacal_set must populate refined planetary AV (>= 7.0°).
    let venus_set = eng
        .heliacal_phenomena_with_events(
            BodyId::Planet(PlanetId::Venus),
            2_460_676.5,
            obs_lon,
            HeliacalOptions {
                max_search_days: 400.0,
                ..HeliacalOptions::default()
            },
            Some(&[HeliacalEvent::HeliacalSet]),
        )
        .expect("venus heliacal_set");
    assert!(venus_set.heliacal_set_jd_ut1.is_some());
    assert!(
        venus_set.arcus_visionis_deg >= 7.0,
        "expected planetary refined AV >= 7.0°, got {}",
        venus_set.arcus_visionis_deg
    );

    // 6. [Pass 2 P3] Inclusive lower bound in `rise_trans_in_range` detects exact crossing at start.
    let exact_t = 2_460_676.85;
    let hz_at_exact = moshier_eng
        .calc_azalt(
            BodyId::Planet(PlanetId::Sun),
            TimeInput::from_ut1_jd(exact_t),
            obs_lon,
            lxephemeris_core::AtmosphereParams::airless(),
        )
        .expect("azalt at exact_t");
    let exact_opts = RiseTransOptions {
        custom_horizon_alt_deg: Some(hz_at_exact.altitude_true_deg),
        disc_mode: DiscMode::Center,
        pressure_hpa: 0.0,
        ..RiseTransOptions::default()
    };
    let exact_hits = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_lon,
            TimeInput::from_ut1_jd(exact_t),
            TimeInput::from_ut1_jd(exact_t + 0.02),
            &[RiseTransEvent::Rise],
            exact_opts,
        )
        .expect("inclusive lower bound range");
    assert_eq!(exact_hits.len(), 1);
    assert_eq!(
        exact_hits.first().expect("hit").jd_ut1.to_bits(),
        exact_t.to_bits()
    );

    // 7. [Pass 1 P2 + Pass 2 P2] Gapped SPK coverage on target (399) AND on intermediate center (3)
    //    must disable fast-path skipping so gaps surface `OutOfCoverage`.
    let jd_gap_test = 2_460_676.5;
    for gapped_id in [399_i32, 3_i32] {
        let gapped_rt = GappedSpk::new(eng.spk(), gapped_id, jd_gap_test + 0.05, jd_gap_test + 0.15);
        let rt_err = rise_trans(
            &gapped_rt,
            eng.time_table(),
            BodyId::Planet(PlanetId::Sun),
            obs_lon,
            jd_gap_test,
            RiseTransEvent::Set,
            RiseTransOptions::default(),
        )
        .expect_err("gapped SPK must surface OutOfCoverage in rise_trans");
        assert!(matches!(rt_err, EphemerisError::OutOfCoverage { .. }));

        let gapped_hel = GappedSpk::new(eng.spk(), gapped_id, jd_gap_test + 10.0, jd_gap_test + 20.0);
        let hel_err = heliacal_phenomena_with_events(
            &gapped_hel,
            eng.time_table(),
            BodyId::FixedStar(HipId(11767)), // Polaris (circumpolar at 51.5°N)
            jd_gap_test,
            obs_lon,
            HeliacalOptions {
                max_search_days: 400.0,
                ..HeliacalOptions::default()
            },
            Some(&[HeliacalEvent::HeliacalRise]),
        )
        .expect_err("gapped SPK must not fast-reject circumpolar star past an uncovered gap");
        assert!(matches!(hel_err, EphemerisError::OutOfCoverage { .. }));
    }

    // 8. [Pass 3 P2] Narrow grazing rise+set peak falling between evenly spaced samples
    //    must be detected via interior altitude-extremum refinement (short & full-day ranges).
    let obs_grazing_narrow = Observer::new(67.8783, 4.5, 0.0).expect("grazing narrow");
    for test_eng in [&eng, &moshier_eng] {
        let tight = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_grazing_narrow,
                TimeInput::from_ut1_jd(2_460_676.989),
                TimeInput::from_ut1_jd(2_460_676.991),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("tight grazing");
        assert_eq!(
            tight.len(),
            2,
            "narrow grazing short-window detector must find both Rise and Set: {tight:?}"
        );
        for (s, e) in [
            (2_460_676.986_2, 2_460_676.995_2),
            (2_460_676.5, 2_460_677.5),
        ] {
            let wide = test_eng
                .rise_trans_in_range(
                    BodyId::Planet(PlanetId::Sun),
                    obs_grazing_narrow,
                    TimeInput::from_ut1_jd(s),
                    TimeInput::from_ut1_jd(e),
                    &[RiseTransEvent::Rise, RiseTransEvent::Set],
                    RiseTransOptions::default(),
                )
                .expect("wide grazing");
            assert_eq!(wide.len(), 2, "missed grazing pair in [{s}, {e}]: {wide:?}");
            assert_eq!(wide.first().expect("r").event, RiseTransEvent::Rise);
            assert_eq!(wide.get(1).expect("s").event, RiseTransEvent::Set);
            assert!(
                (wide.first().expect("r").jd_ut1 - tight.first().expect("r").jd_ut1).abs()
                    < 1.0e-7
            );
            assert!(
                (wide.get(1).expect("s").jd_ut1 - tight.get(1).expect("s").jd_ut1).abs()
                    < 1.0e-7
            );
        }
    }

    // 9. [Pass 3 P2] Event timestamps returned by `rise_trans` must work as inclusive
    //    `rise_trans_in_range` lower and upper bounds despite solver residual (~5.5e-8 deg).
    for test_eng in [&eng, &moshier_eng] {
        let t_ut = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                2_460_676.5,
                RiseTransEvent::UpperTransit,
                RiseTransOptions::default(),
            )
            .expect("ut")
            .expect("ut some");
        let from_start = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                TimeInput::from_ut1_jd(t_ut),
                TimeInput::from_ut1_jd(t_ut + 0.5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("inclusive lower reuse");
        assert_eq!(from_start.len(), 1, "missed event at inclusive start {t_ut}");
        assert!((from_start.first().expect("h").jd_ut1 - t_ut).abs() < 2.0e-8);

        let to_end = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                TimeInput::from_ut1_jd(t_ut - 0.5),
                TimeInput::from_ut1_jd(t_ut),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("inclusive upper reuse");
        assert_eq!(to_end.len(), 1, "missed event at inclusive end {t_ut}");
        assert!((to_end.first().expect("h").jd_ut1 - t_ut).abs() < 2.0e-8);
    }

    // 10. [Pass 3 P2] Filtered heliacal metadata selection must be chronological and identical
    //     between fallback scan (`max_search_days = 32`) and fast path (`max_search_days = 33`).
    let regulus = BodyId::FixedStar(HipId(49669));
    for test_eng in [&eng, &moshier_eng] {
        let fb = test_eng
            .heliacal_phenomena_with_events(
                regulus,
                2_460_716.5,
                obs_lon,
                HeliacalOptions {
                    max_search_days: 32.0,
                    ..HeliacalOptions::default()
                },
                Some(&[HeliacalEvent::MorningSet, HeliacalEvent::EveningRise]),
            )
            .expect("regulus 32d");
        let fp = test_eng
            .heliacal_phenomena_with_events(
                regulus,
                2_460_716.5,
                obs_lon,
                HeliacalOptions {
                    max_search_days: 33.0,
                    ..HeliacalOptions::default()
                },
                Some(&[HeliacalEvent::MorningSet, HeliacalEvent::EveningRise]),
            )
            .expect("regulus 33d");
        assert_eq!(
            fb.morning_set_jd_ut1.map(f64::to_bits),
            fp.morning_set_jd_ut1.map(f64::to_bits)
        );
        assert_eq!(
            fb.evening_rise_jd_ut1.map(f64::to_bits),
            fp.evening_rise_jd_ut1.map(f64::to_bits)
        );
        assert_eq!(
            fb.arcus_visionis_deg.to_bits(),
            fp.arcus_visionis_deg.to_bits(),
            "AV mismatch between fallback ({}) and fast path ({})",
            fb.arcus_visionis_deg,
            fp.arcus_visionis_deg
        );
        assert_eq!(
            fb.visual_magnitude.to_bits(),
            fp.visual_magnitude.to_bits()
        );
    }

    // 11. [Pass 4 P1] Event at inclusive upper bound when Illinois rounds 1 ULP past `jd_ut1_end`.
    for (test_eng, start_jd) in [(&eng, 2_460_693.5), (&moshier_eng, 2_460_719.5)] {
        let t_rise = test_eng
            .rise_trans(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                start_jd,
                RiseTransEvent::Rise,
                RiseTransOptions::default(),
            )
            .expect("rise")
            .expect("rise some");
        let bounded = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_lon,
                TimeInput::from_ut1_jd(t_rise - 0.1),
                TimeInput::from_ut1_jd(t_rise),
                &[RiseTransEvent::Rise],
                RiseTransOptions::default(),
            )
            .expect("bounded upper rise");
        assert_eq!(bounded.len(), 1, "missed inclusive upper rise at {t_rise}");
        let hit = bounded.first().expect("hit").jd_ut1;
        assert!(hit <= t_rise && (t_rise - hit).abs() < 2.0e-8);
    }

    // 12. [Pass 4 P2] Grazing sunset reused as inclusive upper bound must return distinct Rise
    //     and Set times, never collapsing Rise onto Sunset.
    for test_eng in [&eng, &moshier_eng] {
        let full = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_grazing_narrow,
                TimeInput::from_ut1_jd(2_460_676.98),
                TimeInput::from_ut1_jd(2_460_677.005),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("grazing full");
        assert_eq!(full.len(), 2);
        let t_rise = full.first().expect("r").jd_ut1;
        let t_set = full.get(1).expect("s").jd_ut1;
        assert!(t_set > t_rise + 1.0e-4);

        let up_to_set = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_grazing_narrow,
                TimeInput::from_ut1_jd(2_460_676.98),
                TimeInput::from_ut1_jd(t_set),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("grazing up to sunset");
        assert_eq!(up_to_set.len(), 2);
        assert_eq!(up_to_set.first().expect("r").event, RiseTransEvent::Rise);
        assert_eq!(up_to_set.get(1).expect("s").event, RiseTransEvent::Set);
        assert!((up_to_set.first().expect("r").jd_ut1 - t_rise).abs() < 1.0e-7);
        assert!((up_to_set.get(1).expect("s").jd_ut1 - t_set).abs() < 2.0e-8);
    }

    // 13. [Pass 4 P2] Near-zenith custom horizon (89° at equator equinox) must not be pruned.
    let obs_eq_zero = Observer::new(0.0, 0.0, 0.0).expect("eq0");
    let opts_89 = RiseTransOptions {
        custom_horizon_alt_deg: Some(89.0),
        ..RiseTransOptions::default()
    };
    for test_eng in [&eng, &moshier_eng] {
        let zenith_hits = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_eq_zero,
                TimeInput::from_ut1_jd(2_460_754.5),
                TimeInput::from_ut1_jd(2_460_755.5),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                opts_89,
            )
            .expect("89 deg custom horizon");
        assert_eq!(
            zenith_hits.len(),
            2,
            "near-zenith 89° custom horizon crossings missed: {zenith_hits:?}"
        );
        assert_eq!(zenith_hits.first().expect("r").event, RiseTransEvent::Rise);
        assert_eq!(zenith_hits.get(1).expect("s").event, RiseTransEvent::Set);
    }

    // 14. [Pass 4 P2] Filtered lunar heliacal search selects earliest requested event metadata,
    //     while unfiltered search preserves legacy metadata bit-for-bit.
    for test_eng in [&eng, &moshier_eng] {
        let both_filtered = test_eng
            .heliacal_phenomena_with_events(
                BodyId::Planet(PlanetId::Moon),
                2_460_676.5,
                obs_lon,
                HeliacalOptions::default(),
                Some(&[HeliacalEvent::MorningSet, HeliacalEvent::EveningRise]),
            )
            .expect("moon filtered both");
        let earliest_only = test_eng
            .heliacal_phenomena_with_events(
                BodyId::Planet(PlanetId::Moon),
                2_460_676.5,
                obs_lon,
                HeliacalOptions::default(),
                Some(&[HeliacalEvent::EveningRise]),
            )
            .expect("moon evening_rise only");
        assert!(
            both_filtered.evening_rise_jd_ut1.expect("er")
                < both_filtered.morning_set_jd_ut1.expect("ms")
        );
        assert_eq!(
            both_filtered.visual_magnitude.to_bits(),
            earliest_only.visual_magnitude.to_bits(),
            "filtered lunar metadata must match chronologically earliest requested event"
        );
        assert_eq!(
            both_filtered.arcus_visionis_deg.to_bits(),
            earliest_only.arcus_visionis_deg.to_bits()
        );
    }

    // 15. [Pass 5 P2] Grazing sunrise reused as inclusive lower bound must return distinct Rise
    //     and Set times, never collapsing Sunset onto Sunrise.
    for test_eng in [&eng, &moshier_eng] {
        let full = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_grazing_narrow,
                TimeInput::from_ut1_jd(2_460_676.98),
                TimeInput::from_ut1_jd(2_460_677.005),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("grazing full lower");
        assert_eq!(full.len(), 2);
        let t_rise = full.first().expect("r").jd_ut1;
        let t_set = full.get(1).expect("s").jd_ut1;

        let from_rise = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::Sun),
                obs_grazing_narrow,
                TimeInput::from_ut1_jd(t_rise),
                TimeInput::from_ut1_jd(2_460_677.005),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                RiseTransOptions::default(),
            )
            .expect("grazing from sunrise");
        assert_eq!(from_rise.len(), 2);
        assert_eq!(from_rise.first().expect("r").event, RiseTransEvent::Rise);
        assert_eq!(from_rise.get(1).expect("s").event, RiseTransEvent::Set);
        assert!((from_rise.first().expect("r").jd_ut1 - t_rise).abs() < 2.0e-8);
        assert!((from_rise.get(1).expect("s").jd_ut1 - t_set).abs() < 1.0e-7);
    }

    // 16. [Pass 5 P2] Ambiguous fast meridian crossing (EarthMoonBarycenter with |ΔHA| > 90°
    //     in 30 min) must still be found when extending range from <0.01d to >0.01d.
    let obs_50 = Observer::new(50.0, 0.0, 0.0).expect("obs50");
    for test_eng in [&eng, &moshier_eng] {
        let short_emb = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_50,
                TimeInput::from_ut1_jd(2_460_677.062_5),
                TimeInput::from_ut1_jd(2_460_677.068),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("short emb transit");
        let wide_emb = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_50,
                TimeInput::from_ut1_jd(2_460_677.062_5),
                TimeInput::from_ut1_jd(2_460_677.082_5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("wide emb transit");
        assert_eq!(short_emb.len(), 1);
        assert_eq!(wide_emb.len(), 1, "extended EMB range missed transit");
        assert!(
            (short_emb.first().expect("s").jd_ut1 - wide_emb.first().expect("w").jd_ut1).abs()
                < 1.0e-7
        );
    }

    // 17. [Pass 5 P3] Illinois interpolation candidate must stay clamped inside `[a, b]` so
    //     range searches right at the Moshier coverage boundary never step 1 ULP out of coverage.
    let end_cov = 2_816_787.448_786_153;
    let obs_eq_90 = Observer::new(0.0, 90.0, 0.0).expect("eq90");
    let boundary_hits = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_eq_90,
            TimeInput::from_ut1_jd(end_cov - 0.02),
            TimeInput::from_ut1_jd(end_cov),
            &[RiseTransEvent::Rise],
            RiseTransOptions {
                custom_horizon_alt_deg: Some(-17.206_838_339_911_364),
                ..RiseTransOptions::default()
            },
        )
        .expect("Moshier coverage boundary rise_trans_in_range must not step out of bounds");
    assert!(!boundary_hits.is_empty());
    assert!(boundary_hits.iter().all(|h| h.jd_ut1 <= end_cov));

    // 18. [Pass 6 P2] Grazing custom-horizon pair must localize the interior peak so Rise and
    //     Set never collapse onto the same crossing.
    let opts_grazing_lon = RiseTransOptions {
        custom_horizon_alt_deg: Some(15.538_513_312_862_486),
        ..RiseTransOptions::default()
    };
    let lon_grazing = eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_lon,
            TimeInput::from_ut1_jd(2_460_676.993),
            TimeInput::from_ut1_jd(2_460_677.013),
            &[RiseTransEvent::Rise, RiseTransEvent::Set],
            opts_grazing_lon,
        )
        .expect("lon custom grazing");
    assert_eq!(lon_grazing.len(), 2, "expected distinct rise & set: {lon_grazing:?}");
    assert_eq!(lon_grazing.first().expect("r").event, RiseTransEvent::Rise);
    assert_eq!(lon_grazing.get(1).expect("s").event, RiseTransEvent::Set);
    assert!(
        lon_grazing.get(1).expect("s").jd_ut1 - lon_grazing.first().expect("r").jd_ut1 > 3.0e-3,
        "Rise and Set collapsed onto same crossing: {lon_grazing:?}"
    );

    // 19. [Pass 6 P2] Near-singular EMB upper transit requiring >8 bisection depths.
    let obs_emb_4872 = Observer::new(48.72, 0.0, 0.0).expect("obs4872");
    for test_eng in [&eng, &moshier_eng] {
        let short_4872 = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_emb_4872,
                TimeInput::from_ut1_jd(2_460_677.062_5),
                TimeInput::from_ut1_jd(2_460_677.068_5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("emb 48.72 short");
        let wide_4872 = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_emb_4872,
                TimeInput::from_ut1_jd(2_460_677.062_5),
                TimeInput::from_ut1_jd(2_460_677.082_5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("emb 48.72 wide");
        assert_eq!(short_4872.len(), 1);
        assert_eq!(wide_4872.len(), 1, "missed near-singular EMB transit");
        assert!(
            (short_4872.first().expect("s").jd_ut1 - wide_4872.first().expect("w").jd_ut1).abs()
                < 1.0e-7
        );
    }

    // 20. [Pass 6 P3] EarthMoonBarycenter grazing dip at custom horizon -89° must not be pruned.
    let obs_m6 = Observer::new(-6.0, 0.0, 0.0).expect("m6");
    let opts_m89 = RiseTransOptions {
        custom_horizon_alt_deg: Some(-89.0),
        ..RiseTransOptions::default()
    };
    for test_eng in [&eng, &moshier_eng] {
        let emb_dip = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_m6,
                TimeInput::from_ut1_jd(2_460_695.696),
                TimeInput::from_ut1_jd(2_460_695.717),
                &[RiseTransEvent::Rise, RiseTransEvent::Set],
                opts_m89,
            )
            .expect("emb -89 deg dip");
        assert_eq!(emb_dip.len(), 2, "EMB -89° dip missed: {emb_dip:?}");
        assert_eq!(emb_dip.first().expect("s").event, RiseTransEvent::Set);
        assert_eq!(emb_dip.get(1).expect("r").event, RiseTransEvent::Rise);
    }

    // 21. [Pass 6 P3] Fast EMB upper transit reused as inclusive lower bound (~0.000154° residual).
    let obs_488 = Observer::new(48.8, 0.0, 0.0).expect("obs488");
    for test_eng in [&eng, &moshier_eng] {
        let emb_hits = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_488,
                TimeInput::from_ut1_jd(2_460_677.062_5),
                TimeInput::from_ut1_jd(2_460_677.082_5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("emb 48.8");
        assert_eq!(emb_hits.len(), 1);
        let t_emb = emb_hits.first().expect("hit").jd_ut1;
        let reused = test_eng
            .rise_trans_in_range(
                BodyId::Planet(PlanetId::EarthMoonBarycenter),
                obs_488,
                TimeInput::from_ut1_jd(t_emb),
                TimeInput::from_ut1_jd(2_460_677.082_5),
                &[RiseTransEvent::UpperTransit],
                RiseTransOptions::default(),
            )
            .expect("emb 48.8 inclusive start reuse");
        assert_eq!(
            reused.len(),
            1,
            "fast EMB transit missed when reused as inclusive lower bound {t_emb}"
        );
        assert!((reused.first().expect("r").jd_ut1 - t_emb).abs() < 2.0e-8);
    }

    // 22. [Pass 7 P2] Closely spaced sub-second zenith crossings (0.156s apart): reusing Rise
    //     as inclusive lower bound must return BOTH Rise and Set.
    let obs_zenith_tight = Observer::new(-22.955_6, 0.0, 0.0).expect("zenith tight");
    let opts_zenith_tight = RiseTransOptions {
        custom_horizon_alt_deg: Some(89.999_7),
        ..RiseTransOptions::default()
    };
    let tight_pair = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_zenith_tight,
            TimeInput::from_ut1_jd(2_460_676.99),
            TimeInput::from_ut1_jd(2_460_677.01),
            &[RiseTransEvent::Rise, RiseTransEvent::Set],
            opts_zenith_tight,
        )
        .expect("sub-second zenith pair");
    assert_eq!(tight_pair.len(), 2);
    let t_z_rise = tight_pair.first().expect("r").jd_ut1;
    let t_z_set = tight_pair.get(1).expect("s").jd_ut1;
    let from_z_rise = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_zenith_tight,
            TimeInput::from_ut1_jd(t_z_rise),
            TimeInput::from_ut1_jd(2_460_677.01),
            &[RiseTransEvent::Rise, RiseTransEvent::Set],
            opts_zenith_tight,
        )
        .expect("sub-second zenith from rise");
    assert_eq!(
        from_z_rise.len(),
        2,
        "missed inclusive start on 0.156s zenith peak: {from_z_rise:?}"
    );
    assert!((from_z_rise.first().expect("r").jd_ut1 - t_z_rise).abs() < 2.0e-8);
    assert!((from_z_rise.get(1).expect("s").jd_ut1 - t_z_set).abs() < 1.0e-7);

    // 23. [Pass 7 P2] Slow polar star 86s outside the range must NOT be admitted by raw angular tol.
    let obs_npole = Observer::new(90.0, 0.0, 0.0).expect("npole");
    let sirius_out = moshier_eng
        .rise_trans_in_range(
            BodyId::FixedStar(HipId(32349)),
            obs_npole,
            TimeInput::from_ut1_jd(2_460_757.965_496),
            TimeInput::from_ut1_jd(2_460_757.975_496),
            &[RiseTransEvent::Set],
            RiseTransOptions {
                custom_horizon_alt_deg: Some(-16.753_583_2),
                ..RiseTransOptions::default()
            },
        )
        .expect("sirius pole out-of-range");
    assert!(
        sirius_out.is_empty(),
        "out-of-range slow polar star crossing falsely admitted: {sirius_out:?}"
    );

    // 24. [Pass 7 P2] Ultra-shallow polar solstice grazing peak (~5e-10° tall, ~70s wide) must
    //     refine both crossings to time precision rather than snapping to the peak.
    let pole_solstice = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_npole,
            TimeInput::from_ut1_jd(2_460_847.6),
            TimeInput::from_ut1_jd(2_460_847.62),
            &[RiseTransEvent::Rise, RiseTransEvent::Set],
            RiseTransOptions {
                custom_horizon_alt_deg: Some(23.436_238_962),
                ..RiseTransOptions::default()
            },
        )
        .expect("polar solstice shallow grazing");
    assert_eq!(pole_solstice.len(), 2);
    let pole_dur_s = (pole_solstice.get(1).expect("s").jd_ut1
        - pole_solstice.first().expect("r").jd_ut1)
        * 86_400.0;
    assert!(
        (pole_dur_s - 70.0).abs() < 5.0,
        "expected ~70s polar solstice duration, got {pole_dur_s:.2}s ({pole_solstice:?})"
    );

    // 25. [Pass 7 P3] Ordinary horizon crossing near upper bound must preserve bit-for-bit
    //     bracket parity with single `rise_trans`.
    let obs_67 = Observer::new(67.0, 4.5, 0.0).expect("obs67");
    let ord_start = 2_460_676.5;
    let ord_end = 2_460_676.943_515_5;
    let ord_single = moshier_eng
        .rise_trans(
            BodyId::Planet(PlanetId::Sun),
            obs_67,
            ord_start,
            RiseTransEvent::Rise,
            RiseTransOptions {
                max_search_days: ord_end - ord_start,
                ..RiseTransOptions::default()
            },
        )
        .expect("ord single")
        .expect("ord single some");
    let ord_range = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_67,
            TimeInput::from_ut1_jd(ord_start),
            TimeInput::from_ut1_jd(ord_end),
            &[RiseTransEvent::Rise],
            RiseTransOptions::default(),
        )
        .expect("ord range");
    assert_eq!(ord_range.len(), 1);
    assert_eq!(
        ord_range.first().expect("r").jd_ut1.to_bits(),
        ord_single.to_bits(),
        "ordinary crossing near upper bound must match single rise_trans bit-for-bit"
    );

    // 26. [Pass 8 P2] Shallow sign-changing polar solstice bracket must refine by time rather
    //     than stopping 20s late at `|fb| < 1e-9°`.
    let pole_narrow = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::Sun),
            obs_npole,
            TimeInput::from_ut1_jd(2_460_847.605),
            TimeInput::from_ut1_jd(2_460_847.612),
            &[RiseTransEvent::Rise],
            RiseTransOptions {
                custom_horizon_alt_deg: Some(23.436_238_962),
                ..RiseTransOptions::default()
            },
        )
        .expect("polar solstice narrow bracket");
    assert_eq!(pole_narrow.len(), 1);
    assert!(
        (pole_narrow.first().expect("r").jd_ut1 - pole_solstice.first().expect("r").jd_ut1).abs()
            < 1.0e-7,
        "narrow polar bracket stopped early: {:?} vs {:?}",
        pole_narrow,
        pole_solstice
    );

    // 27. [Pass 8 P2] Distant MinorPlanet (Sedna, ~900 AU light time) near Moshier lower edge
    //     must preserve OutOfCoverage parity between unfiltered heliacal and SweAdapter::heliacal_ut.
    #[cfg(feature = "swe-compat")]
    {
        let swe_mosh = SweAdapter::new(Arc::new(Engine::new_moshier(EngineConfig::default())));
        let sedna_res = swe_mosh.heliacal_ut(
            625_313.5,
            [0.0, 0.0, 0.0],
            [1013.25, 15.0, 40.0, 0.25],
            [36.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            "Sedna",
            SE_HELIACAL_RISING,
            SEFLG_MOSEPH as i32,
        );
        assert!(
            matches!(sedna_res, Err(EphemerisError::OutOfCoverage { .. })),
            "Sedna near Moshier coverage boundary must preserve OutOfCoverage: {sedna_res:?}"
        );
    }

    // 28. [Pass 8 P3] Near-singular EMB upper transit with 15.69° residual within 1e-8d must
    //     remain reusable as inclusive lower bound via tan(HA) extrapolation.
    let obs_emb_sing = Observer::new(48.715_72, 0.0, 0.0).expect("obs_emb_sing");
    let emb_sing = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::EarthMoonBarycenter),
            obs_emb_sing,
            TimeInput::from_ut1_jd(2_460_677.062_5),
            TimeInput::from_ut1_jd(2_460_677.182_5),
            &[RiseTransEvent::UpperTransit],
            RiseTransOptions::default(),
        )
        .expect("emb singular");
    assert_eq!(emb_sing.len(), 1);
    let t_emb_sing = emb_sing.first().expect("h").jd_ut1;
    let emb_sing_reused = moshier_eng
        .rise_trans_in_range(
            BodyId::Planet(PlanetId::EarthMoonBarycenter),
            obs_emb_sing,
            TimeInput::from_ut1_jd(t_emb_sing),
            TimeInput::from_ut1_jd(2_460_677.182_5),
            &[RiseTransEvent::UpperTransit],
            RiseTransOptions::default(),
        )
        .expect("emb singular reuse");
    assert_eq!(
        emb_sing_reused.len(),
        1,
        "near-singular EMB transit missed on inclusive start reuse {t_emb_sing}"
    );
    assert!((emb_sing_reused.first().expect("h").jd_ut1 - t_emb_sing).abs() < 2.0e-8);
}
