import unittest
from gridpulse_engine.dga_diagnostics import (
    SUBSTATION_PRESETS,
    classify_duval_triangle_3_fluid,
    classify_duval_triangle_1,
    classify_duval_triangle_4,
    classify_duval_triangle_5,
    compute_duval_pentagon_centroid,
    classify_duval_pentagon_1,
    classify_iec_60599_ratios,
    classify_rogers_ratios,
    calculate_chendong_dp,
    calculate_gassing_rate_regression,
    solve_ieee_c57_91_dynamic_load_cycle,
    calculate_ieee_c57_91_aging,
    evaluate_transformer_dga,
)


class TestVoltPulseDGADiagnostics(unittest.TestCase):
    def test_ieee_c57_104_status_1_healthy(self):
        preset = SUBSTATION_PRESETS["case5_normal_healthy"]
        res = evaluate_transformer_dga(
            gases_ppm=preset["gases_ppm"],
            age_band=preset["age_band"],
            o2_n2_regime=preset["o2_n2_regime"],
            fluid_type=preset["fluid_type"],
            furan_2fal_ppm=preset["furan_2fal_ppm"],
            moisture_ppm=preset["moisture_ppm"],
            bdv_kv=preset["bdv_kv"],
        )
        self.assertEqual(res["ieee_status"], 1)
        self.assertEqual(res["severity"], "PASS")
        self.assertGreaterEqual(res["health_index"], 85.0)

    def test_ieee_c57_104_status_3_acetylene_arcing(self):
        preset = SUBSTATION_PRESETS["case2_d2_high_energy_arcing"]
        res = evaluate_transformer_dga(
            gases_ppm=preset["gases_ppm"],
            age_band=preset["age_band"],
            o2_n2_regime=preset["o2_n2_regime"],
            fluid_type=preset["fluid_type"],
            furan_2fal_ppm=preset["furan_2fal_ppm"],
            moisture_ppm=preset["moisture_ppm"],
            bdv_kv=preset["bdv_kv"],
        )
        self.assertEqual(res["ieee_status"], 3)
        self.assertIn("C2H2", res["exceeded_table2"])
        self.assertEqual(res["duval_triangle_1"]["zone"], "D2")
        self.assertEqual(res["duval_pentagon_1"]["zone"], "D2")

    def test_duval_triangle_1_4_5_classifiers(self):
        t1 = classify_duval_triangle_1(ch4=220.0, c2h4=950.0, c2h2=5.0)
        self.assertEqual(t1["zone"], "T3")

        t4 = classify_duval_triangle_4(h2=920.0, ch4=88.0, c2h6=4.0)
        self.assertEqual(t4["zone"], "PD")

        t5 = classify_duval_triangle_5(ch4=220.0, c2h4=950.0, c2h6=110.0)
        self.assertEqual(t5["zone"], "T3-H")

    def test_duval_triangle_3_alternative_fluids(self):
        # At %C2H4 = 34.3%, mineral oil is T2 (>=20%), while FR3 Natural Ester is T1 (<43%)
        t_min = classify_duval_triangle_3_fluid(195.0, 102.0, 0.2, fluid_type="mineral_oil")
        t_fr3 = classify_duval_triangle_3_fluid(195.0, 102.0, 0.2, fluid_type="natural_ester_fr3")
        self.assertEqual(t_min["zone"], "T2")
        self.assertEqual(t_fr3["zone"], "T1")

    def test_duval_pentagon_single_gas_and_arc_in_paper(self):
        # 100% H2 sample should converge to Cx=0.0, Cy=33.33 -> PD or S top axis
        cx, cy, _, _ = compute_duval_pentagon_centroid(500.0, 0.0, 0.0, 0.0, 0.0)
        self.assertAlmostEqual(cx, 0.0, places=1)
        self.assertAlmostEqual(cy, 33.33, places=1)

        # Arc-in-paper D2-P sub-zone check (centroid inside D2-P polygon around (6.0, 9.5))
        p_arc = classify_duval_pentagon_1(h2=240.0, c2h6=20.0, ch4=95.0, c2h4=190.0, c2h2=210.0)
        self.assertIn(p_arc["zone"], ("D1", "D2"))
        self.assertIn("D", p_arc["pentagon2_subtype"])

    def test_iec_60599_and_rogers_ratios(self):
        iec = classify_iec_60599_ratios(h2=540.0, ch4=140.0, c2h6=35.0, c2h4=210.0, c2h2=150.0)
        self.assertEqual(iec["code"], "D2")
        rog = classify_rogers_ratios(h2=540.0, ch4=140.0, c2h6=35.0, c2h4=210.0, c2h2=150.0)
        self.assertIn("Arcing", rog["diagnosis"])

    def test_cellulose_aging_chendong_dp(self):
        # At 2-FAL = 1.0 ppm, log10(1.0) = 0 -> DP = 1.51 / 0.0035 = 431.4
        res = calculate_chendong_dp(furan_2fal_ppm=1.0, co_ppm=650.0, co2_ppm=4550.0)
        self.assertAlmostEqual(res["dp_chendong"], 431.4, places=1)
        self.assertAlmostEqual(res["co2_co_ratio"], 7.0, places=2)

    def test_gassing_rate_ols_regression(self):
        samples = [
            {"day": 0.0, "H2": 40.0, "CH4": 30.0, "C2H6": 25.0, "C2H4": 20.0, "C2H2": 0.0, "CO": 250.0, "CO2": 2100.0},
            {"day": 30.0, "H2": 85.0, "CH4": 55.0, "C2H6": 32.0, "C2H4": 48.0, "C2H2": 4.0, "CO": 310.0, "CO2": 2600.0},
            {"day": 60.0, "H2": 150.0, "CH4": 90.0, "C2H6": 40.0, "C2H4": 95.0, "C2H2": 12.0, "CO": 390.0, "CO2": 3300.0},
        ]
        res = calculate_gassing_rate_regression(samples, o2_n2_regime="le_0.2")
        self.assertTrue(res["active_gassing_detected"])
        self.assertIn("H2", res["rate_breaches"])
        self.assertIn("C2H2", res["delta_breaches"])

    def test_ieee_c57_91_dynamic_load_and_aging(self):
        loads = [0.65, 0.70, 0.85, 1.00, 1.15, 1.25, 1.10, 0.85]
        ambs = [28.0, 29.0, 31.0, 34.0, 37.0, 38.0, 35.0, 30.0]
        res = solve_ieee_c57_91_dynamic_load_cycle(loads, ambs)
        self.assertGreater(res["peak_hotspot_c"], 110.0)
        self.assertGreater(res["peak_faa"], 1.0)
        self.assertEqual(len(res["hotspot_series_c"]), 8)



    def test_v3_monte_carlo_dga_uncertainty(self):
        from gridpulse_engine.dga_diagnostics import run_monte_carlo_dga_uncertainty
        gases = {"H2": 540.0, "CH4": 140.0, "C2H6": 35.0, "C2H4": 210.0, "C2H2": 165.0, "CO": 680.0, "CO2": 2900.0}
        res = run_monte_carlo_dga_uncertainty(gases, fluid_type="mineral_oil", sigma_pct=8.0, n_samples=500)
        self.assertEqual(res["n_samples"], 500)
        self.assertEqual(res["dominant_triangle_zone"], "D2")
        self.assertEqual(res["dominant_pentagon_zone"], "D2")
        self.assertGreater(res["boundary_stability_confidence_pct"], 50.0)
        self.assertEqual(len(res["triangle_cloud_sample"]), 120)

    def test_v3_duval_triangle_2_oltc_and_stenestam(self):
        from gridpulse_engine.dga_diagnostics import classify_duval_triangle_2_oltc
        # Normal OLTC switching: high C2H2 (>77%), low C2H4 (<23%)
        res_n = classify_duval_triangle_2_oltc(ch4=15.0, c2h4=25.0, c2h2=220.0, c2h6=5.0)
        self.assertEqual(res_n["zone"], "N")
        self.assertLess(res_n["stenestam_ratio"], 0.5)

        # Severe contact coking T3 in OLTC: %C2H4 >= 50%, %C2H2 < 15%
        res_t3 = classify_duval_triangle_2_oltc(ch4=120.0, c2h4=380.0, c2h2=25.0, c2h6=60.0)
        self.assertEqual(res_t3["zone"], "T3")
        self.assertGreaterEqual(res_t3["stenestam_ratio"], 2.0)

    def test_v3_acoustic_pd_tdoa_triangulation(self):
        from gridpulse_engine.dga_diagnostics import triangulate_acoustic_pd_tdoa
        import math
        sensors = [(0.0, 0.5, 1.0), (6.0, 0.5, 1.0), (3.0, 3.2, 2.0), (3.0, 0.0, 3.8)]
        true_src = (1.5, 1.6, 1.9)  # Near Phase A winding
        v_oil = 1413.0 - 3.6 * (65.0 - 20.0)  # 1251.0 m/s
        t_ms = [math.dist(true_src, s) / (v_oil / 1000.0) for s in sensors]
        res = triangulate_acoustic_pd_tdoa(sensors, t_ms, oil_temp_c=65.0, tank_dims_m=(6.0, 3.2, 4.0))
        self.assertAlmostEqual(res["fault_x_m"], true_src[0], places=1)
        self.assertAlmostEqual(res["fault_y_m"], true_src[1], places=1)
        self.assertAlmostEqual(res["fault_z_m"], true_src[2], places=1)
        self.assertLess(res["tdoa_rmse_m"], 0.05)

    def test_v3_ostwald_and_oommen_bubbling_margin(self):
        from gridpulse_engine.dga_diagnostics import compute_ostwald_and_bubbling_margin
        gases = {"H2": 180.0, "CH4": 220.0, "C2H6": 110.0, "C2H4": 950.0, "C2H2": 5.0, "CO": 420.0, "CO2": 3360.0}
        res = compute_ostwald_and_bubbling_margin(
            gases, oil_temp_c=75.0, headspace_ratio=0.08, paper_moisture_pct=2.5, dp_value=380.0, peak_hotspot_c=128.0
        )
        self.assertGreater(res["ostwald_partitioning"]["H2"]["headspace_corrected_ppm"], 300.0)
        self.assertLess(res["effective_bubble_inception_temp_c"], 145.0)
        self.assertIn("bubbling_safety_margin_c", res)

    def test_v3_substation_n_minus_1_dispatch_and_weibull_var(self):
        from gridpulse_engine.dga_diagnostics import optimize_substation_n_minus_1_dispatch
        tx_bank = [
            {"transformer_id": "TX-1 (Faulted D2)", "mva_rating": 315.0, "health_index": 24.0, "age_years": 22.0, "t_bubble_c": 126.0, "ambient_c": 36.0, "replacement_cost_usd": 4500000.0},
            {"transformer_id": "TX-2 (Healthy)", "mva_rating": 315.0, "health_index": 91.0, "age_years": 9.0, "t_bubble_c": 146.0, "ambient_c": 36.0, "replacement_cost_usd": 4500000.0},
            {"transformer_id": "TX-3 (Healthy)", "mva_rating": 315.0, "health_index": 88.0, "age_years": 11.0, "t_bubble_c": 144.0, "ambient_c": 36.0, "replacement_cost_usd": 4500000.0},
        ]
        res = optimize_substation_n_minus_1_dispatch(total_station_load_mva=630.0, transformers=tx_bank)
        self.assertEqual(len(res["dispatch_table"]), 3)
        # Faulted TX-1 should be derated significantly below equal load (0.667 p.u.)
        self.assertLess(res["dispatch_table"][0]["optimal_load_pu"], 0.50)
        self.assertGreater(res["total_fleet_var_usd"], 100000.0)


if __name__ == "__main__":
    unittest.main()
