"""
Core mathematical & geometric engine for VoltPulse DGA v2.0 (Phase 4 Upgraded):
1. IEEE Std C57.104-2019 Table 1 (90th percentile), Table 2 (95th percentile),
   Table 3 (consecutive sample delta), and Table 4 (OLS linear regression ppm/year gassing rate)
2. Classical Duval Triangle 1 (Mineral Oil) + Duval Triangle 3 for Alternative Dielectric Fluids
   (FR3 Natural Ester, Midel 7131 Synthetic Ester, Silicone Oil) per Duval (2008) IEEE EIM 24(6)
3. Duval Triangle 4 (H2, CH4, C2H6) & Duval Triangle 5 (CH4, C2H4, C2H6) subtype classifiers
4. Duval Pentagon 1 & 2 (H2, C2H6, CH4, C2H4, C2H2) exact polygon centroid (Cx, Cy),
   ray-casting classifier, and 2022/2023 Arc-in-Paper (D1-P, D2-P) vs Arc-in-Oil (D1-H, D2-H) subzones
   Source: MDPI Electronics 2024, 13(7), 1338 (https://www.mdpi.com/2079-9292/13/7/1338)
5. IEC 60599 & Rogers Ratio 3-ratio diagnostic codes (C2H2/C2H4, CH4/H2, C2H4/C2H6)
6. Cellulose Insulation Degree of Polymerization (Chendong 2-FAL formula & CO2/CO ratio)
7. IEEE Std C57.91-2011 Clause 5 & Clause 7 Dynamic Per-Unit Load K(t) Top-Oil & Hot-Spot Differential Solver
   Source: Amperis IEEE C57.91 Reference (https://amperis.com/en/resources/tools/transformer-loading-hot-spot-calculator/)
"""
from __future__ import annotations
import hashlib
import json
import math
from typing import Dict, List, Tuple, Any, Optional

IEEE_C57_104_TABLE1: Dict[str, Dict[str, Dict[str, float]]] = {
    "le_0.2": {
        "1_9":     {"H2": 75.0,  "CH4": 45.0,  "C2H6": 30.0,  "C2H4": 20.0, "C2H2": 1.0, "CO": 900.0, "CO2": 5000.0},
        "10_30":   {"H2": 75.0,  "CH4": 90.0,  "C2H6": 90.0,  "C2H4": 50.0, "C2H2": 1.0, "CO": 900.0, "CO2": 10000.0},
        "gt_30":   {"H2": 100.0, "CH4": 110.0, "C2H6": 150.0, "C2H4": 90.0, "C2H2": 1.0, "CO": 900.0, "CO2": 10000.0},
        "unknown": {"H2": 80.0,  "CH4": 90.0,  "C2H6": 90.0,  "C2H4": 50.0, "C2H2": 1.0, "CO": 900.0, "CO2": 9000.0},
    },
    "gt_0.2": {
        "1_9":     {"H2": 40.0,  "CH4": 20.0,  "C2H6": 15.0,  "C2H4": 25.0, "C2H2": 2.0, "CO": 500.0, "CO2": 3500.0},
        "10_30":   {"H2": 40.0,  "CH4": 20.0,  "C2H6": 15.0,  "C2H4": 50.0, "C2H2": 2.0, "CO": 500.0, "CO2": 5000.0},
        "gt_30":   {"H2": 40.0,  "CH4": 20.0,  "C2H6": 15.0,  "C2H4": 60.0, "C2H2": 2.0, "CO": 500.0, "CO2": 5500.0},
        "unknown": {"H2": 40.0,  "CH4": 20.0,  "C2H6": 15.0,  "C2H4": 50.0, "C2H2": 2.0, "CO": 500.0, "CO2": 5000.0},
    },
}

IEEE_C57_104_TABLE2: Dict[str, Dict[str, Dict[str, float]]] = {
    "le_0.2": {
        "1_9":     {"H2": 200.0, "CH4": 100.0, "C2H6": 70.0,  "C2H4": 40.0,  "C2H2": 2.0, "CO": 1100.0, "CO2": 7000.0},
        "10_30":   {"H2": 200.0, "CH4": 150.0, "C2H6": 175.0, "C2H4": 95.0,  "C2H2": 2.0, "CO": 1100.0, "CO2": 14000.0},
        "gt_30":   {"H2": 200.0, "CH4": 200.0, "C2H6": 250.0, "C2H4": 175.0, "C2H2": 4.0, "CO": 1100.0, "CO2": 14000.0},
        "unknown": {"H2": 200.0, "CH4": 150.0, "C2H6": 175.0, "C2H4": 100.0, "C2H2": 2.0, "CO": 1100.0, "CO2": 12500.0},
    },
    "gt_0.2": {
        "1_9":     {"H2": 90.0,  "CH4": 50.0,  "C2H6": 40.0,  "C2H4": 60.0,  "C2H2": 7.0, "CO": 600.0,  "CO2": 5000.0},
        "10_30":   {"H2": 90.0,  "CH4": 60.0,  "C2H6": 40.0,  "C2H4": 100.0, "C2H2": 7.0, "CO": 600.0,  "CO2": 7000.0},
        "gt_30":   {"H2": 90.0,  "CH4": 60.0,  "C2H6": 40.0,  "C2H4": 125.0, "C2H2": 7.0, "CO": 600.0,  "CO2": 8000.0},
        "unknown": {"H2": 90.0,  "CH4": 60.0,  "C2H6": 40.0,  "C2H4": 100.0, "C2H2": 7.0, "CO": 600.0,  "CO2": 7000.0},
    },
}

# IEEE C57.104-2019 Table 3 (Maximum allowable delta between consecutive lab DGA samples, ppm)
IEEE_C57_104_TABLE3_DELTA: Dict[str, Dict[str, float]] = {
    "le_0.2": {"H2": 40.0, "CH4": 30.0, "C2H6": 25.0, "C2H4": 20.0, "C2H2": 0.5, "CO": 250.0, "CO2": 2500.0},
    "gt_0.2": {"H2": 25.0, "CH4": 15.0, "C2H6": 10.0, "C2H4": 20.0, "C2H2": 0.5, "CO": 175.0, "CO2": 1750.0},
}

# IEEE C57.104-2019 Table 4 / IEC 60599 Table 5 (95th percentile annual gassing rate, ppm/year)
IEEE_C57_104_TABLE4_RATE: Dict[str, Dict[str, float]] = {
    "le_0.2": {"H2": 50.0, "CH4": 35.0, "C2H6": 35.0, "C2H4": 30.0, "C2H2": 0.5, "CO": 350.0, "CO2": 3500.0},
    "gt_0.2": {"H2": 35.0, "CH4": 20.0, "C2H6": 15.0, "C2H4": 30.0, "C2H2": 0.5, "CO": 250.0, "CO2": 2500.0},
}

# Duval Triangle 1 (Mineral Oil) vs Duval Triangle 3 (Alternative Dielectric Fluids: FR3, Midel 7131, Silicone)
# Source: Duval (2008), IEEE Electrical Insulation Magazine 24(6), 22-29
DIELECTRIC_FLUID_SPECS: Dict[str, Dict[str, Any]] = {
    "mineral_oil": {
        "id": "mineral_oil",
        "name": "Mineral Insulating Oil (Duval Triangle 1 — IEEE C57.104)",
        "t1_t2_c2h4": 20.0,
        "t2_t3_c2h4": 50.0,
        "d1_d2_c2h4": 23.0,
        "dt_d2_c2h4": 40.0,
    },
    "natural_ester_fr3": {
        "id": "natural_ester_fr3",
        "name": "Natural Ester — FR3 / Envirotemp (Duval Triangle 3 — Soybean/Vegetable)",
        "t1_t2_c2h4": 43.0,
        "t2_t3_c2h4": 63.0,
        "d1_d2_c2h4": 26.0,
        "dt_d2_c2h4": 52.0,
    },
    "synthetic_ester_midel": {
        "id": "synthetic_ester_midel",
        "name": "Synthetic Ester — Midel 7131 (Duval Triangle 3 — Pentaerythritol)",
        "t1_t2_c2h4": 39.0,
        "t2_t3_c2h4": 68.0,
        "d1_d2_c2h4": 25.0,
        "dt_d2_c2h4": 50.0,
    },
    "silicone_fluid": {
        "id": "silicone_fluid",
        "name": "Silicone Dielectric Fluid — PDMS (Duval Triangle 3)",
        "t1_t2_c2h4": 16.0,
        "t2_t3_c2h4": 46.0,
        "d1_d2_c2h4": 9.0,
        "dt_d2_c2h4": 30.0,
    },
}

FAULT_DESCRIPTIONS: Dict[str, str] = {
    "PD": "Corona Partial Discharge in gas-filled voids or paper delaminations (low-energy ionization).",
    "D1": "Low-Energy Electrical Discharge (sparking, treeing, or capacitive tracking).",
    "D2": "High-Energy Electrical Discharge (power follow-through arcing, winding short, or lead flashover).",
    "T1": "Low-Temperature Thermal Fault (< 300°C — overloaded windings, stray flux, or blocked cooling ducts).",
    "T2": "Medium-Temperature Thermal Fault (300°C to 700°C — circulating core currents, defective contacts, or bad joints).",
    "T3": "High-Temperature Thermal Fault (> 700°C — severe localized core lamination short or structural steel overheating).",
    "DT": "Mixed Thermal & Electrical Fault (simultaneous overheating and electrical discharge / tap-changer contamination).",
    "S":  "Stray Gassing of mineral oil at temperatures < 200°C (non-fault chemical outgassing).",
    "O":  "Overheating < 250°C without carbonization of cellulose paper insulation.",
    "C":  "Thermal Fault with probable Carbonization of solid cellulose paper insulation (> 300°C).",
}

PENTAGON_ZONES: Dict[str, List[Tuple[float, float]]] = {
    "PD": [(0.0, 24.5), (0.0, 33.0), (-1.0, 33.0), (-1.0, 24.5)],
    "D1": [(0.0, 40.0), (38.0, 12.4), (32.0, -6.0), (4.0, 16.0), (0.0, 1.5)],
    "D2": [(4.0, 16.0), (32.0, -6.0), (24.0, -30.0), (-1.0, -2.0), (0.0, 1.5)],
    "T3": [(24.0, -30.0), (-1.0, -2.0), (-6.0, -4.0), (1.0, -32.4), (23.5, -32.4)],
    "T2": [(1.0, -32.4), (-6.0, -4.0), (-22.5, -32.4)],
    "T1": [(-22.5, -32.4), (-6.0, -4.0), (-1.0, -2.0), (0.0, 1.5), (-35.0, 3.0), (-23.5, -32.4)],
    "S":  [(-35.0, 3.0), (0.0, 1.5), (0.0, 24.5), (-1.0, 24.5), (-1.0, 33.0), (0.0, 33.0), (0.0, 40.0), (-38.0, 12.4)],
}

# 2022/2023 Duval Pentagon 2 Arc-in-Paper (D1-P, D2-P) polygons from MDPI Electronics 2024, 13(7), 1338
PENTAGON_ARC_PAPER_ZONES: Dict[str, List[Tuple[float, float]]] = {
    "D1-P": [(0.0, 1.5), (0.0, 19.74), (10.19, 17.14), (11.03, 10.56), (4.0, 16.0), (0.97, 4.84)],
    "D2-P": [(4.0, 16.0), (11.03, 10.56), (10.12, 7.25), (0.97, 4.84)],
}

SUBSTATION_PRESETS: Dict[str, Dict[str, Any]] = {
    "case1_t3_hotspot": {
        "id": "case1_t3_hotspot",
        "name": "1. T3 Severe Core/Oil Overheating (>700°C — 120 MVA, 220 kV GSU)",
        "transformer_id": "TX-GSU-220KV-01",
        "mva_rating": 120.0,
        "kv_rating": 220.0,
        "age_band": "1_9",
        "o2_n2_regime": "le_0.2",
        "fluid_type": "mineral_oil",
        "gases_ppm": {"H2": 180.0, "CH4": 220.0, "C2H6": 110.0, "C2H4": 950.0, "C2H2": 5.0, "CO": 420.0, "CO2": 3360.0},
        "furan_2fal_ppm": 0.18,
        "moisture_ppm": 12.0,
        "bdv_kv": 68.0,
        "description": "PAS DGA Case Study 1: 120 MVA, 220 kV unit with severe ethylene surge (950 ppm, %C2H4 = 80.9%) indicating T3 thermal fault >700°C in oil without paper carbonization (CO2/CO = 8.0).",
    },
    "case2_d2_high_energy_arcing": {
        "id": "case2_d2_high_energy_arcing",
        "name": "2. D2 High-Energy Winding Arcing (250 MVA, 400 kV Autotransformer)",
        "transformer_id": "TX-AUTO-400KV-04",
        "mva_rating": 250.0,
        "kv_rating": 400.0,
        "age_band": "10_30",
        "o2_n2_regime": "le_0.2",
        "fluid_type": "mineral_oil",
        "gases_ppm": {"H2": 540.0, "CH4": 140.0, "C2H6": 35.0, "C2H4": 210.0, "C2H2": 165.0, "CO": 680.0, "CO2": 2900.0},
        "furan_2fal_ppm": 0.65,
        "moisture_ppm": 18.0,
        "bdv_kv": 46.0,
        "description": "High-energy arcing (C2H2 = 115 ppm, %C2H2 = 24.7%, %C2H4 = 45.2%) with Buchholz alarm risk; maps to D2 in both Duval Triangle 1 and Duval Pentagon 1.",
    },
    "case3_pd_corona": {
        "id": "case3_pd_corona",
        "name": "3. PD Corona Partial Discharge in Voids (150 MVA, 138 kV Substation)",
        "transformer_id": "TX-SUB-138KV-09",
        "mva_rating": 150.0,
        "kv_rating": 138.0,
        "age_band": "10_30",
        "o2_n2_regime": "le_0.2",
        "fluid_type": "mineral_oil",
        "gases_ppm": {"H2": 920.0, "CH4": 88.0, "C2H6": 14.0, "C2H4": 1.0, "C2H2": 0.2, "CO": 410.0, "CO2": 3200.0},
        "furan_2fal_ppm": 0.12,
        "moisture_ppm": 24.0,
        "bdv_kv": 54.0,
        "description": "Hydrogen-dominated gassing (H2 = 920 ppm, CH4/H2 < 0.1, %CH4 = 98.7% in Triangle 1) characteristic of low-energy partial discharge in gas-filled paper voids.",
    },
    "case4_t1_paper_carbonization": {
        "id": "case4_t1_paper_carbonization",
        "name": "4. T1/T2 Paper Insulation Overheating & Furan Aging (60 MVA, 110 kV)",
        "transformer_id": "TX-DIST-110KV-12",
        "mva_rating": 60.0,
        "kv_rating": 110.0,
        "age_band": "gt_30",
        "o2_n2_regime": "gt_0.2",
        "fluid_type": "mineral_oil",
        "gases_ppm": {"H2": 135.0, "CH4": 260.0, "C2H6": 185.0, "C2H4": 75.0, "C2H2": 0.5, "CO": 1150.0, "CO2": 11800.0},
        "furan_2fal_ppm": 2.45,
        "moisture_ppm": 31.0,
        "bdv_kv": 42.0,
        "description": "Aged >30-year free-breathing transformer with elevated methane/ethane, high CO (1150 ppm) & CO2 (11,800 ppm), and 2.45 ppm 2-FAL indicating severe cellulose depolymerization (DP < 330).",
    },
    "case5_normal_healthy": {
        "id": "case5_normal_healthy",
        "name": "5. Healthy Baseline Operation — IEEE Status 1 (187 MVA, 230 kV)",
        "transformer_id": "TX-GRID-230KV-02",
        "mva_rating": 187.0,
        "kv_rating": 230.0,
        "age_band": "1_9",
        "o2_n2_regime": "le_0.2",
        "fluid_type": "mineral_oil",
        "gases_ppm": {"H2": 28.0, "CH4": 19.0, "C2H6": 12.0, "C2H4": 8.0, "C2H2": 0.1, "CO": 310.0, "CO2": 2400.0},
        "furan_2fal_ppm": 0.04,
        "moisture_ppm": 8.0,
        "bdv_kv": 74.0,
        "description": "All 7 dissolved gases well below IEEE C57.104-2019 Table 1 (90th percentile) limits; cellulose DP > 800 and dielectric breakdown voltage 74 kV.",
    },
    "case6_ester_fr3_t1_vs_t2": {
        "id": "case6_ester_fr3_t1_vs_t2",
        "name": "6. Natural Ester (FR3) Wind Farm Step-Up Transformer (%C2H4 = 34%)",
        "transformer_id": "TX-WIND-FR3-34KV",
        "mva_rating": 45.0,
        "kv_rating": 34.5,
        "age_band": "1_9",
        "o2_n2_regime": "le_0.2",
        "fluid_type": "natural_ester_fr3",
        "gases_ppm": {"H2": 65.0, "CH4": 195.0, "C2H6": 140.0, "C2H4": 102.0, "C2H2": 0.2, "CO": 390.0, "CO2": 3100.0},
        "furan_2fal_ppm": 0.08,
        "moisture_ppm": 45.0,
        "bdv_kv": 66.0,
        "description": "At %C2H4 = 34.3%, Mineral Oil Triangle 1 would falsely flag T2 (300–700°C), whereas Natural Ester FR3 Duval Triangle 3 (T1/T2 boundary = 43% C2H4) correctly identifies low-temperature T1 (<300°C).",
    },
}


def classify_duval_triangle_3_fluid(
    ch4: float, c2h4: float, c2h2: float, fluid_type: str = "mineral_oil"
) -> Dict[str, Any]:
    """
    Classifies a DGA sample using Classical Duval Triangle 1 (mineral_oil) or
    Duval Triangle 3 for non-mineral alternative fluids (natural_ester_fr3, synthetic_ester_midel, silicone_fluid)
    per Duval (2008), IEEE Electrical Insulation Magazine 24(6), 22-29.
    """
    spec = DIELECTRIC_FLUID_SPECS.get(fluid_type, DIELECTRIC_FLUID_SPECS["mineral_oil"])
    total = max(float(ch4) + float(c2h4) + float(c2h2), 1e-9)
    p_ch4 = (float(ch4) / total) * 100.0
    p_c2h4 = (float(c2h4) / total) * 100.0
    p_c2h2 = (float(c2h2) / total) * 100.0

    t1_t2 = spec["t1_t2_c2h4"]
    t2_t3 = spec["t2_t3_c2h4"]
    d1_d2 = spec["d1_d2_c2h4"]
    dt_d2 = spec["dt_d2_c2h4"]

    if p_ch4 >= 98.0:
        zone = "PD"
    elif p_c2h2 < 4.0 and p_c2h4 < t1_t2:
        zone = "T1"
    elif p_c2h2 < 4.0 and t1_t2 <= p_c2h4 < t2_t3:
        zone = "T2"
    elif p_c2h2 < 15.0 and p_c2h4 >= t2_t3:
        zone = "T3"
    elif p_c2h4 < d1_d2 and p_c2h2 >= 13.0:
        zone = "D1"
    elif (d1_d2 <= p_c2h4 < dt_d2 and 13.0 <= p_c2h2 < 29.0) or (p_c2h4 >= d1_d2 and p_c2h2 >= 29.0):
        zone = "D2"
    else:
        zone = "DT"

    x_2d = p_c2h4 + 0.5 * p_ch4
    y_2d = (math.sqrt(3.0) / 2.0) * p_ch4

    return {
        "fluid_type": fluid_type,
        "fluid_name": spec["name"],
        "zone": zone,
        "description": FAULT_DESCRIPTIONS.get(zone, ""),
        "pct_ch4": round(p_ch4, 2),
        "pct_c2h4": round(p_c2h4, 2),
        "pct_c2h2": round(p_c2h2, 2),
        "x_2d": round(x_2d, 2),
        "y_2d": round(y_2d, 2),
        "boundaries": spec,
    }


def classify_duval_triangle_1(ch4: float, c2h4: float, c2h2: float) -> Dict[str, Any]:
    return classify_duval_triangle_3_fluid(ch4, c2h4, c2h2, fluid_type="mineral_oil")


def classify_duval_triangle_4(h2: float, ch4: float, c2h6: float) -> Dict[str, Any]:
    total = max(float(h2) + float(ch4) + float(c2h6), 1e-9)
    p_h2 = (float(h2) / total) * 100.0
    p_ch4 = (float(ch4) / total) * 100.0
    p_c2h6 = (float(c2h6) / total) * 100.0

    if 2.0 <= p_ch4 <= 15.0 and p_c2h6 <= 1.0 and p_h2 >= 84.0:
        zone = "PD"
    elif p_c2h6 >= 46.0 and p_h2 <= 9.0:
        zone = "O"
    elif (p_ch4 >= 36.0 and p_c2h6 <= 24.0) or (p_ch4 >= 47.0 and p_c2h6 <= 30.0):
        zone = "C"
    else:
        zone = "S"

    return {
        "zone": zone,
        "description": FAULT_DESCRIPTIONS.get(zone, ""),
        "pct_h2": round(p_h2, 2),
        "pct_ch4": round(p_ch4, 2),
        "pct_c2h6": round(p_c2h6, 2),
    }


def classify_duval_triangle_5(ch4: float, c2h4: float, c2h6: float) -> Dict[str, Any]:
    total = max(float(ch4) + float(c2h4) + float(c2h6), 1e-9)
    p_ch4 = (float(ch4) / total) * 100.0
    p_c2h4 = (float(c2h4) / total) * 100.0
    p_c2h6 = (float(c2h6) / total) * 100.0

    if p_c2h4 < 10.0:
        zone = "O" if p_c2h6 >= 15.0 else "S"
    elif p_c2h4 >= 70.0 and p_c2h6 <= 14.0:
        zone = "T3-H"
    elif 10.0 <= p_c2h4 < 70.0 and p_c2h6 <= 30.0:
        zone = "C"
    else:
        zone = "T2/T3"

    return {
        "zone": zone,
        "pct_ch4": round(p_ch4, 2),
        "pct_c2h4": round(p_c2h4, 2),
        "pct_c2h6": round(p_c2h6, 2),
    }


def _point_in_polygon(x: float, y: float, poly: List[Tuple[float, float]]) -> bool:
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        intersect = ((yi > y) != (yj > y)) and (
            x < (xj - xi) * (y - yi) / ((yj - yi) if abs(yj - yi) > 1e-12 else 1e-12) + xi
        )
        if intersect:
            inside = not inside
        j = i
    return inside


def compute_duval_pentagon_centroid(
    h2: float, c2h6: float, ch4: float, c2h4: float, c2h2: float
) -> Tuple[float, float, List[Tuple[float, float]], Dict[str, float]]:
    raw_gases = [float(h2), float(c2h6), float(ch4), float(c2h4), float(c2h2)]
    gases = [max(g, 1e-5) for g in raw_gases]
    total = max(sum(gases), 1e-9)
    pcts = [(g / total) * 100.0 for g in gases]
    angles_deg = [90.0, 162.0, 234.0, 306.0, 18.0]

    vertices: List[Tuple[float, float]] = []
    for p, ang in zip(pcts, angles_deg):
        rad = math.radians(ang)
        vertices.append((p * math.cos(rad), p * math.sin(rad)))

    area_sum = 0.0
    cx_sum = 0.0
    cy_sum = 0.0
    for i in range(5):
        x0, y0 = vertices[i]
        x1, y1 = vertices[(i + 1) % 5]
        cross = x0 * y1 - x1 * y0
        area_sum += cross
        cx_sum += (x0 + x1) * cross
        cy_sum += (y0 + y1) * cross

    area = 0.5 * area_sum
    if abs(area) < 1e-7:
        cx = sum(v[0] for v in vertices) / 5.0
        cy = sum(v[1] for v in vertices) / 5.0
    else:
        cx = cx_sum / (6.0 * area)
        cy = cy_sum / (6.0 * area)

    pct_map = {
        "H2": round(pcts[0], 2),
        "C2H6": round(pcts[1], 2),
        "CH4": round(pcts[2], 2),
        "C2H4": round(pcts[3], 2),
        "C2H2": round(pcts[4], 2),
    }
    return round(cx, 2), round(cy, 2), [(round(vx, 2), round(vy, 2)) for vx, vy in vertices], pct_map


def classify_duval_pentagon_1(
    h2: float, c2h6: float, ch4: float, c2h4: float, c2h2: float
) -> Dict[str, Any]:
    cx, cy, vertices, pct_map = compute_duval_pentagon_centroid(h2, c2h6, ch4, c2h4, c2h2)

    matched_zone = None
    for zone_name in ["PD", "D1", "D2", "T3", "T2", "T1", "S"]:
        if _point_in_polygon(cx, cy, PENTAGON_ZONES[zone_name]):
            matched_zone = zone_name
            break

    if matched_zone is None:
        min_dist = float("inf")
        for zone_name, poly in PENTAGON_ZONES.items():
            zx = sum(p[0] for p in poly) / len(poly)
            zy = sum(p[1] for p in poly) / len(poly)
            d = math.hypot(cx - zx, cy - zy)
            if d < min_dist:
                min_dist = d
                matched_zone = zone_name

    pentagon2_subtype = matched_zone
    if matched_zone in ("T1", "T2", "T3"):
        c_poly = [(2.5, -32.0), (-3.5, -3.0), (-11.0, -8.0), (-21.5, -32.0)]
        t3h_poly = [(24.0, -30.0), (-1.0, -2.0), (-3.5, -3.0), (2.5, -32.0)]
        if _point_in_polygon(cx, cy, c_poly):
            pentagon2_subtype = f"{matched_zone}-C (Paper Carbonization Risk)"
        elif _point_in_polygon(cx, cy, t3h_poly):
            pentagon2_subtype = "T3-H (Hot-Spot in Oil Only)"
        else:
            pentagon2_subtype = f"{matched_zone}-O (Overheating without Carbonization)"
    elif matched_zone == "D1":
        if _point_in_polygon(cx, cy, PENTAGON_ARC_PAPER_ZONES["D1-P"]):
            pentagon2_subtype = "D1-P (Low-Energy Arcing in Paper Insulation)"
        else:
            pentagon2_subtype = "D1-H (Low-Energy Discharge in Oil)"
    elif matched_zone == "D2":
        if _point_in_polygon(cx, cy, PENTAGON_ARC_PAPER_ZONES["D2-P"]):
            pentagon2_subtype = "D2-P (CRITICAL High-Energy Arcing in Paper Winding)"
        else:
            pentagon2_subtype = "D2-H (High-Energy Arcing in Bulk Oil)"

    return {
        "zone": matched_zone,
        "pentagon2_subtype": pentagon2_subtype,
        "description": FAULT_DESCRIPTIONS.get(matched_zone, ""),
        "cx": cx,
        "cy": cy,
        "vertices": vertices,
        "percentages": pct_map,
    }


def classify_iec_60599_ratios(
    h2: float, ch4: float, c2h6: float, c2h4: float, c2h2: float
) -> Dict[str, Any]:
    r1 = float(c2h2) / max(float(c2h4), 0.01)
    r2 = float(ch4) / max(float(h2), 0.01)
    r3 = float(c2h4) / max(float(c2h6), 0.01)

    if r1 < 0.1 and r2 < 0.1 and r3 < 0.2:
        code = "PD"
        label = "Partial Discharge (PD)"
    elif r1 > 1.0 and 0.1 <= r2 <= 0.5 and r3 > 1.0:
        code = "D1"
        label = "Low-Energy Discharge (D1)"
    elif 0.6 <= r1 <= 2.5 and 0.1 <= r2 <= 1.0 and r3 > 2.0:
        code = "D2"
        label = "High-Energy Discharge / Arcing (D2)"
    elif r1 < 0.1 and r2 > 1.0 and r3 < 1.0:
        code = "T1"
        label = "Thermal Fault < 300°C (T1)"
    elif r1 < 0.1 and r2 > 1.0 and 1.0 <= r3 <= 4.0:
        code = "T2"
        label = "Thermal Fault 300°C–700°C (T2)"
    elif r1 < 0.2 and r2 > 1.0 and r3 > 4.0:
        code = "T3"
        label = "Thermal Fault > 700°C (T3)"
    else:
        code = "UNRESOLVED"
        label = "Ratio Combination Outside Standard IEC 60599 Table (Use Duval Triangle/Pentagon)"

    return {
        "r1_c2h2_c2h4": round(r1, 3),
        "r2_ch4_h2": round(r2, 3),
        "r3_c2h4_c2h6": round(r3, 3),
        "code": code,
        "label": label,
    }


def classify_rogers_ratios(
    h2: float, ch4: float, c2h6: float, c2h4: float, c2h2: float
) -> Dict[str, Any]:
    r1 = float(c2h2) / max(float(c2h4), 0.01)
    r2 = float(ch4) / max(float(h2), 0.01)
    r5 = float(c2h4) / max(float(c2h6), 0.01)

    if r1 < 0.1 and 0.1 < r2 < 1.0 and r5 < 1.0:
        fault = "Normal Insulation Deterioration"
    elif r1 < 0.1 and r2 < 0.1 and r5 < 1.0:
        fault = "Low-Energy Partial Discharge (PD)"
    elif 0.1 <= r1 <= 3.0 and 0.1 <= r2 <= 1.0 and r5 > 3.0:
        fault = "High-Energy Arcing (D2)"
    elif r1 < 0.1 and 0.1 < r2 < 1.0 and 1.0 <= r5 <= 3.0:
        fault = "Low-Temperature Thermal Overload < 150°C"
    elif r1 < 0.1 and r2 >= 1.0 and 1.0 <= r5 <= 3.0:
        fault = "Medium Thermal Fault 150°C–700°C (T1/T2)"
    elif r1 < 0.1 and r2 >= 1.0 and r5 > 3.0:
        fault = "High-Temperature Thermal Fault > 700°C (T3)"
    else:
        fault = "Unresolved / Mixed Multi-Mechanism Ratio"

    return {
        "r1": round(r1, 3),
        "r2": round(r2, 3),
        "r5": round(r5, 3),
        "diagnosis": fault,
    }


def calculate_chendong_dp(
    furan_2fal_ppm: float, co_ppm: float, co2_ppm: float
) -> Dict[str, Any]:
    fal = max(float(furan_2fal_ppm), 0.005)
    dp_chendong = (1.51 - math.log10(fal)) / 0.0035
    dp_chendong = max(150.0, min(1200.0, dp_chendong))
    dp_depablo = 7100.0 / (8.88 + fal)
    remaining_life_pct = max(0.0, min(100.0, ((dp_chendong - 200.0) / (1000.0 - 200.0)) * 100.0))

    co2_co_ratio = float(co2_ppm) / max(float(co_ppm), 1.0)
    if co2_co_ratio < 3.0 and co_ppm > 500.0:
        cellulose_state = "CRITICAL: Severe Cellulose Carbonization (CO2/CO < 3.0)"
    elif co2_co_ratio > 10.0 and co2_ppm > 10000.0:
        cellulose_state = "WARNING: Thermal Cellulose Oxidation > 160°C (CO2/CO > 10 with CO2 > 10,000 ppm)"
    elif dp_chendong < 250.0:
        cellulose_state = "CRITICAL: End-of-Life Brittle Paper Insulation (DP < 250)"
    elif dp_chendong < 450.0:
        cellulose_state = "MODERATE AGING: Accelerated Paper Depolymerization (250 <= DP < 450)"
    else:
        cellulose_state = "HEALTHY: Intact Cellulose Polymer Chains (DP >= 450)"

    return {
        "furan_2fal_ppm": round(float(furan_2fal_ppm), 3),
        "dp_chendong": round(dp_chendong, 1),
        "dp_depablo": round(dp_depablo, 1),
        "remaining_paper_life_pct": round(remaining_life_pct, 1),
        "co2_co_ratio": round(co2_co_ratio, 2),
        "cellulose_condition": cellulose_state,
    }


def calculate_gassing_rate_regression(
    samples: List[Dict[str, Any]],
    o2_n2_regime: str = "le_0.2",
) -> Dict[str, Any]:
    """
    Evaluates IEEE Std C57.104-2019 Table 3 (consecutive sample delta) and Table 4
    (multi-point Ordinary Least Squares linear regression gassing rate in ppm/year).
    Each entry in `samples` has {"day": float, "H2": ..., "CH4": ..., "C2H6": ..., "C2H4": ..., "C2H2": ..., "CO": ..., "CO2": ...}.
    """
    if len(samples) < 2:
        raise ValueError("At least 2 historical DGA samples are required for delta/rate calculation.")

    sorted_s = sorted(samples, key=lambda x: float(x.get("day", 0.0)))
    n = len(sorted_s)
    days = [float(s["day"]) for s in sorted_s]
    years = [d / 365.0 for d in days]
    mean_y = sum(years) / n
    denom_y = sum((y - mean_y) ** 2 for y in years)

    t3_limits = IEEE_C57_104_TABLE3_DELTA.get(o2_n2_regime, IEEE_C57_104_TABLE3_DELTA["le_0.2"])
    t4_limits = IEEE_C57_104_TABLE4_RATE.get(o2_n2_regime, IEEE_C57_104_TABLE4_RATE["le_0.2"])

    gas_keys = ["H2", "CH4", "C2H6", "C2H4", "C2H2", "CO", "CO2"]
    rates_per_gas: Dict[str, Dict[str, Any]] = {}
    delta_breaches: List[str] = []
    rate_breaches: List[str] = []

    for g in gas_keys:
        vals = [float(s.get(g, 0.0)) for s in sorted_s]
        last_delta = vals[-1] - vals[-2]
        mean_v = sum(vals) / n
        if denom_y > 1e-12:
            slope_ppm_yr = sum((y - mean_y) * (v - mean_v) for y, v in zip(years, vals)) / denom_y
        else:
            slope_ppm_yr = 0.0

        d_lim = t3_limits[g]
        r_lim = t4_limits[g]
        d_exceed = last_delta > d_lim
        r_exceed = slope_ppm_yr > r_lim
        if d_exceed:
            delta_breaches.append(g)
        if r_exceed:
            rate_breaches.append(g)

        rates_per_gas[g] = {
            "latest_ppm": round(vals[-1], 2),
            "last_delta_ppm": round(last_delta, 2),
            "table3_delta_limit": d_lim,
            "delta_exceeded": d_exceed,
            "ols_rate_ppm_year": round(slope_ppm_yr, 2),
            "table4_rate_limit": r_lim,
            "rate_exceeded": r_exceed,
        }

    return {
        "sample_count": n,
        "span_days": round(days[-1] - days[0], 1),
        "delta_breaches": delta_breaches,
        "rate_breaches": rate_breaches,
        "active_gassing_detected": bool(delta_breaches or rate_breaches),
        "per_gas": rates_per_gas,
    }


def solve_ieee_c57_91_dynamic_load_cycle(
    load_pu_24h: List[float],
    ambient_c_24h: Optional[List[float]] = None,
    delta_theta_to_r: float = 36.0,
    delta_theta_h_r: float = 28.6,
    loss_ratio_r: float = 4.87,
    tau_to_hours: float = 3.5,
    insulation_rise_class: int = 65,
    normal_life_hours: float = 180000.0,
) -> Dict[str, Any]:
    """
    Solves the 24-hour IEEE Std C57.91-2011 Clause 7 / Annex C transient thermal equations
    from per-unit load K(t) and ambient temperature Theta_A(t):
      Ultimate top-oil rise: Delta_Theta_TO,U = Delta_Theta_TO,R * ((K^2 * R + 1) / (R + 1))^n
      Transient step: Delta_Theta_TO(t) = Delta_Theta_TO,i + (Delta_Theta_TO,U - Delta_Theta_TO,i) * (1 - exp(-dt / tau_TO))
      Winding hot-spot rise: Delta_Theta_H = Delta_Theta_H,R * K^(2m)
      Total Hot-Spot Temp: Theta_H(t) = Theta_A(t) + Delta_Theta_TO(t) + Delta_Theta_H(t)
    Default parameters match the IEEE C57.91 Annex C 187 MVA OA/FOA/FOA benchmark transformer.
    """
    if not load_pu_24h:
        raise ValueError("load_pu_24h cannot be empty.")

    n = len(load_pu_24h)
    amb = ambient_c_24h if (ambient_c_24h and len(ambient_c_24h) == n) else [30.0] * n
    dt_h = 1.0

    # Initialize top-oil rise from steady-state at first load point and iterate twice so 24h cycle closes on itself per Annex C
    k0 = float(load_pu_24h[0])
    dto = delta_theta_to_r * (((k0 * k0 * loss_ratio_r + 1.0) / (loss_ratio_r + 1.0)) ** 1.0)

    top_oil_c: List[float] = []
    hotspot_c: List[float] = []
    for _pass in range(2):
        top_oil_c = []
        hotspot_c = []
        for k_val, ta in zip(load_pu_24h, amb):
            k = max(0.0, float(k_val))
            dto_u = delta_theta_to_r * (((k * k * loss_ratio_r + 1.0) / (loss_ratio_r + 1.0)) ** 1.0)
            dto = dto + (dto_u - dto) * (1.0 - math.exp(-dt_h / max(tau_to_hours, 0.1)))
            dh = delta_theta_h_r * (k ** 1.6)
            to_temp = float(ta) + dto
            hs_temp = to_temp + dh
            top_oil_c.append(round(to_temp, 2))
            hotspot_c.append(round(hs_temp, 2))

    aging = calculate_ieee_c57_91_aging(
        hotspot_c,
        durations_hours=[dt_h] * n,
        insulation_rise_class=insulation_rise_class,
        normal_life_hours=normal_life_hours,
    )
    aging["top_oil_series_c"] = top_oil_c
    aging["hotspot_series_c"] = hotspot_c
    aging["peak_top_oil_c"] = round(max(top_oil_c), 2)
    return aging


def calculate_ieee_c57_91_aging(
    hotspot_temps_c: List[float],
    durations_hours: Optional[List[float]] = None,
    insulation_rise_class: int = 65,
    normal_life_hours: float = 180000.0,
) -> Dict[str, Any]:
    if not hotspot_temps_c:
        raise ValueError("Hot-spot temperature array cannot be empty.")

    n = len(hotspot_temps_c)
    weights = durations_hours if (durations_hours and len(durations_hours) == n) else [1.0] * n
    total_hours = sum(max(float(w), 1e-6) for w in weights)
    ref_kelvin = 383.0 if insulation_rise_class == 65 else 368.0

    faa_series: List[float] = []
    weighted_faa_sum = 0.0
    for theta_h, dt in zip(hotspot_temps_c, weights):
        faa = math.exp((15000.0 / ref_kelvin) - (15000.0 / (float(theta_h) + 273.0)))
        faa_series.append(round(faa, 4))
        weighted_faa_sum += faa * max(float(dt), 1e-6)

    feqa = weighted_faa_sum / total_hours
    equiv_aging_hours = feqa * total_hours
    loss_of_life_pct = (equiv_aging_hours * 100.0) / float(normal_life_hours)

    return {
        "insulation_rise_class": insulation_rise_class,
        "reference_temp_c": 110.0 if insulation_rise_class == 65 else 95.0,
        "normal_life_hours": normal_life_hours,
        "total_cycle_hours": round(total_hours, 2),
        "peak_hotspot_c": round(max(hotspot_temps_c), 2),
        "peak_faa": round(max(faa_series), 3),
        "feqa": round(feqa, 4),
        "equiv_aging_hours": round(equiv_aging_hours, 2),
        "equiv_aging_days": round(equiv_aging_hours / 24.0, 2),
        "loss_of_life_pct": round(loss_of_life_pct, 5),
        "faa_series": faa_series,
    }


def evaluate_transformer_dga(
    gases_ppm: Dict[str, float],
    age_band: str = "10_30",
    o2_n2_regime: str = "le_0.2",
    fluid_type: str = "mineral_oil",
    furan_2fal_ppm: float = 0.15,
    moisture_ppm: float = 12.0,
    bdv_kv: float = 65.0,
    hotspot_profile_c: Optional[List[float]] = None,
) -> Dict[str, Any]:
    t1_limits = IEEE_C57_104_TABLE1.get(o2_n2_regime, IEEE_C57_104_TABLE1["le_0.2"]).get(
        age_band, IEEE_C57_104_TABLE1["le_0.2"]["unknown"]
    )
    t2_limits = IEEE_C57_104_TABLE2.get(o2_n2_regime, IEEE_C57_104_TABLE2["le_0.2"]).get(
        age_band, IEEE_C57_104_TABLE2["le_0.2"]["unknown"]
    )

    h2 = float(gases_ppm.get("H2", 0.0))
    ch4 = float(gases_ppm.get("CH4", 0.0))
    c2h6 = float(gases_ppm.get("C2H6", 0.0))
    c2h4 = float(gases_ppm.get("C2H4", 0.0))
    c2h2 = float(gases_ppm.get("C2H2", 0.0))
    co = float(gases_ppm.get("CO", 0.0))
    co2 = float(gases_ppm.get("CO2", 0.0))

    tdcg = h2 + ch4 + c2h6 + c2h4 + c2h2 + co

    per_gas_status: Dict[str, Dict[str, Any]] = {}
    max_status = 1
    exceeded_table1: List[str] = []
    exceeded_table2: List[str] = []

    for g_name in ["H2", "CH4", "C2H6", "C2H4", "C2H2", "CO", "CO2"]:
        val = float(gases_ppm.get(g_name, 0.0))
        l1 = t1_limits[g_name]
        l2 = t2_limits[g_name]
        if val > l2:
            st = 3
            exceeded_table2.append(g_name)
        elif val > l1:
            st = 2
            exceeded_table1.append(g_name)
        else:
            st = 1
        max_status = max(max_status, st)
        per_gas_status[g_name] = {
            "ppm": round(val, 2),
            "table1_limit": l1,
            "table2_limit": l2,
            "multiple_of_table1": round(val / max(l1, 0.1), 2),
            "status": st,
        }

    tri1 = classify_duval_triangle_3_fluid(ch4, c2h4, c2h2, fluid_type=fluid_type)
    tri_mineral = classify_duval_triangle_1(ch4, c2h4, c2h2)
    tri4 = classify_duval_triangle_4(h2, ch4, c2h6)
    tri5 = classify_duval_triangle_5(ch4, c2h4, c2h6)
    pent1 = classify_duval_pentagon_1(h2, c2h6, ch4, c2h4, c2h2)
    iec_ratios = classify_iec_60599_ratios(h2, ch4, c2h6, c2h4, c2h2)
    rogers = classify_rogers_ratios(h2, ch4, c2h6, c2h4, c2h2)
    cellulose = calculate_chendong_dp(furan_2fal_ppm, co, co2)

    if hotspot_profile_c is None:
        hotspot_profile_c = [88.0, 92.0, 98.0, 110.0, 118.0, 124.0, 115.0, 96.0]
    thermal = calculate_ieee_c57_91_aging(hotspot_profile_c)

    dga_penalty = 0.0
    for g_name, info in per_gas_status.items():
        mult = info["multiple_of_table1"]
        if mult > 1.0:
            weight = 3.5 if g_name == "C2H2" else (2.0 if g_name in ("C2H4", "H2") else 1.2)
            dga_penalty += min(25.0, (mult - 1.0) * 6.0 * weight)
    dga_penalty = min(55.0, dga_penalty)

    dp_penalty = max(0.0, (800.0 - cellulose["dp_chendong"]) / 600.0 * 25.0)
    oil_penalty = max(0.0, (float(moisture_ppm) - 10.0) * 0.5) + max(0.0, (60.0 - float(bdv_kv)) * 0.4)
    health_index = max(5.0, min(100.0, 100.0 - dga_penalty - dp_penalty - oil_penalty))

    if max_status == 1 and health_index >= 85.0:
        overall_action = "IEEE STATUS 1 — NORMAL OPERATION (Routine 6–12 Month DGA)"
        severity = "PASS"
    elif max_status == 2 and c2h2 <= t2_limits["C2H2"]:
        overall_action = "IEEE STATUS 2 — INCREASED SURVEILLANCE (Resample Monthly & Monitor Trend)"
        severity = "ADVISORY"
    elif tri1["zone"] in ("D2", "DT") or pent1["zone"] == "D2" or c2h2 >= 10.0:
        overall_action = "IEEE STATUS 3 CRITICAL — HIGH-ENERGY ARCING (D2): Immediate De-Energization / Buchholz & Acoustic Inspection"
        severity = "CRITICAL"
    else:
        overall_action = f"IEEE STATUS 3 ALARM — ACTIVE FAULT ({tri1['zone']} / {pent1['pentagon2_subtype']}): Schedule Outage & Diagnostic Testing"
        severity = "WARNING_CRITICAL"

    manifest_hash = hashlib.sha256(
        json.dumps(
            {
                "gases": gases_ppm,
                "fluid": fluid_type,
                "status": max_status,
                "tri1": tri1["zone"],
                "pent1": pent1["zone"],
                "dp": cellulose["dp_chendong"],
                "hi": round(health_index, 1),
            },
            sort_keys=True,
        ).encode("utf-8")
    ).hexdigest()

    return {
        "ieee_status": max_status,
        "overall_action": overall_action,
        "severity": severity,
        "health_index": round(health_index, 1),
        "tdcg_ppm": round(tdcg, 1),
        "fluid_type": fluid_type,
        "exceeded_table1": exceeded_table1,
        "exceeded_table2": exceeded_table2,
        "per_gas_status": per_gas_status,
        "duval_triangle_1": tri1,
        "duval_triangle_mineral_ref": tri_mineral,
        "duval_triangle_4": tri4,
        "duval_triangle_5": tri5,
        "duval_pentagon_1": pent1,
        "iec_60599_ratios": iec_ratios,
        "rogers_ratios": rogers,
        "cellulose_dp": cellulose,
        "ieee_c57_91_thermal": thermal,
        "moisture_ppm": round(float(moisture_ppm), 1),
        "bdv_kv": round(float(bdv_kv), 1),
        "sha256_manifest": manifest_hash,
    }


# ==============================================================================
# GRIDPULSE DGA v3.0 — ENTERPRISE MULTI-PHYSICS & PROBABILISTIC MODULES
# ==============================================================================

# IEC 60567 / PAS DGA Ostwald Solubility Coefficients at 20°C and 50°C
# Source: https://pasdga.com/knowledge/dga-fundamentals/
OSTWALD_SOLUBILITY_COEFFS: Dict[str, Dict[str, float]] = {
    "H2":   {"k_20c": 0.050, "k_50c": 0.055},
    "CO":   {"k_20c": 0.121, "k_50c": 0.115},
    "CH4":  {"k_20c": 0.427, "k_50c": 0.392},
    "C2H6": {"k_20c": 2.170, "k_50c": 1.660},
    "C2H4": {"k_20c": 1.450, "k_50c": 1.140},
    "C2H2": {"k_20c": 1.150, "k_50c": 0.940},
    "CO2":  {"k_20c": 1.080, "k_50c": 0.880},
}


def run_monte_carlo_dga_uncertainty(
    gases_ppm: Dict[str, float],
    fluid_type: str = "mineral_oil",
    sigma_pct: float = 8.0,
    n_samples: int = 500,
    seed: int = 42,
) -> Dict[str, Any]:
    """
    Runs a deterministic 500-iteration Monte Carlo simulation over Gas Chromatography
    analytical repeatability/reproducibility uncertainty (+/- sigma_pct %, IEC 60567)
    using a deterministic Mulberry32 / LCG + Box-Muller Gaussian sampler.
    Computes empirical probability distributions over Duval Triangle 1/3 and Duval Pentagon 1/2
    zones and Shannon Entropy diagnostic confidence.
    """
    state = seed & 0xFFFFFFFF

    def rand_u01() -> float:
        nonlocal state
        state = (state + 0x6D2B79F5) & 0xFFFFFFFF
        t = state
        t = ((t ^ (t >> 15)) * (t | 1)) & 0xFFFFFFFF
        t ^= (t + ((t ^ (t >> 7)) * (t | 61))) & 0xFFFFFFFF
        return ((t ^ (t >> 14)) & 0xFFFFFFFF) / 4294967296.0

    def rand_normal() -> float:
        u1 = max(rand_u01(), 1e-9)
        u2 = rand_u01()
        return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)

    sigma_frac = max(0.005, float(sigma_pct) / 100.0)
    tri_counts: Dict[str, int] = {}
    pent_counts: Dict[str, int] = {}
    sub_counts: Dict[str, int] = {}
    tri_cloud: List[Tuple[float, float, str]] = []
    pent_cloud: List[Tuple[float, float, str]] = []

    h2_0 = max(float(gases_ppm.get("H2", 0.0)), 0.01)
    ch4_0 = max(float(gases_ppm.get("CH4", 0.0)), 0.01)
    c2h6_0 = max(float(gases_ppm.get("C2H6", 0.0)), 0.01)
    c2h4_0 = max(float(gases_ppm.get("C2H4", 0.0)), 0.01)
    c2h2_0 = max(float(gases_ppm.get("C2H2", 0.0)), 0.01)

    for i in range(n_samples):
        h2_s = max(0.001, h2_0 * (1.0 + sigma_frac * rand_normal()))
        ch4_s = max(0.001, ch4_0 * (1.0 + sigma_frac * rand_normal()))
        c2h6_s = max(0.001, c2h6_0 * (1.0 + sigma_frac * rand_normal()))
        c2h4_s = max(0.001, c2h4_0 * (1.0 + sigma_frac * rand_normal()))
        c2h2_s = max(0.001, c2h2_0 * (1.0 + sigma_frac * rand_normal()))

        t_res = classify_duval_triangle_3_fluid(ch4_s, c2h4_s, c2h2_s, fluid_type=fluid_type)
        p_res = classify_duval_pentagon_1(h2_s, c2h6_s, ch4_s, c2h4_s, c2h2_s)

        tz = t_res["zone"]
        pz = p_res["zone"]
        sz = p_res["pentagon2_subtype"].split(" ")[0]

        tri_counts[tz] = tri_counts.get(tz, 0) + 1
        pent_counts[pz] = pent_counts.get(pz, 0) + 1
        sub_counts[sz] = sub_counts.get(sz, 0) + 1

        if i < 120:
            tri_cloud.append((t_res["x_2d"], t_res["y_2d"], tz))
            pent_cloud.append((p_res["cx"], p_res["cy"], pz))

    tri_probs = {k: round((v / n_samples) * 100.0, 1) for k, v in sorted(tri_counts.items(), key=lambda x: -x[1])}
    pent_probs = {k: round((v / n_samples) * 100.0, 1) for k, v in sorted(pent_counts.items(), key=lambda x: -x[1])}
    sub_probs = {k: round((v / n_samples) * 100.0, 1) for k, v in sorted(sub_counts.items(), key=lambda x: -x[1])}

    # Normalized Shannon Entropy confidence (100% when 100% of samples fall in a single zone)
    entropy = 0.0
    for count in tri_counts.values():
        p = count / n_samples
        if p > 0:
            entropy -= p * math.log(p)
    max_entropy = math.log(7.0)
    confidence_pct = max(0.0, min(100.0, (1.0 - (entropy / max_entropy)) * 100.0))

    return {
        "n_samples": n_samples,
        "sigma_pct": round(float(sigma_pct), 1),
        "triangle_zone_probabilities_pct": tri_probs,
        "pentagon_zone_probabilities_pct": pent_probs,
        "pentagon2_subtype_probabilities_pct": sub_probs,
        "dominant_triangle_zone": next(iter(tri_probs.keys())),
        "dominant_pentagon_zone": next(iter(pent_probs.keys())),
        "boundary_stability_confidence_pct": round(confidence_pct, 1),
        "triangle_cloud_sample": tri_cloud,
        "pentagon_cloud_sample": pent_cloud,
    }


def classify_duval_triangle_2_oltc(
    ch4: float, c2h4: float, c2h2: float, c2h6: float = 0.0
) -> Dict[str, Any]:
    """
    Classifies On-Load Tap Changer (OLTC / LTC) compartment DGA using Duval Triangle 2
    per Duval (2008), IEEE Electrical Insulation Magazine 24(6), 22-29, and computes the
    IEEE Std C57.139-2015 Stenestam Ratio: SR = (CH4 + C2H4 + C2H6) / C2H2.
    Zones:
      - N:  Normal OLTC switching arc in oil (%C2H2 >= 60% and %CH4 < 19%, or %C2H2 >= 77% and %C2H4 < 23%)
      - X1: Mild contact overheating < 300°C (%C2H2 < 15% and %C2H4 < 23%)
      - T2: Moderate contact coking 300–700°C (%C2H2 < 15% and 23% <= %C2H4 < 50%)
      - T3: Severe contact coking > 700°C (%C2H2 < 15% and %C2H4 >= 50%)
      - X3: Developing coking T2/T3 mixed with normal switching arc N, or severe arcing D2 (15% <= %C2H2 < 77% and %C2H4 >= 23%)
      - D1: Abnormal sparking outside normal zone N
    """
    total = max(float(ch4) + float(c2h4) + float(c2h2), 1e-9)
    p_ch4 = (float(ch4) / total) * 100.0
    p_c2h4 = (float(c2h4) / total) * 100.0
    p_c2h2 = (float(c2h2) / total) * 100.0

    if (p_c2h2 >= 77.0 and p_c2h4 < 23.0) or (60.0 <= p_c2h2 < 77.0 and p_ch4 < 19.0 and p_c2h4 < 23.0):
        zone = "N"
        desc = "Normal OLTC Switching Operation in Oil (healthy diverter/selector contact arcing)."
        severity = "PASS"
    elif p_c2h2 < 15.0 and p_c2h4 < 23.0:
        zone = "X1"
        desc = "Mild Overheating < 300°C or Transition Resistor Anomaly in OLTC Compartment."
        severity = "ADVISORY"
    elif p_c2h2 < 15.0 and 23.0 <= p_c2h4 < 50.0:
        zone = "T2"
        desc = "Thermal Fault T2 (300–700°C): Moderate Pyrolytic Carbon Coking on Tap-Changer Contacts."
        severity = "WARNING_CRITICAL"
    elif p_c2h2 < 15.0 and p_c2h4 >= 50.0:
        zone = "T3"
        desc = "Severe Thermal Fault T3 (> 700°C): Runaway Contact Coking & High Contact Resistance."
        severity = "CRITICAL"
    elif 15.0 <= p_c2h2 < 77.0 and p_c2h4 >= 23.0:
        zone = "X3"
        desc = "Fault T2/T3 Coking in Progress Mixed with Normal Switching Gas (or High-Energy Arcing D2)."
        severity = "WARNING_CRITICAL"
    else:
        zone = "D1"
        desc = "Abnormal Low-Energy Sparking / Dielectric Tracking Outside Normal OLTC Zone N."
        severity = "WARNING_CRITICAL"

    stenestam_ratio = (float(ch4) + float(c2h4) + float(c2h6)) / max(float(c2h2), 0.1)
    if stenestam_ratio < 0.5:
        sr_status = "Normal Arcing Dominance (SR < 0.5)"
    elif stenestam_ratio < 2.0:
        sr_status = "Elevated Thermal/Coking Component (0.5 <= SR < 2.0)"
    else:
        sr_status = "CRITICAL Thermal Coking Dominance (SR >= 2.0 per IEEE C57.139)"

    x_2d = p_c2h4 + 0.5 * p_ch4
    y_2d = (math.sqrt(3.0) / 2.0) * p_ch4

    return {
        "zone": zone,
        "description": desc,
        "severity": severity,
        "pct_ch4": round(p_ch4, 2),
        "pct_c2h4": round(p_c2h4, 2),
        "pct_c2h2": round(p_c2h2, 2),
        "x_2d": round(x_2d, 2),
        "y_2d": round(y_2d, 2),
        "stenestam_ratio": round(stenestam_ratio, 3),
        "stenestam_status": sr_status,
    }


def triangulate_acoustic_pd_tdoa(
    sensor_coords_m: List[Tuple[float, float, float]],
    arrival_times_ms: List[float],
    oil_temp_c: float = 65.0,
    tank_dims_m: Tuple[float, float, float] = (6.0, 3.2, 4.0),
) -> Dict[str, Any]:
    """
    Solves 3D Acoustic Emission Partial Discharge (AE-PD) source localization inside a
    transformer tank per IEEE Std C57.127 using 4+ tank-wall piezoelectric sensors and
    iterative Gauss-Newton Time-Difference-of-Arrival (TDOA) non-linear least squares.
    Acoustic propagation velocity in transformer oil: v(T) = 1413.0 - 3.6 * (T - 20.0) m/s.
    """
    if len(sensor_coords_m) < 4 or len(arrival_times_ms) != len(sensor_coords_m):
        raise ValueError("At least 4 sensor coordinates and matching arrival times are required.")

    v_oil_m_s = max(1100.0, min(1550.0, 1413.0 - 3.6 * (float(oil_temp_c) - 20.0)))
    v_m_per_ms = v_oil_m_s / 1000.0

    lx, ly, lz = tank_dims_m
    x, y, z = lx * 0.5, ly * 0.5, lz * 0.5

    t0 = min(arrival_times_ms)
    idx0 = arrival_times_ms.index(t0)
    s0 = sensor_coords_m[idx0]
    obs_dd = [(arrival_times_ms[i] - t0) * v_m_per_ms for i in range(len(sensor_coords_m))]

    # Damped Gauss-Newton optimization over (x, y, z)
    for _iter in range(60):
        d0 = max(math.sqrt((x - s0[0]) ** 2 + (y - s0[1]) ** 2 + (z - s0[2]) ** 2), 1e-6)
        j_rows = []
        r_vec = []
        for i, si in enumerate(sensor_coords_m):
            if i == idx0:
                continue
            di = max(math.sqrt((x - si[0]) ** 2 + (y - si[1]) ** 2 + (z - si[2]) ** 2), 1e-6)
            pred_dd = di - d0
            r_vec.append(obs_dd[i] - pred_dd)
            jx = (x - si[0]) / di - (x - s0[0]) / d0
            jy = (y - si[1]) / di - (y - s0[1]) / d0
            jz = (z - si[2]) / di - (z - s0[2]) / d0
            j_rows.append((jx, jy, jz))

        # Solve 3x3 normal equations (J^T J + lambda I) delta = J^T r
        lam = 1e-3
        jtj = [[lam if r == c else 0.0 for c in range(3)] for r in range(3)]
        jtr = [0.0, 0.0, 0.0]
        for row, rv in zip(j_rows, r_vec):
            for r in range(3):
                jtr[r] += row[r] * rv
                for c in range(3):
                    jtj[r][c] += row[r] * row[c]

        # Cramer's rule / Gaussian elimination on 3x3
        det = (
            jtj[0][0] * (jtj[1][1] * jtj[2][2] - jtj[1][2] * jtj[2][1])
            - jtj[0][1] * (jtj[1][0] * jtj[2][2] - jtj[1][2] * jtj[2][0])
            + jtj[0][2] * (jtj[1][0] * jtj[2][1] - jtj[1][1] * jtj[2][0])
        )
        if abs(det) < 1e-12:
            break
        dx = (
            jtr[0] * (jtj[1][1] * jtj[2][2] - jtj[1][2] * jtj[2][1])
            - jtj[0][1] * (jtr[1] * jtj[2][2] - jtj[1][2] * jtr[2])
            + jtj[0][2] * (jtr[1] * jtj[2][1] - jtj[1][1] * jtr[2])
        ) / det
        dy = (
            jtj[0][0] * (jtr[1] * jtj[2][2] - jtj[1][2] * jtr[2])
            - jtr[0] * (jtj[1][0] * jtj[2][2] - jtj[1][2] * jtj[2][0])
            + jtj[0][2] * (jtj[1][0] * jtr[2] - jtr[1] * jtj[2][0])
        ) / det
        dz = (
            jtj[0][0] * (jtj[1][1] * jtr[2] - jtr[1] * jtj[2][1])
            - jtj[0][1] * (jtj[1][0] * jtr[2] - jtr[1] * jtj[2][0])
            + jtr[0] * (jtj[1][0] * jtj[2][1] - jtj[1][1] * jtj[2][0])
        ) / det

        x = max(0.05, min(lx - 0.05, x + 0.6 * dx))
        y = max(0.05, min(ly - 0.05, y + 0.6 * dy))
        z = max(0.05, min(lz - 0.05, z + 0.6 * dz))
        if math.hypot(dx, dy, dz) < 1e-4:
            break

    d0_f = math.sqrt((x - s0[0]) ** 2 + (y - s0[1]) ** 2 + (z - s0[2]) ** 2)
    res_sq = 0.0
    for i, si in enumerate(sensor_coords_m):
        di_f = math.sqrt((x - si[0]) ** 2 + (y - si[1]) ** 2 + (z - si[2]) ** 2)
        err_m = (di_f - d0_f) - obs_dd[i]
        res_sq += err_m * err_m
    rmse_m = math.sqrt(res_sq / max(1, len(sensor_coords_m) - 1))

    # Internal transformer structural component mapping
    structures = [
        ("Phase A HV/LV Winding & Electrostatic Shield", (lx * 0.25, ly * 0.50, lz * 0.48)),
        ("Phase B (Center Limb) HV/LV Winding & Core Window", (lx * 0.50, ly * 0.50, lz * 0.48)),
        ("Phase C HV/LV Winding & Regulating Winding", (lx * 0.75, ly * 0.50, lz * 0.48)),
        ("HV Bushing Turret & Condenser Shield", (lx * 0.50, ly * 0.50, lz * 0.88)),
        ("OLTC Diverter Compartment & Tap Leads", (lx * 0.88, ly * 0.50, lz * 0.55)),
    ]
    nearest_name = structures[0][0]
    nearest_dist = float("inf")
    for s_name, (sx, sy, sz) in structures:
        d = math.sqrt((x - sx) ** 2 + (y - sy) ** 2 + (z - sz) ** 2)
        if d < nearest_dist:
            nearest_dist = d
            nearest_name = s_name

    return {
        "fault_x_m": round(x, 3),
        "fault_y_m": round(y, 3),
        "fault_z_m": round(z, 3),
        "acoustic_velocity_m_s": round(v_oil_m_s, 1),
        "tdoa_rmse_m": round(rmse_m, 4),
        "identified_component": nearest_name,
        "component_distance_m": round(nearest_dist, 3),
    }


def compute_ostwald_and_bubbling_margin(
    gases_ppm: Dict[str, float],
    oil_temp_c: float = 75.0,
    headspace_ratio: float = 0.08,
    paper_moisture_pct: float = 2.2,
    dp_value: float = 480.0,
    peak_hotspot_c: float = 124.0,
    system_pressure_mmhg: float = 760.0,
) -> Dict[str, Any]:
    """
    1. Computes temperature-interpolated Ostwald solubility coefficients k_i(T) from IEC 60567
       (20°C and 50°C reference points) and calculates total equivalent dissolved gas concentration
       accounting for gas lost into a nitrogen headspace blanket (V_gas / V_oil = headspace_ratio):
         C_total = C_oil * (1 + headspace_ratio / k_i(T))
    2. Computes the Oommen & Lindgren / Przybylek Water-Vapor Bubble Inception Temperature (T_bubble)
       per IEEE Std C57.91 / IEC 60076-7:2018 and MDPI Energies 2023, 16(9), 3829:
         T_bubble_0 (°C) = 6996.7 / (22.454 + 1.4495 * ln(W_paper%) - ln(P_mmHg)) - 273.15
         DP degradation shift: Delta_T_DP = max(0, (600 - DP) / 600 * 14.0) °C
    """
    t_frac = (float(oil_temp_c) - 20.0) / 30.0
    ostwald_table: Dict[str, Dict[str, float]] = {}
    for g_name, coeffs in OSTWALD_SOLUBILITY_COEFFS.items():
        k20 = coeffs["k_20c"]
        k50 = coeffs["k_50c"]
        k_t = max(0.02, k20 + (k50 - k20) * t_frac)
        c_oil = float(gases_ppm.get(g_name, 0.0))
        partition_multiplier = 1.0 + (max(0.0, float(headspace_ratio)) / k_t)
        c_total_equiv = c_oil * partition_multiplier
        ostwald_table[g_name] = {
            "ostwald_k_at_temp": round(k_t, 4),
            "measured_oil_ppm": round(c_oil, 2),
            "headspace_corrected_ppm": round(c_total_equiv, 2),
            "headspace_loss_pct": round((1.0 - (1.0 / partition_multiplier)) * 100.0, 1),
        }

    w_pct = max(0.3, min(8.0, float(paper_moisture_pct)))
    p_mmhg = max(500.0, float(system_pressure_mmhg))
    t_bubble_oommen = (6996.7 / (22.454 + 1.4495 * math.log(w_pct) - math.log(p_mmhg))) - 273.15
    dp_penalty_c = max(0.0, ((600.0 - float(dp_value)) / 600.0) * 14.0)
    t_bubble_effective = round(t_bubble_oommen - dp_penalty_c, 1)
    margin_c = round(t_bubble_effective - float(peak_hotspot_c), 1)

    if margin_c <= 0.0:
        status = "CRITICAL BUBBLE EVOLUTION IMMINENT (Theta_H >= T_bubble: Dielectric Flashover Hazard)"
    elif margin_c < 10.0:
        status = "SEVERE WARNING: Bubbling Margin < 10°C (Curtail Load Immediately)"
    elif margin_c < 20.0:
        status = "CAUTION: Reduced Bubbling Margin (< 20°C)"
    else:
        status = "SAFE: Adequate Thermal Margin Below Bubble Inception Temperature"

    return {
        "oil_temp_c": round(float(oil_temp_c), 1),
        "headspace_ratio": round(float(headspace_ratio), 3),
        "ostwald_partitioning": ostwald_table,
        "paper_moisture_pct": round(w_pct, 2),
        "oommen_bit_fresh_paper_c": round(t_bubble_oommen, 1),
        "przybylek_dp_penalty_c": round(dp_penalty_c, 1),
        "effective_bubble_inception_temp_c": t_bubble_effective,
        "peak_hotspot_c": round(float(peak_hotspot_c), 1),
        "bubbling_safety_margin_c": margin_c,
        "bubbling_status": status,
    }


def optimize_substation_n_minus_1_dispatch(
    total_station_load_mva: float,
    transformers: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """
    Optimizes parallel substation bank MVA dispatch across N transformers to minimize
    aggregate IEEE C57.91 Arrhenius insulation aging and prevent bubble inception,
    while computing CIGRE TB 761 2-parameter Weibull failure probability and financial Value-at-Risk ($).
    """
    if not transformers:
        raise ValueError("Transformers list cannot be empty.")

    # Inverse health/thermal capacity weighting: healthy units with higher T_bubble and higher DP take higher PU load
    weights = []
    for tx in transformers:
        mva = float(tx.get("mva_rating", 100.0))
        hi = max(15.0, float(tx.get("health_index", 80.0)))
        t_bub = float(tx.get("t_bubble_c", 140.0))
        derating = max(0.35, min(1.15, (hi / 85.0) * ((t_bub - 90.0) / 50.0)))
        weights.append(mva * derating)

    w_sum = max(sum(weights), 1e-6)
    results = []
    total_equal_faa = 0.0
    total_opt_faa = 0.0
    total_var_usd = 0.0
    total_capacity_mva = sum(float(tx.get("mva_rating", 100.0)) for tx in transformers)

    for tx, w in zip(transformers, weights):
        mva = float(tx.get("mva_rating", 100.0))
        hi = float(tx.get("health_index", 80.0))
        age_yr = float(tx.get("age_years", 18.0))
        t_bub = float(tx.get("t_bubble_c", 140.0))
        ambient_c = float(tx.get("ambient_c", 34.0))
        repl_cost_usd = float(tx.get("replacement_cost_usd", 3200000.0))

        # Equal load sharing vs Health-aware optimal dispatch
        k_equal = (float(total_station_load_mva) * (mva / total_capacity_mva)) / mva
        opt_mva = float(total_station_load_mva) * (w / w_sum)
        k_opt = opt_mva / mva

        hs_equal = ambient_c + 36.0 * (((k_equal * k_equal * 4.87 + 1.0) / 5.87)) + 28.6 * (k_equal ** 1.6)
        hs_opt = ambient_c + 36.0 * (((k_opt * k_opt * 4.87 + 1.0) / 5.87)) + 28.6 * (k_opt ** 1.6)

        faa_equal = math.exp((15000.0 / 383.0) - (15000.0 / (hs_equal + 273.0)))
        faa_opt = math.exp((15000.0 / 383.0) - (15000.0 / (hs_opt + 273.0)))
        total_equal_faa += faa_equal
        total_opt_faa += faa_opt

        # CIGRE TB 761 Weibull failure probability over next 12 months adjusted by Health Index
        eta_eff = max(8.0, 42.0 * (hi / 100.0))
        beta = 3.4
        p_fail_1yr = 1.0 - math.exp(-(((age_yr + 1.0) / eta_eff) ** beta - ((age_yr / eta_eff) ** beta)))
        p_fail_1yr = max(0.002, min(0.95, p_fail_1yr))
        var_usd = p_fail_1yr * repl_cost_usd
        total_var_usd += var_usd

        results.append({
            "transformer_id": tx.get("transformer_id", "TX"),
            "mva_rating": mva,
            "equal_load_pu": round(k_equal, 3),
            "optimal_load_mva": round(opt_mva, 2),
            "optimal_load_pu": round(k_opt, 3),
            "hotspot_equal_c": round(hs_equal, 1),
            "hotspot_optimal_c": round(hs_opt, 1),
            "bubbling_margin_optimal_c": round(t_bub - hs_opt, 1),
            "faa_equal": round(faa_equal, 3),
            "faa_optimal": round(faa_opt, 3),
            "weibull_1yr_failure_prob_pct": round(p_fail_1yr * 100.0, 2),
            "expected_financial_var_usd": round(var_usd, 0),
        })

    aging_reduction_pct = max(0.0, ((total_equal_faa - total_opt_faa) / max(total_equal_faa, 1e-6)) * 100.0)
    return {
        "total_station_load_mva": round(float(total_station_load_mva), 2),
        "total_equal_faa": round(total_equal_faa, 3),
        "total_optimal_faa": round(total_opt_faa, 3),
        "aging_reduction_pct": round(aging_reduction_pct, 1),
        "total_fleet_var_usd": round(total_var_usd, 0),
        "dispatch_table": results,
    }
