# VoltPulse DGA

[**Open the live demo ↗**](https://mohammedkashimji1.github.io/projects/volt-pulse-dga/) · [All project demos](https://mohammedkashimji1.github.io/projects/)

Switch between sample transformers and compare the diagnostic charts. Use sample data for educational simulations only.

Created by [Mohammed Kashimji](https://github.com/mohammedkashimji1)

VoltPulse DGA turns transformer oil measurements into a report for each transformer in a fleet. Use the Python command line to process a CSV, or open the browser workbench to explore how gas concentrations, measurement uncertainty and load affect the model.

## Run the six-transformer example

Use Python 3 with SQLite support. The command line uses only the standard library and was tested with Python 3.12. Run these commands from the repository root. On Windows, you can use `py` in place of `python3`.

```bash
python3 cli.py --csv sample_data/substation_fleet_dga.csv --db fleet.db --json-out fleet_report.json
```

The [sample CSV](sample_data/substation_fleet_dga.csv) contains six transformer records. The command prints one row per asset, saves the detailed results in `fleet_report.json` and appends six rows to the `transformer_evaluations` table in `fleet.db`. Repeating the command adds another set of rows.

For your own CSV, use the sample header and provide a `transformer_id` plus numeric gas concentrations in ppm for `H2`, `CH4`, `C2H6`, `C2H4`, `C2H2`, `CO` and `CO2`.

## Explore the workbench

Serve the repository on the loopback interface.

```bash
python3 -m http.server 8080 --bind 127.0.0.1
```

Open [VoltPulse DGA](http://127.0.0.1:8080/gridpulse_dga.html) and stop the server with Ctrl+C when finished. The [HTML interface](gridpulse_dga.html) loads Chart.js, Tailwind CSS and Google Fonts from external services. The Python analysis works offline.

## What the models cover

| Question | Methods in the project |
| --- | --- |
| Which gas patterns stand out? | IEEE C57.104 screening, Duval triangles and pentagons, IEC 60599 and Rogers ratios |
| How stable is a classification? | Monte Carlo sampling of gas concentrations and comparison of fault zones |
| How does loading affect insulation? | Chendong estimates from 2-FAL, winding hot-spot temperatures and thermal aging based on IEEE C57.91 |
| What else can I explore? | Tap changer analysis, acoustic source localization, gas partitioning, bubbling margins and three-transformer load redistribution |

The [Python engine](gridpulse_engine/dga_diagnostics.py) contains the individual models. The [batch command](cli.py) uses a subset of them for each CSV row.

## Verify the calculations

```bash
python3 -m unittest discover -s tests -v
```

The [14 tests](tests/test_dga_diagnostics.py) exercise classification, regression, thermal calculations and simulation examples.

## Scope

This is a research and teaching project. The test suite checks software behavior. It does not establish standards compliance or validate the model for operational maintenance decisions.
