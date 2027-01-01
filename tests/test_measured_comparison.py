"""Measured data committed as published, and the comparison script runs.
Agreement with the model is deliberately not asserted."""
import pytest

from validation.measured import compare as m


def test_khan_values_match_table4():
    # Khan 2019 Table 4 (30, 60, 90 deg) and Khan 2020 Table 4 (2, 5, 10 wt.%)
    rows = m.load("khan_slug_elbow.csv")
    assert [float(r["mass_loss_kg_m2_s"]) for r in rows] == [
        2.31e-7, 3.78e-7, 2.77e-6, 2.77e-6, 3.12e-6, 5.33e-6]
    assert len(m.khan()) == 5                      # shared row counted once


def test_wang_values_match_table3():
    rows = {r["sample"]: r for r in m.load("wang_copper_bend.csv")}
    assert len(rows) == 24
    assert float(rows["1"]["loss_g_m2"]) == 23.0321
    assert float(rows["24"]["loss_g_m2"]) == 62.0623
    assert [s for s, r in rows.items() if r["flag"]] == ["11"]


def test_co2_values_match_workbook():
    rows = {r["run_id"]: r for r in m.load("co2_x65_rates.csv")}
    assert len(rows) == 33 and not any("DIGFIX" in r["qa_flags"] for r in rows.values())
    r = rows["D-1000-rep1"]
    assert (float(r["peak_mm_yr"]), float(r["final_mm_yr"]), float(r["pH"])) == (2.5, 0.625, 6.8)


def test_measured_flux_conversion():
    # 2.77e-6 kg/m2/s / 7870 kg/m3 * 1000 mm/m * 3.156e7 s/yr = 11.11 mm/yr
    r = next(r for r in m.khan() if r["elbow"] == 90 and r["sand"] == 2)
    assert r["meas"] == pytest.approx(11.11, abs=0.01)


def test_velocity_exponent_groups():
    # 24 h: 1.5870 g/m2 at 2 m/s, 62.0623 at 8 m/s -> about ln(39.1)/ln(4) = 2.64
    assert sorted(k[0] for k in m.wang_exponent()) == [8, 16, 24]
    assert m.wang_exponent()[(24, 1.0, 0.85)][0] == pytest.approx(2.64, abs=0.01)


def test_script_runs(tmp_path, capsys):
    png = tmp_path / "f.png"
    m.main(["--figure", str(png)])
    assert png.stat().st_size > 10_000
    assert "predicted/measured" in capsys.readouterr().out
