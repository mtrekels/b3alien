# tests/test_rate_years.py
# Annual rates must cover every year: the Solow-Costello model treats its input
# as consecutive years (GitHub issues #17 and #21).
import numpy as np
import pandas as pd
import pytest

from b3alien import b3cube, simulation


def checklist_table():
    """Checklist-style table: rows only for years with new introductions."""
    years = [1970, 1972, 1975, 1980, 1990, 2000, 2005, 2010, 2015, 2016, 2017, 2019, 2025]
    nspec = [3, 2, 4, 1, 5, 6, 2, 7, 6, 7, 7, 7, 7]
    table = pd.DataFrame({"introDate": pd.to_datetime([f"{y}-01-01" for y in years]), "nspec": nspec})
    table["cumn"] = table["nspec"].cumsum()
    return table


# ---------------------------------------------------------------------------
# calculate_rate
# ---------------------------------------------------------------------------

def test_calculate_rate_returns_every_year():
    years, rates = b3cube.calculate_rate(checklist_table(), time_col="introDate", cumulative_col="cumn")
    assert years == list(range(1971, 2026))
    rate = dict(zip(years, rates))
    assert rate[2019] == 7 and rate[2025] == 7
    assert all(rate[y] == 0 for y in (2018, 2020, 2021, 2022, 2023, 2024))
    # The total is preserved: all species after the reference year are counted once
    assert sum(rates) == checklist_table()["nspec"].iloc[1:].sum()


def test_calculate_rate_default_columns_and_no_side_effects():
    table = checklist_table().rename(columns={"introDate": "time", "cumn": "cumulative_species"})
    table["time"] = table["time"].dt.strftime("%Y-%m-%d")  # dates as text
    before = table.copy()
    years, rates = b3cube.calculate_rate(table)
    assert years[0] == 1971 and years[-1] == 2025 and len(rates) == 55
    pd.testing.assert_frame_equal(table, before)  # input not modified


def test_calculate_rate_missing_columns_message():
    with pytest.raises(KeyError, match="time_col"):
        b3cube.calculate_rate(checklist_table()[["introDate", "nspec", "cumn"]])


def test_calculate_rate_monthly_cumulative_unchanged_for_consecutive_years():
    # Monthly cumulative curve (as returned by cumulative_species) without gaps
    df = pd.DataFrame({
        "time": pd.to_datetime(["2000-03-01", "2000-11-01", "2001-05-01", "2002-02-01", "2002-12-01"]),
        "cumulative_species": [1, 4, 6, 6, 10],
    })
    years, rates = b3cube.calculate_rate(df)
    assert years == [2001, 2002]
    assert rates == [2.0, 4.0]


def test_calculate_rate_empty():
    assert b3cube.calculate_rate(pd.DataFrame({"time": [], "cumulative_species": []})) == ([], [])


# ---------------------------------------------------------------------------
# fill_missing_years
# ---------------------------------------------------------------------------

def test_fill_missing_years():
    years, rates = b3cube.fill_missing_years([2019, 2016, 2017], [3, 1, 2])
    assert years == [2016, 2017, 2018, 2019]
    assert rates == [1.0, 2.0, 0.0, 3.0]


def test_fill_missing_years_duplicates():
    with pytest.raises(ValueError, match="duplicates"):
        b3cube.fill_missing_years([2000, 2000], [1, 2])


# ---------------------------------------------------------------------------
# Solow-Costello and bootstrap: reject gaps instead of fitting a compressed axis
# ---------------------------------------------------------------------------

GAPPED_YEARS = [2015, 2016, 2017, 2019, 2025]
GAPPED_RATES = [6, 7, 7, 7, 7]


@pytest.mark.parametrize("func", [simulation.simulate_solow_costello, simulation.simulate_solow_costello_scipy])
def test_simulation_rejects_missing_years(func):
    with pytest.raises(ValueError, match="Missing years: 2018, 2020"):
        func(GAPPED_YEARS, GAPPED_RATES)


def test_bootstrap_rejects_missing_years_before_starting_workers():
    with pytest.raises(ValueError, match="fill_missing_years"):
        simulation.parallel_bootstrap_solow_costello(GAPPED_YEARS, GAPPED_RATES, n_iterations=2)
    with pytest.raises(ValueError, match="fill_missing_years"):
        simulation.run_bootstrap_analysis(GAPPED_YEARS, GAPPED_RATES, n_iterations=2)
    with pytest.raises(ValueError, match="fill_missing_years"):
        simulation.get_bootstrap_errors(GAPPED_YEARS, GAPPED_RATES, iterations=2)


def test_simulation_rejects_length_mismatch_and_unsorted_years():
    with pytest.raises(ValueError, match="same length"):
        simulation.simulate_solow_costello_scipy([2000, 2001, 2002], [1, 2])
    with pytest.raises(ValueError, match="increasing order"):
        simulation.simulate_solow_costello_scipy([2001, 2000, 2002], [1, 2, 3])


def test_simulation_accepts_datetime_years():
    years = pd.Series(pd.to_datetime(["2000-01-01", "2001-01-01", "2002-01-01", "2003-01-01"]))
    C1, _ = simulation.simulate_solow_costello_scipy(years, [1, 2, 1, 3])
    assert len(C1) == 4


def test_issue_21_estimate_for_every_year_up_to_last_year():
    """Checklist without introductions in 2020-2024 still gives a fitted rate for each year."""
    years, rates = b3cube.calculate_rate(checklist_table(), time_col="introDate", cumulative_col="cumn")
    df = pd.DataFrame({"year": years, "rate": rates})
    years, rates = b3cube.filter_time_window(df, 1970, 2025)
    C1, vec1 = simulation.simulate_solow_costello_scipy(years, rates)
    assert len(C1) == len(years) == 55
    assert list(years[-5:]) == [2021, 2022, 2023, 2024, 2025]
    assert np.all(np.isfinite(C1))
