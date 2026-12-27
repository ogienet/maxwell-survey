# Programs of the Maxwell Survey

`paper_1/` holds the programs of the first paper, in the order of the work. They were written and run by Claude, an AI model, and are here so that others can check every step. Paths are those of the machines that ran them, so change them before you run anything.

| Folder | What it does |
|---|---|
| `1_stars_and_light` | Picks the orange dwarfs, reads NASA's light curves, takes out slow changes and packs the light for the search |
| `2_search` | The search on the graphics card (`k4_run.py` starts it), also for light turned upside down, the limits that a signal has to meet (`limits_of_the_search.py`), and the 6,000 fake planets (`fake_planets_kepler.py`; the ends of two of its lines were cut off in our copy of the record and are written anew) |
| `3_raw_pixels` | Measures each signal in the raw pixels and finds the place where the light is lost |
| `4_second_check` | The program of the second check, written by a separate instance of the model, its mixed lists, the rule for the verdicts (`verdicts.py`), the test of its rule for bright and dark exposures (`outlier_rule_test.py`), the final measurement (`final_strengths.py`, first without the cut of known planets in `final_even.py`), and the test whether single dips agree with each other (`scatter_and_known_planets.py`) |
| `5_sizes_and_odds` | Fits the transits and works out the odds of something else than a planet (with TRICERATOPS) |
| `6_neighbors` | Finds faint neighbors in the pictures of the Roman Space Telescope and in Gaia's Data Release 4 |
| `7_telescope_and_seasons` | Compares the dips with the moments when Kepler unloaded its reaction wheels (`unloading.py` works out what these moments add to each dip), and the four seasons with each other |
| `8_figures_and_tables` | Makes the figures, the tables and the light curve files |
| `9_version_2` | Two tests for version 2 of the paper: the light of Maxwell-141 b halfway between its dips (`half_a_year_later.py`), and the search for the 11 stars in the index of DataCite, which holds the works on Zenodo as well (`datacite_lookup.py`) |
