# Maxwell Survey, Data Release 1

**11 small planet candidates around 11 orange dwarfs of the first Kepler field, 17 signals without a number, and the tests behind them.** None of the candidates is confirmed. Eight are new as far as we know, and Nicholas Hernandez had the signals of the other three before us.

- Author: Jason Peyton ([ORCID 0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)), Maxwell Survey, Long Beach, California (ogiebo@gmail.com)
- Date: December 26, 2026
- Version: 1.2 (see the end)
- License: Creative Commons Attribution 4.0 (CC BY 4.0). Use it for anything, and name the source.

## What to know first

1. These are **candidates** close to the noise. No other telescope has seen them, and no professional astronomer has reviewed the work yet.
2. A signal got a number if its dips reach 7σ in the star's own noise in each of three ways to add up the light, and if they come from more than one quarter. We set that limit after we had seen the first results.
3. We searched the same light upside down as well. None of its 75 signals that passed the first limits reaches 7σ. The strongest one stops at 6.7σ.
4. All 160 signals of the second check were measured twice. The first measurement (columns that begin with `first_`) threw out bright exposures from 4.5σ on and dark ones only from 6σ on (12σ in the weighted light), which favored the real light a little. The final one (`strength_…`) uses the same limits for both (6σ, or 8σ in the weighted light), cuts out the dips of all planets that NASA lists for the star, and compares with 10,000 new false clocks. The verdicts come from the first measurement, when the checker did not know what the signals were. The numbers of the candidates come from the final one.
5. Times are in days. `t0_bjd_tdb` is a Barycentric Julian Date (TDB), and `t0_bkjd` is the same minus 2,454,833.

## Files

| File | What it holds |
|---|---|
| `../papers/maxwell_survey_1.pdf` | How the search was done, how each signal was tested, and what could still be wrong |
| `maxwell_candidates_1.csv` | The 11 candidates, one row each (the same as `../candidates.csv`) |
| `signals_set_aside_1.csv` | The 17 signals without a number, with the reason (the same as `../signals_set_aside.csv`) |
| `counts_by_score_1.csv` | How many signals the search finds in the real light and upside down, by score. Signals with the clock of a known planet, candidate or eclipsing pair of the same star are left out on both sides. |
| `fake_planets_1.csv` | The 5,675 fake planets that crossed their star at least three times, by size and year: how many there were, which share the search found, and which share met all limits at a score of 7 |
| `fake_planets_1_single_results.csv` | All 6,000 fake planets, one row each: the star (`kic`), the year, the size, how far from the middle of the star the planet crosses (`impact_parameter`), the length of a transit, the time of one transit, and how many transits fall on dates with light. `score_at_true_clock` is the score at the planet's true clock, and `score_found` the one that the search gave it. `found` and `within_all_limits` say 1 for yes and 0 for no. `waves_taken_out` counts the waves of the star's own light that the search took out first, and `single_dips` the lone dips that it cut out: a star with any wave or with more than one lone dip does not meet the limits. The 325 planets with fewer than three transits were not searched, so they have no scores. |
| `raw_pixels_1.csv` | All 353 real and 416 upside-down signals, measured in Kepler's raw pixels. `place_chi2_difference` says how much better another place than the star fits the loss of light. A signal passes with a strength of 6 or more and a value below 16. |
| `second_check_1.csv` | All 160 signals of the two rounds of the second check: what each one was, its strength in three ways of adding up the light in both measurements, its two halves, the place where the light is lost, and the verdict |
| `folded_dips_1.csv` | The points and lines of the figure with the folded dips |
| `neighbors_1.csv` | The 25 neighbors of the 11 stars that Gaia's Data Release 4 lists within 9″ or that Roman's pictures show within 5″: how much each would have to dim to make the dips, and how strongly the place of the dips speaks against it |
| `roman_pictures_1.csv` | 28 Roman pictures of 15 stars, 16 of them of nine candidates: how far the telescope moved, and how faint a neighbor each picture would show. The pictures of October 9 are drawn out and tell nothing at half an arcsecond, so that field is empty. |
| `odds_1.csv` | What TRICERATOPS says about each candidate and about six signals without a number: planet of the star, planet of a companion, eclipsing pair. The mean of three runs. Noise is not part of it. |
| `telescope_clock_and_seasons_1.csv` | How many dips fall within six hours of the moments when Kepler unloaded its reaction wheels, how often a random starting time gives as many, the strength without them, what the average shift of the light between two unloadings adds to the depth (a negative value makes the dip shallower), and the depth in each of the four seasons, all in our own light. `strength_…` counts in units of the scatter of the exposures, `own_noise_strength_…` in units of the star's own noise. They were worked out anew with the fitted times and lengths, so they differ a little from `strength_in_our_first_program`. |
| `known_planets_of_the_same_stars.csv` | The 1,243 planets and candidates that NASA lists around the stars that we searched, sized with our star radii |
| `compared_with_caceres_2019.csv` | The strongest period of each star in the table of Caceres et al. (2019) next to ours |
| `../light_curves/` | The light of each star from Kepler's pixels in NASA's aperture, divided by the median of each quarter. Slow changes of the star are still in it. |

## Words in the tables

- `strength_weakest`: the smallest of the three strengths `strength_own_pixels`, `strength_nasa_pixels` and `strength_weighted`, in units of the star's own noise (σ)
- `strength_in_our_first_program`: the same signal in the simpler light of our own program, also in units of the star's own noise
- `verdict`: STANDS, DOUBTFUL or FAILS, by one rule for all signals. `why` gives the reason.
- `place_offset_sigma`: how strongly the place of the lost light speaks against the star itself
- `excluded_sigma`: how much worse the neighbor fits that place than the star does
- `odds_not_a_planet_of_this_star`: mostly the case of a real planet that circles an unseen companion of the star
- `evidence`: fair if the star has another transiting planet or candidate, thin otherwise
- `new_as_far_as_we_know`: no if somebody had the signal before us
- `earlier_hint`: who had it, or a trace of it, when and where, with a link

## Changes

**Version 1.2, December 26, 2026.** The single results of the 6,000 fake planets are new: `fake_planets_1_single_results.csv`. Their program is now complete as well. No other table changed.

**Version 1.1, December 26, 2026.** In `maxwell_candidates_1.csv`, `new_as_far_as_we_know` now says no for Maxwell-134 d, 140 c and 142 b, and the column `earlier_hint` is new. No measured value changed.
