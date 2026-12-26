# The Maxwell Survey: small planet candidates in the light of Kepler

This repository goes with the first paper of the Maxwell Survey, posted on alphaXiv on December 26, 2026: [The Maxwell Survey I: small planet candidates around orange dwarfs of the first Kepler field](https://www.alphaxiv.org/abs/2612.maxwell-survey-i-small-planets-kepler-orange-dwarfs). The link leads to the newest version.

**These are candidates, not confirmed planets.** No other telescope has seen them, no mass has been measured, and no professional astronomer has reviewed the work yet. All 11 are close to the noise. Light turned upside down, where no signal can be a planet, gives nothing above our limit, but up to three false alarms among the 11 would still fit. The case for the 11 rests on one program, and we chose the limit after we had seen the first results. About two of the 11 may circle an unseen companion of their star and be larger than listed.

**All 11 are new as far as we know.** One had left a trace before: Caceres et al. (2019) have the year of Maxwell-139 b as the strongest period of its star in their table of all stars ([VizieR J/AJ/158/58](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/158/58)), but not among their candidates. If you know of an earlier report, please tell us. We will credit whoever was first.

**Who did what.** Jason Peyton, an amateur astronomer, started the survey, asked for the search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and wrote the texts. If you find a mistake, please write to Jason Peyton, ogiebo@gmail.com (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144)).

## Where the numbers come from

The Maxwell Survey carries on the [Marion Survey](https://github.com/ogienet/marion-survey) under a new name, and the numbers go on. The Marion lists end with Marion-133 and Marion-G77. So the main list goes on with Maxwell-134, and the list of larger candidates will go on with Maxwell-G78. No number stands for two stars, and no number is ever changed or used again. Letters go on after the confirmed planets of a star: Kepler-1245 has the planets b and c, so its new candidate is Maxwell-134 d.

## The 11 candidates

| Name | Star | Radius (Earth = 1) | Year (days) | Light (Earth = 1) | Strength (σ) | Evidence |
| --- | --- | --- | --- | --- | --- | --- |
| Maxwell-134 d | KIC 7604328 (Kepler-1245) | 1.83 | 41.0783 | 7.7 | 8.5 | fair |
| Maxwell-135 b | KIC 10120548 (KOI-4451) | 1.22 | 11.9516 | 36 | 7.7 | fair |
| Maxwell-136 c | KIC 10468885 (Kepler-1284) | 0.89 | 3.0609 | 285 | 7.6 | fair |
| Maxwell-137 b | KIC 8883231 | 1.19 | 9.9809 | 56 | 7.4 | thin |
| Maxwell-138 b | KIC 8821780 | 1.01 | 17.6879 | 23 | 7.4 | thin |
| Maxwell-139 b | KIC 9894073 | 0.89 | 2.5606 | 288 | 7.4 | thin |
| Maxwell-140 c | KIC 7047824 (Kepler-1353) | 1.30 | 8.4662 | 40 | 7.3 | fair |
| Maxwell-141 b | KIC 10904004 (KOI-2957) | 0.63 | 3.2104 | 147 | 7.3 | fair |
| Maxwell-142 b | KIC 8801761 | 0.67 | 4.0449 | 207 | 7.3 | thin |
| Maxwell-143 b | KIC 8111356 | 0.78 | 1.9929 | 197 | 7.3 | thin |
| Maxwell-144 b | KIC 8522745 | 0.78 | 1.1502 | 362 | 7.1 | thin |

Five of them circle stars where NASA already lists a planet or a candidate, although only 3% of the stars that we searched have one. For these five the evidence is fair, for the other six it is thin. It is strong for none.

## Signals without a number

Fifteen more signals stop just below the limit of 7σ. Light turned upside down has four signals of that strength, so about four of the 15 are probably noise and the others real, but we cannot tell which. Two others were seen in a single quarter only. All 17 are in `signals_set_aside.csv`, with their years and times.

## Files

- `candidates.csv`: one row per candidate, with position, year, transit time, sizes, test results and odds
- `signals_set_aside.csv`: the 17 signals without a number
- `data_release_1/`: the tables behind the paper. Its README explains each file.
- `light_curves/`: the light of the 11 stars and of six stars whose signals we set aside, one file per star
- `figures/`: the four figures of the paper
- `papers/`: the paper as a PDF, and its text in `papers/source/`
- `code/`: the programs

## Corrections

None so far. Later corrections will be listed here.

## Sources

Kepler light curves and pixels and the pictures of the Roman Space Telescope (program 1087) come from the MAST archive of the Space Telescope Science Institute, distances and neighbor stars from the ESA mission Gaia, infrared brightness from 2MASS, and lists of known planets from the NASA Exoplanet Archive. Brian Jordan was first to look for neighbors of Kepler's planet stars in Roman's pictures ([Skydex](https://skydex.org/roman-wfi-kepler-exoplanet-neighbors)).

## License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the data, figures, texts and code. You may use and share them if you credit the Maxwell Survey (Jason Peyton) and link to the paper. The code may also be used under the MIT License (`code/LICENSE`). The measurements come from public archives, which ask for their own credit: NASA Kepler and Roman through MAST, and ESA Gaia.
