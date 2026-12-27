# The Maxwell Survey I: small planet candidates around orange dwarfs of the first Kepler field

Version 3, December 26, 2026 · Jason Peyton (ORCID [0009-0000-3123-2144](https://orcid.org/0009-0000-3123-2144))

Maxwell Survey, Long Beach, California · ogiebo@gmail.com

Versions 1 and 2 were posted earlier on the same day. The candidates, their numbers and their measured values are the same in all three. Since version 2, Sections 5 and 6 say that Nicholas Hernandez had three of the signals before us. Version 3 changes one sentence on the data. Two lists near the end say what changed.

## Abstract

We report 11 small planet candidates around 11 orange dwarfs. Eight of them are new as far as we know. Nicholas Hernandez had the signals of the other three in his public files about ten days before our first version, though not among his candidates. On Zenodo, where many new lists appear, we could search only titles and summaries, and the files of 407 deposits from before December 25. The 11 come from the light that the Kepler space telescope recorded from 2009 to 2013. This is the first paper of the Maxwell Survey, which carries on the Marion Survey under a new name. The numbers go on as well, from Maxwell-134 d to Maxwell-144 b. We searched 29,188 stars that are smaller and cooler than the Sun. Many teams have searched this light before, so what is left lies close to the noise. We therefore searched the same light upside down as well, where no signal can be a planet, and sent the signals of both searches through the same checks. Only signals that reach 7σ in the star's own noise, in each of three ways to measure them, got a number. None of the 75 signals from the light turned upside down does. The strongest one stops at 6.7σ. Five of the 11 candidates circle stars where NASA already lists a planet or a candidate, although only 3% of the stars that we searched have one. The candidates measure 0.63 to 1.83 times the radius of Earth, and six are smaller than Earth. Their years last 1.15 to 41.1 days, and all are far too hot for liquid water. Up to three of the 11 could still be noise. The case for them rests on one program, and we chose the limit after we had seen the first results. About two more may circle a companion that is too close to its star to be seen, and then they are larger than we say. Fifteen more signals stop just below the limit. By our count most of those are probably real as well, but we cannot tell which, so they have no number. None of the candidates is confirmed.

## 1. Introduction

The Marion Survey looked for small planets in public data. Its four papers list 227 candidates around 205 stars ([Peyton 2026a, 2026b, 2026c, 2026d](#references)), and 201 of the candidates are new as far as we know. The search goes on under a new name, the Maxwell Survey, and the numbers go on with it. The main list of the Marion Survey ends with Marion-133, so the first star here is Maxwell-134. That way no number stands for two stars, and nothing on the old lists is renamed.

This paper turns to the first field of the Kepler space telescope ([Borucki et al. 2010](https://doi.org/10.1126/science.1185402)). From May 2009 to May 2013 Kepler watched the same patch of sky in Cygnus and Lyra almost without a break. No other telescope has recorded so many dips of the same small planets. NASA's own search of the four years found 34,032 signals, and 8,054 of them became objects of interest ([Thompson et al. 2018](https://arxiv.org/abs/1710.06758)).

Others have searched the same light again. Caceres et al. ([2019](https://arxiv.org/abs/1905.09852)) used another model of the noise. Kunimoto et al. ([2020](https://arxiv.org/abs/2003.04397)) found 17 new candidates. Bryson et al. ([2021](https://arxiv.org/abs/2109.05398)) rescued signals that the official catalog had turned down. Wang et al. ([2024](https://arxiv.org/abs/2312.17382)) looked for years of less than a day. In 2026 several groups brought neural networks to the task ([Liu et al. 2026](https://arxiv.org/abs/2605.29428); [Yan et al. 2026](https://arxiv.org/abs/2606.18932); [Priyanshu 2026](https://arxiv.org/abs/2606.02778)). And in December 2026 Nicholas Hernandez ([2026](https://github.com/nichher/kepler-searched-again)) searched about 180,000 of the stars once more, with his own version of NASA's program, in a public project. What is left after all this is weak, close to the noise.

So this paper is as much about noise as about planets. We searched the light of 29,188 stars that are smaller and cooler than the Sun. Then we searched it once more upside down, where every dip is in truth a brightening and no signal can be a planet. We sent the signals of both searches through the same checks. What the upside-down light leaves at the end tells us how far the rest can be trusted.

## 2. Stars, light and search

**Stars.** From the targets of the Kepler mission we took every star that its distance, its infrared brightness and its color make an orange dwarf. It had to be brighter than magnitude 16.6 in the Kepler band and to have three quarters of light or more, and its parallax had to be larger than 0.6 milliarcseconds and at least eight times its error. That gave 25,291 stars with temperatures of 3,860 to 5,400 K and 0.59 to 0.87 times the radius of the Sun. Half of them are fainter than magnitude 15.3. We added the 3,959 red dwarfs of the field. The first Marion paper had searched 3,945 of them, but only for years of up to 150 days. For 29,188 of these 29,250 stars there is light that we can use. Distances come from Gaia ([Gaia Collaboration 2023](https://arxiv.org/abs/2208.00211)) and infrared brightness from 2MASS ([Skrutskie et al. 2006](https://doi.org/10.1086/498708)). Together they give the absolute brightness of a star, and the table of dwarf stars by [Pecaut & Mamajek (2013)](https://arxiv.org/abs/1307.2657) turns it into a radius, a mass and a temperature. We give radii and masses an error of 4%.

**Light.** We used NASA's corrected light curves of all quarters, with one exposure every 29.4 minutes. A stiff spline took out the slow changes of each star and left dips of up to about half a day alone. Moments when many stars on the same detector were restless got less weight.

**Search.** The program lays a box-shaped dip over the light of all four years at once and tries every year from 0.5 to 500 days. The score of a signal is the strength of its dips in units of the star's own noise on that time scale. After each find the program cuts the dips out and searches again, up to eight times. A signal had to have three dips or more, a year of more than 0.8 days, and a length of 0.35 to 1.35 times that of a planet that crosses the middle of the star. The scatter of its single dips had to stay within limits, and odd and even dips could not differ by more than 3σ. No dip could carry more than 55% of the strength, and without the strongest one 60% of the score had to remain. A second dip half a year later could have at most 30% of the strength, and the light could hold at most one lone dip besides. Stars with strong waves of their own were left out.

**Known planets.** At a score of 7 or more, 748 signals meet these limits. Of these, 628 belong to known planets and candidates and 56 to known false alarms and pairs of eclipsing stars. The other 64 are not on NASA's lists.

**Noise.** The same light turned upside down gives 58 signals. That leaves out five more that keep the clocks of two known pairs of eclipsing stars, KIC 9838975 and KIC 10002261. Table 1 shows that the two kinds of light are close at every limit: the search finds hardly more unlisted signals than noise makes. That is what one would expect after NASA's own search, whose limit was 7.1. So a score proves nothing here. We went down to 6.6 and let the raw pixels decide.

**Table 1. Signals that are not on NASA's lists, and signals in the light turned upside down.** Each column counts the signals with at least that score. Four of the real ones are not ours. KIC 11350118 (2.66 days) and KIC 7269798 (21.4 days) are candidates of Kunimoto et al. (2020), KIC 6382044 (2.17 days) is a candidate of Caceres et al. (2019), and one is Marion-G31 b.

| Light | 6.6 | 6.8 | 7.0 | 7.5 | 8.0 | 9.0 |
| --- | --- | --- | --- | --- | --- | --- |
| Real | 353 | 154 | 64 | 13 | 5 | 0 |
| Upside down | 416 | 157 | 58 | 11 | 2 | 0 |

**Fake planets.** We put 6,000 fake planets with radii of 0.5 to 3 Earth radii and years of 0.8 to 400 days into the light and searched again. Of the 5,675 that crossed their star three times or more, the search found 61%, and 43% met all limits at a score of 7. Table 2 has the shares by size and year. At the sizes and years of our candidates the share runs from 8% to 66%. The fake planets went through the search only and not through the later checks.

**Table 2. Share of fake planets that pass all limits of the search at a score of 7.** Rows give the radius (Earth = 1), columns the year.

| Radius | 0.8–3 d | 3–10 d | 10–30 d | 30–100 d | 100–400 d |
| --- | --- | --- | --- | --- | --- |
| 0.5–0.7 | 20% | 8% | 3% | 1% | 0% |
| 0.7–1.0 | 53% | 32% | 17% | 6% | 2% |
| 1.0–1.4 | 76% | 66% | 50% | 29% | 10% |
| 1.4–2.0 | 85% | 77% | 67% | 53% | 26% |
| 2.0–3.0 | 88% | 79% | 73% | 64% | 35% |

## 3. Raw pixels and noise

**The raw pixels.** We measured all 353 real and all 416 upside-down signals again in the raw pixels of the telescope, with our own program. It adds up the same pixels as NASA's light curves do. A signal had to reach 6σ there, judged by the scatter of the exposures around each dip, and the light had to be lost on the star and not on a neighbor. Table 3 shows what was left. For years of less than five days, the real light has three times as many signals as the light turned upside down. For years of more than 20 days it is the other way round, 22 against 70. Flares and other short brightenings become dips when the light is turned upside down, which may be the reason. There the upside-down light is a harsh test. After the first round below we left out years of more than 100 days, which rest on few dips and where 8 real signals stand against 22 that cannot be real.

**Table 3. Signals that pass the raw pixels, by the length of the year.**

| Light | 0.8–5 d | 5–20 d | 20–60 d | 60–100 d | Over 100 d |
| --- | --- | --- | --- | --- | --- |
| Real | 20 | 25 | 11 | 3 | 8 |
| Upside down | 6 | 21 | 30 | 18 | 22 |

**The second check.** A separate instance of the AI model that ran the search had written its own program for this. It starts from the raw pixels as well and adds up the light in three ways: with its own choice of pixels, with that of NASA, and with weights that keep the noise low. Each time it compares the dips with thousands of false clocks, other years and other times, in the light of the same star. That gives the strength of the dips in units of the star's own noise, and we go by the weakest of the three values.

**First round.** The checker got a list of 53 signals without knowing what they were: 26 of ours, three that others had reported, six small planets and candidates from NASA's list, and 18 false ones. A signal failed if the light was lost more than 5σ from the star or if the three values averaged less than 4.7σ. It was doubtful if one of them was below 6σ, if the star was watched in a single quarter only, or if there was a second dip half a year later. Otherwise it stood. Of the false ones the checker turned down 16, called two doubtful and let none stand. Of NASA's six, five stood and one was doubtful. Of the three that others had reported, two stood, and the third, KIC 7269798, turned out to be the light of a faint star 2.7″ away. Of ours, 20 stood and six were doubtful.

**Second round.** Then the same program measured the other 32 real signals with years of up to 100 days and all 75 upside-down ones in one mixed list, and the same rule judged them. Seven of the real ones stood. But so did five of the upside-down ones, and those are noise. So 6σ is not enough. We set the limit for a number at 7σ. Seventeen real signals with light from more than one quarter lay above it, and no upside-down one did. The strongest of those had 6.6σ.

**A fairer measurement.** Then we tested the check itself and found two weak points. The program threw out single exposures that were too bright from 4.5σ on, but single dark ones only from 6σ on, or from 12σ on where it weighs the pixels. Many programs do something like that to get rid of flares. But in the light turned upside down bright and dark change places, so this rule cleaned the real light better than the other. And the program cut out the dips of a star's known planets only where it had found them itself. So we measured all 160 signals once more, with the same limits for bright and dark exposures (6σ, or 8σ with weights), with the dips of all listed planets cut out, and against 10,000 new false clocks each. The strengths of the 17 fell by 4% in the median, and those of the upside-down signals stayed the same. We kept the limit of 7σ. Six of the 17 slipped just below it. Eleven stay above it, and those got a Maxwell number. The strongest upside-down signal now has 6.7σ, and NASA's six have 8.1σ or more.

Figure 1 compares both kinds of signals. It leaves out those that others had reported, Marion-G31 b, one signal with a year of 104 days, and two with light from a single quarter. With none out of 75 above the limit, up to three false alarms among the 11 would still fit (95% confidence). The short years are tested less well than the others. Only six of the 75 have years of less than five days, where six of our 11 lie, and two of these six are the strongest of all.

![Strength of real and upside-down signals](../../figures/paper_1_figure_1_strengths.png){width=5.9in}

**Figure 1.** Strength of the signals that passed the raw pixels, with years of up to 100 days. Real signals point up, signals from the light turned upside down point down. The value is the weakest of three in the final measurement. Hatched bars are real signals of stars where NASA lists a planet or a candidate. One upside-down signal, at 5.3σ, belongs to such a star as well.

**One program decides.** In the simpler measurement of our own program the candidates do not stand out. In units of the star's own noise, which is larger than the scatter of the exposures, they reach 3.7 to 6.7σ there, and the upside-down signals 3.1 to 8.9σ. The light of the second check is cleaner. It lifts the 54 real signals of Figure 1 by 18% in the median and the 75 upside-down ones not at all. That is what one expects if many of the real ones are planets, because a true dip stands out better when the noise goes down. The 11 candidates gain 31%. But the same program picked them, so a part of that is luck: the four upside-down signals above 6σ gain 24%. The case for the candidates rests on this one program.

**Stars with known planets.** NASA lists a planet or a candidate for 904 of our stars, or 3.1%. The share is the same among the stars that are as bright and as well observed as our candidates. Of 11 signals spread at random, 0.3 would fall on such a star. Five of ours do. Of the 15 real signals between 6 and 7σ four do, and of the 28 weaker ones in Figure 1 none does. Of the 75 upside-down ones only one does. Planets often come in families whose orbits lie in nearly the same plane, so a star with one transiting planet is a good place to look for another ([Lissauer et al. 2012](https://arxiv.org/abs/1201.5424)). Noise knows nothing of that. The dips of the known planets themselves should not explain it, because we had cut them out. None of the five years is a multiple of a known one, though that of Maxwell-134 d comes close (Section 5). When we set the limit we had already seen that strong signals sit on such stars, so this is no proof that 7σ is the right place for the line. But it is hard to explain by noise. It speaks for the five directly, and for the other six only because they passed the same test.

**The telescope itself.** Kepler unloaded its reaction wheels every 2.98 days, and some of our years are close to that time or to a multiple of it. Between 15 and 31% of the dips of a candidate fall within six hours of such a moment, where chance gives 16 to 17%. The highest share belongs to Maxwell-135 b, whose year is four times the interval. Fewer than one in 100 random starting times would give as many. So we looked closer. Averaged over all unloadings, the light of our stars does shift between one and the next, by up to 34 to 158 parts per million, depending on the star. But along the dips of the 11 candidates these shifts nearly cancel, and what is left makes every one of them a little shallower, by 4 to 25 parts per million. So the unloading cannot be the source. Without the dips near such moments all 11 signals are still there. That of Maxwell-135 b, which loses the largest share of its dips, falls from 5.3 to 3.8σ in the simpler measurement. Kepler also turned by 90° every three months, so each star fell on four detectors in turn. For all 11 candidates the star is fainter at the dips in each of the four seasons, and the depths agree within the noise.

## 4. Which star?

A pixel of Kepler covers 4″ of sky, so a faint neighbor can hide in it. If that neighbor is a pair of eclipsing stars, it can look like a small planet of the brighter star. The second check places the loss of light with an error of 0.3 to 0.5″. For all 11 candidates it agrees with the star within 2.7σ.

**Pictures from Roman.** On October 9 and November 3, 2026, the new Roman Space Telescope ([Akeson et al. 2019](https://arxiv.org/abs/1902.05569)) took pictures of the Kepler field, and they are public. [Jordan (2026)](https://skydex.org/roman-wfi-kepler-exoplanet-neighbors) was first to look in them for neighbors of Kepler's planet stars. We looked at our own stars and found 16 exposures of 28.5 seconds that show nine of the 11. Maxwell-138 and Maxwell-144 fall outside the pictures. We turned each picture by 180° about the star, subtracted it, and looked for what was left. Every picture would show a neighbor six magnitudes fainter than the star at a distance of 1″ or more. In the sharp pictures of November the reach at 0.5″ is three to four magnitudes.

On October 9 the telescope moved a little during the exposures, so every star in those nine pictures is drawn out or double (Figure 2). There we compared our star with others in the same picture, and we did not count anything that they show too. At half an arcsecond from the star those pictures tell us nothing.

![Roman pictures of Maxwell-134, Maxwell-142 and a comparison star](../../figures/paper_1_figure_2_roman.png){width=6.6in}

**Figure 2.** Pictures of the Roman Space Telescope from October 9, 2026, each 9″ wide. Circles mark the closest neighbors, with their distance from the star as these blurred pictures show it. Gaia has 1.0″ instead of 1.1″ and 2.9″ instead of 3.1″. Others farther out are not marked. The dark spot left of the center of Maxwell-142 is not a neighbor: another star of the same picture has it in the same place, because the telescope moved. White centers are overexposed.

**Neighbors.** The pictures show 15 neighbors within 5″ of six of the stars. Gaia's Data Release 4 ([Gaia Collaboration 2026](https://www.cosmos.esa.int/web/gaia/data-release-4)) lists five of them and ten more stars within 9″. Jordan's table has some of them too, among them the one next to Maxwell-134. To make the dips that we see, a neighbor would have to dim itself, and the light would be lost at its place. For 24 of the 25, the place of the dips speaks against that at more than 4σ. The exception is the star 1″ from Maxwell-134 (Section 5).

**Companions that nobody sees.** The sharp pictures reach down to about half an arcsecond, but they cover only four of the 11 stars. For five others the limit is about one arcsecond, and for two there is no picture. A closer companion escapes us. The program TRICERATOPS ([Giacalone et al. 2021](https://arxiv.org/abs/2002.00691)) weighs what it could do. The odds that a candidate is something else than a planet of its star run from 7% to 50%, and they add up to 2.2 out of 11. Nearly all of this is one case: the planet is real, but it circles a companion of the star, and then it is larger than we say. Pairs of eclipsing stars get less than 1% each. In about two more cases the planet circles the star itself, but the star has a faint companion, and then the planet is a little larger than we say. The odds do not include noise, and the program did not know what Roman rules out. It also does not know about the other planets of a star. False signals are much rarer where a star has several transiting planets (Lissauer et al. 2012), so for five of the 11 the true odds should be better.

**Shared clocks.** The light of a bright eclipsing pair can spill over to other stars of the field and give them its clock ([Coughlin et al. 2014](https://arxiv.org/abs/1401.1240)). We compared the 11 with 101,528 clocks of 24,131 Kepler stars. A match needs the same year, or a simple fraction or multiple of it, and dips at the same times. One partial match came up, where chance gives 2.6: the year of Maxwell-144 b is two thirds of that of an unconfirmed signal in the light of KIC 6715331.

## 5. The candidates

Tables 4 and 5 list the candidates in the order of their strength, and Figure 3 shows their dips. All come out below 1.85 Earth radii, our limit for planets that can be solid. Within its errors Maxwell-134 d could be larger, and so could any planet that circles an unseen companion. So the main list goes on with them, and the list for larger planets stays as it was, with Maxwell-G78 as its next free number. Letters go on after the confirmed planets of a star. Kepler-1245, the star of Maxwell-134 d, already has a planet b and a planet c.

**Table 4. Positions and timing.** KIC is the number in the catalog of the Kepler mission. Magnitudes are in the Kepler band. Digits in parentheses are the uncertainty in the last places. Times are Barycentric Julian Dates in the TDB scale. Positions are for epoch 2016.

| Name | KIC | Known as | RA (°) | Dec (°) | Mag | Year (days) | Mid-transit (BJD − 2,454,833) | Transits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Maxwell-134 d | 7604328 | Kepler-1245 | 290.7443 | 43.2608 | 15.4 | 41.07827(55) | 819.5618(39) | 29 |
| Maxwell-135 b | 10120548 | KOI-4451 | 282.1956 | 47.1056 | 15.9 | 11.95157(14) | 902.0241(85) | 100 |
| Maxwell-136 c | 10468885 | Kepler-1284 | 291.2790 | 47.6876 | 15.6 | 3.060909(14) | 875.0284(61) | 283 |
| Maxwell-137 b | 8883231 | – | 290.9549 | 45.1820 | 15.9 | 9.980870(73) | 846.0869(56) | 124 |
| Maxwell-138 b | 8821780 | – | 293.0017 | 45.0503 | 15.2 | 17.68789(10) | 824.5331(74) | 73 |
| Maxwell-139 b | 9894073 | – | 293.1963 | 46.7109 | 15.6 | 2.560554(17) | 868.3807(32) | 506 |
| Maxwell-140 c | 7047824 | Kepler-1353 | 295.7354 | 42.5762 | 15.5 | 8.466165(34) | 871.8108(37) | 141 |
| Maxwell-141 b | 10904004 | KOI-2957 | 282.3431 | 48.3409 | 14.5 | 3.210425(16) | 845.7864(37) | 380 |
| Maxwell-142 b | 8801761 | – | 283.7187 | 45.0194 | 14.9 | 4.044900(30) | 857.4084(62) | 319 |
| Maxwell-143 b | 8111356 | – | 296.3559 | 43.9396 | 15.9 | 1.992915(10) | 960.2440(40) | 550 |
| Maxwell-144 b | 8522745 | – | 300.1858 | 44.5485 | 15.5 | 1.1502357(85) | 881.2994(28) | 1,090 |

**Table 5. Sizes, light and evidence.** Radii and masses of stars are in units of the Sun, planet radii in units of Earth. The depth is the square of the ratio of the radii, in parts per million. Light is relative to what Earth gets. The strength is the weakest of the three values of the final measurement. The odds say how likely the signal is something else than a planet of this star. They do not include noise.

| Name | Distance (pc) | Star radius | Star mass | Star temp. (K) | Depth (ppm) | Length (h) | Planet radius | Light | Strength (σ) | Evidence | Odds false |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Maxwell-134 d | 818 | 0.78 | 0.82 | 5,070 | 463 | 2.7 | 1.83 +0.15 −0.14 | 7.7 | 8.5 | fair | 21% |
| Maxwell-135 b | 876 | 0.77 | 0.80 | 4,960 | 211 | 3.4 | 1.22 +0.11 −0.12 | 36 | 7.7 | fair | 7% |
| Maxwell-136 c | 881 | 0.81 | 0.87 | 5,240 | 102 | 2.1 | 0.89 +0.10 −0.11 | 285 | 7.6 | fair | 11% |
| Maxwell-137 b | 1,077 | 0.80 | 0.86 | 5,180 | 188 | 3.0 | 1.19 +0.12 −0.11 | 56 | 7.4 | thin | 10% |
| Maxwell-138 b | 734 | 0.78 | 0.81 | 5,030 | 141 | 2.7 | 1.01 +0.13 −0.13 | 23 | 7.4 | thin | 33% |
| Maxwell-139 b | 811 | 0.77 | 0.80 | 4,990 | 112 | 1.5 | 0.89 +0.10 −0.09 | 288 | 7.4 | thin | 17% |
| Maxwell-140 c | 607 | 0.72 | 0.74 | 4,630 | 277 | 1.4 | 1.30 +0.18 −0.17 | 40 | 7.3 | fair | 50% |
| Maxwell-141 b | 417 | 0.72 | 0.74 | 4,640 | 65 | 1.8 | 0.63 +0.07 −0.06 | 147 | 7.3 | fair | 9% |
| Maxwell-142 b | 691 | 0.82 | 0.88 | 5,280 | 57 | 2.0 | 0.67 +0.10 −0.10 | 207 | 7.3 | thin | 15% |
| Maxwell-143 b | 608 | 0.68 | 0.69 | 4,350 | 111 | 1.6 | 0.78 +0.09 −0.08 | 197 | 7.3 | thin | 23% |
| Maxwell-144 b | 492 | 0.66 | 0.68 | 4,260 | 117 | 1.1 | 0.78 +0.12 −0.10 | 362 | 7.1 | thin | 28% |

**Sizes.** Six of the 11 are smaller than Earth (Figure 4). NASA lists 1,243 planets and candidates around the stars that we searched, and 141 of them are smaller than Earth if we size them with our star radii. Signals so close to a limit have a bias. Noise that happens to deepen a dip helps it over the limit, so the true radii are probably smaller than ours by a few percent on average.

**Evidence.** None of the 11 has strong evidence. All are close to the noise, and no other telescope has seen them. We call the evidence fair for the five whose star has another transiting planet or candidate, and thin for the other six. Gaia's measurements fit a single star for all 11 (RUWE of 1.02 or less).

**Families.** Five of the stars have six planets and candidates on NASA's list. With rough masses from their sizes, the orbits are far enough apart to be stable: even the closest two, those of KOI-4451 (Maxwell-135), lie more than ten times the reach of their gravity (their Hill radius) apart. The planets of Kepler-1245, Kepler-1284 and Kepler-1353 count as confirmed ([Morton et al. 2016](https://arxiv.org/abs/1605.02825)). KOI-4451 and KOI-2957 have one candidate each.

![Folded dips of the 11 candidates](../../figures/paper_1_figure_3_dips.png){width=6.6in}

**Figure 3.** Dips of the 11 candidates in our own light. All transits of a candidate are laid on top of each other. The red line is the fitted transit. Each panel gives the radius (Earth = 1) at the bottom left and the year at the bottom right.

**Maxwell-134 d** (Kepler-1245) is the strongest signal, the largest candidate and the one with the longest year, 41.08 days. It gets 7.7 times as much light as Earth. Roman shows a star 1.1″ away. Gaia has it at 1.0″, 4.7 magnitudes fainter, and it moves across the sky in another way, so it does not belong to Kepler-1245. The place of the dips speaks against that star at only 1.9σ, so it could be the source. It would then have to dim by 3%. The shape of the dips and the rarity of such eclipses speak against that as well. In TRICERATOPS this case has less than 1% of the odds of a planet that circles Kepler-1245 itself. The year agrees within a minute with the clock of the eclipsing pair Kepler-16 ([Doyle et al. 2011](https://arxiv.org/abs/1109.3432)), 41.0776 days in NASA's list of eclipsing stars. That seems to be chance: the dips come almost 30 days after its deep eclipses and almost ten days after its shallow ones, and the two stars are 8.6° apart. One in seven years of this length agrees as well with some known clock of the field. The year is also close to 14 times that of planet c, but over the four years the two drift apart by more than a day. Only a few of the dips meet transits of b or c. With those cut out, the signal has 8.5σ instead of 9.1σ.

Hernandez (2026) had this signal in his files on December 16, with the same clock. On December 18 he warned that at such years his search cannot tell planets from noise: among 37,383 light curves turned upside down, three false signals with years of 36 to 46 days had passed his tests. His list of December 22 has one candidate with such a year, KIC 11822200 at 41.05 days, and he gives it a chance of 49% to be no planet. In our upside-down light eight signals with such years pass the raw pixels. The second check puts them at 6.1σ or less, and Maxwell-134 d at 8.5σ.

**Maxwell-139 b.** The table of all stars of Caceres et al. (2019) has the same year, 2.5606 days, as the strongest period of this star. Their classifier gave it a chance of 6% to be a planet, so it is not among their candidates. They saw this clock first, with another model of the noise. But they used the same light, so this is no independent proof. The loss of light lies 1.0 ± 0.4″ from the star. At 2.6σ this is the most significant offset of all, but among 11 candidates one like it can well be chance.

**Maxwell-140 c** (Kepler-1353). Hernandez (2026) had this signal on December 15 and set it aside as “probably a background source”. Two measures of his put the loss of light 1.6″ and 3.1″ from the star. But both values hang on the two dips of quarter 17. Without them his own numbers give 0.7″ at 2.4σ and 1.5″ at 1.6σ. Our second check, with 139 dips, puts the loss of light 0.3 ± 0.4″ from the star. Roman shows no neighbor within 5″. The nearest one that Gaia lists is 5.2″ away, and the place of the dips rules it out at 14.8σ. So we see no sign of a background source. Still, this candidate has the highest odds of all to be something else, 50%, nearly all of it for a planet that circles an unseen companion.

**Maxwell-141 b** (KOI-2957) is the smallest, with 0.63 Earth radii. Its single dips scatter more than the noise of the star allows. Much of that comes from one moment in the second quarter that is far too bright. Without the four dips that stick out most, the scatter is normal and the signal is as strong as before. Another project had this signal at half our year (Section 6). Then there would be a second dip halfway between two of ours. The light is lower by 14 ± 9 parts per million there, against 66 ± 9 at the dips. So the light speaks for a year of 3.21 days.

**Maxwell-142 b.** The loss of light lies 0.8 ± 0.4″ northwest of the star. Roman shows neighbors 1.2″ to the east, 2.9″ to the southwest and 4.7″ to the west. The place of the dips rules them out at 4.3σ, 8.3σ and 10.7σ. Hernandez (2026) had this signal in his files on December 16, with the same clock.

![Size and light of the candidates](../../figures/paper_1_figure_4_sizes.png){width=6.0in}

**Figure 4.** Radius and light of the 11 candidates among the planets and candidates that NASA lists around the same stars. Numbers are Maxwell numbers. Light is relative to what Earth gets. The plot leaves out planets of more than three Earth radii, and those that get more than 2,000 or less than 0.3 times Earth's light.

## 6. Earlier reports

A find counts as new only if we can find nobody who reported it before. For each star we compared the year with NASA's lists of signals from four runs of its pipeline and with its list of candidates, and looked it up in the NASA Exoplanet Archive, on ExoFOP, in exoplanet.eu, in the forums of Planet Hunters, on Skydex, in Gaia's Data Release 4 and in the newer catalogs of VizieR. We also searched the text of 16 papers for the stars and for the years:

- searches of the Kepler field by other teams: [Ofir & Dreizler 2013](https://arxiv.org/abs/1206.5347), [Huang et al. 2013](https://arxiv.org/abs/1205.6492), [Petigura et al. 2013](https://arxiv.org/abs/1311.6806), [Sanchis-Ojeda et al. 2014](https://arxiv.org/abs/1403.2379), [Dressing & Charbonneau 2015](https://arxiv.org/abs/1501.01623), Caceres et al. 2019, Kunimoto et al. 2020, Bryson et al. 2021, Wang et al. 2024, [Bienias & Szabó 2025](https://arxiv.org/abs/2501.09152), Liu et al. 2026, Yan et al. 2026, Priyanshu 2026 and [Hansen & Dittmann 2026](https://arxiv.org/abs/2608.23425)
- candidates of volunteers: [Wang et al. 2013](https://arxiv.org/abs/1301.0644) and [Schmitt et al. 2014](https://arxiv.org/abs/1310.5912)

None of these lists has one of the 11 as a planet or a candidate. The one early sign in them is the period in the table of Caceres et al. (2019) for the star of Maxwell-139 b.

**Three signals that Nicholas Hernandez had first.** For version 1 we had missed his public project *Kepler, searched again* ([Hernandez 2026](https://github.com/nichher/kepler-searched-again)). It holds three of the 11 with the same clocks: Maxwell-140 c since December 15, 2026, and Maxwell-134 d and Maxwell-142 b since December 16. All three passed the first tests of his program, and his own look-up found no earlier report of them. They are not among the seven candidates that he published on December 22. He was first, so we count only the other eight as new. All 11 keep their numbers. That another program finds the same three clocks shows that they are not made by ours. But the light is the same, so it does not rule out noise.

**Raw signals of others.** Two more projects on GitHub had one of the 11 among their raw signals. Neither claims it. PlanetFinder ([desenyon 2026](https://github.com/desenyon/PlanetFinder)) has had Maxwell-141 b since December 13, at 1.6052 days, half our year. In the light that it had held back for a test it saw no dip. In the project *wonder* ([Thakuria 2026](https://github.com/Krishiv-Thakuria/wonder)) the clock of Maxwell-134 d came up on December 15, at 41.079 days, and did not pass the test on held-back light.

**Zenodo.** Many new lists appear there. On December 26 we looked for the 11 stars in the titles and summaries of its deposits, which the index of [DataCite](https://datacite.org) holds as well, and in the files of 407 deposits that we had picked out and read for the Marion papers up to December 24. None has one of our signals. The files of all other deposits, and of all later ones, we have not read, because we could not open them this time. And the newest searches do not always publish all of their signals.

## 7. Signals that we set aside

Fifteen more real signals reach 6σ in all three ways and stay below 7σ. The light turned upside down has four signals between 6 and 7σ, and two more that just miss 6σ. So by our count about four of the 15 are noise, though anything from one to ten would fit (95% confidence). The others are probably real, but we cannot tell which they are. Two others come from a single quarter of light, too little to compare one half with the other. Table 6 lists all 17. They have no numbers, and we do not count them. We have not looked into the history of all of them as carefully as for the 11.

**Table 6. Signals set aside.** Depth and strength come from the final measurement. The radius (Earth = 1) is a rough value that follows from this depth. The times are good to about an hour.

| KIC | Known as | Mag | Year (days) | Mid-transit (BJD − 2,454,833) | Length (h) | Depth (ppm) | Radius | Dips | Quarters | Strength (σ) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 9811915 | KOI-7232 | 15.6 | 3.4841 | 777.27 | 1.7 | 267 ± 37 | 1.5 | 168 | 9 | 6.9 |
| 12116380 | Kepler-1123 | 14.8 | 8.2219 | 817.92 | 1.4 | 196 ± 22 | 1.2 | 145 | 17 | 6.9 |
| 7009179 | – | 14.4 | 2.9079 | 860.53 | 2.2 | 59 ± 9 | 0.6 | 444 | 17 | 6.9 |
| 10190873 | – | 15.5 | 1.2095 | 866.65 | 1.4 | 71 ± 10 | 0.6 | 1,069 | 17 | 6.8 |
| 7983449 | – | 15.6 | 3.3726 | 861.06 | 2.1 | 142 ± 21 | 1.0 | 318 | 14 | 6.8 |
| 10064256 | Kepler-1692 | 14.5 | 11.1852 | 885.58 | 1.4 | 106 ± 16 | 0.9 | 114 | 17 | 6.8 |
| 8564020 | – | 13.7 | 11.7413 | 863.05 | 2.6 | 63 ± 8 | 0.7 | 109 | 17 | 6.8 |
| 5962262 | Kepler-1966 | 14.8 | 12.1835 | 814.29 | 3.2 | 114 ± 17 | 0.9 | 99 | 17 | 6.8 |
| 10974176 | – | 15.6 | 2.9929 | 871.25 | 1.9 | 92 ± 13 | 0.7 | 435 | 17 | 6.7 |
| 9174862 | – | 16.0 | 3.2967 | 861.77 | 1.2 | 230 ± 35 | 1.3 | 384 | 17 | 6.6 |
| 6366817 | – | 14.3 | 1.6727 | 861.33 | 1.3 | 40 ± 6 | 0.5 | 771 | 17 | 6.5 |
| 6715368 | – | 15.1 | 2.7679 | 860.67 | 2.5 | 62 ± 10 | 0.7 | 456 | 17 | 6.4 |
| 11393970 | – | 15.4 | 5.6320 | 862.72 | 1.5 | 162 ± 25 | 1.1 | 179 | 14 | 6.4 |
| 9701450 | – | 14.9 | 11.0656 | 864.22 | 2.2 | 126 ± 19 | 0.9 | 110 | 17 | 6.3 |
| 6224166 | – | 15.9 | 0.8719 | 859.98 | 1.2 | 95 ± 14 | 0.5 | 1,467 | 17 | 6.3 |
| 9136993 | – | 16.7 | 3.2430 | 860.44 | 1.0 | 1,361 ± 174 | 1.7 | 25 | 1 | 7.7 |
| 8702130 | – | 15.9 | 4.7528 | 1582.19 | 0.9 | 1,303 ± 208 | 1.7 | 4 | 1 | 6.1 |

Four of the 15 circle stars with a known planet or candidate. Noise should put only 0.1 of its four signals there, so these four are probably real: KIC 9811915 (KOI-7232), KIC 12116380 (Kepler-1123), KIC 10064256 (Kepler-1692) and KIC 5962262 (Kepler-1966). Two of them have their own doubts. The dips of KIC 12116380 are twice as deep in the second half of the four years as in the first, 267 ± 32 against 124 ± 32 parts per million. And KIC 5962262 is probably a double star. Gaia's measurements fit a single star badly (a RUWE of 2.7, where about 1 is normal), and a study of LAMOST spectra ([Jing et al. 2025](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/277/15)) puts the chance of a second star in its light at 97%.

For KIC 6224166 the table of Caceres et al. (2019) has the same year as ours, 0.8719 days, as the strongest period of the star.

Other entries have doubts of their own. KIC 7009179 is probably a close double star (RUWE 10). The year of KIC 7983449 is one fifth of the time in which its star turns, 16.9 days. Three other stars have clocks that agree in part with that of KIC 10190873, where chance gives 0.5. Roman shows a faint star 1.0″ from KIC 6715368. KIC 9136993 is the star of Marion-G31, and our first Marion paper had set KIC 8702130 aside as well.

## 8. What could still be wrong

- **Noise.** Light turned upside down is a good stand-in for noise, but not a perfect one. Flares become dips in it that the real light does not have, and for long years it has three times as many signals as the real light. Sudden drops in the sensitivity of a pixel make dips in the real light and bumps in the other. Up to three of the 11 could be noise by our count, and that count rests on 75 signals, few of them with years as short as those of most of our candidates.
- **The limit.** We chose 7σ after we had seen the first results. The final measurement came later, but from the same light.
- **One program.** Only the second check tells the candidates from noise. Our own simpler measurement does not.
- **Companions.** About two of the 11 may circle a companion of the star that nobody sees.
- **What we miss.** No fake planets went through the raw pixels and the second check, so we do not know how many planets of this kind are left in the light. Four of the 11 scored only 6.6 to 7 in the search, below the limit of Table 2.
- **One telescope.** All dips come from Kepler. The deepest take away 0.05% of the light of a star of magnitude 15, too little for the telescopes that usually follow up on planets.
- **One mind.** The same AI model wrote the search and, in a separate instance, the second check. Both may share a blind spot.
- **Sizes of stars.** They rest on distance and color. An unseen companion also makes a star look larger than it is.

## 9. Conclusions

Kepler's first field probably still holds small planets that nobody has listed. After more than ten years of searches they lie at the edge of the noise, and a score alone cannot tell the two apart: our search found about as many signals in the light turned upside down as new ones in the real light. The raw pixels, the noise of each star and a strict limit left 11 candidates and none of the upside-down signals.

The best sign that many of them are real is where they are. Five of the 11 circle stars where a planet or a candidate is known, and so do four of the 15 signals just below the limit, but none of the 28 weaker ones. The next step is to search the sun-like stars of the same field in the same way.

## Use of AI, data and acknowledgments

**Use of AI.** Jason Peyton, an amateur astronomer, started the survey, asked for this search and set its goals. Claude, an AI model made by Anthropic (Claude Opus 5.6), designed and ran the search, wrote the code, made the figures and drafted this text. Another instance of the same model wrote the program for the second check, and a further one checked the text against the tables. They may share the same blind spots. No professional astronomer has reviewed the work yet, and it needs that review before it goes to a journal.

**Data.** Every measurement comes from public archives: MAST for the Kepler light and the Roman pictures, the ESA Gaia archive, and 2MASS. Maxwell Survey Data Release 1, which goes with this paper, is public at [github.com/ogienet/maxwell-survey](https://github.com/ogienet/maxwell-survey). It holds the tables, the results of the second check for all 160 signals, the light curves, the folded dips, the neighbors, the figures and the code. The single results of the 6,000 fake planets are there as well, in the file fake_planets_1_single_results.csv. The four papers and data releases of the Marion Survey are at [github.com/ogienet/marion-survey](https://github.com/ogienet/marion-survey).

**Acknowledgments.** This work uses data from the Kepler mission, which was funded by NASA’s Science Mission Directorate, and pictures of the Nancy Grace Roman Space Telescope, a NASA mission (program 1087). Both were obtained from the MAST archive at the Space Telescope Science Institute. It also uses data from the ESA mission Gaia, processed by the Gaia Data Processing and Analysis Consortium, and from the Two Micron All Sky Survey, a joint project of the University of Massachusetts and IPAC/Caltech, funded by NASA and the National Science Foundation. It made use of the NASA Exoplanet Archive and the Exoplanet Follow-up Observation Program website, both operated by Caltech under contract with NASA, and of the VizieR catalog service of the CDS in Strasbourg. We thank the volunteers of Planet Hunters, Brian Jordan, who was first to look in Roman's pictures for neighbors of Kepler's planet stars, and Nicholas Hernandez, who works in the open, so that we could see that he had three of the signals first. Software: asdf, astropy, batman, gwcs, matplotlib, numba, numpy, pandas, scipy and TRICERATOPS.

## Changes in version 3

- **Data.** Version 2 said that the single results of the 6,000 fake planets would follow. They are public now, and the part on the data names the file.

Nothing else changed.

## Changes in version 2

- **Credit.** Nicholas Hernandez had the signals of Maxwell-134 d, 140 c and 142 b before us. Version 1 called all 11 candidates new. We now count eight as new. Section 5 takes up his doubt about Maxwell-140 c, and Section 6 names two more projects that had one of the 11 among their raw signals.
- **Zenodo.** Version 1 said that we could not search it. We have now searched its titles and summaries, and the files of 407 deposits. The abstract names the gap that is left.
- **Maxwell-141 b.** A test of the light halfway between the dips speaks against a year of half the length.
- **Names.** The note to Table 1 says who had reported the three signals that are not ours.
- **Small slips.** 201 of the Marion candidates are new as far as we know, not 206. The first Marion paper had searched 3,945 of the 3,959 red dwarfs. The southwestern neighbor of Maxwell-142 stands 2.9″ away. The 3.1″ of version 1 were read from the blurred picture of Figure 2.

No candidate was added or removed, and no measured value of a candidate changed.

## References

- Akeson, R., et al. 2019, the Wide Field Infrared Survey Telescope (now Roman). [arXiv:1902.05569](https://arxiv.org/abs/1902.05569)
- Bienias, J., & Szabó, R. 2025, background exoplanet candidates in the original Kepler field. [arXiv:2501.09152](https://arxiv.org/abs/2501.09152)
- Borucki, W. J., et al. 2010, the Kepler mission. [doi:10.1126/science.1185402](https://doi.org/10.1126/science.1185402)
- Bryson, S., et al. 2021, rescuing unrecognized exoplanet candidates in Kepler data. [arXiv:2109.05398](https://arxiv.org/abs/2109.05398)
- Caceres, G. A., et al. 2019, autoregressive planet search: application to the Kepler mission. [arXiv:1905.09852](https://arxiv.org/abs/1905.09852), with the table [VizieR J/AJ/158/58](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/158/58)
- Coughlin, J. L., et al. 2014, contamination in the Kepler field. [arXiv:1401.1240](https://arxiv.org/abs/1401.1240)
- desenyon 2026, PlanetFinder: Kepler and TESS archive search. [github.com/desenyon/PlanetFinder](https://github.com/desenyon/PlanetFinder)
- Doyle, L. R., et al. 2011, Kepler-16: a transiting circumbinary planet. [arXiv:1109.3432](https://arxiv.org/abs/1109.3432)
- Dressing, C. D., & Charbonneau, D. 2015, planets of red dwarfs in the full Kepler data. [arXiv:1501.01623](https://arxiv.org/abs/1501.01623)
- Gaia Collaboration 2023, Gaia Data Release 3. [arXiv:2208.00211](https://arxiv.org/abs/2208.00211)
- Gaia Collaboration 2026, Gaia Data Release 4. [ESA](https://www.cosmos.esa.int/web/gaia/data-release-4)
- Giacalone, S., et al. 2021, TRICERATOPS. [arXiv:2002.00691](https://arxiv.org/abs/2002.00691)
- Hansen, M. T., & Dittmann, J. A. 2026, four new planet candidates from Kepler with periods of more than 342 days. [arXiv:2608.23425](https://arxiv.org/abs/2608.23425)
- Hernandez, N. 2026, Kepler, searched again: a rewrite of the Kepler Transit Planet Search. [github.com/nichher/kepler-searched-again](https://github.com/nichher/kepler-searched-again)
- Huang, X., Bakos, G. Á., & Hartman, J. D. 2013, 150 new transiting planet candidates from Kepler Q1-Q6 data. [arXiv:1205.6492](https://arxiv.org/abs/1205.6492)
- Jing, Y., et al. 2025, binary stars in LAMOST spectra. [VizieR J/ApJS/277/15](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/277/15)
- Jordan, B. 2026, Roman survey of 3,248 Kepler planet hosts, Skydex. [skydex.org](https://skydex.org/roman-wfi-kepler-exoplanet-neighbors)
- Kunimoto, M., Matthews, J. M., & Ngo, H. 2020, searching the entirety of Kepler data: 17 new planet candidates. [arXiv:2003.04397](https://arxiv.org/abs/2003.04397)
- Lissauer, J. J., et al. 2012, almost all of Kepler's multiple planet candidates are planets. [arXiv:1201.5424](https://arxiv.org/abs/1201.5424)
- Liu, Q., et al. 2026, DELOS: a deep learning search for faint transits in Kepler data. [arXiv:2605.29428](https://arxiv.org/abs/2605.29428)
- Morton, T. D., et al. 2016, false positive probabilities for all Kepler objects of interest. [arXiv:1605.02825](https://arxiv.org/abs/1605.02825)
- Ofir, A., & Dreizler, S. 2013, an independent planet search in the Kepler dataset. [arXiv:1206.5347](https://arxiv.org/abs/1206.5347)
- Pecaut, M. J., & Mamajek, E. E. 2013, colors and temperatures of dwarf stars. [arXiv:1307.2657](https://arxiv.org/abs/1307.2657)
- Petigura, E. A., Howard, A. W., & Marcy, G. W. 2013, prevalence of Earth-size planets orbiting Sun-like stars. [arXiv:1311.6806](https://arxiv.org/abs/1311.6806)
- Peyton, J. 2026a, The Marion Survey: rocky planet candidates around red dwarfs. [alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates](https://www.alphaxiv.org/abs/2612.marion-survey-rocky-planet-candidates)
- Peyton, J. 2026b, The Marion Survey II: planet candidates around orange and sun-like stars watched by K2. [alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2](https://www.alphaxiv.org/abs/2612.marion-survey-ii-orange-and-sun-like-stars-k2)
- Peyton, J. 2026c, The Marion Survey III: faint planet candidates of red dwarfs and candidates with long years in the light of K2. [alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2](https://www.alphaxiv.org/abs/2612.marion-survey-iii-faint-planets-long-years-k2)
- Peyton, J. 2026d, The Marion Survey IV: planet candidates with long years around stars that K2 watched more than once. [alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited](https://www.alphaxiv.org/abs/2612.marion-survey-iv-planets-long-years-k2-revisited)
- Priyanshu, P. 2026, EXOVEIL: a search for single transits in Kepler data. [arXiv:2606.02778](https://arxiv.org/abs/2606.02778)
- Sanchis-Ojeda, R., et al. 2014, a study of the shortest-period planets found with Kepler. [arXiv:1403.2379](https://arxiv.org/abs/1403.2379)
- Schmitt, J. R., et al. 2014, Planet Hunters VI. [arXiv:1310.5912](https://arxiv.org/abs/1310.5912)
- Skrutskie, M. F., et al. 2006, 2MASS. [doi:10.1086/498708](https://doi.org/10.1086/498708)
- Thakuria, K. 2026, wonder. [github.com/Krishiv-Thakuria/wonder](https://github.com/Krishiv-Thakuria/wonder)
- Thompson, S. E., et al. 2018, planetary candidates observed by Kepler VIII: Data Release 25. [arXiv:1710.06758](https://arxiv.org/abs/1710.06758)
- Wang, J., et al. 2013, Planet Hunters V. [arXiv:1301.0644](https://arxiv.org/abs/1301.0644)
- Wang, K., et al. 2024, small planets with very short years around Kepler's stars. [arXiv:2312.17382](https://arxiv.org/abs/2312.17382)
- Yan, X., et al. 2026, TransitNet: a deep learning search for faint transits. [arXiv:2606.18932](https://arxiv.org/abs/2606.18932)
