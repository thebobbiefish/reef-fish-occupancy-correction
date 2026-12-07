# Correcting reef-fish surveys for the fish we miss

I am Bobbie J Suarez, a quantitative ecologist. This repository is a small, runnable example of a problem from my master's work at the University of Hawaii at Hilo. Divers counting reef fish miss species that are really there. The design I have in mind is the kind of survey run by NOAA's Coral Reef Ecosystem Program: many sites, and two replicate surveys at each site.

Every survey in this repository is simulated. The site labels are made up. There are no coordinates and no estimates from a field study.

## The problem

**Occupancy** is the share of sites where a species is present. The species can be present at a site even when nobody wrote it down.

**Detection probability** is the chance that a diver records the species on one survey when it is present. A blank on the datasheet can mean the species was absent, or that it was present and missed.

The raw tally, often called naive occupancy, is the share of sites where the species was recorded on at least one of the two surveys. That share falls short of true occupancy whenever detection is imperfect. The shortfall is small for a fish that is easy to see, and large for a fish that hides.

Two surveys still miss fish. They do give the model a way to estimate the miss rate, from sites where the species was seen on only one survey and from sites where it was seen on both.

## The approach

I fit a single-species occupancy model (MacKenzie et al. 2002, Ecology). The model has two pieces. The probability a site is occupied is called psi in the code. The detection probability is called p. Here, occupancy depends on a simulated reef-complexity score, and detection depends on a simulated visibility score for that survey. I fitted the original analysis in RPresence. This demo fits the same kind of model in R with the package unmarked (Fiske and Chandler 2011, Journal of Statistical Software).

For each species I compare four models. Occupancy is either constant or depends on reef complexity. Detection is either constant or depends on visibility. AIC is a score that trades off how well a model fits against how many parameters it has. I keep the model with the lowest AIC. Each fit is tried from the default start and from three jittered starts, and I keep the best likelihood, because a bad start can stop in the wrong place.

Two surveys produce only four possible records at a site: missed both times (00), seen only on the first (10), seen only on the second (01), or seen both times (11). I check the chosen model with the MacKenzie-Bailey test (MacKenzie and Bailey 2004, Journal of Agricultural, Biological, and Environmental Statistics). The test compares the counts of those four records with the counts the model expects. The reference distribution is a parametric bootstrap. I simulate new detection histories from the fitted model, refit, and recompute the chi-square, 250 times. The chi-square is large when the four counts disagree with the model.

**c-hat** is that chi-square divided by the average chi-square from the bootstrap. c-hat near 1 means the amount of scatter looks about right. c-hat above 1 means the data vary more than the model expects. That extra variation is called overdispersion. c-hat below 1 means the chi-square is smaller than the bootstrap average. The bootstrap values have a long right tail, so the average sits above the middle of the distribution, and c-hat can fall below 1 even when the observed value is typical. The p-value is the share of bootstrap chi-squares at least as large as the one from the fitted model. A small p-value is a sign of a bad fit. I skip the test when a species was detected at fewer than five sites, and when the fit is on the boundary (the next section).

When c-hat is above 1, I re-rank the models with QAIC. QAIC divides the fit by c-hat and then penalizes extra parameters, counting c-hat itself as one parameter:

QAIC = -2 log L / c-hat + 2(K + 1)

K is the number of parameters in the occupancy model. When c-hat is 1 or smaller, this re-ranking leaves the AIC order unchanged, so I keep the AIC ranking.

## What the figure shows

![Recorded at a site, versus actually present. Blue points are the raw share of sites where the species was seen. Orange points correct for missed detections. Black triangles are the true occupancy in the simulation. The open orange circle is a boundary estimate.](figures/naive_vs_corrected.png)

Each group is one simulated species. The percentage under the name is the detection probability I built into the simulation: the chance a diver records the species on one survey when it is present.

Blue is the raw result. Orange is occupancy after the model allows for fish that were missed. Black triangles are the true occupancy, which I know only because I simulated the data.

For the easy-to-see species, detection is about 87%. The raw share of sites is about 71%, and the corrected occupancy is about 73%, next to the true value of 73%.

For the moderately cryptic species, detection is about 43%. The raw share is about 43%. The corrected occupancy is about 65%, close to the true value of 61%. For the quite cryptic species, detection is about 31%. The raw share is about 28%, and the corrected occupancy is about 54%, next to the true value of 55%. In both cases the top model uses reef complexity and visibility. The fitted curves sit on top of the curves I simulated (`figures/covariate_effects.png`).

The very cryptic species is detected on about 4% of surveys when it is present. In this draw it was recorded at 13 sites, and never on both surveys at the same site. The model with the lowest AIC pushes occupancy up to about 99%, against a true value of 48%, and the largest standard error is about 35 on the logit scale. I mark that point as a boundary estimate and I do not treat it as an occupancy. Another model is about 1 AIC unit behind it and gives a much lower occupancy. Thirteen single detections cannot separate "present at about half the sites, and almost never seen" from "present almost everywhere, and almost never seen."

For the three species I could test, c-hat was about 0.41, 0.19, and 0.76, and the p-values were about 0.54, 0.84, and 0.43. None of those tests flag a bad fit, which is what I expect, because those species were simulated from the model I fitted. The bootstrap histogram is in `figures/gof_bootstrap.png`. c-hat was below 1, so QAIC leaves the top model unchanged. The script still writes the QAIC columns. On a run where c-hat comes out above 1, those columns re-rank the models.

## How to run it

Install [R](https://cran.r-project.org/) and then, in R:

```r
install.packages(c("unmarked", "data.table"))
```

From this folder:

```bash
Rscript R/run_demo.R
```

The script rebuilds the simulated data from seed 2026, fits the models, runs 250 bootstrap replicates for each species that can be tested, and writes the figures. A full run takes about half a minute. For a quicker look, with a noisier c-hat:

```bash
NSIM=50 Rscript R/run_demo.R
```

The figures and tables in the repository are from seed 2026 and 250 bootstrap replicates. I edit the scripts in Notepad++ on Windows. `.R`, `.md`, and `.txt` files are set to Windows line endings in `.gitattributes`.

## Repository layout

- `R/run_demo.R` runs the whole demo.
- `R/01_simulate_survey.R` builds the simulated survey.
- `R/02_fit_occupancy.R` fits the models, runs the goodness-of-fit test, and writes the QAIC columns.
- `R/03_make_figures.R` draws the figures. The palette is blue, orange, black, and gray.
- `R/demo_utils.R` holds the shared functions, including the MacKenzie-Bailey chi-square.
- `data/simulated/` holds the simulated survey. Labels run `site_001`, `site_002`, and so on.
- `output/` holds the model table, the species summary, the bootstrap draws, and the R session info.
- `figures/` holds the three figures.

## References

MacKenzie, D. I., J. D. Nichols, G. B. Lachman, S. Droege, J. A. Royle, and C. A. Langtimm. 2002. Estimating site occupancy rates when detection probabilities are less than one. Ecology 83:2248–2255.

MacKenzie, D. I., and L. L. Bailey. 2004. Assessing the fit of site-occupancy models. Journal of Agricultural, Biological, and Environmental Statistics 9:300–318.

Fiske, I., and R. Chandler. 2011. unmarked: an R package for fitting hierarchical models of wildlife occurrence and abundance. Journal of Statistical Software 43(10):1–23.

## License

MIT. Copyright Bobbie J Suarez. See [LICENSE](LICENSE).
