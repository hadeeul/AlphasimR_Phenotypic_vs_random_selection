# Quantitative Genetics Simulation: Random Mating vs. Phenotypic Selection

An R-based simulation project using **`AlphaSimR`** to evaluate the **average phenotypic response** of **Average Daily Gain (ADG)** in Black Bengal goats under two breeding strategies: **Random Mating** and **Mass (Phenotypic) Selection**, accounting for sex differences and maternal Common Environmental Effects (CEE).

---

## Overview

Evaluating phenotypic trends in livestock requires accounting for non-genetic factors—such as sex differences and maternal common environmental effects—that can influence phenotypic selection decisions. This simulation tracks a closed Black Bengal goat population over **10 discrete generations** across **20 independent replicates** to compare average phenotypic performance:

* **Generations 0–3 (Shared Base Phase):** Both lines originate from the same randomly mated population to establish baseline allele frequencies and pedigree structure.
* **Generations 4–10 (Divergent Selection Phase):** The population branches into two parallel breeding schemes:
  1. **Random Selection (Control):** Sires and dams are sampled without regard to performance.
  2. **Phenotypic Selection:** Candidates are ranked on observed ADG, selecting the top 20 males and top 200 females as parents for the next generation.

---
## Repository Structure

* [`phn_rnd_sim.R`](phn_rnd_sim.R) — Main `AlphaSimR` simulation and `ggplot2` visualization script
* [`parameters.md`](parameters.md) — Literature references for trait and population parameters
* [`README.md`](README.md) — Project overview, methodology, and usage guide
* [`LICENSE`](LICENSE) — MIT License details
* [`expected_output/`](expected_output/) — Generated simulation outputs and summary notes
  * [`comparison_avg_phenotype.csv`](expected_output/comparison_avg_phenotype.csv) — Generation-wise average ADG table across 20 replicates
  * [`comparison_avg_phenotype.png`](expected_output/comparison_avg_phenotype.png) — High-resolution line plot comparing Random vs. Phenotypic selection
  * [`description.md`](expected_output/description.md) — Summary description of the output files

## Genetic & Simulation Parameters

The phenotypic variance (`Vp`) is partitioned into additive genetic (`Va`), maternal common environmental (`Vc`), and residual environmental (`Ve`) components:

`P = mu + Sex + A + C + E`

| Parameter | Symbol | Value | Description |
| :--- | :---: | :---: | :--- |
| **Population Mean** | `mu` | `26.47` | Baseline average daily gain (ADG, g/day) |
| **Sex Effect** | `sex_diff` | `+5.47` | Additional ADG effect applied to males |
| **Phenotypic SD** | `sd_p` | `11.63` | Standard deviation (`Vp = 135.26`) |
| **Narrow-Sense Heritability** | `h2` | `0.30` | Proportion of variance due to additive genetics (`Va = 0.30 * Vp`) |
| **Common Environment Ratio** | `c2` | `0.10` | Proportion of variance due to dam/maternal effect (`Vc = 0.10 * Vp`) |
| **Selected Males / Gen** | `nMale` | `20` | Number of sires selected per generation |
| **Selected Females / Gen** | `nFemale` | `200` | Number of dams selected per generation (10 dams per sire) |
| **Progeny per Mating** | `noOffspring` | `4` | Offspring produced per dam (`N = 800` individuals/gen) |
| **Genome Architecture** | — | `10 Chr` | 1,000 segregating sites & 100 QTLs per chromosome |
| **Simulation Replicates** | `nRuns` | `20` | Independent simulation runs averaged for final output |

**Note:** Detailed literature sources for the biological parameters are documented in [`parameters.md`](parameters.md).

---

## Methodology & Code Structure

1. **Founder Population (`runMacs2`):** Generates 500 historical founder individuals across 10 chromosomes (`histNe = 1000`, `histGen = 1000`) with an additive genetic trait (`addTraitA`) and systematic sex assignment (`yes_sys`).
2. **Phenotype Generation (`makepheno`):** Computes individual ADG by combining baseline mean (`mu`), male sex effect, true breeding value (`gv`), dam-specific common environmental effect (`C ~ N(0, Vc)`), and random residual error (`E ~ N(0, Ve)`).
3. **Mating Design (`makenextgen` & `makephenogen`):**
   * Uses a hierarchical mating design (`makeCross2`) where each of the 20 selected sires is mated to 10 unique dams (`200` matings total, yielding `800` progeny per generation).
   * `makenextgen` samples parents randomly; `makephenogen` ranks candidates by phenotypic ADG and selects the top 20 males (top 5%) and top 200 females (top 50%).
4. **Aggregation & Visualization:** Averages phenotypic trajectories across all 20 replicates from Generation 0 to 10 and plots the divergence starting at Generation 3.

---

## Prerequisites & Installation

Ensure you have **R (>= 4.0)** installed along with the required packages:

    install.packages(c("AlphaSimR", "ggplot2"))

---

## Usage

1. Clone this repository:

       git clone https://github.com/hadeeul/random-vs-phenotypic-selection.git
       cd random-vs-phenotypic-selection

2. Update the output directory path (`out_dir`) in the R script if needed (currently set to `"B:/my project/random_vs_phenotypic"`).
3. Run the simulation script in R or RStudio:

       source("simulation.R")

---

## Outputs

Running the script automatically creates the output directory and exports two files:

* **`comparison_avg_phenotype.csv`**: A summary table containing the mean ADG across 20 replicates for Generations `0` through `10` under both selection regimes.
* **`comparison_avg_phenotype.png`**: A high-resolution (`300 dpi`) line plot comparing average phenotypic trends over generations, with a vertical dashed marker at **Generation 3** indicating the onset of phenotypic selection.

---


## License

This project is licensed under the MIT License. See the `LICENSE` file for details.
