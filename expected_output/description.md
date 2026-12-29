## Outputs

Running the script automatically creates the output directory and exports two files summarizing the mean Average Daily Gain (ADG, g/day) across 20 independent replicates from Generation 0 to Generation 10:

* **[`comparison_avg_phenotype.csv`](results/comparison_avg_phenotype.csv)**: Contains generation-wise average ADG values for both selection schemes. During the shared random-mating phase (Generations 0–3), mean ADG remains stable around `29.16–29.75` g/day. Following selection onset at Generation 3, **Phenotypic Selection** increases steadily to **`59.306` g/day** at Generation 10 (`+29.762` g/day gain over Generation 3), whereas **Random Selection** stays near baseline at **`27.996` g/day** (a net difference of **`31.310` g/day** by Generation 10).
* **[`comparison_avg_phenotype.png`](results/comparison_avg_phenotype.png)**: Visualizes the phenotypic trajectories across Generations 0–10, with a vertical dashed reference line at **Generation 3** marking the divergence between random mating and directional phenotypic selection.
