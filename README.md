ProbStab R Package
ProbStab provides tools for probabilistic stability, performance, and risk analysis of genotypes evaluated across multiple environments. The package combines machine learning pipelines, bootstrap resampling, and classical analysis of variance (ANOVA) to support genotype evaluation and selection.
Installation
Install the package directly from GitHub using devtools:
# Install devtools if not already installed
install.packages("devtools")

# Install ProbStab from GitHub
devtools::install_github("Mohammadreza-shiri/ProbStab")
Main Functions
The package includes the following main functions:
* load_data(): Loads training and analysis datasets.
* ml_tcp_pipe(): Performs machine learning modeling and evaluates predictive performance.
* prob_stab_pipe(): Performs probabilistic stability and performance analysis.
* risk_potential_pipe(): Evaluates genotype risk and potential.
* ci_perf_pipe(): Generates confidence interval visualizations for genotype performance.
* perform_anova(): Performs classical ANOVA on observed data.
Usage
A complete example of the package workflow, including data loading, model fitting, stability analysis, risk and potential evaluation, and classical ANOVA, is provided in the Usage.txt file.
License
This package is licensed under the MIT License.
