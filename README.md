# Benchmarking computational methods for differential alternative polyadenylation analysis of 3' tag-based single-cell RNA-seq data
This repository contains R scripts that were used to generate results and plots for the paper titled "**Benchmarking computational methods for differential alternative polyadenylation analysis of 3' tag-based single-cell RNA-seq data**".  


**1. DEAPA_script/**: This directory contains code for running the DEAPA analysis methods, including 17 pA-level DEPA detection methods and 8 gene-level DEAPA gene detection methods.


**2. Benchmark/**: This directory contains scripts to evaluate the performance of the 25 DEAPA analysis methods acorss various aspects.

  **_DEAPA_functions.R_**: Common functions called by other scripts.
  
  **_readPACs.R_**: This script is used to  read the APA data output from [polyApipe](https://github.com/MonashBioinformaticsPlatform/polyApipe) and store it as a *PACdataset* object from [movAPA](https://github.com/BMILAB/movAPA/) for filtering, annotation, statistical analysis, and other operations.

  **_sim.pac_benchmark.R_**: This script is used to evaluate the performance of different methods for DEAPA gene detection using simulated datasets and plot the corresponding figures for the manuscript.
  
  **_DEPA_benchmark.R_**: This script is used to compare the number and consistency of DEPAs identified by different methods and plot the corresponding figures for the manuscript.
  
  **_DEPA_accuracy_benchmark.R_**: This script is used to evaluate the accuracy of DEPA detection by different methods based on the consensus DEPA set and plot the corresponding figures for the manuscript.
  
  **_DEAPA_benchmark.R_**: This script is used to evaluate the performance of different methods for DEAPA gene detection using real-world datasets, including detection sensitivity, consistency, accuracy evaluation, and downstream analyses, and plot the corresponding figures for the manuscript.
  
  **_DEPA_characteristics.R_**: This script is used to analyze the characteristics of DEPAs classified as TP, FP, TN, and FN for different methods, including pA expression, differential usage, and expression variability, and plot the corresponding figures for the manuscript.
  
   **_DEPA_vs_DEAPA.R_**: This script is used to compare DEAPA gene detection between pA-level and gene-level methods, including detection differences across DEAPA gene types and differences in APA index characteristics between overlapping and non-overlapping DEAPA genes, and plot the corresponding figures for the manuscript.
  
  **_summary_benchmark.R_**: This script is used to compare the time and memory consumption of different methods, summarize evaluation results, and plot the corresponding figures for the manuscript.
