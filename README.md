# Scientific Computing and Simulation for Ecology and Evolution

This is my coursework for the Scientific Computing and Simulation for Ecology and Evolution module.

The coursework has three parts:

- **Part 1:** Comparing deterministic and stochastic population models.
- **Part 2:** Building a neutral community model in R.
- **Part 3:** Developing my own model to explore an ecological question.

I will use this repository to keep my code, results, figures and development diary.

## Development Diary

### 2026-11-26 [10:55] — Day 1

**What I did today**

Today I started by reading through the coursework instructions to understand what I need to do. There is quite a lot to cover, so I decided to split the work into ten days.

I created this GitHub repository and got the R code and matrix information provided for Part 1.

**AI Usage**

I used AI to help me understand the coursework requirements and make a ten-day plan. It also pointed out a few possible problems in the R code.

**Next Steps**

I will start by looking through the R code for Part 1 and trying to understand how the functions work. Then I will run the deterministic model using the given parameters before moving on to the stochastic model.

I want to make sure the basic model works before changing anything.

### 2026-11-26 19:25 — Day 1: First model test

**What I did**

I set up RStudio and connected my GitHub repository to my computer. I then loaded the `Demographic.R` file and used the matrices provided by the lecturer to test the deterministic model.

I started with 10 adults and ran the model for 24 time steps. The code worked without any errors and returned 25 values, including the starting population. The population increased from 10 to about 46.61 by the end of the simulation.

I also saved the code as `01_deterministic_test.R` and pushed it to GitHub.

**AI Usage**

I used AI to understand the model parameters. I ran the code myself and checked the results in RStudio.

**Reflection and Next Steps**

The deterministic model seems to work with the given parameters. My next step is to test the stochastic model and investigate any errors before starting the comparison plots.

### 2026-11-27 [16:28] — Day 2: Stochastic population model

**Plan for today**

Today I will continue working on Part 1. Yesterday I managed to run the deterministic model, so my next step is to get the stochastic model working.

I will first look through the functions in `Demographic.R` and check a few possible problems in the code. I want to understand what each function does before changing anything.

Once the code works, I will run the stochastic model with starting populations of 10 and 100 adults. I will use different random seeds to compare several simulation runs.

**What I expect**

I expect the stochastic simulations to give different results each time, even when the starting population is the same. I also think smaller populations may be more affected by random births and deaths.

**Testing**

I will start with short simulations and check that the results have the correct length and contain valid population sizes. I will also check whether using the same random seed produces the same result.

**AI Usage**

I plan to use AI to review the code and help identify possible errors.

### 2026-11-27 [17:21] — Day 2: Results and reflection

**What I did today**

Today I worked on the stochastic population model. At first, the code did not run because the `sum_vect()` function was missing. I added the function and managed to get the simulation working.

I also found that `rmultinom()` was making 11 random draws when only one was needed. I changed this to improve the code and kept the original file unchanged.

After fixing the code, I tested the model again. All the tests passed, including checking that the same random seed gave the same results.

I then made Figure 1A to compare deterministic and stochastic population changes. I used starting populations of 10 and 100 adults, with five stochastic runs for each. The graph shows that smaller populations have more variation relative to their size.

**AI Usage**

I used AI to help find problems in the code and checked the results myself.

**Reflection and Next Steps**

I learned that even a small error in the code can stop the whole simulation. I also noticed that different random runs can give quite different results, especially for smaller populations.

Tomorrow I will work on Figure 1B and use the HTC cluster to estimate extinction probabilities for different starting population sizes.

### 2026-11-29 [17:56] — Day 3: Extinction probability simulations

**Plan for today**

Today I will continue with Part 1 and work on Figure 1B. I have already completed Figure 1A, so the next step is to investigate how starting population size affects the chance of extinction.

I will use starting populations of 3, 10, 30 and 100 adults, and run each simulation for 120 time steps. I plan to use the HTC cluster to run multiple simulations and calculate the extinction probability for each population size.

**What I expect**

I expect smaller populations to have a higher chance of extinction because random changes in births and deaths may have a greater effect on them.

**Testing**

I will first test the simulation code on my computer before submitting jobs to the cluster. I will check the output length, random seeds and whether extinction is recorded correctly.

**AI Usage**

I plan to use AI to check the cluster scripts.

### 2026-11-29 [20:31] — Day 3: Results and reflection

**What I did today**

Today I wrote a batch simulation script for Part 1 to investigate how starting population size affects extinction probability.

I tested the script on my computer using starting populations of 3, 10, 30 and 100 adults. I ran two simulations for each population size, with 120 time steps per simulation. The script worked and saved the results correctly.

I also wrote a script for Figure 1B. It loads the results, calculates extinction probabilities and creates a graph with 95% confidence intervals.

In the small test, one of the two populations starting with 3 adults went extinct. None of the other six simulations went extinct. However, the sample size was too small to draw any conclusions.

I have decided to leave the full HTC simulations until Day 8, when I will use the university computing system.

**Reflection and Next Steps**

I learned how to save simulation results, load them again and calculate extinction probabilities.

The local workflow is now working, but Figure 1B is not finished because it still needs the full HTC results.

Tomorrow I will move on to Part 2 and start building the neutral community model in R.

### 2026-11-30 [19:40] — Day 4: Starting the neutral community model

**Plan for today**

Today I will start Part 2 of the coursework. The aim is to build a neutral community model in R and study how species richness changes over time.

I will use a community of 100 individuals, a speciation rate of 0.1 and a simulation length of 200 generations.

I will start by writing a function for one neutral step, where an individual dies and is replaced by a new individual. The new individual will either belong to an existing species or become a new species.

I will then test the function with small communities before running the full simulation.

**What I expect**

I expect the number of species to change over time because of random deaths, reproduction and speciation.

I also want to see whether communities starting with one species and communities starting with many species eventually reach a similar level of species richness.

**Testing**

I will check that the community size stays constant, species identities are recorded correctly and the simulation can be repeated using the same random seed.

**AI Usage**

I plan to use AI to help review the R code.

**Next Steps**

Once the basic neutral model works, I will use it to produce the species richness time series and species abundance distributions required for Figure 2.

### 2026-11-30 [20:37] — Day 4: Neutral community model results and reflection

**What I did today**

Today I started Part 2 of the coursework and built a basic neutral community model in R.

I first wrote a function to simulate one neutral step, where one individual dies and is replaced by the offspring of another individual. The offspring can also become a new species with a probability of 0.1.

I then created a function to simulate one generation and tested it using a community of 100 individuals. The community size stayed constant, and the reproducibility test passed.

Next, I ran the model for 200 generations using two different initial conditions: 100 different species and only one species.

The simulations ran without errors. The community starting with 100 species finished with 24 species, while the community starting with one species finished with 23.

I also plotted the species richness over time. Both communities appeared to approach a similar range of species richness, although more analysis is needed to confirm dynamic equilibrium.

**AI Usage**

I used AI to test code. I ran the simulations myself in RStudio and checked the outputs and graph.

**Reflection and Next Steps**

I learned how random deaths, reproduction and speciation can change the number of species in a community.

I found it interesting that two communities starting with very different species richness ended with similar numbers of species.

Tomorrow I will continue Part 2 by calculating species abundance distributions using octaves and combining the results into the final two-panel Figure 2.

### 2026-12-01 [17:01] — Day 5: Completing Part 2 and starting Part 3

**Plan for today**

Today I will continue Part 2 of the coursework. Yesterday I successfully simulated species richness over 200 generations using two different initial conditions.

My first task is to calculate species abundance distributions using octaves. I will then investigate the community structure at dynamic equilibrium by collecting results from several generations rather than using only one observation.

I will combine the species richness time series and species abundance distributions into the final two-panel figure for Part 2.

After completing Part 2, I will start planning Part 3 by choosing an ecological question and considering how to develop the neutral model.

**What I expect**

I expect the two communities to approach similar species richness and species abundance distributions over time, despite having different initial conditions.

**Testing**

I will test the octave calculations using small examples with known species abundances. I will also check that the final figure can be reproduced using a fixed random seed and that the complete script runs within one minute.

**AI Usage**

I plan to use AI to help review the R code and identify possible errors. I will run the code and check the results myself.

**Next Steps**

My aim is to finish Part 2 today and have a clear research question for Part 3 before starting the more substantial model development tomorrow.

### 2026-12-01 [18:40] — Day 5: Part 3 model testing

**What I did**

Today I started Part 3 by developing a nearly-neutral invasion model based on the neutral community model from Part 2.

I decided to investigate how reproductive advantage affects the probability that an introduced species replaces the resident community.

The model uses random mortality and fitness-weighted reproduction. I decided to stop speciation during the invasion phase to keep the model simple and avoid confusing species identity with descendants of the invader.

I ran 17 tests in RStudio, and all passed.

For a community of 20 individuals with a competitive advantage of 0.1, the simulated fixation probability was 0.099 from 2,000 repetitions. This was close to the theoretical value of 0.1032.

**AI Usage**

I used AI to test scripts, and review the research design and identify possible implementation risks. I ran the code and checked the results myself.

**Reflection and Next Steps**

The initial tests suggest that the model is behaving as expected. However, the tests do not guarantee that the larger simulations will run efficiently on the university HPC cluster.

My next step is to benchmark the model using the intended community size and prepare the HPC scripts, output files and analysis pipeline before visiting the university.

### 2026-12-02 [18:01] — Day 6: Preparing HPC deployment

**Plan**

Today I will prepare the HPC execution workflow for Part 1 and check that both Part 1 and Part 3 can be deployed reliably during my single university HPC visit.

For Part 1, I will preserve the tested demographic model and make minimal changes to the batch execution script. My priorities are separating local and formal results, preventing accidental file overwriting, checking random seeds and preparing PBS submission scripts.

I also plan to verify the analysis pipeline and prepare clear instructions for checking HPC outputs and collecting results.

**Predictions**

I expect the Part 1 extinction probability to be highest for the smallest initial population and to decrease as initial population size increases.

I expect the local smoke tests to produce correctly named output files without affecting formal results. Invalid inputs should cause clear errors.

**AI use**

I used AI to review the existing Part 1 scripts and identify risks.

**Testing strategy**

I will first run small local tests, verify file contents, repeat completed jobs to check overwrite protection, and test incorrect job indices and run modes. I will also test the Shell scripts locally before using PBS.

**Next steps**

Once these checks pass, I will complete the HPC deployment checklist and prepare the remaining Part 3 report components.

### 2026-12-02 [19:01] — Day 6: HPC pipeline testing and validation

**Work completed**

I updated the Part 1 extinction simulation script to separate local tests, smoke tests and formal HPC runs. I also prepared PBS array and single-job submission scripts. The corrected demographic model was left unchanged.

I updated the Figure 1B analysis script to support local testing, smoke testing, complete formal analysis and explicitly incomplete analysis.

**Testing and results**

The Part 1 R script and both Shell scripts passed syntax checks. A local smoke test completed eight simulations using the array script, and the single-job script correctly recognised the existing output without overwriting it.

I tested the overwrite protection by rerunning a completed task and changing its replicate count. The script skipped a compatible result and rejected incompatible settings. The saved file's SHA-256 checksum remained unchanged.

The Figure 1B smoke and local-test analyses both completed successfully.

Using synthetic data in a separate temporary directory, I tested the partial analysis with five of twenty tasks (800 records). The script correctly reported fifteen missing tasks and labelled the plot as incomplete.

I then tested the formal analysis with twenty synthetic task files (3,200 records). The script validated all records and generated PDF, PNG, CSV and RDA outputs. It also correctly rejected a deliberately corrupted random seed.

**Problems and limitations**

The partial-data plot has some overlap between its main title and subtitle. This is a presentation issue to fix before using the fallback figure.

All simulations and analysis tests today were performed on my Mac or with synthetic test data. They do not constitute a completed university HPC experiment. Actual PBS execution, cluster R availability and job logs still need to be verified.

**AI use and reflection**

I used AI to review the code.

**Next steps**

On 3 December, I will verify HPC access and R availability, run small cluster smoke tests, submit the compulsory Part 1 and Part 3 formal jobs, check their completion, and collect the results and separate stdout/stderr logs. I will then run the formal analyses on the verified HPC outputs.

### 2026-12-03 [13:30] — Day 7: University HPC simulations

**Plan**

Today is my only planned visit to the university HPC facilities. My main priority is to complete the compulsory HPC simulations for Part 1 and Part 3, verify that the results are valid, and preserve the output files and job logs.

I will first check access to the HPC login node, the PBS job scheduler, the availability of R and the project files. Before submitting full-scale simulations, I will run small smoke tests and inspect their outputs for errors.

For Part 1, the formal experiment consists of 20 array tasks, with 40 stochastic simulations for each of four initial adult population sizes (3, 10, 30 and 100). This gives 3,200 simulations in total, each lasting 120 time steps.

For Part 3, I plan to run 20 array tasks, each containing 250 independent invasion simulations for each selection advantage (s = 0, 0.02, 0.05 and 0.1), giving 20,000 simulations in total. I will use the previously tested model and analysis pipeline without changing the scientific assumptions.

**Predictions**

For Part 1, I predict that populations starting with fewer adults will have a higher probability of extinction after 120 time steps.

For Part 3, I predict that increasing the competitive advantage of a single introduced species will increase its probability of successful establishment. I will also investigate how the time to fixation varies with competitive advantage among successful invasions.

**Testing and risk management**

The execution and analysis pipelines were tested locally before today's visit. However, these tests do not guarantee successful execution on the university HPC.

I will verify the actual cluster environment, submit small tests before formal jobs, monitor PBS job status, check result files and keep representative standard-output and standard-error logs.

I will keep local and smoke-test data separate from formal HPC results. If some jobs fail, I will identify the missing tasks and attempt to rerun them. I will not describe incomplete results as a complete experiment.

**AI use**

I am using AI to help organise the HPC workflow, interpret command outputs and troubleshoot any deployment problems.

**Success criteria**

My goal is to obtain valid HPC-generated results for both compulsory experiments, preserve the required logs and submission scripts, and transfer the results safely for subsequent analysis and reporting.

**Next steps**

After the HPC runs, I will check the completeness of the datasets, generate the final figures, document the actual results and any problems encountered, and update this Development Diary again.

### 2026-12-03 — Day 7: Results and reflection

**HPC execution**

I successfully accessed Imperial's CX3 HPC cluster, verified PBSPro and loaded R/4.6.1-gfbf-2026.1. Both Part 1 and Part 3 passed their initial HPC smoke tests before the formal experiments were submitted.

For Part 1, all 20 PBS array tasks completed successfully. The formal analysis validated all 3,200 simulations, with 800 replicates per initial population size. The estimated extinction probabilities were 0.43625 (3 adults), 0.04125 (10 adults), 0 (30 adults) and 0 (100 adults). These results supported my prediction that smaller initial populations would be more vulnerable to extinction within 120 time steps. Figure 1B and the CSV/RDA summary files were generated successfully.

For Part 3, all 20 formal array tasks completed successfully. The analysis validated 80 RDS blocks containing 20,000 invasion simulations, with no missing blocks or censored runs. The observed fixation probabilities were 0.0126, 0.0248, 0.0426 and 0.0936 for selection advantages s = 0, 0.02, 0.05 and 0.1, respectively. Fixation probability increased with competitive advantage, consistent with my prediction. The theoretical fixation probabilities also fell within the corresponding 95% confidence intervals. The formal summary and three-panel PDF figure were saved.

**Problems and solutions**

The first Part 1 plotting attempt failed because the HPC login node did not provide an X11 display. The simulation data were unaffected. I confirmed that Cairo was available and reran the analysis with the Cairo bitmap device, which generated the required PNG and PDF successfully.

I also accidentally submitted the Part 3 formal array twice. I cancelled the duplicate PBS job before continuing and retained the original job. The final formal dataset passed the analysis pipeline's completeness and integrity checks.

**Reproducibility and backup**

Both formal experiments produced 20 successful stdout logs and no non-empty stderr logs. I retained three representative stdout/stderr pairs for each part, along with the PBS submission scripts.

I transferred the complete HPC archive to my Mac and verified that the compressed backup could be read. The formal data, analysis outputs and relevant logs were then integrated into the local project. The Part 3 PBS script was updated to load the verified R module and retain separate stdout/stderr logs.

**Reflection**

The local pipeline tests were useful, but the real HPC runs revealed cluster-specific issues that were not apparent during local development. Validating the individual task outputs and then analysing the complete datasets provided stronger evidence of successful execution than relying on PBS job status alone.

The compulsory HPC computations are now complete. Plan B was not needed. The next stage is to inspect and refine the figures, interpret the results, and prepare the final coursework report.

**AI use**

AI assisted with organising commands, interpreting HPC diagnostics and troubleshooting the plotting issue. I checked the actual outputs, task logs and analysis results before recording the conclusions.

### 2026-12-04 — Day 8: Figure review and results preparation

**Plan**

Today I will review the figures and simulation results from all three parts of the coursework.

For Part 1, I will check Figure 1A and Figure 1B, focusing on the population dynamics, extinction probabilities and presentation of the results.

For Part 2, I will review the species richness trajectories and octave distributions, checking whether the figures accurately represent the neutral community simulations.

For Part 3, I will examine the three-panel figure generated from the formal HPC results and prepare a conceptual diagram to explain the model structure and invasion process.

**Predictions**

For Part 1, I expect extinction probability to decrease as initial population size increases.

For Part 2, I expect communities starting from different species compositions to approach similar levels of species richness.

For Part 3, I expect fixation probability to increase with competitive advantage, although the effect on fixation time may be more complicated.

**Testing**

I will compare the figures with the numerical results, check the axis labels and legends, and identify any presentation problems. I will not change the validated model assumptions or rerun the completed HPC simulations.

**AI use**

I will use AI to assist with reviewing figure presentation.

**Next steps**

After completing the figure review, I will organise the final outputs and record today's results and reflections. The Part 3 report will be written on Day 10.

### 2026-12-04 — Day 8: Results and reflection

**Work completed**

Today I reviewed the final figures for all three parts of the coursework.

For Part 1, I checked Figure 1A and Figure 1B. The figures clearly distinguish deterministic and stochastic population dynamics and show the extinction probabilities estimated from the formal HPC simulations.

For Part 2, I reviewed the two-panel neutral community figure. The species richness trajectories from contrasting initial conditions approached similar ranges, and the octave distributions showed broadly comparable community structures.

For Part 3, I inspected the three-panel HPC results figure. The simulated fixation probabilities increased with competitive advantage, and the theoretical predictions were within the corresponding 95% confidence intervals.

I also created a conceptual workflow diagram for the nearly-neutral invasion model using Base R. It illustrates the burn-in process, invader introduction, stochastic competition and possible simulation outcomes.

**Testing and validation**

I checked all figures for major scientific inconsistencies, unclear labels and presentation problems. No major issues requiring changes were identified.

The conceptual diagram was generated as a PDF using a reproducible R script. I preserved the validated simulation models and formal HPC results without modification.

**Reflection**

Reviewing the figures together helped me understand how the three parts of the coursework connect. Part 1 demonstrates demographic stochasticity, Part 2 explores neutral community dynamics, and Part 3 extends the neutral framework to investigate competitive advantage.

The figures and numerical results are now organised for the final report.

**AI use**

AI assisted with reviewing the figures.

**Next steps**

On Day 9, I will focus on writing the Part 1 and Part 2 report sections. The Part 3 report will be written on Day 10.