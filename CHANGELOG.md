# Change Log

## Jan 01, 2027 (v0.57.1)
- Improved the convergence of multi-trait REML/MINQUE, especially for highly correlated traits.
- Improved the speed of REML/MINQUE by using a blocked Cholesky decomposition and parallelizing several single-threaded steps.

## Jan 01, 2027 (v0.57.0)
- Added support for multi-trait predictions in --pred.
- Reduced the memory use of --make_grm by about half.
- Reduced the memory use of --reml/--minque by up to half with --save_memory.
- Reduced the memory use of --merge_grms, --deduct_grms, --make_fore, --simulate, and --pred, and parallelized their matrix operations.
- Increased the SNP batch size in --make_grm for more than 100,000 individuals to improve speed.

## Dec 27, 2026 (v0.56.0)
- Added support for PLINK 2 PGEN files in --make_grm (--pfile). Only hard calls are used.
- Improved the speed of genotype reading in --make_grm.
- Improved the speed of REML/MINQUE by parallelizing matrix operations.
- Changed the handling of missing genotypes in --make_grm. Results are unchanged for fully imputed data.

## Dec 09, 2025 (v0.55.1) 
- Fixed: variance component initial values in --grm_list can now be set to 0 (regression from v0.55.0). 
- Changed: --heritability now accepts 0 as a valid value.

## Jul 21, 2025 (v0.55.0)
- Added GRM subsetting functionality (--subset_grm with --keep).
- Enhanced REML/MINQUE GRM input: now supports the use of --grm_list and/or --binary_grm_file.
- Refactored code: moved REML functions to separate module and general cleanup.

## Jul 16, 2024 (v0.54.0)
- Implemented custom genotype coding for GRM computation (--snp_genotype_coding).

## May 16, 2024 (v0.53.2)
- Added the sampling variance-covariance matrix for all fixed-effect estimates to the BLUE output file.
- Corrected the fixed-effect estimate of the intercept.

## Jan 29, 2024 (v0.52.1)
- Fixed a bug in --pred. 

## Jan 27, 2024 (v0.52.0)
- Updated the structure of the .mq.vc.csv file format to improve readability.
- Eliminated subroutines related to eigen-decomposition-based single-GRM REML.

## Nov 26, 2023 (v0.51.0)
- Implemented multi-trait REML.
- Fine-tuned the threshold for rank determination.

## Sep 18, 2023 (v0.49.1)
- Added a flag (--exact_init) to initialize exact values for variance components.

## Apr 10, 2023 (v0.49.0)
- Enabled user-specified SNP weighting for dominance GRM.

## Sep 19, 2022
- Improved performance by reducing overhead.

## Sep 08, 2022
- Added a memory-saving mode (--save_memory).
- Improved GRM reading by multithreading.

## Aug 22, 2022
- Enabled on-the-fly genotype reading for making GRM.

## Jul 29, 2022
- Improved the computation of MAFs and HWE p-values by multithreading.

## Jul 15, 2022
- Added --deduct_grms for deducting GRMs.
- Added --dominance for computing dominance GRM.
- Added --make_core for computing COvariance between Random Effects (CORE).
- Added --make_fore for computing First-Order interaction between Random Effects (FORE).
- Improved --predict by outputting EBLUPs for each variance component.
- Improved --simulate by outputting the last 10% individuals' BLUPs.

## Jan 20, 2022
- Scaled logLL relative to null model.
- Added the sampling variance-covariance matrix of all VC estimates to the VC output file.

## Sep 06, 2021
- Fixed a bug in reading CSV files.

## Sep 02, 2021
- Added an output file to keep key information of --minque iterations.

## Aug 21, 2021
- Added an option --predict to predict total genetic values.
