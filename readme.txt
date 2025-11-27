This "readme" file includes basic instructions to run ESLIM and reproduce the results stated in 
"ESLIM: Extended Sparse Learning via Iterative Minimization" by Avi Leikind and Ofer Amrani.

1) The main script to run is "main_ESLIM.m".

1a) The simulation type that is set (and the only one that runs with the attached code) is 'Radar'.

1b.i) Keep 'SINGLE_SNR_OR_SNR_SWEEP' to be 0 in order to run illustrative example of radar (recommended).
For this type of choice, 'SNRs_dB_to_sweep' should be a scalar, and is set to 20 by default.
Also, it's recommended to keep 'num_checks_per_comb' to be 1 (as set by default), to save unnecessary realizations (the
last realization only is being plotted anyway).
1b.ii) It is also possible to set 'SINGLE_SNR_OR_SNR_SWEEP' to be 1, if it is desired to evaluate various performance metrics.
It is a leftover from the research that had been performed during the Thesis work, and can be reproduced if desired.
In this case, set 'SNRs_dB_to_sweep' to the vector of SNRs you are interested to evaluate performance for.
Also, choose the number of realizations per SNR through the 'num_checks_per_comb' variable.
Finally, turn the 'plot_performance_vs_SNR_flag' to True in order to see the graphical results of this mode.

1c) To view an illustrative example's graphical results, keep the 'plot_last_run_comparison_flag' variable as true.

1d) The recommended approach of results' plotting ('plot_approach_of_last_run_comparison') is 1. Keep it as is.

1e) The current algorithms' hyperparameters reproduce the results shown in the paper.
However, some more interesting variables to be configured and tested (if desired) are:
1e.i) 'q_values_to_check': set a scalar or a vector of the q values to be examined. Values should be in the range [0, 1]. Default: 0.
1e.ii) 'pNorm_values_to_check': set a scalar or a vector of the p-norm values to be examined. Values should be positive only (and >= 2 for stability). Default: 2.
1e.iii) 'kernels_to_check': set a cell array of the kernels to be examined. Values can be 'Sqrt', 'Reg', 'CubeRoot'. Default: {'Sqrt'}.
Also note that 'alpha' is set according to the power kernel choice (automatically set in lines 172-178, according to the kernel).
1e.iv) 'x_and_p_init_types_to_check': set a cell array of x (and p, [x's power in this context]) initialization approach(es).
The values can be 'MF x 1st, p 2nd', 'MF p 1st, x 2nd', 'pinv'. Default: {'MF x 1st, p 2nd'}.
1e.v) 'eta_init_types_to_check': set a cell array of eta initialization approach(es).
The values can be 'Percentile & Exp. Dist.', 'Kernel(Variance Est.)', 'Generalized Noise Floor Est.'. Default: {'Percentile & Exp. Dist.'}.
1e.vi) 'comparable_algorithms': set a cell array of the comparable algorithms to be test along with ESLIM.
The values can be 'MMSE', 'OMP', 'CoSaMP', 'FOCUSS', 'IAA', 'SLIM'. Default: {'CoSaMP', 'FOCUSS', 'IAA', 'SLIM'}.
1e.vii) From line 117 (the comment: 'Prepare parameters for SLIM and other comparable algorithms'), there are the other 
algorithms parameters (summarized in Table 2 of the paper) that can be tuned if desired.

2) Another important script is "SLIM_Radar.m" that sets all the parameters of the Radar example (Table 1 of the paper) and prepares the 
appropriate dictionary matrix ('A'), that is used in the main script as a part of the basic model: y=Ax+n.

2a) In lines 1-19, the default parameters (summarized in Table 1 of the paper) are being set. Their meaning is noted at each line's comment, and is consistent
with the description from the paper (Section 3.1).

2b) In lines 21-32, the signal set that is being transmitted in the Radar example is being set. It is needed to uncomment the desired signal set to be used.
The options are as follows:
2b.i) Line 22: run 'GenerateSequenceSetWithCan'. It will prepare the CAN-based signal set from scratch.
2b.ii) Line 23: run 'CreateLFMSignal'. It will prepare the duplicated LFM signal set from scratch.
2b.iii) Line 24: load an already-generated CAN-based signal set of 32-samples length.
2b.iv) Line 25: load an already-generated CAN-based signal set of 64-samples length.
2b.v) Line 26: the same as Line 24, but WeCAN-based (weighted CAN). This signal family isn't described in the paper due to space limitation, but is described in Thesis book (Chapter 4.3.4.2).
2b.vi) Line 27: the same as Line 25, but WeCAN-based (weighted CAN). This signal family isn't described in the paper due to space limitation, but is described in Thesis book (Chapter 4.3.4.2).

2c) Note that 'main_ESLIM' runs 'SLIM_Radar' as a whole (when needed), so that SLIM_Radar's configuration should be set before running main_ESLIM.

3) For any questions or issues about the code, please contact us by email: avileikind@gmail.com or ofera@tauex.tau.ac.il
