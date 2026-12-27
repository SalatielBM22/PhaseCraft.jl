<!-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22 -->
<!-- SPDX-License-Identifier: Apache-2.0 -->

# Stress suite results

Written by `test/stress/run_stress_suite.jl --report`. Do not edit by hand.

Each row compares a claim of the compiler with a measurement that shares no code with it. The group `refusal` checks that a specification no filter can meet delivers no file.

## deep

4 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| remez lowpass N=255 transition=0.08pi | both bands reach the levelled error of the solver within 1 percent | bits = 128; passband_db = -158.036; solver_db = -158.036; stopband_db = -158.036 | met |
| remez lowpass N=255 transition=0.08pi | certificate at most 2.0 dB above the measured peak, never below it | certificate_db = -157.727; measured_db = -158.036 | met |
| remez lowpass N=513 transition=0.04pi | both bands reach the levelled error of the solver within 1 percent | bits = 128; passband_db = -159.634; solver_db = -159.634; stopband_db = -159.634 | met |
| remez lowpass N=513 transition=0.04pi | certificate at most 2.0 dB above the measured peak, never below it | certificate_db = -159.259; measured_db = -159.634 | met |

## deep_1025

2 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| remez lowpass N=1025 transition=0.02pi | both bands reach the levelled error of the solver within 1 percent | bits = 128; passband_db = -159.915; solver_db = -159.915; stopband_db = -159.915 | met |
| remez lowpass N=1025 transition=0.02pi | certificate at most 2.0 dB above the measured peak, never below it | certificate_db = -158.461; measured_db = -159.915 | met |

## minimax

17 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| remez lowpass N=255 transition=0.01pi | both bands reach the levelled error of the solver within 1 percent | bits = 53; passband_db = -29.3227; solver_db = -29.3227; stopband_db = -29.3227 | met |
| remez lowpass N=255 transition=0.01pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -29.0783; measured_db = -29.3227 | met |
| remez lowpass N=513 transition=0.005pi | both bands reach the levelled error of the solver within 1 percent | bits = 53; passband_db = -29.5951; solver_db = -29.5951; stopband_db = -29.5951 | met |
| remez lowpass N=513 transition=0.005pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -29.5385; measured_db = -29.5951 | met |
| remez lowpass N=513 transition=0.01pi | both bands reach the levelled error of the solver within 1 percent | bits = 53; passband_db = -49.4842; solver_db = -49.4842; stopband_db = -49.4842 | met |
| remez lowpass N=513 transition=0.01pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -49.1858; measured_db = -49.4842 | met |
| remez lowpass N=1025 transition=0.005pi | both bands reach the levelled error of the solver within 1 percent | bits = 53; passband_db = -49.6026; solver_db = -49.6026; stopband_db = -49.6026 | met |
| remez lowpass N=1025 transition=0.005pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -49.2907; measured_db = -49.6026 | met |
| remez lowpass N=1025 transition=0.01pi | both bands reach the levelled error of the solver within 1 percent | bits = 53; passband_db = -87.2136; solver_db = -87.2136; stopband_db = -87.2136 | met |
| remez lowpass N=1025 transition=0.01pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -87.0288; measured_db = -87.2136 | met |
| LP against Remez N=65 transition=0.05pi | two solvers agree within 0.2 dB (the LP sees 6N points per band) | lp_db = -34.6279; remez_db = -34.6577; status = OPTIMAL | met |
| LP against Remez N=65 transition=0.12pi | two solvers agree within 0.2 dB (the LP sees 6N points per band) | lp_db = -69.1306; remez_db = -69.2537; status = OPTIMAL | met |
| LP against Remez N=129 transition=0.03pi | two solvers agree within 0.2 dB (the LP sees 6N points per band) | lp_db = -39.3333; remez_db = -39.3798; status = OPTIMAL | met |
| LP against Remez N=255 transition=0.02pi | two solvers agree within 0.2 dB (the LP sees 6N points per band) | lp_db = -48.8707; remez_db = -48.9818; status = OPTIMAL | met |
| remez asymmetric band-pass N=255 | no band exceeds the levelled error of the solver by 1 percent | bits = 128; solver = 0.0101622; weighted_errors = 0.0101622, 0.0101622, 0.0101622 | met |
| remez five-band N=255 | no band exceeds the levelled error of the solver by 1 percent | bits = 128; solver = 0.00125091; weighted_errors = 0.00125091, 0.00125091, 0.00125091, 0.00125091, 0.00125091 | met |
| remez band-stop N=513 | no band exceeds the levelled error of the solver by 1 percent | bits = 128; solver = 0.00172653; weighted_errors = 0.00172653, 0.00172653, 0.00172653 | met |

## conic

28 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| lp minimum phase N=33 0.2pi-0.4pi | the power spectrum stays positive between grid points | minimum = 1.02839e-08; status = ALMOST_OPTIMAL | met |
| lp minimum phase N=33 0.2pi-0.4pi | strictly minimum phase | max_k = 0.573684 | met |
| lp minimum phase N=33 0.2pi-0.4pi | stopband no worse than the solver's optimum plus the lift | claimed_db = -62.7571; measured_db = -65.5942 | met |
| lp minimum phase N=33 0.2pi-0.4pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -65.425; measured_db = -65.5942 | met |
| lp minimum phase N=65 0.3pi-0.4pi | the power spectrum stays positive between grid points | minimum = 1.02256e-08; status = ALMOST_OPTIMAL | met |
| lp minimum phase N=65 0.3pi-0.4pi | strictly minimum phase | max_k = 0.578386 | met |
| lp minimum phase N=65 0.3pi-0.4pi | stopband no worse than the solver's optimum plus the lift | claimed_db = -61.7441; measured_db = -64.6508 | met |
| lp minimum phase N=65 0.3pi-0.4pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -64.4297; measured_db = -64.6508 | met |
| lp minimum phase N=65 0.3pi-0.32pi | the power spectrum stays positive between grid points | minimum = 1e-08; status = OPTIMAL | met |
| lp minimum phase N=65 0.3pi-0.32pi | strictly minimum phase | max_k = 0.609296 | met |
| lp minimum phase N=65 0.3pi-0.32pi | stopband no worse than the solver's optimum plus the lift | claimed_db = -13.5451; measured_db = -13.5279 | met |
| lp minimum phase N=65 0.3pi-0.32pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -13.52; measured_db = -13.5279 | met |
| kyp_sdp minimum phase N=21 0.2pi-0.45pi | the power spectrum stays positive between grid points | minimum = 1e-08; status = ALMOST_OPTIMAL | met |
| kyp_sdp minimum phase N=21 0.2pi-0.45pi | strictly minimum phase | max_k = 0.637432 | met |
| kyp_sdp minimum phase N=21 0.2pi-0.45pi | stopband no worse than the solver's optimum plus the lift | claimed_db = -62.7527; measured_db = -64.6196 | met |
| kyp_sdp minimum phase N=21 0.2pi-0.45pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -64.5452; measured_db = -64.6196 | met |
| kyp_sdp minimum phase N=33 0.3pi-0.45pi | the power spectrum stays positive between grid points | minimum = 1e-08; status = ALMOST_OPTIMAL | met |
| kyp_sdp minimum phase N=33 0.3pi-0.45pi | strictly minimum phase | max_k = 0.640765 | met |
| kyp_sdp minimum phase N=33 0.3pi-0.45pi | stopband no worse than the solver's optimum plus the lift | claimed_db = -61.6105; measured_db = -63.6986 | met |
| kyp_sdp minimum phase N=33 0.3pi-0.45pi | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -63.4529; measured_db = -63.6986 | met |
| socp low delay N=65 delay=20.0 | stopband as reported within 0.2 dB, at the optimum within 5 percent | measured_db = -54.7915; optimum_db = -54.8001; reported_db = -54.7946; status = OPTIMAL | met |
| socp low delay N=65 delay=20.0 | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -54.6117; measured_db = -54.7915 | met |
| socp low delay N=127 delay=40.0 | stopband as reported within 0.2 dB, at the optimum within 5 percent | measured_db = -54.8659; optimum_db = -54.8718; reported_db = -54.8641; status = OPTIMAL | met |
| socp low delay N=127 delay=40.0 | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -54.6855; measured_db = -54.8659 | met |
| socp low delay N=127 delay=30.0 | stopband as reported within 0.2 dB, at the optimum within 5 percent | measured_db = -26.5216; optimum_db = -26.5271; reported_db = -26.5196; status = OPTIMAL | met |
| socp low delay N=127 delay=30.0 | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -26.4607; measured_db = -26.5216 | met |
| socp low delay N=201 delay=60.0 | stopband as reported within 0.2 dB, at the optimum within 5 percent | measured_db = -52.3124; optimum_db = -52.3438; reported_db = -52.3134; status = OPTIMAL | met |
| socp low delay N=201 delay=60.0 | certificate at most 0.5 dB above the measured peak, never below it | certificate_db = -51.9616; measured_db = -52.3124 | met |

## integer

9 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| sparse LP N=65 | reported band errors are the measured ones within 2 percent | passband = 0.00871045; reported = 0.00261646; reported_passband = 0.00870994; stopband = 0.00261659; zeros = 16 | met |
| sparse LP N=65 | limits kept within 2 percent after pruning | passband = 0.00871045; stopband = 0.00261659 | met |
| sparse LP N=127 | reported band errors are the measured ones within 2 percent | passband = 0.00795178; reported = 0.00239054; reported_passband = 0.00795191; stopband = 0.00239069; zeros = 38 | met |
| sparse LP N=127 | limits kept within 2 percent after pruning | passband = 0.00795178; stopband = 0.00239069 | met |
| sparse LP N=255 | reported band errors are the measured ones within 2 percent | passband = 0.0188235; reported = 0.00941742; reported_passband = 0.0188192; stopband = 0.00941757; zeros = 100 | met |
| sparse LP N=255 | limits kept within 2 percent after pruning | passband = 0.0188235; stopband = 0.00941757 | met |
| milp N=21 Q1.11 | integer taps, never worse than rounding the continuous optimum | fallback = false; milp_db = -40.9639; rounding_db = -40.0776; status = OPTIMAL | met |
| milp N=31 Q1.13 | integer taps, never worse than rounding the continuous optimum | fallback = false; milp_db = -43.2441; rounding_db = -42.7048; status = TIME_LIMIT | met |
| milp N=41 Q1.15 | integer taps, never worse than rounding the continuous optimum | fallback = false; milp_db = -39.5401; rounding_db = -39.4973; status = TIME_LIMIT | met |

## refusal

22 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| convex_socp N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 12.81 dB < required 120.0 dB; files =  | met |
| convex_lp N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 5.16 dB < required 120.0 dB; files =  | met |
| kyp_sdp N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 5.17 dB < required 120.0 dB; files =  | met |
| wls_qr N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 7.72 dB < required 120.0 dB; files =  | met |
| milp N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 12.26 dB < required 120.0 dB; files =  | met |
| csd_local_search N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 12.26 dB < required 120.0 dB; files =  | met |
| remez N=15 at 120 dB | refused, and no file is delivered | error = ProductionExportBlockedError: Production export blocked: quantized manifest bank phase_linear violated continuous stopband bound in [0.9425, 3.1416] rad/sample:; files =  | met |
| minimum phase N=15 at 120 dB | refused, and no file is delivered | error = ProductionExportBlockedError: Production export blocked: quantized manifest bank phase_minimum violated continuous stopband bound in [0.9425, 3.1416] rad/sample; files =  | met |
| half-band N=15 at 120 dB | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 32.47 dB < required 120.0 dB; files =  | met |
| wls_qr N=255 at 120 dB in Q1.15 (word length, not order) | refused, and no file is delivered | error = ArgumentError: Quantized realization stopband attenuation 69.95 dB < required 120.0 dB; files =  | met |
| sparse FIR with 98 percent zeros | refused, and no file is delivered | error = ArgumentError: No design meets the recipe limits. Closest candidate fails: [quantization.sparsity].min_zeros (missed by 0.34). Relax these limits, raise [design; files =  | met |
| room correction with a true peak of -60 dBTP | refused, and no file is delivered | error = ArgumentError: No design meets the recipe limits: rejected: multi-point ERB 1.8888039761873328 dB not below warm start 1.3104727480461709 dB; selected taps viol; files =  | met |
| wls_qr N=127 at 45 dB | attainable limit accepted | error =  | met |
| remez N=127 at 45 dB | attainable limit accepted | error =  | met |
| convex_socp N=101 at 40 dB | attainable limit accepted | error =  | met |
| convex_lp N=45 at 30 dB | attainable limit accepted | error =  | met |
| kyp_sdp N=21 at 20 dB | attainable limit accepted | error =  | met |
| milp N=21 at 20 dB | attainable limit accepted | error =  | met |
| csd_local_search N=61 at 20 dB | attainable limit accepted | error =  | met |
| minimum phase N=127 at 45 dB | attainable limit accepted | error =  | met |
| half-band N=15 at 20 dB | attainable limit accepted | error =  | met |
| sparse LP N=15 at 120 dB | refused by the solver | error = Baran sparse LP infeasible for given delta_p=1.0e-6, delta_s=1.0e-6 | met |

## gradients

24 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| adjoint M=64 N=8 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 2.6761e-15 | met |
| adjoint M=128 N=8 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 4.83882e-15 | met |
| adjoint M=64 N=24 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 4.3514e-15 | met |
| adjoint M=128 N=24 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 3.18699e-15 | met |
| adjoint M=64 N=48 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 4.09192e-14 | met |
| adjoint M=128 N=48 beta=20.0 random | equals the complex-step derivative to 1e-10 | relative_error = 9.7896e-15 | met |
| adjoint M=64 N=8 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 5.83635e-16 | met |
| adjoint M=128 N=8 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 1.47238e-15 | met |
| adjoint M=64 N=24 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 1.09569e-14 | met |
| adjoint M=128 N=24 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 4.44796e-15 | met |
| adjoint M=64 N=48 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 2.43439e-14 | met |
| adjoint M=128 N=48 beta=60.0 random | equals the complex-step derivative to 1e-10 | relative_error = 8.44358e-15 | met |
| adjoint M=64 N=8 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 1.27413e-15 | met |
| adjoint M=128 N=8 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 1.55078e-15 | met |
| adjoint M=64 N=24 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 5.21904e-15 | met |
| adjoint M=128 N=24 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 2.28982e-15 | met |
| adjoint M=64 N=48 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 4.84981e-15 | met |
| adjoint M=128 N=48 beta=20.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 6.12373e-15 | met |
| adjoint M=64 N=8 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 1.12204e-15 | met |
| adjoint M=128 N=8 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 2.78274e-15 | met |
| adjoint M=64 N=24 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 2.68143e-15 | met |
| adjoint M=128 N=24 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 2.67947e-15 | met |
| adjoint M=64 N=48 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 2.79744e-14 | met |
| adjoint M=128 N=48 beta=60.0 decay | equals the complex-step derivative to 1e-10 | relative_error = 3.03438e-15 | met |

## ddsp

44 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| ddsp 5 positions minimum budget=1x1 boost<=6.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 5 positions minimum budget=1x1 boost<=6.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.30537; start_db = 4.30772 | met |
| ddsp 5 positions minimum budget=1x1 boost<=6.0 dB | a result called feasible keeps the gain limit | gain_db = -1.41802; limit_db = 6 | met |
| ddsp 5 positions minimum budget=1x1 boost<=6.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 5 positions minimum budget=2x40 boost<=6.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 5 positions minimum budget=2x40 boost<=6.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.30464; start_db = 4.30772 | met |
| ddsp 5 positions minimum budget=2x40 boost<=6.0 dB | a result called feasible keeps the gain limit | gain_db = -1.35803; limit_db = 6 | met |
| ddsp 5 positions minimum budget=2x40 boost<=6.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 6 positions minimum budget=2x40 boost<=1.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 6 positions minimum budget=2x40 boost<=1.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.37915; start_db = 4.38796 | met |
| ddsp 6 positions minimum budget=2x40 boost<=1.0 dB | a result called feasible keeps the gain limit | gain_db = -2.04865; limit_db = 1 | met |
| ddsp 6 positions minimum budget=2x40 boost<=1.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 7 positions linear budget=1x1 boost<=6.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 7 positions linear budget=1x1 boost<=6.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.34486; start_db = 4.35306 | met |
| ddsp 7 positions linear budget=1x1 boost<=6.0 dB | a result called feasible keeps the gain limit | gain_db = -1.36388; limit_db = 6 | met |
| ddsp 7 positions linear budget=1x1 boost<=6.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 7 positions linear budget=2x40 boost<=3.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 7 positions linear budget=2x40 boost<=3.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.34333; start_db = 4.35306 | met |
| ddsp 7 positions linear budget=2x40 boost<=3.0 dB | a result called feasible keeps the gain limit | gain_db = -0.963645; limit_db = 3 | met |
| ddsp 7 positions linear budget=2x40 boost<=3.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 8 positions minimum budget=1x3 boost<=0.5 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 8 positions minimum budget=1x3 boost<=0.5 dB | accepted only if the error of the quantized taps went down | result_db = 4.3792; start_db = 4.38796 | met |
| ddsp 8 positions minimum budget=1x3 boost<=0.5 dB | a result called feasible keeps the gain limit | gain_db = -2.01014; limit_db = 0.5 | met |
| ddsp 8 positions minimum budget=1x3 boost<=0.5 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| ddsp 8 positions minimum budget=3x60 boost<=6.0 dB | the result never violates the limits more than the starting point | accepted = true; result = 0; start = 0 | met |
| ddsp 8 positions minimum budget=3x60 boost<=6.0 dB | accepted only if the error of the quantized taps went down | result_db = 4.37915; start_db = 4.38796 | met |
| ddsp 8 positions minimum budget=3x60 boost<=6.0 dB | a result called feasible keeps the gain limit | gain_db = -2.04864; limit_db = 6 | met |
| ddsp 8 positions minimum budget=3x60 boost<=6.0 dB | integer multiples of the Q1.23 step | taps = 255 | met |
| iir pole_zero_polar fc=40.0 Q=20.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.998 | met |
| iir pole_zero_polar fc=40.0 Q=20.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.743522; without_filter_db = 0.903741 | met |
| iir cytomic_svf fc=40.0 Q=20.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.999739 | met |
| iir cytomic_svf fc=40.0 Q=20.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.232244; without_filter_db = 0.903741 | met |
| iir pole_zero_polar fc=60.0 Q=30.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.99697 | met |
| iir pole_zero_polar fc=60.0 Q=30.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.783626; without_filter_db = 0.92204 | met |
| iir cytomic_svf fc=60.0 Q=30.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.999605 | met |
| iir cytomic_svf fc=60.0 Q=30.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.0254293; without_filter_db = 0.92204 | met |
| iir pole_zero_polar fc=100.0 Q=10.0 r_max=0.9995 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.9995 | met |
| iir pole_zero_polar fc=100.0 Q=10.0 r_max=0.9995 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.507202; without_filter_db = 1.91635 | met |
| iir cytomic_svf fc=100.0 Q=10.0 r_max=0.9995 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.999734 | met |
| iir cytomic_svf fc=100.0 Q=10.0 r_max=0.9995 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.644136; without_filter_db = 1.91635 | met |
| iir pole_zero_polar fc=12000.0 Q=25.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.98585 | met |
| iir pole_zero_polar fc=12000.0 Q=25.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.0292872; without_filter_db = 0.808569 | met |
| iir cytomic_svf fc=12000.0 Q=25.0 r_max=0.998 | stable after quantization; polar form also inside r_max, up to the coefficient step 2^-30 | pole_radius = 0.993858 | met |
| iir cytomic_svf fc=12000.0 Q=25.0 r_max=0.998 | the quantized sections come closer to the target than no filter at all | rms_error_db = 0.151412; without_filter_db = 0.808569 | met |

## multirate

44 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| cic R=32 stages=5 M=1 | ripple and stopband of the chain as reported, within 0.02 and 0.5 dB (a stopband below -200 dB counts as -200) | reported_ripple_db = 5.21723e-07; reported_stopband_db = -150.448; ripple_db = 5.21723e-07; stopband_db = -150.448 | met |
| cic R=32 stages=5 M=1 | register width covers the largest possible sum | bits = 41 | met |
| cic R=32 stages=5 M=2 | ripple and stopband of the chain as reported, within 0.02 and 0.5 dB (a stopband below -200 dB counts as -200) | reported_ripple_db = 8.31057e-12; reported_stopband_db = -289.973; ripple_db = 8.35686e-12; stopband_db = -288.586 | met |
| cic R=32 stages=5 M=2 | register width covers the largest possible sum | bits = 46 | met |
| cic R=8 stages=3 M=1 | ripple and stopband of the chain as reported, within 0.02 and 0.5 dB (a stopband below -200 dB counts as -200) | reported_ripple_db = 0.00225899; reported_stopband_db = -77.7187; ripple_db = 0.002259; stopband_db = -77.7186 | met |
| cic R=8 stages=3 M=1 | register width covers the largest possible sum | bits = 25 | met |
| cic R=64 stages=6 M=1 | ripple and stopband of the chain as reported, within 0.02 and 0.5 dB (a stopband below -200 dB counts as -200) | reported_ripple_db = 1.26645e-10; reported_stopband_db = -222.752; ripple_db = 1.26676e-10; stopband_db = -222.751 | met |
| cic R=64 stages=6 M=1 | register width covers the largest possible sum | bits = 52 | met |
| half-band N=31 | centre tap 1/2, exact zeros at every other tap on both sides, and symmetry | centre = 0.5 | met |
| half-band N=31 | both bands have the same error (power symmetry), the stopband is as reported within 0.1 dB and below -20 dB | reported_db = -57.3694; stopband_db = -57.3694 | met |
| half-band N=127 | centre tap 1/2, exact zeros at every other tap on both sides, and symmetry | centre = 0.5 | met |
| half-band N=127 | both bands have the same error (power symmetry), the stopband is as reported within 0.1 dB and below -20 dB | reported_db = -104.65; stopband_db = -104.65 | met |
| half-band N=255 | centre tap 1/2, exact zeros at every other tap on both sides, and symmetry | centre = 0.5 | met |
| half-band N=255 | both bands have the same error (power symmetry), the stopband is as reported within 0.1 dB and below -20 dB | reported_db = -86.7429; stopband_db = -86.7429 | met |
| farrow N=8 P=3 mu=0.0 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 0.00140327; limit = 0.00606584 | met |
| farrow N=8 P=3 mu=1.0e-9 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 0.00140327; limit = 0.00606584 | met |
| farrow N=8 P=3 mu=0.5 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 0.000951325; limit = 0.00606584 | met |
| farrow N=8 P=3 mu=0.999999999 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 0.00140327; limit = 0.00606584 | met |
| farrow N=12 P=5 mu=0.0 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.75276e-06; limit = 3.29571e-05 | met |
| farrow N=12 P=5 mu=1.0e-9 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.75276e-06; limit = 3.29571e-05 | met |
| farrow N=12 P=5 mu=0.5 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 3.26848e-06; limit = 3.29571e-05 | met |
| farrow N=12 P=5 mu=0.999999999 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.75276e-06; limit = 3.29571e-05 | met |
| farrow N=16 P=6 mu=0.0 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.33274e-05; limit = 0.00026875 | met |
| farrow N=16 P=6 mu=1.0e-9 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.33274e-05; limit = 0.00026875 | met |
| farrow N=16 P=6 mu=0.5 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 1.09692e-05; limit = 0.00026875 | met |
| farrow N=16 P=6 mu=0.999999999 | delay N/2 - 1 + mu within the reported ripple and phase error, and within 0.1 of the ideal response | error = 7.33274e-05; limit = 0.00026875 | met |
| lagrange N=3 D=1.000001 | moments up to order N vanish | largest = 1.76465e-23 | met |
| lagrange N=3 D=1.5 | moments up to order N vanish | largest = 0 | met |
| lagrange N=3 D=1.9999989999999999 | moments up to order N vanish | largest = 1.76465e-23 | met |
| lagrange N=7 D=3.000001 | moments up to order N vanish | largest = 7.56279e-24 | met |
| lagrange N=7 D=3.5 | moments up to order N vanish | largest = 0 | met |
| lagrange N=7 D=3.999999 | moments up to order N vanish | largest = 8.03547e-24 | met |
| lagrange N=11 D=5.000001 | moments up to order N vanish | largest = 2.22045e-16 | met |
| lagrange N=11 D=5.5 | moments up to order N vanish | largest = 0 | met |
| lagrange N=11 D=5.999999 | moments up to order N vanish | largest = 1.25205e-23 | met |
| thiran N=2 D=1.501 | delay at DC is D, poles inside the unit circle | delay = 1.501; pole_radius = 0.460978 | met |
| thiran N=2 D=2.0 | delay at DC is D, poles inside the unit circle | delay = 2; pole_radius = 0 | met |
| thiran N=2 D=2.499 | delay at DC is D, poles inside the unit circle | delay = 2.499; pole_radius = 0.217982 | met |
| thiran N=5 D=4.501 | delay at DC is D, poles inside the unit circle | delay = 4.501; pole_radius = 0.614347 | met |
| thiran N=5 D=5.0 | delay at DC is D, poles inside the unit circle | delay = 5; pole_radius = 0 | met |
| thiran N=5 D=5.499 | delay at DC is D, poles inside the unit circle | delay = 5.499; pole_radius = 0.311879 | met |
| thiran N=10 D=9.501 | delay at DC is D, poles inside the unit circle | delay = 9.501; pole_radius = 0.709096 | met |
| thiran N=10 D=10.0 | delay at DC is D, poles inside the unit circle | delay = 10; pole_radius = 0 | met |
| thiran N=10 D=10.499 | delay at DC is D, poles inside the unit circle | delay = 10.499; pole_radius = 0.414362 | met |

## warped

9 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| wfir lambda=0.5 N=24 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 7.4473e-16; erb_error_db = 0.78552; float32 = 1.13618e-07 | met |
| wfir lambda=0.5 N=64 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 1.25718e-15; erb_error_db = 0.74077; float32 = 1.94069e-07 | met |
| wfir lambda=0.5 N=128 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 1.92192e-15; erb_error_db = 0.521921; float32 = 2.61251e-07 | met |
| wfir lambda=0.766 N=24 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 8.91449e-16; erb_error_db = 0.744271; float32 = 1.19101e-07 | met |
| wfir lambda=0.766 N=64 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 8.4402e-16; erb_error_db = 0.509248; float32 = 1.92408e-07 | met |
| wfir lambda=0.766 N=128 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 1.81079e-15; erb_error_db = 0.269577; float32 = 2.64263e-07 | met |
| wfir lambda=0.9 N=24 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 5.72035e-16; erb_error_db = 0.541476; float32 = 1.27885e-07 | met |
| wfir lambda=0.9 N=64 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 8.76688e-16; erb_error_db = 0.222062; float32 = 2.23078e-07 | met |
| wfir lambda=0.9 N=128 | response equals the all-pass chain; Float32 runtime below 1e-4 against 256 bits | difference = 1.49075e-15; erb_error_db = 0.0529609; float32 = 2.86922e-07 | met |

## zeros

30 checks, 0 failed.

| Case | Rule | Measured | Result |
|---|---|---|---|
| zero extraction, simple zeros at 12 frequencies, margin 1.0e-8 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 7.03332e-16; strictly_minimum_phase = true | met |
| zero extraction, simple zeros at 12 frequencies, margin 1.0e-6 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 9.8097e-12; strictly_minimum_phase = true | met |
| zero extraction, simple zeros at 12 frequencies, margin 0.0001 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 9.81284e-08; strictly_minimum_phase = true | met |
| zero extraction, simple zeros at 12 frequencies | one margin up to 1e-4 gives a strictly minimum phase factor |  | met |
| zero extraction, double zero at pi, margin 1.0e-8 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 4.75671e-16; strictly_minimum_phase = false | met |
| zero extraction, double zero at pi, margin 1.0e-6 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 5.41097e-13; strictly_minimum_phase = false | met |
| zero extraction, double zero at pi, margin 0.0001 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 5.41542e-09; strictly_minimum_phase = true | met |
| zero extraction, double zero at pi | one margin up to 1e-4 gives a strictly minimum phase factor |  | met |
| zero extraction, zeros 1e-3 rad apart, margin 1.0e-8 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 2.48656e-16; strictly_minimum_phase = true | met |
| zero extraction, zeros 1e-3 rad apart, margin 1.0e-6 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 1.55223e-12; strictly_minimum_phase = true | met |
| zero extraction, zeros 1e-3 rad apart, margin 0.0001 | a returned factor has the same magnitude to 1e-6, and is called strictly minimum phase only if it is | residual = 1.55277e-08; strictly_minimum_phase = true | met |
| zero extraction, zeros 1e-3 rad apart | one margin up to 1e-4 gives a strictly minimum phase factor |  | met |
| zero extraction, zeros 1e-6 rad apart, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, zeros 1e-6 rad apart, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, zeros 1e-6 rad apart, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 4 at pi, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 4 at pi, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 4 at pi, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 8 at pi, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 8 at pi, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 8 at pi, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, order 4 at DC and at pi, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: the remainder still vanishes on the grid | met |
| zero extraction, order 4 at DC and at pi, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: the remainder still vanishes on the grid | met |
| zero extraction, order 4 at DC and at pi, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: the remainder still vanishes on the grid | met |
| zero extraction, double zero inside the band, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, double zero inside the band, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, double zero inside the band, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, triple zero inside the band, margin 1.0e-8 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, triple zero inside the band, margin 1.0e-6 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |
| zero extraction, triple zero inside the band, margin 0.0001 | refused only where refusing is allowed | error = Unit-circle zero extraction: zeros of even order or closer to the circle than the grid resolves | met |

