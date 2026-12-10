
## kolkata: 38 circuits

Verification labels per participant (all rows):

- qoptct: checked-numeric 5, checked-qcec 21, proved-within-eps 10, refuted 1, unverified 1
- qoptct_noblk: checked-numeric 5, checked-qcec 18, proved-within-eps 13, refuted 1, unverified 1
- qiskit: checked-numeric 3, checked-qcec 7, proved-within-eps 26, refuted 1, unverified 1
- qiskit_reloc: checked-numeric 3, checked-qcec 7, proved-within-eps 26, refuted 1, unverified 1
- qiskit_post: checked-numeric 3, checked-qcec 10, proved-within-eps 23, refuted 1, unverified 1
- tket: checked-numeric 1, checked-qcec 6, proved-within-eps 31
- tket_reloc: checked-numeric 1, checked-qcec 5, proved-within-eps 32

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 33/3/0 | 1.377 | 36 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 29/5/2 | 0.757 | 36 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 30/4/2 | 0.750 | 36 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 32/1/3 | 0.742 | 36 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 23/2/2 | 1.387 | 27 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 20/4/3 | 1.108 | 27 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity under the OTHER calibration snapshot | 13/2/4 | 1.316 | 19 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 30/5/1 | 1.259 | 36 |
| with the same region polish (+reloc) | 2q native gates | 28/6/2 | 0.775 | 36 |
| with the same region polish (+reloc) | 2q depth | 30/5/1 | 0.736 | 36 |
| with the same region polish (+reloc) | duration | 25/4/7 | 0.863 | 36 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 21/4/3 | 1.232 | 28 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 18/4/6 | 1.044 | 28 |
| with the same region polish (+reloc) | SIM state fidelity under the OTHER calibration snapshot | 11/2/6 | 1.334 | 19 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 28/7/1 | 1.259 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 27/7/2 | 0.792 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 27/8/1 | 0.750 | 36 |
| with polish + Qiskit O3 + OUR post-pass | duration | 23/6/7 | 0.882 | 36 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 21/4/3 | 1.232 | 28 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 17/5/6 | 1.044 | 28 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity under the OTHER calibration snapshot | 11/2/6 | 1.334 | 19 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 9, fewer 2q 3; Qiskit O3+reloc with our post-pass better than without: fidelity 7, fewer 2q 6.

Strategy that produced the qoptct result: qopt+hw 9, hw 9, hw+blk 6, qopt+hw+blk 4, qiskit+reloc 4, qopt+qiskit 3, qiskit 2, qiskit+reloc+blk 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): gf24_mult (model fidelity ratio 1.177, simulated state fidelity ratio 0.777); grover_6 (model fidelity ratio 2.642, simulated state fidelity ratio 0.740); medium_qec9xz_n17 (model fidelity ratio 0.641); qwalk_5 (model fidelity ratio 1.000, simulated state fidelity ratio 0.990); randomcircuit_10 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); small_dnn_n8 (model fidelity ratio 0.996, simulated state fidelity ratio 1.000); small_ising_n10 (model fidelity ratio 1.009, simulated state fidelity ratio 1.012); small_pea_n5 (model fidelity ratio 1.000, simulated state fidelity ratio 0.980); vqe_su2_10 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); wstate_16 (model fidelity ratio 1.000)
qoptct time per circuit (compile incl. its internal verification): median 11.5 s, max 119 s; final end-to-end check median 0.6 s.
Rows NOT verified (excluded from comparisons): 10: qft_16/qoptct=refuted; qft_16/qoptct_noblk=refuted; qft_16/qiskit=refuted; qft_16/qiskit_reloc=refuted; qft_16/qiskit_post=refuted; small_hhl_n7/qoptct=unverified; small_hhl_n7/qoptct_noblk=unverified; small_hhl_n7/qiskit=unverified; small_hhl_n7/qiskit_reloc=unverified; small_hhl_n7/qiskit_post=unverified

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 93 / 67 / 0.248 / 0.182 / checked-qcec | 107 / 78 / 0.193 / 0.159 / checked-qcec | 116 / 85 / 0.187 / 0.126 / checked-qcec | 107 / 78 / 0.193 / 0.159 / checked-qcec |
| barenco_tof_4 | 7 | 33 / 33 / 0.551 / 0.502 / checked-qcec | 78 / 59 / 0.381 / 0.259 / proved-within-eps | 78 / 70 / 0.321 / 0.234 / proved-within-eps | 78 / 59 / 0.381 / 0.259 / proved-within-eps |
| barenco_tof_5 | 9 | 46 / 46 / 0.403 / 0.327 / checked-qcec | 116 / 86 / 0.174 / 0.081 / checked-qcec | 135 / 100 / 0.131 / 0.053 / proved-within-eps | 116 / 86 / 0.174 / 0.081 / checked-qcec |
| cdkm_ripple_carry_adder_8 | 8 | 42 / 40 / 0.445 / 0.391 / checked-qcec | 70 / 63 / 0.329 / 0.282 / proved-within-eps | 65 / 60 / 0.312 / 0.238 / proved-within-eps | 70 / 63 / 0.329 / 0.282 / proved-within-eps |
| csla_mux_3 | 15 | 142 / 67 / 0.087 / - / checked-numeric | 142 / 82 / 0.065 / - / proved-within-eps | 159 / 82 / 0.008 / - / proved-within-eps | 142 / 82 / 0.065 / - / proved-within-eps |
| draper_qft_adder_8 | 8 | 54 / 36 / 0.471 / 0.457 / proved-within-eps | 71 / 51 / 0.382 / 0.288 / proved-within-eps | 78 / 61 / 0.233 / 0.158 / proved-within-eps | 71 / 51 / 0.382 / 0.288 / proved-within-eps |
| gf24_mult | 12 | 197 / 115 / 0.041 / 0.020 / checked-qcec | 203 / 123 / 0.035 / 0.005 / proved-within-eps | 240 / 136 / 0.024 / 0.026 / proved-within-eps | 203 / 123 / 0.035 / 0.005 / proved-within-eps |
| graphstate_16 | 16 | 18 / 6 / 0.701 / - / proved-within-eps | 28 / 11 / 0.556 / - / checked-numeric | 30 / 10 / 0.601 / - / checked-numeric | 28 / 6 / 0.614 / - / checked-numeric |
| grover_6 | 6 | 774 / 573 / 0.001 / 0.020 / checked-qcec | 783 / 646 / 0.000 / 0.027 / checked-qcec | 900 / 732 / 0.000 / 0.021 / checked-qcec | 783 / 646 / 0.000 / 0.027 / checked-qcec |
| hwb6 | 7 | 181 / 132 / 0.090 / 0.044 / checked-qcec | 200 / 165 / 0.075 / 0.042 / proved-within-eps | 225 / 187 / 0.055 / 0.029 / proved-within-eps | 200 / 165 / 0.075 / 0.042 / proved-within-eps |
| medium_bv_n14 | 14 | 22 / 22 / 0.451 / - / proved-within-eps | 49 / 37 / 0.217 / - / proved-within-eps | 40 / 34 / 0.216 / - / proved-within-eps | 48 / 34 / 0.249 / - / proved-within-eps |
| medium_multiplier_n15 | 15 | 249 / 130 / 0.005 / - / proved-within-eps | 439 / 239 / 0.000 / - / proved-within-eps | 554 / 301 / 0.000 / - / proved-within-eps | 439 / 239 / 0.000 / - / proved-within-eps |
| medium_qec9xz_n17 | 17 | 78 / 36 / 0.157 / - / checked-numeric | 95 / 43 / 0.134 / - / checked-numeric | 48 / 25 / 0.245 / - / proved-within-eps | 95 / 43 / 0.134 / - / checked-numeric |
| mod5_4 | 5 | 18 / 16 / 0.809 / 0.802 / checked-qcec | 45 / 45 / 0.583 / 0.509 / proved-within-eps | 27 / 19 / 0.738 / 0.732 / proved-within-eps | 45 / 45 / 0.583 / 0.509 / proved-within-eps |
| mod_mult_55 | 9 | 73 / 45 / 0.355 / 0.284 / checked-qcec | 83 / 49 / 0.289 / 0.206 / proved-within-eps | 89 / 66 / 0.251 / 0.175 / proved-within-eps | 83 / 49 / 0.289 / 0.206 / proved-within-eps |
| mod_red_21 | 11 | 140 / 99 / 0.046 / 0.019 / proved-within-eps | 194 / 156 / 0.026 / 0.017 / proved-within-eps | 202 / 144 / 0.011 / 0.008 / proved-within-eps | 194 / 156 / 0.026 / 0.017 / proved-within-eps |
| qaoa_10 | 10 | 161 / 95 / 0.058 / 0.013 / checked-qcec | 241 / 131 / 0.039 / 0.011 / proved-within-eps | 249 / 140 / 0.016 / 0.003 / proved-within-eps | 241 / 131 / 0.039 / 0.011 / proved-within-eps |
| qaoa_16 | 16 | 415 / 164 / 0.001 / - / checked-numeric | 610 / 237 / 0.000 / - / proved-within-eps | 708 / 266 / 0.000 / - / proved-within-eps | 610 / 237 / 0.000 / - / proved-within-eps |
| qft_16 | 16 | 343 / 83 / 0.011 / - / refuted | 377 / 130 / 0.003 / - / refuted | 546 / 218 / 0.000 / - / proved-within-eps | 377 / 130 / 0.003 / - / refuted |
| qft_8 | 8 | 74 / 43 / 0.384 / 0.347 / proved-within-eps | 87 / 57 / 0.330 / 0.269 / proved-within-eps | 121 / 77 / 0.216 / 0.176 / proved-within-eps | 87 / 57 / 0.330 / 0.269 / proved-within-eps |
| qftentangled_8 | 8 | 77 / 47 / 0.339 / 0.213 / proved-within-eps | 99 / 63 / 0.300 / 0.184 / proved-within-eps | 137 / 81 / 0.168 / 0.091 / proved-within-eps | 99 / 63 / 0.300 / 0.184 / proved-within-eps |
| qpeexact_10 | 10 | 120 / 46 / 0.251 / 0.236 / proved-within-eps | 142 / 73 / 0.152 / 0.131 / proved-within-eps | 202 / 118 / 0.055 / 0.048 / proved-within-eps | 126 / 67 / 0.156 / 0.124 / proved-within-eps |
| qwalk_5 | 5 | 501 / 442 / 0.007 / 0.033 / proved-within-eps | 501 / 442 / 0.007 / 0.033 / proved-within-eps | 600 / 555 / 0.002 / 0.033 / proved-within-eps | 501 / 442 / 0.007 / 0.033 / proved-within-eps |
| randomcircuit_10 | 10 | 754 / 313 / 0.000 / 0.004 / checked-qcec | 754 / 313 / 0.000 / 0.004 / checked-qcec | 1074 / 465 / 0.000 / 0.004 / checked-qcec | 754 / 313 / 0.000 / 0.004 / checked-qcec |
| rc_adder_6 | 14 | 104 / 66 / 0.097 / - / checked-numeric | 144 / 95 / 0.054 / - / proved-within-eps | 161 / 101 / 0.042 / - / proved-within-eps | 144 / 95 / 0.054 / - / proved-within-eps |
| small_adder_n10 | 10 | 57 / 54 / 0.284 / 0.202 / checked-qcec | 91 / 82 / 0.186 / 0.117 / proved-within-eps | 94 / 88 / 0.144 / 0.132 / proved-within-eps | 91 / 82 / 0.186 / 0.117 / proved-within-eps |
| small_dnn_n8 | 8 | 109 / 31 / 0.371 / 0.339 / checked-qcec | 109 / 31 / 0.371 / 0.339 / checked-qcec | 109 / 31 / 0.372 / 0.332 / checked-qcec | 109 / 31 / 0.371 / 0.339 / checked-qcec |
| small_hhl_n7 | 7 | 173 / 133 / 0.111 / - / unverified | 172 / 114 / 0.138 / - / unverified | 181 / 151 / 0.044 / 0.024 / checked-qcec | 172 / 114 / 0.138 / - / unverified |
| small_ising_n10 | 10 | 70 / 16 / 0.501 / 0.521 / checked-qcec | 90 / 20 / 0.441 / 0.453 / proved-within-eps | 90 / 20 / 0.441 / 0.443 / proved-within-eps | 72 / 16 / 0.497 / 0.515 / proved-within-eps |
| small_pea_n5 | 5 | 23 / 19 / 0.748 / 0.737 / checked-qcec | 26 / 22 / 0.726 / 0.752 / proved-within-eps | 29 / 26 / 0.673 / 0.662 / proved-within-eps | 23 / 19 / 0.748 / 0.737 / checked-qcec |
| small_qpe_n9 | 9 | 48 / 29 / 0.512 / 0.463 / checked-qcec | 67 / 60 / 0.300 / 0.250 / proved-within-eps | 80 / 47 / 0.245 / 0.177 / proved-within-eps | 62 / 49 / 0.315 / 0.282 / checked-qcec |
| small_sat_n7 | 7 | 75 / 50 / 0.402 / 0.337 / proved-within-eps | 97 / 73 / 0.273 / 0.206 / proved-within-eps | 112 / 81 / 0.238 / 0.175 / proved-within-eps | 93 / 69 / 0.276 / 0.219 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.670 / 0.637 / checked-qcec | 41 / 37 / 0.549 / 0.489 / proved-within-eps | 45 / 41 / 0.477 / 0.430 / proved-within-eps | 41 / 37 / 0.549 / 0.489 / proved-within-eps |
| tof_5 | 9 | 33 / 33 / 0.507 / 0.387 / checked-qcec | 63 / 57 / 0.325 / 0.219 / checked-qcec | 71 / 65 / 0.244 / 0.149 / proved-within-eps | 63 / 57 / 0.325 / 0.219 / checked-qcec |
| vbe_adder_3 | 10 | 50 / 37 / 0.405 / 0.473 / checked-qcec | 96 / 67 / 0.213 / 0.268 / proved-within-eps | 94 / 63 / 0.141 / 0.128 / proved-within-eps | 96 / 67 / 0.213 / 0.268 / proved-within-eps |
| vqe_su2_10 | 10 | 27 / 13 / 0.644 / 0.616 / checked-qcec | 27 / 13 / 0.644 / 0.616 / checked-qcec | 27 / 13 / 0.644 / 0.614 / proved-within-eps | 27 / 13 / 0.644 / 0.616 / checked-qcec |
| vqe_two_local_6 | 6 | 77 / 57 / 0.402 / 0.316 / checked-qcec | 104 / 67 / 0.332 / 0.228 / proved-within-eps | 76 / 65 / 0.365 / 0.241 / proved-within-eps | 104 / 67 / 0.332 / 0.228 / proved-within-eps |
| wstate_16 | 16 | 30 / 17 / 0.389 / - / checked-numeric | 30 / 17 / 0.389 / - / checked-numeric | 32 / 22 / 0.315 / - / proved-within-eps | 30 / 17 / 0.389 / - / checked-numeric |

## torino: 38 circuits

Verification labels per participant (all rows):

- qoptct: checked-numeric 4, checked-qcec 13, proved-within-eps 19, refuted 1, unverified 1
- qoptct_noblk: checked-numeric 4, checked-qcec 12, proved-within-eps 20, refuted 1, unverified 1
- qiskit: checked-numeric 5, checked-qcec 21, proved-within-eps 9, refuted 1, unverified 2
- qiskit_reloc: checked-numeric 4, checked-qcec 21, proved-within-eps 11, refuted 1, unverified 1
- qiskit_post: checked-numeric 4, checked-qcec 23, proved-within-eps 9, refuted 1, unverified 1
- tket: checked-numeric 4, checked-qcec 15, proved-within-eps 18, unverified 1
- tket_reloc: checked-numeric 6, checked-qcec 14, proved-within-eps 17, unverified 1

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 35/0/0 | 1.297 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 32/3/0 | 0.748 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 32/2/1 | 0.776 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 31/0/4 | 0.745 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 21/3/3 | 1.275 | 27 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 24/1/2 | 1.289 | 27 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 33/3/0 | 1.146 | 36 |
| with the same region polish (+reloc) | 2q native gates | 32/3/1 | 0.797 | 36 |
| with the same region polish (+reloc) | 2q depth | 31/3/2 | 0.780 | 36 |
| with the same region polish (+reloc) | duration | 31/2/3 | 0.769 | 36 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 24/2/2 | 1.224 | 28 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 22/5/1 | 1.048 | 28 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 32/4/0 | 1.145 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 31/4/1 | 0.797 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 30/3/3 | 0.800 | 36 |
| with polish + Qiskit O3 + OUR post-pass | duration | 30/2/4 | 0.773 | 36 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 24/2/2 | 1.211 | 28 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 21/5/2 | 1.048 | 28 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 20, fewer 2q 4; Qiskit O3+reloc with our post-pass better than without: fidelity 13, fewer 2q 9.

Strategy that produced the qoptct result: hw+blk 11, qopt+hw+blk 10, hw 8, qopt+hw 5, qopt+qiskit 1, qiskit+reloc+blk 1, qiskit+reloc 1, qiskit 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): mod5_4 (model fidelity ratio 1.051, simulated state fidelity ratio 0.963); mod_mult_55 (model fidelity ratio 0.990, simulated state fidelity ratio 1.161); qwalk_5 (model fidelity ratio 0.996, simulated state fidelity ratio 1.037); randomcircuit_10 (model fidelity ratio 1.161, simulated state fidelity ratio 0.796); small_dnn_n8 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); vqe_su2_10 (model fidelity ratio 1.000, simulated state fidelity ratio 1.005)
qoptct time per circuit (compile incl. its internal verification): median 13.0 s, max 930 s; final end-to-end check median 0.7 s.
Rows NOT verified (excluded from comparisons): 13: qft_16/qoptct=refuted; qft_16/qoptct_noblk=refuted; qft_16/qiskit=refuted; qft_16/qiskit_reloc=refuted; qft_16/qiskit_post=refuted; randomcircuit_10/qiskit=unverified; small_hhl_n7/qoptct=unverified; small_hhl_n7/qoptct_noblk=unverified; small_hhl_n7/qiskit=unverified; small_hhl_n7/qiskit_reloc=unverified; small_hhl_n7/qiskit_post=unverified; small_hhl_n7/tket=unverified; small_hhl_n7/tket_reloc=unverified

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 92 / 67 / 0.481 / 0.249 / checked-qcec | 110 / 86 / 0.431 / 0.198 / checked-qcec | 107 / 84 / 0.439 / 0.202 / checked-qcec | 113 / 83 / 0.431 / 0.217 / checked-qcec |
| barenco_tof_4 | 7 | 30 / 30 / 0.718 / 0.534 / checked-qcec | 77 / 62 / 0.604 / 0.399 / checked-qcec | 78 / 70 / 0.541 / 0.304 / checked-qcec | 77 / 62 / 0.604 / 0.399 / checked-qcec |
| barenco_tof_5 | 9 | 42 / 42 / 0.613 / 0.357 / checked-qcec | 117 / 92 / 0.401 / 0.139 / checked-qcec | 129 / 114 / 0.362 / 0.126 / proved-within-eps | 117 / 92 / 0.401 / 0.139 / checked-qcec |
| cdkm_ripple_carry_adder_8 | 8 | 42 / 39 / 0.672 / 0.445 / proved-within-eps | 67 / 61 / 0.546 / 0.333 / checked-qcec | 65 / 61 / 0.545 / 0.299 / proved-within-eps | 67 / 61 / 0.546 / 0.333 / checked-qcec |
| csla_mux_3 | 15 | 139 / 66 / 0.281 / - / checked-numeric | 148 / 81 / 0.245 / - / checked-numeric | 170 / 102 / 0.185 / - / checked-numeric | 145 / 71 / 0.245 / - / checked-numeric |
| draper_qft_adder_8 | 8 | 53 / 39 / 0.630 / 0.429 / proved-within-eps | 75 / 57 / 0.554 / 0.269 / proved-within-eps | 79 / 58 / 0.520 / 0.390 / proved-within-eps | 75 / 57 / 0.554 / 0.269 / proved-within-eps |
| gf24_mult | 12 | 211 / 115 / 0.232 / 0.066 / proved-within-eps | 212 / 137 / 0.204 / 0.025 / checked-qcec | 244 / 163 / 0.153 / 0.028 / proved-within-eps | 212 / 137 / 0.204 / 0.025 / checked-qcec |
| graphstate_16 | 16 | 18 / 4 / 0.597 / - / proved-within-eps | 28 / 9 / 0.552 / - / proved-within-eps | 43 / 13 / 0.537 / - / checked-numeric | 26 / 9 / 0.552 / - / proved-within-eps |
| grover_6 | 6 | 679 / 577 / 0.031 / 0.028 / checked-qcec | 798 / 657 / 0.018 / 0.024 / checked-qcec | 877 / 730 / 0.014 / 0.023 / checked-qcec | 798 / 657 / 0.018 / 0.021 / checked-qcec |
| hwb6 | 7 | 180 / 138 / 0.341 / 0.184 / checked-qcec | 200 / 165 / 0.276 / 0.107 / checked-qcec | 226 / 183 / 0.253 / 0.090 / checked-qcec | 197 / 160 / 0.277 / 0.104 / checked-qcec |
| medium_bv_n14 | 14 | 21 / 21 / 0.614 / - / proved-within-eps | 28 / 28 / 0.568 / - / proved-within-eps | 52 / 45 / 0.496 / - / proved-within-eps | 28 / 28 / 0.568 / - / proved-within-eps |
| medium_multiplier_n15 | 15 | 293 / 164 / 0.101 / - / checked-numeric | 429 / 239 / 0.034 / - / checked-numeric | 482 / 268 / 0.025 / - / checked-numeric | 429 / 239 / 0.034 / - / checked-numeric |
| medium_qec9xz_n17 | 17 | 58 / 25 / 0.431 / - / proved-within-eps | 105 / 40 / 0.357 / - / proved-within-eps | 59 / 25 / 0.424 / - / checked-numeric | 105 / 40 / 0.357 / - / proved-within-eps |
| mod5_4 | 5 | 18 / 16 / 0.855 / 0.808 / proved-within-eps | 45 / 45 / 0.746 / 0.645 / proved-within-eps | 27 / 19 / 0.814 / 0.839 / proved-within-eps | 45 / 45 / 0.746 / 0.645 / proved-within-eps |
| mod_mult_55 | 9 | 68 / 44 / 0.546 / 0.392 / proved-within-eps | 85 / 53 / 0.551 / 0.337 / checked-qcec | 80 / 56 / 0.484 / 0.338 / proved-within-eps | 85 / 53 / 0.551 / 0.337 / checked-qcec |
| mod_red_21 | 11 | 140 / 115 / 0.283 / 0.137 / checked-qcec | 192 / 146 / 0.208 / 0.052 / checked-qcec | 204 / 146 / 0.184 / 0.064 / checked-qcec | 188 / 136 / 0.209 / 0.039 / checked-qcec |
| qaoa_10 | 10 | 162 / 75 / 0.319 / 0.061 / checked-qcec | 227 / 123 / 0.222 / 0.037 / proved-within-eps | 274 / 158 / 0.170 / 0.016 / proved-within-eps | 222 / 120 / 0.224 / 0.038 / checked-qcec |
| qaoa_16 | 16 | 430 / 169 / 0.042 / - / checked-numeric | 633 / 230 / 0.014 / - / proved-within-eps | 721 / 257 / 0.008 / - / proved-within-eps | 633 / 230 / 0.014 / - / proved-within-eps |
| qft_16 | 16 | 343 / 83 / 0.114 / - / refuted | 397 / 161 / 0.065 / - / refuted | 583 / 221 / 0.018 / - / checked-numeric | 377 / 141 / 0.079 / - / refuted |
| qft_8 | 8 | 75 / 45 / 0.580 / 0.461 / proved-within-eps | 85 / 55 / 0.538 / 0.382 / proved-within-eps | 121 / 85 / 0.412 / 0.205 / checked-qcec | 85 / 55 / 0.544 / 0.420 / proved-within-eps |
| qftentangled_8 | 8 | 80 / 51 / 0.588 / 0.349 / proved-within-eps | 100 / 66 / 0.484 / 0.238 / proved-within-eps | 139 / 92 / 0.371 / 0.103 / proved-within-eps | 100 / 66 / 0.484 / 0.238 / proved-within-eps |
| qpeexact_10 | 10 | 120 / 46 / 0.438 / 0.330 / checked-qcec | 151 / 98 / 0.320 / 0.149 / checked-qcec | 191 / 108 / 0.254 / 0.057 / proved-within-eps | 151 / 98 / 0.320 / 0.149 / checked-qcec |
| qwalk_5 | 5 | 503 / 446 / 0.086 / 0.048 / checked-qcec | 513 / 449 / 0.085 / 0.045 / checked-qcec | 622 / 563 / 0.058 / 0.037 / checked-qcec | 503 / 444 / 0.086 / 0.047 / checked-qcec |
| randomcircuit_10 | 10 | 799 / 471 / 0.012 / 0.002 / checked-numeric | 772 / 465 / 0.010 / 0.003 / checked-numeric | 918 / 534 / 0.004 / 0.002 / checked-numeric | 772 / 465 / 0.010 / 0.003 / checked-numeric |
| rc_adder_6 | 14 | 101 / 68 / 0.337 / - / proved-within-eps | 152 / 88 / 0.243 / - / checked-numeric | 179 / 127 / 0.161 / - / proved-within-eps | 144 / 84 / 0.249 / - / checked-numeric |
| small_adder_n10 | 10 | 57 / 54 / 0.543 / 0.315 / proved-within-eps | 94 / 84 / 0.398 / 0.130 / checked-qcec | 93 / 86 / 0.417 / 0.141 / proved-within-eps | 94 / 84 / 0.398 / 0.130 / checked-qcec |
| small_dnn_n8 | 8 | 109 / 31 / 0.516 / 0.476 / checked-qcec | 109 / 31 / 0.516 / 0.476 / checked-qcec | 113 / 58 / 0.451 / 0.236 / checked-qcec | 109 / 31 / 0.516 / 0.476 / checked-qcec |
| small_hhl_n7 | 7 | 178 / 122 / 0.324 / - / unverified | 181 / 131 / 0.349 / - / unverified | 197 / 156 / 0.286 / - / unverified | 181 / 131 / 0.349 / - / unverified |
| small_ising_n10 | 10 | 70 / 16 / 0.581 / 0.577 / checked-qcec | 90 / 20 / 0.531 / 0.478 / checked-qcec | 72 / 36 / 0.533 / 0.338 / checked-qcec | 90 / 20 / 0.531 / 0.478 / checked-qcec |
| small_pea_n5 | 5 | 23 / 21 / 0.826 / 0.853 / proved-within-eps | 28 / 26 / 0.801 / 0.798 / checked-qcec | 28 / 26 / 0.806 / 0.821 / proved-within-eps | 29 / 26 / 0.802 / 0.806 / checked-qcec |
| small_qpe_n9 | 9 | 46 / 27 / 0.679 / 0.553 / proved-within-eps | 77 / 70 / 0.516 / 0.216 / proved-within-eps | 83 / 44 / 0.557 / 0.384 / proved-within-eps | 73 / 62 / 0.523 / 0.273 / checked-qcec |
| small_sat_n7 | 7 | 83 / 58 / 0.541 / 0.337 / checked-qcec | 102 / 77 / 0.517 / 0.263 / checked-qcec | 112 / 89 / 0.450 / 0.222 / proved-within-eps | 102 / 77 / 0.517 / 0.263 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.758 / 0.670 / proved-within-eps | 41 / 37 / 0.707 / 0.557 / checked-qcec | 41 / 37 / 0.705 / 0.604 / checked-qcec | 41 / 37 / 0.707 / 0.557 / checked-qcec |
| tof_5 | 9 | 33 / 31 / 0.666 / 0.418 / proved-within-eps | 60 / 56 / 0.579 / 0.265 / checked-qcec | 58 / 52 / 0.567 / 0.345 / checked-qcec | 60 / 56 / 0.579 / 0.265 / checked-qcec |
| vbe_adder_3 | 10 | 36 / 27 / 0.632 / 0.528 / proved-within-eps | 92 / 68 / 0.428 / 0.322 / checked-qcec | 90 / 66 / 0.454 / 0.242 / checked-qcec | 92 / 68 / 0.428 / 0.322 / checked-qcec |
| vqe_su2_10 | 10 | 27 / 13 / 0.695 / 0.659 / checked-qcec | 27 / 13 / 0.695 / 0.656 / checked-qcec | 27 / 13 / 0.695 / 0.641 / checked-qcec | 27 / 13 / 0.695 / 0.656 / checked-qcec |
| vqe_two_local_6 | 6 | 73 / 52 / 0.635 / 0.412 / proved-within-eps | 110 / 72 / 0.538 / 0.305 / checked-qcec | 76 / 65 / 0.568 / 0.391 / checked-qcec | 104 / 70 / 0.549 / 0.317 / checked-qcec |
| wstate_16 | 16 | 30 / 19 / 0.548 / - / proved-within-eps | 30 / 17 / 0.534 / - / proved-within-eps | 30 / 17 / 0.533 / - / proved-within-eps | 30 / 17 / 0.534 / - / proved-within-eps |

## sherbrooke: 38 circuits

Verification labels per participant (all rows):

- qoptct: checked-numeric 9, checked-qcec 27, refuted 1, unverified 1
- qoptct_noblk: checked-numeric 9, checked-qcec 27, refuted 1, unverified 1
- qiskit: checked-numeric 8, checked-qcec 27, refuted 1, unverified 2
- qiskit_reloc: checked-numeric 9, checked-qcec 27, refuted 1, unverified 1
- qiskit_post: checked-numeric 9, checked-qcec 27, refuted 1, unverified 1
- tket: checked-numeric 3, checked-qcec 15, proved-within-eps 20
- tket_reloc: checked-numeric 9, checked-qcec 27, refuted 1, unverified 1

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 35/0/0 | 1.718 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 31/4/0 | 0.736 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 30/4/1 | 0.722 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 31/0/4 | 0.745 | 35 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 24/2/1 | 1.633 | 27 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 25/1/1 | 1.371 | 27 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 31/3/2 | 1.250 | 36 |
| with the same region polish (+reloc) | 2q native gates | 29/3/4 | 0.803 | 36 |
| with the same region polish (+reloc) | 2q depth | 29/3/4 | 0.772 | 36 |
| with the same region polish (+reloc) | duration | 30/1/5 | 0.781 | 36 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 25/3/0 | 1.312 | 28 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 22/3/3 | 1.156 | 28 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 31/3/2 | 1.231 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 29/3/4 | 0.803 | 36 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 29/3/4 | 0.778 | 36 |
| with polish + Qiskit O3 + OUR post-pass | duration | 30/1/5 | 0.783 | 36 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 25/3/0 | 1.312 | 28 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 22/3/3 | 1.156 | 28 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 17, fewer 2q 5; Qiskit O3+reloc with our post-pass better than without: fidelity 9, fewer 2q 1.

Strategy that produced the qoptct result: hw+blk 12, qopt+hw+blk 10, qopt+hw 6, hw 6, qiskit+reloc 2, qopt+qiskit 1, qiskit 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): csla_mux_3 (model fidelity ratio 0.789); grover_6 (model fidelity ratio 1.924, simulated state fidelity ratio 0.991); qwalk_5 (model fidelity ratio 0.982, simulated state fidelity ratio 1.019); small_dnn_n8 (model fidelity ratio 0.999, simulated state fidelity ratio 0.992); vqe_su2_10 (model fidelity ratio 0.993, simulated state fidelity ratio 1.000); wstate_16 (model fidelity ratio 1.004)
qoptct time per circuit (compile incl. its internal verification): median 17.4 s, max 263 s; final end-to-end check median 1.4 s.
Rows NOT verified (excluded from comparisons): 13: qft_16/qoptct=refuted; qft_16/qoptct_noblk=refuted; qft_16/qiskit=refuted; qft_16/qiskit_reloc=refuted; qft_16/qiskit_post=refuted; qft_16/tket_reloc=refuted; randomcircuit_10/qiskit=unverified; small_hhl_n7/qoptct=unverified; small_hhl_n7/qoptct_noblk=unverified; small_hhl_n7/qiskit=unverified; small_hhl_n7/qiskit_reloc=unverified; small_hhl_n7/qiskit_post=unverified; small_hhl_n7/tket_reloc=unverified

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 89 / 61 / 0.346 / 0.320 / checked-qcec | 107 / 85 / 0.272 / 0.252 / checked-qcec | 104 / 81 / 0.285 / 0.268 / checked-qcec | 107 / 85 / 0.272 / 0.252 / checked-qcec |
| barenco_tof_4 | 7 | 30 / 30 / 0.636 / 0.663 / checked-qcec | 80 / 59 / 0.432 / 0.438 / checked-qcec | 64 / 56 / 0.434 / 0.419 / checked-qcec | 80 / 59 / 0.432 / 0.438 / checked-qcec |
| barenco_tof_5 | 9 | 42 / 42 / 0.472 / 0.476 / checked-qcec | 120 / 88 / 0.220 / 0.210 / checked-qcec | 120 / 90 / 0.210 / 0.184 / checked-qcec | 120 / 88 / 0.229 / 0.205 / checked-qcec |
| cdkm_ripple_carry_adder_8 | 8 | 41 / 39 / 0.530 / 0.543 / checked-qcec | 67 / 61 / 0.398 / 0.395 / checked-qcec | 67 / 62 / 0.365 / 0.291 / checked-qcec | 67 / 60 / 0.400 / 0.385 / checked-qcec |
| csla_mux_3 | 15 | 137 / 78 / 0.073 / - / checked-numeric | 139 / 73 / 0.093 / - / checked-numeric | 159 / 81 / 0.061 / - / checked-numeric | 139 / 73 / 0.093 / - / checked-numeric |
| draper_qft_adder_8 | 8 | 50 / 41 / 0.485 / 0.473 / checked-qcec | 76 / 55 / 0.384 / 0.350 / checked-qcec | 81 / 59 / 0.357 / 0.324 / checked-qcec | 76 / 53 / 0.414 / 0.344 / checked-qcec |
| gf24_mult | 12 | 192 / 124 / 0.053 / 0.040 / checked-qcec | 213 / 132 / 0.045 / 0.026 / checked-qcec | 231 / 147 / 0.036 / 0.033 / checked-qcec | 213 / 132 / 0.045 / 0.026 / checked-qcec |
| graphstate_16 | 16 | 18 / 4 / 0.630 / - / checked-numeric | 28 / 9 / 0.510 / - / checked-numeric | 38 / 13 / 0.353 / - / checked-numeric | 27 / 8 / 0.527 / - / checked-numeric |
| grover_6 | 6 | 682 / 560 / 0.006 / 0.019 / checked-qcec | 795 / 657 / 0.003 / 0.019 / checked-qcec | 884 / 736 / 0.002 / 0.019 / checked-qcec | 795 / 657 / 0.003 / 0.019 / checked-qcec |
| hwb6 | 7 | 177 / 145 / 0.167 / 0.118 / checked-qcec | 200 / 165 / 0.131 / 0.057 / checked-qcec | 226 / 183 / 0.118 / 0.075 / checked-qcec | 200 / 165 / 0.131 / 0.057 / checked-qcec |
| medium_bv_n14 | 14 | 21 / 21 / 0.395 / - / checked-numeric | 37 / 33 / 0.265 / - / checked-numeric | 37 / 30 / 0.289 / - / checked-numeric | 37 / 33 / 0.265 / - / checked-numeric |
| medium_multiplier_n15 | 15 | 288 / 179 / 0.011 / - / checked-numeric | 432 / 235 / 0.001 / - / checked-numeric | 498 / 254 / 0.000 / - / checked-numeric | 432 / 235 / 0.001 / - / checked-numeric |
| medium_qec9xz_n17 | 17 | 64 / 25 / 0.238 / - / checked-numeric | 104 / 36 / 0.171 / - / checked-numeric | 60 / 29 / 0.220 / - / checked-numeric | 104 / 36 / 0.171 / - / checked-numeric |
| mod5_4 | 5 | 17 / 16 / 0.800 / 0.859 / checked-qcec | 45 / 45 / 0.645 / 0.650 / checked-qcec | 26 / 15 / 0.782 / 0.794 / checked-qcec | 45 / 45 / 0.656 / 0.646 / checked-qcec |
| mod_mult_55 | 9 | 68 / 44 / 0.392 / 0.377 / checked-qcec | 78 / 46 / 0.374 / 0.348 / checked-qcec | 91 / 57 / 0.319 / 0.324 / checked-qcec | 78 / 46 / 0.383 / 0.336 / checked-qcec |
| mod_red_21 | 11 | 173 / 122 / 0.069 / 0.067 / checked-qcec | 195 / 139 / 0.061 / 0.052 / checked-qcec | 207 / 177 / 0.034 / 0.026 / checked-qcec | 195 / 139 / 0.061 / 0.052 / checked-qcec |
| qaoa_10 | 10 | 157 / 70 / 0.168 / 0.099 / checked-qcec | 249 / 129 / 0.072 / 0.035 / checked-qcec | 253 / 128 / 0.063 / 0.028 / checked-qcec | 249 / 129 / 0.072 / 0.035 / checked-qcec |
| qaoa_16 | 16 | 440 / 161 / 0.001 / - / checked-numeric | 628 / 239 / 0.000 / - / checked-numeric | 720 / 256 / 0.000 / - / checked-numeric | 628 / 239 / 0.000 / - / checked-numeric |
| qft_16 | 16 | 343 / 83 / 0.029 / - / refuted | 436 / 144 / 0.004 / - / refuted | 585 / 227 / 0.000 / - / refuted | 436 / 144 / 0.004 / - / refuted |
| qft_8 | 8 | 73 / 43 / 0.455 / 0.498 / checked-qcec | 85 / 55 / 0.398 / 0.424 / checked-qcec | 118 / 81 / 0.223 / 0.193 / checked-qcec | 85 / 55 / 0.398 / 0.424 / checked-qcec |
| qftentangled_8 | 8 | 79 / 46 / 0.440 / 0.420 / checked-qcec | 104 / 73 / 0.331 / 0.290 / checked-qcec | 159 / 101 / 0.215 / 0.167 / checked-qcec | 104 / 73 / 0.331 / 0.290 / checked-qcec |
| qpeexact_10 | 10 | 120 / 46 / 0.274 / 0.364 / checked-qcec | 145 / 89 / 0.168 / 0.202 / checked-qcec | 201 / 119 / 0.091 / 0.081 / checked-qcec | 150 / 79 / 0.181 / 0.179 / checked-qcec |
| qwalk_5 | 5 | 515 / 451 / 0.028 / 0.042 / checked-qcec | 513 / 449 / 0.028 / 0.041 / checked-qcec | 601 / 550 / 0.014 / 0.034 / checked-qcec | 513 / 449 / 0.028 / 0.041 / checked-qcec |
| randomcircuit_10 | 10 | 782 / 494 / 0.000 / 0.002 / checked-numeric | 769 / 472 / 0.000 / 0.001 / checked-numeric | 938 / 531 / 0.000 / 0.001 / checked-numeric | 769 / 472 / 0.000 / 0.001 / checked-numeric |
| rc_adder_6 | 14 | 102 / 68 / 0.117 / - / checked-numeric | 155 / 93 / 0.068 / - / checked-numeric | 156 / 95 / 0.056 / - / checked-numeric | 155 / 93 / 0.068 / - / checked-numeric |
| small_adder_n10 | 10 | 56 / 53 / 0.330 / 0.312 / checked-qcec | 94 / 84 / 0.192 / 0.162 / checked-qcec | 92 / 85 / 0.189 / 0.149 / checked-qcec | 94 / 84 / 0.196 / 0.164 / checked-qcec |
| small_dnn_n8 | 8 | 109 / 31 / 0.430 / 0.288 / checked-qcec | 109 / 31 / 0.430 / 0.291 / checked-qcec | 109 / 31 / 0.430 / 0.290 / checked-qcec | 109 / 31 / 0.430 / 0.291 / checked-qcec |
| small_hhl_n7 | 7 | 176 / 133 / 0.070 / - / unverified | 160 / 112 / 0.217 / - / unverified | 194 / 160 / 0.138 / - / unverified | 160 / 112 / 0.217 / - / unverified |
| small_ising_n10 | 10 | 70 / 16 / 0.539 / 0.495 / checked-qcec | 90 / 20 / 0.471 / 0.423 / checked-qcec | 90 / 20 / 0.474 / 0.403 / checked-qcec | 90 / 20 / 0.472 / 0.417 / checked-qcec |
| small_pea_n5 | 5 | 23 / 21 / 0.764 / 0.825 / checked-qcec | 26 / 22 / 0.749 / 0.812 / checked-qcec | 26 / 24 / 0.749 / 0.801 / checked-qcec | 26 / 22 / 0.749 / 0.812 / checked-qcec |
| small_qpe_n9 | 9 | 46 / 27 / 0.537 / 0.557 / checked-qcec | 77 / 61 / 0.331 / 0.327 / checked-qcec | 73 / 41 / 0.379 / 0.345 / checked-qcec | 77 / 61 / 0.331 / 0.327 / checked-qcec |
| small_sat_n7 | 7 | 79 / 54 / 0.431 / 0.418 / checked-qcec | 100 / 80 / 0.336 / 0.313 / checked-qcec | 91 / 66 / 0.348 / 0.304 / checked-qcec | 100 / 80 / 0.336 / 0.313 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.679 / 0.691 / checked-qcec | 41 / 37 / 0.530 / 0.552 / checked-qcec | 45 / 41 / 0.556 / 0.595 / checked-qcec | 41 / 37 / 0.530 / 0.552 / checked-qcec |
| tof_5 | 9 | 33 / 31 / 0.534 / 0.565 / checked-qcec | 58 / 54 / 0.396 / 0.344 / checked-qcec | 58 / 52 / 0.367 / 0.304 / checked-qcec | 58 / 54 / 0.396 / 0.344 / checked-qcec |
| vbe_adder_3 | 10 | 41 / 32 / 0.463 / 0.572 / checked-qcec | 100 / 70 / 0.241 / 0.329 / checked-qcec | 85 / 57 / 0.311 / 0.321 / checked-qcec | 100 / 70 / 0.241 / 0.329 / checked-qcec |
| vqe_su2_10 | 10 | 27 / 13 / 0.616 / 0.555 / checked-qcec | 27 / 13 / 0.616 / 0.555 / checked-qcec | 27 / 13 / 0.620 / 0.546 / checked-qcec | 27 / 13 / 0.616 / 0.555 / checked-qcec |
| vqe_two_local_6 | 6 | 73 / 52 / 0.516 / 0.488 / checked-qcec | 111 / 73 / 0.407 / 0.364 / checked-qcec | 66 / 54 / 0.469 / 0.416 / checked-qcec | 111 / 73 / 0.407 / 0.364 / checked-qcec |
| wstate_16 | 16 | 30 / 17 / 0.406 / - / checked-numeric | 30 / 17 / 0.404 / - / checked-numeric | 31 / 20 / 0.374 / - / checked-numeric | 30 / 17 / 0.404 / - / checked-numeric |

## fez: 21 circuits

Verification labels per participant (all rows):

- qoptct: checked-qcec 11, proved-within-eps 10
- qoptct_noblk: checked-qcec 11, proved-within-eps 10
- qiskit: checked-qcec 14, proved-within-eps 7
- qiskit_reloc: checked-qcec 14, proved-within-eps 7
- qiskit_post: checked-qcec 15, proved-within-eps 6
- tket: checked-qcec 11, proved-within-eps 10
- tket_reloc: checked-qcec 10, proved-within-eps 11

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 21/0/0 | 1.139 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 18/3/0 | 0.760 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 18/3/0 | 0.683 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 19/2/0 | 0.694 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 21/0/0 | 1.400 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 18/2/1 | 1.056 | 21 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 18/3/0 | 1.101 | 21 |
| with the same region polish (+reloc) | 2q native gates | 18/3/0 | 0.778 | 21 |
| with the same region polish (+reloc) | 2q depth | 18/3/0 | 0.684 | 21 |
| with the same region polish (+reloc) | duration | 19/2/0 | 0.710 | 21 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 17/3/1 | 1.222 | 21 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 16/3/2 | 1.050 | 21 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 17/4/0 | 1.101 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 18/3/0 | 0.778 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 17/3/1 | 0.684 | 21 |
| with polish + Qiskit O3 + OUR post-pass | duration | 17/3/1 | 0.710 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 17/2/2 | 1.222 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 15/4/2 | 1.041 | 21 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 14, fewer 2q 2; Qiskit O3+reloc with our post-pass better than without: fidelity 6, fewer 2q 4.

Strategy that produced the qoptct result: qopt+hw+blk 9, hw+blk 7, hw 3, qiskit+reloc 1, qiskit+reloc+blk 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): qwalk_5 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); small_dnn_n8 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); small_pea_n5 (model fidelity ratio 1.002, simulated state fidelity ratio 0.971); vqe_su2_10 (model fidelity ratio 1.000, simulated state fidelity ratio 0.960)
qoptct time per circuit (compile incl. its internal verification): median 8.5 s, max 565 s; final end-to-end check median 0.6 s.
Rows NOT verified (excluded from comparisons): 0

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 87 / 63 / 0.587 / 0.266 / checked-qcec | 111 / 70 / 0.527 / 0.224 / checked-qcec | 105 / 81 / 0.529 / 0.194 / checked-qcec | 111 / 70 / 0.527 / 0.224 / checked-qcec |
| barenco_tof_4 | 7 | 30 / 30 / 0.793 / 0.550 / checked-qcec | 74 / 61 / 0.656 / 0.356 / checked-qcec | 72 / 52 / 0.670 / 0.367 / proved-within-eps | 74 / 61 / 0.656 / 0.356 / checked-qcec |
| cdkm_ripple_carry_adder_8 | 8 | 40 / 39 / 0.725 / 0.405 / checked-qcec | 70 / 63 / 0.641 / 0.331 / checked-qcec | 65 / 60 / 0.644 / 0.282 / proved-within-eps | 70 / 63 / 0.641 / 0.331 / checked-qcec |
| draper_qft_adder_8 | 8 | 54 / 36 / 0.725 / 0.474 / proved-within-eps | 70 / 53 / 0.658 / 0.334 / proved-within-eps | 78 / 62 / 0.633 / 0.276 / checked-qcec | 70 / 53 / 0.658 / 0.334 / proved-within-eps |
| mod5_4 | 5 | 18 / 13 / 0.902 / 0.865 / proved-within-eps | 45 / 45 / 0.796 / 0.574 / proved-within-eps | 30 / 19 / 0.867 / 0.814 / proved-within-eps | 45 / 45 / 0.796 / 0.574 / proved-within-eps |
| mod_mult_55 | 9 | 66 / 41 / 0.661 / 0.396 / proved-within-eps | 78 / 46 / 0.634 / 0.384 / checked-qcec | 90 / 59 / 0.593 / 0.334 / proved-within-eps | 78 / 46 / 0.634 / 0.384 / checked-qcec |
| qaoa_10 | 10 | 160 / 71 / 0.414 / 0.090 / checked-qcec | 237 / 128 / 0.288 / 0.039 / proved-within-eps | 253 / 132 / 0.286 / 0.035 / proved-within-eps | 233 / 123 / 0.293 / 0.045 / proved-within-eps |
| qft_8 | 8 | 74 / 44 / 0.657 / 0.396 / proved-within-eps | 89 / 57 / 0.611 / 0.326 / proved-within-eps | 134 / 85 / 0.492 / 0.260 / checked-qcec | 89 / 57 / 0.622 / 0.359 / proved-within-eps |
| qftentangled_8 | 8 | 79 / 46 / 0.646 / 0.349 / proved-within-eps | 100 / 66 / 0.565 / 0.198 / proved-within-eps | 143 / 102 / 0.476 / 0.125 / proved-within-eps | 100 / 66 / 0.569 / 0.220 / proved-within-eps |
| qpeexact_10 | 10 | 120 / 46 / 0.542 / 0.350 / checked-qcec | 151 / 84 / 0.436 / 0.178 / proved-within-eps | 200 / 121 / 0.329 / 0.090 / proved-within-eps | 151 / 84 / 0.436 / 0.178 / proved-within-eps |
| qwalk_5 | 5 | 513 / 449 / 0.104 / 0.035 / checked-qcec | 513 / 449 / 0.104 / 0.035 / checked-qcec | 605 / 553 / 0.071 / 0.032 / checked-qcec | 513 / 449 / 0.104 / 0.035 / checked-qcec |
| small_adder_n10 | 10 | 59 / 56 / 0.610 / 0.309 / proved-within-eps | 94 / 84 / 0.499 / 0.128 / checked-qcec | 88 / 82 / 0.519 / 0.127 / proved-within-eps | 94 / 84 / 0.499 / 0.128 / checked-qcec |
| small_dnn_n8 | 8 | 109 / 31 / 0.637 / 0.591 / checked-qcec | 109 / 31 / 0.636 / 0.591 / checked-qcec | 109 / 46 / 0.595 / 0.401 / checked-qcec | 109 / 31 / 0.637 / 0.591 / checked-qcec |
| small_ising_n10 | 10 | 70 / 16 / 0.712 / 0.698 / checked-qcec | 90 / 20 / 0.667 / 0.616 / checked-qcec | 90 / 20 / 0.667 / 0.617 / checked-qcec | 90 / 20 / 0.667 / 0.616 / checked-qcec |
| small_pea_n5 | 5 | 23 / 21 / 0.871 / 0.779 / proved-within-eps | 28 / 24 / 0.854 / 0.785 / checked-qcec | 28 / 26 / 0.849 / 0.768 / proved-within-eps | 24 / 20 / 0.869 / 0.802 / checked-qcec |
| small_qpe_n9 | 9 | 45 / 29 / 0.742 / 0.504 / proved-within-eps | 76 / 69 / 0.601 / 0.226 / proved-within-eps | 83 / 49 / 0.614 / 0.333 / proved-within-eps | 74 / 60 / 0.612 / 0.311 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.841 / 0.679 / proved-within-eps | 41 / 39 / 0.769 / 0.491 / checked-qcec | 45 / 41 / 0.746 / 0.518 / proved-within-eps | 41 / 39 / 0.769 / 0.491 / checked-qcec |
| tof_5 | 9 | 31 / 31 / 0.753 / 0.446 / proved-within-eps | 60 / 54 / 0.630 / 0.199 / checked-qcec | 58 / 52 / 0.643 / 0.324 / checked-qcec | 60 / 54 / 0.630 / 0.199 / checked-qcec |
| vbe_adder_3 | 10 | 36 / 28 / 0.731 / 0.530 / checked-qcec | 94 / 79 / 0.510 / 0.317 / checked-qcec | 106 / 67 / 0.516 / 0.195 / checked-qcec | 94 / 79 / 0.510 / 0.317 / checked-qcec |
| vqe_su2_10 | 10 | 27 / 13 / 0.810 / 0.673 / checked-qcec | 27 / 13 / 0.810 / 0.701 / checked-qcec | 27 / 13 / 0.810 / 0.680 / checked-qcec | 27 / 13 / 0.810 / 0.701 / checked-qcec |
| vqe_two_local_6 | 6 | 74 / 54 / 0.690 / 0.460 / checked-qcec | 116 / 76 / 0.590 / 0.332 / checked-qcec | 76 / 65 / 0.676 / 0.391 / checked-qcec | 99 / 72 / 0.617 / 0.345 / checked-qcec |

## brisbane: 21 circuits

Verification labels per participant (all rows):

- qoptct: checked-qcec 21
- qoptct_noblk: checked-qcec 21
- qiskit: checked-qcec 21
- qiskit_reloc: checked-qcec 21
- qiskit_post: checked-qcec 21
- tket: checked-qcec 10, proved-within-eps 11
- tket_reloc: checked-qcec 20, proved-within-eps 1

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 21/0/0 | 1.496 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 18/3/0 | 0.760 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 19/2/0 | 0.690 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 19/0/2 | 0.726 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 20/0/1 | 1.645 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 17/4/0 | 1.136 | 21 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 17/3/1 | 1.265 | 21 |
| with the same region polish (+reloc) | 2q native gates | 17/3/1 | 0.760 | 21 |
| with the same region polish (+reloc) | 2q depth | 16/4/1 | 0.727 | 21 |
| with the same region polish (+reloc) | duration | 17/2/2 | 0.726 | 21 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 17/2/2 | 1.296 | 21 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 16/3/2 | 1.049 | 21 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 17/3/1 | 1.265 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 17/3/1 | 0.760 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 16/4/1 | 0.727 | 21 |
| with polish + Qiskit O3 + OUR post-pass | duration | 17/2/2 | 0.726 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 17/2/2 | 1.296 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 16/3/2 | 1.049 | 21 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 14, fewer 2q 2; Qiskit O3+reloc with our post-pass better than without: fidelity 7, fewer 2q 1.

Strategy that produced the qoptct result: hw+blk 8, qopt+hw+blk 6, qopt+hw 2, hw 2, qiskit+reloc 2, qopt+qiskit 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): qwalk_5 (model fidelity ratio 1.000, simulated state fidelity ratio 0.948); small_dnn_n8 (model fidelity ratio 1.000, simulated state fidelity ratio 0.997); vqe_su2_10 (model fidelity ratio 0.993, simulated state fidelity ratio 0.951); vqe_two_local_6 (model fidelity ratio 0.983, simulated state fidelity ratio 1.009)
qoptct time per circuit (compile incl. its internal verification): median 10.7 s, max 75 s; final end-to-end check median 1.1 s.
Rows NOT verified (excluded from comparisons): 0

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 82 / 62 / 0.257 / 0.209 / checked-qcec | 109 / 78 / 0.187 / 0.130 / checked-qcec | 104 / 81 / 0.198 / 0.097 / checked-qcec | 109 / 78 / 0.189 / 0.133 / checked-qcec |
| barenco_tof_4 | 7 | 30 / 30 / 0.516 / 0.440 / checked-qcec | 80 / 59 / 0.345 / 0.255 / checked-qcec | 66 / 58 / 0.351 / 0.218 / checked-qcec | 80 / 58 / 0.350 / 0.266 / checked-qcec |
| cdkm_ripple_carry_adder_8 | 8 | 42 / 40 / 0.400 / 0.276 / checked-qcec | 67 / 61 / 0.287 / 0.235 / checked-qcec | 67 / 62 / 0.267 / 0.173 / checked-qcec | 66 / 59 / 0.290 / 0.241 / checked-qcec |
| draper_qft_adder_8 | 8 | 55 / 40 / 0.405 / 0.319 / checked-qcec | 76 / 55 / 0.320 / 0.241 / checked-qcec | 79 / 57 / 0.263 / 0.236 / checked-qcec | 76 / 55 / 0.320 / 0.241 / checked-qcec |
| mod5_4 | 5 | 17 / 15 / 0.763 / 0.762 / checked-qcec | 48 / 45 / 0.536 / 0.480 / checked-qcec | 26 / 15 / 0.749 / 0.743 / checked-qcec | 48 / 45 / 0.536 / 0.480 / checked-qcec |
| mod_mult_55 | 9 | 67 / 40 / 0.312 / 0.243 / checked-qcec | 78 / 46 / 0.287 / 0.216 / checked-qcec | 91 / 57 / 0.225 / 0.162 / checked-qcec | 78 / 46 / 0.287 / 0.216 / checked-qcec |
| qaoa_10 | 10 | 159 / 84 / 0.086 / 0.019 / checked-qcec | 249 / 129 / 0.044 / 0.007 / checked-qcec | 253 / 128 / 0.033 / 0.006 / checked-qcec | 249 / 129 / 0.044 / 0.007 / checked-qcec |
| qft_8 | 8 | 73 / 43 / 0.356 / 0.277 / checked-qcec | 85 / 55 / 0.294 / 0.231 / checked-qcec | 118 / 81 / 0.135 / 0.091 / checked-qcec | 85 / 55 / 0.294 / 0.231 / checked-qcec |
| qftentangled_8 | 8 | 79 / 46 / 0.351 / 0.228 / checked-qcec | 104 / 69 / 0.235 / 0.126 / checked-qcec | 143 / 106 / 0.122 / 0.070 / proved-within-eps | 104 / 69 / 0.235 / 0.127 / checked-qcec |
| qpeexact_10 | 10 | 120 / 46 / 0.260 / 0.259 / checked-qcec | 155 / 87 / 0.121 / 0.108 / checked-qcec | 199 / 118 / 0.042 / 0.024 / checked-qcec | 155 / 87 / 0.121 / 0.108 / checked-qcec |
| qwalk_5 | 5 | 513 / 449 / 0.013 / 0.032 / checked-qcec | 513 / 449 / 0.013 / 0.032 / checked-qcec | 601 / 550 / 0.007 / 0.034 / checked-qcec | 513 / 449 / 0.013 / 0.032 / checked-qcec |
| small_adder_n10 | 10 | 54 / 51 / 0.238 / 0.168 / checked-qcec | 94 / 84 / 0.133 / 0.096 / checked-qcec | 92 / 85 / 0.137 / 0.130 / checked-qcec | 94 / 84 / 0.133 / 0.096 / checked-qcec |
| small_dnn_n8 | 8 | 109 / 31 / 0.416 / 0.386 / checked-qcec | 109 / 31 / 0.417 / 0.387 / checked-qcec | 109 / 31 / 0.411 / 0.378 / checked-qcec | 109 / 31 / 0.417 / 0.387 / checked-qcec |
| small_ising_n10 | 10 | 70 / 16 / 0.491 / 0.517 / checked-qcec | 90 / 20 / 0.428 / 0.442 / checked-qcec | 90 / 20 / 0.429 / 0.443 / checked-qcec | 90 / 20 / 0.428 / 0.449 / checked-qcec |
| small_pea_n5 | 5 | 23 / 21 / 0.706 / 0.701 / checked-qcec | 26 / 22 / 0.688 / 0.664 / checked-qcec | 26 / 24 / 0.681 / 0.676 / checked-qcec | 26 / 22 / 0.688 / 0.664 / checked-qcec |
| small_qpe_n9 | 9 | 46 / 28 / 0.456 / 0.406 / checked-qcec | 69 / 62 / 0.221 / 0.191 / checked-qcec | 73 / 41 / 0.293 / 0.208 / checked-qcec | 69 / 60 / 0.229 / 0.193 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.624 / 0.599 / checked-qcec | 41 / 37 / 0.493 / 0.413 / checked-qcec | 45 / 41 / 0.447 / 0.367 / checked-qcec | 41 / 37 / 0.493 / 0.413 / checked-qcec |
| tof_5 | 9 | 31 / 31 / 0.441 / 0.362 / checked-qcec | 58 / 52 / 0.287 / 0.169 / checked-qcec | 58 / 52 / 0.276 / 0.179 / checked-qcec | 58 / 52 / 0.288 / 0.183 / checked-qcec |
| vbe_adder_3 | 10 | 36 / 28 / 0.419 / 0.438 / checked-qcec | 100 / 70 / 0.151 / 0.206 / checked-qcec | 85 / 57 / 0.209 / 0.154 / checked-qcec | 100 / 70 / 0.151 / 0.206 / checked-qcec |
| vqe_su2_10 | 10 | 27 / 13 / 0.578 / 0.547 / checked-qcec | 27 / 13 / 0.578 / 0.546 / checked-qcec | 27 / 13 / 0.582 / 0.576 / checked-qcec | 27 / 13 / 0.578 / 0.546 / checked-qcec |
| vqe_two_local_6 | 6 | 76 / 58 / 0.394 / 0.230 / checked-qcec | 111 / 73 / 0.318 / 0.176 / checked-qcec | 66 / 54 / 0.401 / 0.228 / checked-qcec | 111 / 73 / 0.318 / 0.176 / checked-qcec |

## mumbai: 21 circuits

Verification labels per participant (all rows):

- qoptct: checked-qcec 15, proved-within-eps 6
- qoptct_noblk: checked-qcec 12, proved-within-eps 9
- qiskit: checked-qcec 5, proved-within-eps 16
- qiskit_reloc: checked-qcec 4, proved-within-eps 17
- qiskit_post: checked-qcec 7, proved-within-eps 14
- tket: checked-qcec 3, proved-within-eps 18
- tket_reloc: checked-qcec 2, proved-within-eps 19

| competitors | metric | qoptct W/T/L | median ours/best other | circuits compared |
|---|---|---|---|---|
| as they come (Qiskit O3 best of 10, TKET) | model fidelity (ESP+idle) | 18/3/0 | 1.224 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q native gates | 17/4/0 | 0.761 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | 2q depth | 18/3/0 | 0.710 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | duration | 17/3/1 | 0.792 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM state fidelity (mean over inputs) | 16/5/0 | 1.273 | 21 |
| as they come (Qiskit O3 best of 10, TKET) | SIM Hellinger fidelity | 15/3/3 | 1.125 | 21 |
| with the same region polish (+reloc) | model fidelity (ESP+idle) | 18/3/0 | 1.143 | 21 |
| with the same region polish (+reloc) | 2q native gates | 17/4/0 | 0.779 | 21 |
| with the same region polish (+reloc) | 2q depth | 18/3/0 | 0.784 | 21 |
| with the same region polish (+reloc) | duration | 17/2/2 | 0.834 | 21 |
| with the same region polish (+reloc) | SIM state fidelity (mean over inputs) | 16/3/2 | 1.244 | 21 |
| with the same region polish (+reloc) | SIM Hellinger fidelity | 14/3/4 | 1.060 | 21 |
| with polish + Qiskit O3 + OUR post-pass | model fidelity (ESP+idle) | 16/5/0 | 1.127 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q native gates | 16/5/0 | 0.788 | 21 |
| with polish + Qiskit O3 + OUR post-pass | 2q depth | 16/5/0 | 0.784 | 21 |
| with polish + Qiskit O3 + OUR post-pass | duration | 15/4/2 | 0.844 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM state fidelity (mean over inputs) | 15/4/2 | 1.244 | 21 |
| with polish + Qiskit O3 + OUR post-pass | SIM Hellinger fidelity | 13/4/4 | 1.060 | 21 |

Rebuild contribution: qoptct better than its own run without the rebuild: fidelity (>0.05 %) 7, fewer 2q 1; Qiskit O3+reloc with our post-pass better than without: fidelity 4, fewer 2q 4.

Strategy that produced the qoptct result: qopt+hw 6, hw+blk 4, hw 4, qiskit 3, qopt+hw+blk 2, qopt+qiskit 1, qiskit+blk 1
Circuits where qoptct is not clearly ahead of the polished competitors (model ratio < 1.01 or simulated state-fidelity ratio < 1): qwalk_5 (model fidelity ratio 1.000, simulated state fidelity ratio 0.989); small_dnn_n8 (model fidelity ratio 0.996, simulated state fidelity ratio 1.000); small_ising_n10 (model fidelity ratio 1.005, simulated state fidelity ratio 1.001); small_pea_n5 (model fidelity ratio 1.000, simulated state fidelity ratio 1.000); vqe_su2_10 (model fidelity ratio 1.000, simulated state fidelity ratio 0.985)
qoptct time per circuit (compile incl. its internal verification): median 7.2 s, max 23 s; final end-to-end check median 0.5 s.
Rows NOT verified (excluded from comparisons): 0

| circuit | n | qoptct 2q / d2q / fid / simF / label | best qiskit(reloc) | best tket(reloc) | qiskit post |
|---|---|---|---|---|---|
| ae_8 | 8 | 91 / 62 / 0.237 / 0.215 / checked-qcec | 107 / 78 / 0.203 / 0.201 / checked-qcec | 116 / 85 / 0.159 / 0.123 / checked-qcec | 107 / 78 / 0.203 / 0.201 / checked-qcec |
| barenco_tof_4 | 7 | 30 / 30 / 0.525 / 0.541 / proved-within-eps | 74 / 61 / 0.348 / 0.286 / proved-within-eps | 78 / 70 / 0.292 / 0.218 / proved-within-eps | 74 / 61 / 0.348 / 0.286 / proved-within-eps |
| cdkm_ripple_carry_adder_8 | 8 | 42 / 41 / 0.382 / 0.355 / checked-qcec | 67 / 62 / 0.310 / 0.285 / proved-within-eps | 65 / 60 / 0.283 / 0.262 / proved-within-eps | 67 / 62 / 0.310 / 0.285 / proved-within-eps |
| draper_qft_adder_8 | 8 | 53 / 40 / 0.414 / 0.377 / proved-within-eps | 68 / 51 / 0.368 / 0.282 / checked-qcec | 78 / 61 / 0.259 / 0.253 / proved-within-eps | 68 / 51 / 0.368 / 0.282 / checked-qcec |
| mod5_4 | 5 | 17 / 16 / 0.736 / 0.817 / proved-within-eps | 45 / 45 / 0.575 / 0.545 / proved-within-eps | 27 / 19 / 0.697 / 0.792 / proved-within-eps | 45 / 45 / 0.575 / 0.545 / proved-within-eps |
| mod_mult_55 | 9 | 66 / 42 / 0.288 / 0.313 / checked-qcec | 83 / 49 / 0.272 / 0.261 / proved-within-eps | 89 / 66 / 0.218 / 0.172 / proved-within-eps | 83 / 49 / 0.272 / 0.261 / proved-within-eps |
| qaoa_10 | 10 | 157 / 81 / 0.086 / 0.047 / checked-qcec | 243 / 124 / 0.033 / 0.015 / proved-within-eps | 249 / 140 / 0.025 / 0.009 / proved-within-eps | 243 / 124 / 0.033 / 0.015 / proved-within-eps |
| qft_8 | 8 | 70 / 43 / 0.315 / 0.371 / proved-within-eps | 88 / 52 / 0.301 / 0.290 / proved-within-eps | 121 / 77 / 0.183 / 0.202 / proved-within-eps | 88 / 52 / 0.301 / 0.290 / proved-within-eps |
| qftentangled_8 | 8 | 78 / 49 / 0.304 / 0.282 / checked-qcec | 99 / 63 / 0.280 / 0.241 / proved-within-eps | 137 / 81 / 0.174 / 0.112 / proved-within-eps | 99 / 63 / 0.280 / 0.241 / proved-within-eps |
| qpeexact_10 | 10 | 120 / 46 / 0.187 / 0.252 / checked-qcec | 142 / 73 / 0.115 / 0.138 / proved-within-eps | 202 / 118 / 0.048 / 0.067 / proved-within-eps | 126 / 67 / 0.124 / 0.141 / checked-qcec |
| qwalk_5 | 5 | 501 / 442 / 0.013 / 0.033 / proved-within-eps | 501 / 442 / 0.013 / 0.033 / proved-within-eps | 600 / 555 / 0.005 / 0.034 / proved-within-eps | 501 / 442 / 0.013 / 0.033 / proved-within-eps |
| small_adder_n10 | 10 | 56 / 56 / 0.212 / 0.124 / checked-qcec | 97 / 88 / 0.130 / 0.065 / proved-within-eps | 94 / 88 / 0.111 / 0.091 / proved-within-eps | 97 / 88 / 0.130 / 0.065 / proved-within-eps |
| small_dnn_n8 | 8 | 109 / 31 / 0.333 / 0.376 / checked-qcec | 109 / 31 / 0.333 / 0.376 / checked-qcec | 109 / 31 / 0.335 / 0.372 / checked-qcec | 109 / 31 / 0.333 / 0.376 / checked-qcec |
| small_ising_n10 | 10 | 70 / 16 / 0.382 / 0.505 / checked-qcec | 90 / 20 / 0.334 / 0.433 / proved-within-eps | 90 / 20 / 0.334 / 0.432 / proved-within-eps | 72 / 16 / 0.380 / 0.505 / proved-within-eps |
| small_pea_n5 | 5 | 23 / 19 / 0.689 / 0.788 / checked-qcec | 26 / 22 / 0.670 / 0.786 / proved-within-eps | 29 / 26 / 0.652 / 0.769 / proved-within-eps | 23 / 19 / 0.689 / 0.788 / checked-qcec |
| small_qpe_n9 | 9 | 47 / 25 / 0.425 / 0.481 / checked-qcec | 65 / 58 / 0.233 / 0.277 / proved-within-eps | 80 / 47 / 0.262 / 0.274 / proved-within-eps | 63 / 53 / 0.238 / 0.270 / checked-qcec |
| tof_4 | 7 | 21 / 21 / 0.587 / 0.622 / checked-qcec | 41 / 39 / 0.475 / 0.463 / proved-within-eps | 45 / 41 / 0.434 / 0.445 / proved-within-eps | 41 / 39 / 0.475 / 0.463 / proved-within-eps |
| tof_5 | 9 | 31 / 31 / 0.381 / 0.367 / checked-qcec | 63 / 51 / 0.280 / 0.164 / checked-qcec | 71 / 65 / 0.202 / 0.157 / proved-within-eps | 63 / 51 / 0.280 / 0.164 / checked-qcec |
| vbe_adder_3 | 10 | 36 / 28 / 0.385 / 0.486 / checked-qcec | 94 / 71 / 0.167 / 0.196 / proved-within-eps | 94 / 63 / 0.183 / 0.200 / proved-within-eps | 94 / 71 / 0.167 / 0.196 / proved-within-eps |
| vqe_su2_10 | 10 | 27 / 13 / 0.486 / 0.583 / proved-within-eps | 27 / 13 / 0.486 / 0.592 / proved-within-eps | 27 / 13 / 0.486 / 0.583 / proved-within-eps | 27 / 13 / 0.486 / 0.592 / proved-within-eps |
| vqe_two_local_6 | 6 | 76 / 62 / 0.360 / 0.305 / checked-qcec | 100 / 65 / 0.342 / 0.303 / proved-within-eps | 76 / 65 / 0.354 / 0.287 / proved-within-eps | 100 / 65 / 0.342 / 0.303 / proved-within-eps |
