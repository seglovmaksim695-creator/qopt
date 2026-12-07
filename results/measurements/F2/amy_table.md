| circuit | q | input CX/T | Qiskit L3 CX/T | default CX/T (s) [check] | --fast CX/T (s) [check] | --fast-clock CX/T (s) [check] |
|---|---|---|---|---|---|---|
| adder_8.qc | 24 | 409/399 | 409/361 | 245/211 (113.3) [proved-exact] | 283/215 (8.02) [proved-exact] | 301/215 (6.98) [proved-exact] |
| barenco_tof_10.qc | 19 | 192/224 | 192/192 | 72/72 (30.72) [proved-exact] | 72/72 (5.86) [proved-exact] | 72/72 (6.59) [proved-exact] |
| barenco_tof_3.qc | 5 | 24/28 | 24/24 | 14/16 (0.91) [proved-exact] | 14/16 (0.74) [proved-exact] | 14/16 (0.73) [proved-exact] |
| barenco_tof_4.qc | 7 | 48/56 | 48/48 | 24/24 (2.26) [proved-exact] | 24/24 (1.91) [proved-exact] | 24/24 (1.98) [proved-exact] |
| barenco_tof_5.qc | 9 | 72/84 | 72/72 | 32/32 (4.35) [proved-exact] | 32/32 (3.45) [proved-exact] | 32/32 (3.62) [proved-exact] |
| csla_mux_3.qc | 15 | 80/70 | 72/64 | 64/64 (22.13) [proved-exact] | 66/64 (6.75) [proved-exact] | 66/64 (6.66) [proved-exact] |
| csum_mux_9.qc | 30 | 168/196 | 168/196 | 112/84 (44.57) [proved-exact] | 112/84 (4.4) [proved-exact] | 112/84 (6.89) [proved-exact] |
| gf2^4_mult.qc | 12 | 99/112 | 99/96 | 87/68 (11.01) [proved-exact] | 87/68 (8.98) [proved-exact] | 87/68 (6.78) [proved-exact] |
| gf2^5_mult.qc | 15 | 154/175 | 154/155 | 134/115 (20.59) [proved-exact] | 154/115 (10.9) [proved-exact] | 154/115 (6.84) [proved-exact] |
| grover_5.qc | 9 | 288/336 | 288/296 | 168/178 (25.42) [proved-exact] | 168/178 (6.92) [proved-exact] | 168/178 (7.03) [proved-exact] |
| ham15-low.qc | 17 | 236/161 | 236/147 | 180/97 (41.68) [proved-exact] | 181/97 (8.96) [proved-exact] | 181/97 (6.83) [proved-exact] |
| mod5_4.qc | 5 | 28/28 | 28/22 | 11/8 (1.97) [proved-exact] | 14/8 (0.96) [proved-exact] | 14/8 (0.93) [proved-exact] |
| mod_mult_55.qc | 9 | 48/49 | 48/45 | 40/35 (2.49) [proved-exact] | 40/35 (2.17) [proved-exact] | 40/35 (2.2) [proved-exact] |
| mod_red_21.qc | 11 | 105/119 | 105/107 | 62/73 (9.57) [proved-exact] | 63/73 (7.01) [proved-exact] | 63/73 (6.61) [proved-exact] |
| qcla_com_7.qc | 24 | 186/203 | 174/169 | 107/91 (40.95) [proved-exact] | 116/91 (9.55) [proved-exact] | 116/91 (6.42) [proved-exact] |
| qcla_mod_7.qc | 26 | 382/413 | 366/351 | 260/237 (303.14) [proved-exact] | 264/237 (34.98) [proved-exact] | 264/237 (13.65) [proved-exact] |
| qft_4.qc | 5 | 46/69 | 45/412 | 42/67 (1.52) [proved-exact] | 42/67 (1.43) [proved-exact] | 42/67 (1.52) [proved-exact] |
| rc_adder_6.qc | 14 | 93/77 | 83/67 | 65/47 (6.49) [proved-exact] | 65/47 (6.06) [proved-exact] | 65/47 (6.45) [proved-exact] |
| tof_10.qc | 19 | 102/119 | 102/103 | 54/71 (7.33) [proved-exact] | 54/71 (4.13) [proved-exact] | 54/71 (6.88) [proved-exact] |
| tof_3.qc | 5 | 18/21 | 18/19 | 12/15 (0.58) [proved-exact] | 12/15 (0.56) [proved-exact] | 12/15 (0.57) [proved-exact] |
| tof_4.qc | 7 | 30/35 | 30/31 | 18/23 (1.09) [proved-exact] | 18/23 (1.14) [proved-exact] | 18/23 (1.06) [proved-exact] |
| tof_5.qc | 9 | 42/49 | 42/43 | 24/31 (1.91) [proved-exact] | 24/31 (2.07) [proved-exact] | 24/31 (1.87) [proved-exact] |
| vbe_adder_3.qc | 10 | 70/70 | 58/56 | 28/24 (3.75) [proved-exact] | 28/24 (3.96) [proved-exact] | 28/24 (4.08) [proved-exact] |

sums over independently checked rows [CX, T, cpu s, circuits, unchecked]:
  default [1855, 1683, 697.73, 23, 0]
  --fast [1933, 1687, 140.91, 23, 0]
  --fast-clock [1951, 1687, 113.17, 23, 0]
  Qiskit L3 (equiv checked): [2861, 3076]
--fast (work) vs --fast-clock CX: 1933 vs 1951 (-0.92 %)
verification labels: {'default': ['proved-exact'], '--fast': ['proved-exact'], '--fast-clock': ['proved-exact']}
