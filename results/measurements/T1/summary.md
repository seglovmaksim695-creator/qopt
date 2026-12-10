# T1: CX и глубина (сумма по схемам; базис cx+u, optimization_level=0)

## Основная: вход, dev, T1, O3, TKET (схем 89 из 141; у всех столбцов выход проверен независимо)

| столбец | CX | глубина | CX + глубина |
|---|---|---|---|
| вход | 5240 | 5641 | 10881 |
| dev 60232de | 5036 | 4747 | 9783 |
| T1 --best | 3158 | 2570 | 5728 |
| Qiskit O3 | 4144 | 4936 | 9080 |
| TKET | 4098 | 3425 | 7523 |
- T1 против вход (меньше/поровну/больше): CX (35, 54, 0), глубина (69, 19, 1)
- T1 против dev 60232de (меньше/поровну/больше): CX (33, 56, 0), глубина (57, 32, 0)
- T1 против Qiskit O3 (меньше/поровну/больше): CX (26, 61, 2), глубина (87, 1, 1)
- T1 против TKET (меньше/поровну/больше): CX (29, 58, 2), глубина (52, 35, 2)

## Вход, dev, T1 (без O3 и TKET) (схем 130 из 141; у всех столбцов выход проверен независимо)

| столбец | CX | глубина | CX + глубина |
|---|---|---|---|
| вход | 78008 | 70910 | 148918 |
| dev 60232de | 77363 | 67273 | 144636 |
| T1 --best | 75252 | 63654 | 138906 |
- T1 против вход (меньше/поровну/больше): CX (52, 78, 0), глубина (96, 33, 1)
- T1 против dev 60232de (меньше/поровну/больше): CX (48, 82, 0), глубина (78, 51, 1)

## Проверка цели «CX не хуже dev ни на одной схеме» (все 141 схем, где есть оба выхода, проверены или нет)
- CX у T1 больше, чем у dev: 0 []
- глубина у T1 больше, чем у dev: 3 [('ae_30_num', 373, 527), ('qaoa_20_num', 98, 127), ('qpeexact_30_num', 231, 353)]
- T1 хуже Qiskit O3 по CX (2): [('draper_qft_adder_10_num', 69, 65), ('draper_qft_adder_20_num', 290, 280)]
- T1 хуже Qiskit O3 по глубине (1): [('ae_10_num', 101, 98)]
- T1 хуже TKET по CX (2): [('draper_qft_adder_10_num', 69, 65), ('draper_qft_adder_20_num', 290, 280)]
- T1 хуже TKET по глубине (2): [('ae_10_num', 101, 92), ('qb_small_adder_n4', 14, 11)]

## По семействам (основной набор): CX / глубина

| семейство | схем | вход | dev | T1 | O3 | TKET |
|---|---|---|---|---|---|---|
| adder | 1 | 10 / 11 | 8 / 15 | 8 / 14 | 10 / 14 | 10 / 11 |
| ae | 2 | 146 / 161 | 146 / 161 | 106 / 133 | 110 / 140 | 110 / 129 |
| basis_change | 1 | 10 / 37 | 10 / 37 | 10 / 21 | 10 / 47 | 10 / 21 |
| basis_trotter | 1 | 582 / 894 | 550 / 912 | 141 / 198 | 179 / 409 | 159 / 207 |
| bell | 1 | 7 / 13 | 7 / 13 | 5 / 6 | 5 / 15 | 5 / 6 |
| bv | 6 | 60 / 128 | 60 / 78 | 60 / 68 | 60 / 116 | 60 / 72 |
| cat_state | 2 | 24 / 26 | 24 / 26 | 24 / 26 | 24 / 30 | 24 / 26 |
| deutsch | 1 | 1 / 4 | 1 / 4 | 1 / 2 | 1 / 6 | 1 / 3 |
| dj | 4 | 61 / 76 | 61 / 69 | 61 / 69 | 61 / 81 | 61 / 69 |
| dnn | 3 | 618 / 498 | 618 / 498 | 195 / 73 | 195 / 140 | 195 / 73 |
| draper_qft_adder | 2 | 360 / 268 | 360 / 139 | 359 / 135 | 345 / 267 | 345 / 219 |
| error_correctiond3 | 1 | 49 / 77 | 39 / 67 | 8 / 10 | 35 / 124 | 9 / 13 |
| fredkin | 1 | 8 / 11 | 8 / 11 | 8 / 11 | 8 / 14 | 8 / 12 |
| full_adder | 2 | 210 / 316 | 184 / 303 | 171 / 277 | 210 / 379 | 197 / 316 |
| ghz | 4 | 61 / 65 | 61 / 65 | 61 / 65 | 61 / 73 | 61 / 65 |
| ghz_state | 1 | 22 / 23 | 22 / 23 | 22 / 23 | 22 / 25 | 22 / 23 |
| graphstate | 4 | 65 / 46 | 65 / 27 | 65 / 27 | 65 / 64 | 65 / 32 |
| grover | 1 | 2 / 11 | 2 / 8 | 2 / 4 | 2 / 11 | 4 / 6 |
| half_adder | 1 | 23 / 33 | 19 / 28 | 17 / 26 | 19 / 34 | 19 / 28 |
| hhl | 1 | 196 / 550 | 196 / 550 | 92 / 136 | 92 / 235 | 92 / 147 |
| hs4 | 1 | 4 / 9 | 4 / 7 | 4 / 4 | 4 / 10 | 8 / 6 |
| ising | 2 | 140 / 85 | 140 / 46 | 119 / 37 | 140 / 73 | 140 / 49 |
| iswap | 1 | 2 / 7 | 2 / 7 | 2 / 4 | 2 / 8 | 4 / 6 |
| linearsolver | 1 | 4 / 11 | 4 / 11 | 4 / 9 | 4 / 13 | 4 / 9 |
| lpn | 1 | 2 / 4 | 2 / 4 | 2 / 3 | 2 / 8 | 2 / 4 |
| multiplier | 1 | 246 / 255 | 164 / 137 | 126 / 94 | 222 / 246 | 222 / 235 |
| multiply | 1 | 40 / 42 | 40 / 28 | 40 / 28 | 40 / 44 | 40 / 44 |
| pea | 1 | 42 / 83 | 20 / 28 | 16 / 19 | 17 / 36 | 17 / 28 |
| qaoa | 4 | 188 / 216 | 186 / 190 | 140 / 100 | 170 / 194 | 170 / 147 |
| qec9xz | 1 | 32 / 16 | 32 / 14 | 20 / 7 | 32 / 22 | 32 / 16 |
| qec_en | 1 | 10 / 17 | 10 / 15 | 8 / 10 | 10 / 22 | 14 / 16 |
| qf21 | 1 | 115 / 233 | 111 / 49 | 74 / 33 | 115 / 200 | 115 / 188 |
| qft | 3 | 143 / 130 | 143 / 87 | 140 / 82 | 143 / 124 | 143 / 113 |
| qftentangled | 2 | 144 / 112 | 144 / 76 | 139 / 76 | 144 / 107 | 144 / 97 |
| qnn | 3 | 32 / 38 | 32 / 38 | 32 / 38 | 32 / 59 | 32 / 38 |
| qpe | 1 | 43 / 89 | 41 / 28 | 32 / 22 | 43 / 83 | 43 / 75 |
| qrng | 1 | 0 / 1 | 0 / 1 | 0 / 1 | 0 / 3 | 0 / 1 |
| quantumwalks | 1 | 3 / 7 | 3 / 7 | 3 / 7 | 3 / 16 | 3 / 7 |
| randomcircuit | 2 | 378 / 380 | 362 / 307 | 344 / 267 | 361 / 390 | 362 / 329 |
| simon | 1 | 14 / 27 | 12 / 17 | 4 / 6 | 14 / 33 | 14 / 26 |
| teleportation | 1 | 2 / 6 | 2 / 4 | 2 / 3 | 2 / 8 | 2 / 4 |
| toffoli | 1 | 6 / 12 | 6 / 10 | 6 / 9 | 6 / 14 | 6 / 12 |
| variational | 1 | 16 / 33 | 16 / 29 | 8 / 13 | 8 / 29 | 8 / 13 |
| vqe | 1 | 9 / 27 | 9 / 23 | 9 / 11 | 9 / 23 | 9 / 11 |
| vqe_real_amp | 3 | 96 / 56 | 96 / 56 | 96 / 56 | 96 / 95 | 96 / 56 |
| vqe_su2 | 3 | 96 / 56 | 96 / 56 | 96 / 56 | 96 / 95 | 96 / 78 |
| vqe_two_local | 3 | 735 / 143 | 735 / 142 | 96 / 56 | 735 / 179 | 735 / 143 |
| wstate | 6 | 183 / 298 | 183 / 296 | 180 / 195 | 180 / 578 | 180 / 196 |

## Схемы 22-30 кубитов (схем 9 из 27; у всех столбцов выход проверен независимо)

| столбец | CX | глубина | CX + глубина |
|---|---|---|---|
| вход | 305 | 349 | 654 |
| dev 60232de | 305 | 311 | 616 |
| T1 --best | 305 | 251 | 556 |
| Qiskit O3 | 305 | 511 | 816 |
| TKET | 305 | 253 | 558 |
- T1 против вход (меньше/поровну/больше): CX (0, 9, 0), глубина (6, 3, 0)
- T1 против dev 60232de (меньше/поровну/больше): CX (0, 9, 0), глубина (4, 5, 0)
- T1 против Qiskit O3 (меньше/поровну/больше): CX (0, 9, 0), глубина (9, 0, 0)
- T1 против TKET (меньше/поровну/больше): CX (0, 9, 0), глубина (2, 7, 0)

## Метки выходов T1 и выбранная ветка
- метки: {'PROVED-WITHIN-EPS': 81, 'PROVED': 60}
- выбрано (dev = результат обычного optimize; opt = блоки/слияние от него; pauli = от rot pauli --fast): {'pauli': 39, 'opt': 49, 'dev': 53}
- граница расстояния (PROVED-WITHIN-EPS): наибольшая 6.33e-13, медиана 6.78e-15 (порог 1e-9)
- обычный `rot optimize` T1 (с сокращением через коммутацию; доказано точно, независимо НЕ проверялся в этом замере): CX 87743 против dev 87876 на 141 схемах; меньше на 9 схемах, больше на 0

## Не проверено / не получено
- dev 60232de: 10: draper_qft_adder_30_num (unchecked:qcec EquivalenceCriterion.probably_), qaoa_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_knn_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_swap_test_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qft_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qftentangled_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeinexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), randomcircuit_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_two_local_30_num (unchecked:qcec EquivalenceCriterion.no_inform)
- T1 --best: 11: ae_30_num (unchecked:qcec EquivalenceCriterion.no_inform), draper_qft_adder_30_num (unchecked:qcec EquivalenceCriterion.probably_), qaoa_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_knn_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_swap_test_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qft_30_num (unchecked:qcec EquivalenceCriterion.probably_), qftentangled_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeinexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), randomcircuit_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_two_local_30_num (unchecked:qcec EquivalenceCriterion.no_inform)
- Qiskit O3: 23: ae_20_num (different(err=2.1e-06)), ae_30_num (unchecked:qcec EquivalenceCriterion.no_inform), grover_10_num (unchecked:check did not finish (killed by the), qaoa_20_num (unchecked:check did not finish (killed by the), qaoa_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_knn_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_qft_n18 (different(err=3.6e-06)), qb_medium_swap_test_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qft_20_num (different(err=3.5e-06)), qft_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qftentangled_20_num (different(err=7.7e-07)), qftentangled_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qnn_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeexact_20_num (different(err=3.5e-06)), qpeexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeinexact_20_num (different(err=3.5e-06)), qpeinexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qwalk_20_num (unchecked:too large for the statevector check), qwalk_30_num (unchecked:qcec EquivalenceCriterion.no_inform), randomcircuit_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_real_amp_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_su2_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_two_local_30_num (unchecked:qcec EquivalenceCriterion.no_inform)
- TKET: 47: ae_30_num (unchecked:qcec EquivalenceCriterion.no_inform), cdkm_ripple_carry_adder_10_num (different), cdkm_ripple_carry_adder_20_num (different(err=6.0e-02)), cdkm_ripple_carry_adder_30_num (unchecked:qcec says not_equivalent (not confi), draper_qft_adder_30_num (unchecked:qcec EquivalenceCriterion.probably_), full_adder_30_num (unchecked:qcec EquivalenceCriterion.probably_), grover_10_num (different), grover_5_num (different), qaoa_10_sym (ValueError: qiskit_to_tk conversion found a P), qaoa_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qaoa_5_sym (ValueError: qiskit_to_tk conversion found a P), qb_medium_bigadder_n18 (different(err=7.0e-02)), qb_medium_knn_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qb_medium_qram_n20 (different(err=5.3e-02)), qb_medium_sat_n11 (different(err=2.6e-01)), qb_medium_swap_test_n25 (unchecked:qcec EquivalenceCriterion.no_inform), qb_small_adder_n10 (different), qb_small_sat_n7 (different), qft_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qftentangled_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qnn_10_sym (ValueError: qiskit_to_tk conversion found a P), qnn_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qnn_5_sym (ValueError: qiskit_to_tk conversion found a P), qpeexact_10_num (different), qpeexact_20_num (different(err=4.7e-02)), qpeexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeexact_5_num (different), qpeinexact_10_num (different), qpeinexact_20_num (different(err=4.7e-02)), qpeinexact_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qpeinexact_5_num (different), qwalk_10_num (different), qwalk_20_num (unchecked:too large for the statevector check), qwalk_30_num (unchecked:qcec EquivalenceCriterion.no_inform), qwalk_5_num (different), randomcircuit_20_num (KeyError: <Qubit uid=67>), randomcircuit_30_num (KeyError: <Qubit uid=65>), vbe_ripple_carry_adder_10_num (different), vqe_real_amp_10_sym (ValueError: qiskit_to_tk conversion found a P), vqe_real_amp_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_real_amp_5_sym (ValueError: qiskit_to_tk conversion found a P), vqe_su2_10_sym (ValueError: qiskit_to_tk conversion found a P), vqe_su2_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_su2_5_sym (ValueError: qiskit_to_tk conversion found a P), vqe_two_local_10_sym (ValueError: qiskit_to_tk conversion found a P), vqe_two_local_30_num (unchecked:qcec EquivalenceCriterion.no_inform), vqe_two_local_5_sym (ValueError: qiskit_to_tk conversion found a P)
