# R6 results (auto, summarize.py)

## all, same 90 circuits for every tool (input, ours, ours_blocks, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 5608 | 4709 | 818 | 6825 | 0.44 | 0.9 |
| ours | 5392 | 3685 | 74 | 7785 | 0.61 | 5.6 |
| ours_blocks | 4423 | 4110 | 231 | 5407 | 0.64 | 7.6 |
| qiskit_o3 | 4512 | 3759 | 1029 | 5084 | 0.45 | 0.8 |
| tket | 4466 | 3455 | 1037 | 9270 | 1.34 | 5.5 |

## mqt_num, same 48 circuits for every tool (input, ours, ours_blocks, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 3185 | 2048 | 258 | 2602 | 0.48 | 0.9 |
| ours | 3127 | 1647 | 10 | 2766 | 0.92 | 5.6 |
| ours_blocks | 3083 | 1656 | 28 | 2835 | 1.00 | 7.6 |
| qiskit_o3 | 3113 | 2079 | 650 | 2791 | 0.49 | 0.8 |
| tket | 3101 | 1872 | 641 | 5213 | 1.47 | 5.5 |

## qasmbench, same 42 circuits for every tool (input, ours, ours_blocks, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 2423 | 2661 | 560 | 4223 | 0.37 | 0.5 |
| ours | 2265 | 2038 | 64 | 5019 | 0.44 | 2.5 |
| ours_blocks | 1340 | 2454 | 203 | 2572 | 0.44 | 2.9 |
| qiskit_o3 | 1399 | 1680 | 379 | 2293 | 0.36 | 0.7 |
| tket | 1365 | 1583 | 396 | 4057 | 1.05 | 2.2 |

## Status per tool (all circuits that have a result)
| tool | circuits | equal | different | unchecked | error/timeout | over 120 s |
|---|---|---|---|---|---|---|
| input | 141 | 141 | 0 | 0 | 0 | 0 |
| ours | 141 | 125 | 0 | 16 | 0 | 2 |
| ours_blocks | 141 | 126 | 0 | 15 | 0 | 2 |
| qiskit_o3 | 141 | 122 | 6 | 13 | 0 | 0 |
| tket | 141 | 99 | 18 | 12 | 12 | 2 |
