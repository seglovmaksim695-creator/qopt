# R4 results (auto, summarize.py)

## all, same 90 circuits for every tool (input, ours, plugin, qiskit_o3, tket, pyzx)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 5783 | 4609 | 818 | 7148 | 0.40 | 0.9 |
| ours | 5539 | 3634 | 74 | 8101 | 0.60 | 5.5 |
| plugin | 5650 | 3758 | 242 | 7621 | 0.47 | 2.6 |
| qiskit_o3 | 4687 | 3696 | 1197 | 5481 | 0.39 | 0.8 |
| tket | 4627 | 3392 | 1205 | 10200 | 1.16 | 5.5 |
| pyzx | 8319 | 3329 | 829 | 8858 | 0.51 | 1.7 |

## all, same 91 circuits for every tool (input, ours, plugin, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 5833 | 4709 | 818 | 7163 | 0.40 | 0.9 |
| ours | 5589 | 3685 | 74 | 8109 | 0.59 | 5.5 |
| plugin | 5700 | 3809 | 242 | 7629 | 0.47 | 2.6 |
| qiskit_o3 | 4737 | 3759 | 1197 | 5491 | 0.40 | 0.8 |
| tket | 4677 | 3455 | 1205 | 10224 | 1.17 | 5.5 |

## mqt_num, same 49 circuits for every tool (input, ours, plugin, qiskit_o3, tket, pyzx)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 3410 | 2048 | 258 | 2940 | 0.42 | 0.9 |
| ours | 3324 | 1647 | 10 | 3090 | 0.86 | 5.5 |
| plugin | 3329 | 1647 | 18 | 2810 | 0.46 | 1.3 |
| qiskit_o3 | 3338 | 2079 | 818 | 3198 | 0.43 | 0.8 |
| tket | 3312 | 1872 | 809 | 6167 | 1.30 | 5.5 |
| pyzx | 6223 | 1639 | 614 | 6057 | 0.56 | 1.3 |

## mqt_num, same 49 circuits for every tool (input, ours, plugin, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 3410 | 2048 | 258 | 2940 | 0.42 | 0.9 |
| ours | 3324 | 1647 | 10 | 3090 | 0.86 | 5.5 |
| plugin | 3329 | 1647 | 18 | 2810 | 0.46 | 1.3 |
| qiskit_o3 | 3338 | 2079 | 818 | 3198 | 0.43 | 0.8 |
| tket | 3312 | 1872 | 809 | 6167 | 1.30 | 5.5 |

## qasmbench, same 41 circuits for every tool (input, ours, plugin, qiskit_o3, tket, pyzx)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 2373 | 2561 | 560 | 4208 | 0.37 | 0.5 |
| ours | 2215 | 1987 | 64 | 5011 | 0.47 | 2.5 |
| plugin | 2321 | 2111 | 224 | 4811 | 0.47 | 2.6 |
| qiskit_o3 | 1349 | 1617 | 379 | 2283 | 0.36 | 0.7 |
| tket | 1315 | 1520 | 396 | 4033 | 1.05 | 2.2 |
| pyzx | 2096 | 1690 | 215 | 2801 | 0.48 | 1.7 |

## qasmbench, same 42 circuits for every tool (input, ours, plugin, qiskit_o3, tket)
| tool | CX | arbitrary rot. | T-like | depth | median time s | max time s |
|---|---|---|---|---|---|---|
| input | 2423 | 2661 | 560 | 4223 | 0.37 | 0.5 |
| ours | 2265 | 2038 | 64 | 5019 | 0.47 | 2.5 |
| plugin | 2371 | 2162 | 224 | 4819 | 0.47 | 2.6 |
| qiskit_o3 | 1399 | 1680 | 379 | 2293 | 0.36 | 0.7 |
| tket | 1365 | 1583 | 396 | 4057 | 1.05 | 2.2 |

## Status per tool (all circuits that have a result)
| tool | circuits | equal | different | unchecked | error/timeout | over 120 s |
|---|---|---|---|---|---|---|
| input | 141 | 141 | 0 | 0 | 0 | 0 |
| ours | 141 | 125 | 0 | 16 | 0 | 2 |
| plugin | 141 | 125 | 0 | 16 | 0 | 0 |
| qiskit_o3 | 141 | 122 | 6 | 13 | 0 | 0 |
| tket | 141 | 100 | 18 | 11 | 12 | 2 |
| pyzx | 141 | 121 | 0 | 9 | 11 | 2 |
