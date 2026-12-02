### Mesh statistics (quadratic tetrahedra; SICN = signed inverse condition number)

| Mesh | Variant | Panel t (mm) | h / rod h (mm) | Nodes | Tetrahedra | Min SICN | Median SICN | Failed checks |
|---|---|---|---|---|---|---|---|---|
| A_t1mm_h2.5_hr1 | A | 1 | 2.5 / 1 | 221,977 | 114,881 | 0.239 | 0.786 | 0 |
| A_t1mm_h3_hr1 | A | 1 | 3 / 1 | 158,469 | 80,163 | 0.287 | 0.731 | 0 |
| A_t2mm_h2.5_hr0.85 | A | 2 | 2.5 / 0.85 | 227,615 | 118,117 | 0.230 | 0.860 | 0 |
| A_t2mm_h2_hr0.7 | A | 2 | 2 / 0.7 | 373,897 | 201,512 | 0.201 | 0.881 | 0 |
| A_t2mm_h3_hr1 | A | 2 | 3 / 1 | 149,163 | 75,171 | 0.301 | 0.850 | 0 |
| A_t2mm_h4_hr1.5 | A | 2 | 4 / 1.5 | 79,431 | 39,822 | 0.260 | 0.858 | 0 |
| A_t3mm_h3_hr1 | A | 3 | 3 / 1 | 143,607 | 72,217 | 0.306 | 0.845 | 0 |
| B_h2.5_hr0.85 | B | 0 | 2.5 / 0.85 | 171,996 | 91,912 | 0.239 | 0.813 | 0 |
| B_h3_hr1 | B | 0 | 3 / 1 | 116,294 | 59,708 | 0.199 | 0.798 | 0 |
| C_t2mm_m13_h2.5_hr0.85 | C | 2 | 2.5 / 0.85 | 197,529 | 103,373 | 0.230 | 0.820 | 0 |
| C_t2mm_m13_h3_hr1 | C | 2 | 3 / 1 | 128,649 | 65,075 | 0.299 | 0.820 | 0 |

### Mass bookkeeping (h = 3 mm cases; payload mass = total minus structure and rods)

| Case | Total (kg) | Structure and rods (g) | Payload (g) |
|---|---|---|---|
| A_t1mm_h3_hr1_fixed_b8 | 1.33 | 357.87 | 972.13 |
| A_t2mm_h3_hr1_fixed_b8 | 1.33 | 447.51 | 882.49 |
| A_t2mm_h3_hr1_fixed_b8_M1kg | 1.00 | 447.51 | 552.49 |
| A_t2mm_h3_hr1_fixed_b8_M2kg | 2.00 | 447.51 | 1552.49 |
| A_t3mm_h3_hr1_fixed_b8 | 1.33 | 537.15 | 792.85 |
| B_h3_hr1_fixed_b8 | 1.33 | 268.23 | 1061.77 |
| C_t2mm_m13_h3_hr1_fixed_b8 | 1.33 | 356.40 | 973.60 |

### Frequencies by architecture (h = 3 mm, fixed base, 1.33 kg, Hz)

| Mode type | A | B | C | B / A | C / A |
|---|---|---|---|---|---|
| Payload lateral pair (mean of the two) | 120.8 | 100.1 | 113.8 | 0.829 | 0.942 |
| Payload z-torsion | 168.2 | 145.8 | 159.5 | 0.867 | 0.948 |
| Payload rocking pair (mean of the two) | 1473.2 | 1053.8 | 1370.2 | 0.715 | 0.930 |
| Payload axial (plate-controlled) | 1278.0 | 811.7 | 1146.7 | 0.635 | 0.897 |
| Lowest panel-dominated mode | 1687.7 | n/a | 3881.9 | n/a | 2.300 |
| Lowest other mode (not a payload mode) | 1687.7 | 417.9 | 977.4 | 0.248 | 0.579 |

### Panel thickness sweep, variant A (frequency in Hz; ratio to the 2 mm panel)

| Panel thickness (mm) | Payload lateral | Ratio | Lowest panel mode | Ratio |
|---|---|---|---|---|
| 1 | 115.0 | 0.9518 | 1035.1 | 0.6133 |
| 2 | 120.8 | 1.0000 | 1687.7 | 1.0000 |
| 3 | 127.6 | 1.0558 | 2077.2 | 1.2308 |

### Payload-mass sensitivity, variant A (total mass 1.0, 1.33 and 2.0 kg; frequency in Hz; ratio to the 1.33 kg baseline in brackets)

| Payload mass | lateral | torsion | axial | panel |
|---|---|---|---|---|
| 552.490 g | 152.2 (1.2601) | 211.5 (1.2572) | 1490.3 (1.1661) | 1687.7 (1.0000) |
| 882.490 g | 120.8 (1.0000) | 168.2 (1.0000) | 1278.0 (1.0000) | 1687.7 (1.0000) |
| 1552.490 g | 91.3 (0.7556) | 127.3 (0.7569) | 1012.4 (0.7922) | 1687.7 (1.0000) |

### Structure participation (mean displacement of a group divided by the largest displacement of the mode)

| Mode and group | A | B | C |
|---|---|---|---|
| lateral top plate | 0.006 | 0.346 | 0.046 |
| torsion top plate | 0.002 | 0.145 | 0.016 |
| lateral rails | 0.003 | 0.150 | 0.023 |
| torsion rails | 0.002 | 0.110 | 0.014 |

### Mesh convergence, variant A (h = 4, 3 and 2.5 mm; frequencies in Hz; * = assumed order 2)

| Mode | f (4 mm) | f (3 mm) | f (2.5 mm) | Change 3 to 2.5 mm (%) | Order used | f extrapolated | GCI fine (%) |
|---|---|---|---|---|---|---|---|
| 1 | 121.54 | 120.77 | 120.52 | -0.206 | 4.00 | 120.22 | 0.31 |
| 2 | 121.58 | 120.86 | 120.55 | -0.258 | 2.72 | 119.93 | 0.64 |
| 3 | 169.15 | 168.21 | 167.82 | -0.229 | 2.98 | 167.14 | 0.51 |
| 4 | 1284.44 | 1278.04 | 1274.69 | -0.262 | 1.68 | 1263.05 | 1.14 |
| 5 | 1480.71 | 1472.39 | 1469.16 | -0.219 | 3.29 | 1464.13 | 0.43 |
| 6 | 1481.09 | 1474.06 | 1469.53 | -0.307 | 2.00* | 1456.64 | 1.10 |

### Effective modal mass (own computation, fixed base, 1.33 kg; fractions of the total mass)

| Case | Payload mass fraction | Lateral pair (modes) | Pair sum x | Pair sum y | Axial mode | Axial z fraction | Cumulative x / y / z over 20 modes |
|---|---|---|---|---|---|---|---|
| A_t2mm_h3_hr1 | 0.6635 | 1, 2 | 0.6765 | 0.6765 | 4 (1278.0 Hz) | 0.7610 | 0.911 / 0.911 / 0.801 |
| B_h3_hr1 | 0.7983 | 1, 2 | 0.8637 | 0.8637 | 7 (811.7 Hz) | 0.8631 | 0.916 / 0.916 / 0.926 |
| C_t2mm_m13_h3_hr1 | 0.7320 | 1, 2 | 0.7551 | 0.7551 | 6 (1146.7 Hz) | 0.8211 | 0.903 / 0.903 / 0.863 |
