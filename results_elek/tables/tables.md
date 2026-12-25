# Our tables
Written by `export_elek_tables.py` from the files in this folder.

**our counts against other programs** (`table_exact.csv`)

| Test | Number | Unit | Alloys listed | Wrong |
|---|---|---|---|---|
| All methods against a complete listing | 549 | random queries | – | 0 |
| A limit close to an alloy, against 50 digits | 275 | queries | – | 0 |
| A limit that needs more than 32 bits, against whole numbers | 332 | queries | – | 0 |
| Boxes dropped or counted, every alloy listed | 248,201 | boxes | 869,567,960 | 0 |
| Recount by an independent program | 5 | queries | 12,324,670,512 | 0 |
| Recount of the designer's query on the main library | 1 | query | 234,645,349,025 | 0 |
| Closed form of Theorem 1 against random tables | 10,996,050 | tables | 219,921 | 0 |
| Queries on the main library with proved margins, against the timed program | 21 | queries | – | 0 |
| Boxes with proved margins, a limit planted on an alloy | 381,769 | boxes | 7,050,946,432 | 0 |
| Certain alloys of the main library, by a second independent program | 9 | counts | 829,633,854,680 | 0 |
| Counts behind the figure on two tables of radii, by a third independent program | 156 | counts | 53,867,048,235 | 0 |

**our queries and their limits** (`table_questions.csv`)

| Query | Limits |
|---|---|
| Designer's six limits | Ω at least 1.1; size mismatch at most 6.6 %; electron count below 6.87; density below 9 g/cm³; melting temperature at least 2,273 K; supply index at most 4,500 |
| Light fcc alloys | Ω at least 1.1; size mismatch at most 6.6 %; electron count at least 8; density at most 7 g/cm³; entropy at least 1.35 R; enthalpy from −15 to 5 kJ/mol |
| Light bcc alloys | Entropy at least 1.35 R; size mismatch below 6.6 %; relative spread of the electronegativity below 10 %; enthalpy from −15 to 5 kJ/mol; Ω at least 1.1; density at most 6.5 g/cm³; electron count below 6.87; melting temperature at least 1,800 K |
| Narrow window | Electron count from 4.3 to 4.6; melting temperature at least 2,300 K; density at most 8 g/cm³; size mismatch at most 5 %; enthalpy from −5 to 5 kJ/mol; spread of the electronegativity at most 0.2; entropy at least 1.35 R |
| Four solid-solution rules | Ω at least 1.1; size mismatch at most 6.6 %; enthalpy between −11.6 and 3.2 kJ/mol; entropy over squared mismatch above 0.96; packing parameter below 1.175 |
| Best 100, melting | Ω at least 1.1; size mismatch at most 6.6 %; electron count below 6.87; density below 9 g/cm³; the 100 alloys with the highest melting temperature |
| Best 100, low mass | Ω at least 1.1; size mismatch at most 6.6 %; electron count below 6.87; melting temperature at least 2,273 K; the 100 alloys with the lowest mean molar mass |
| Ω, size | Ω at least 1.1; size mismatch at most 6.6 % |
| Ω, size, fcc | Ω at least 1.1; size mismatch at most 6.6 %; electron count at least 8 |
| Ω, size, bcc | Ω at least 1.1; size mismatch at most 6.6 %; electron count below 6.87 |
| Enthalpy, size | Enthalpy between −11.6 and 3.2 kJ/mol; size mismatch below 6.6 % |
| Entropy over size | Entropy over squared mismatch above 0.96 |
| Packing | Packing parameter below 1.175 |
| Size alone | Size mismatch at most 6.6 % |
| Enthalpy alone | Enthalpy between −11.6 and 3.2 kJ/mol |
| Metallic glasses | Size mismatch at least 9 %; enthalpy from −49 to −5.5 kJ/mol; entropy at least 7 J/(mol K) |
| Electrons, fcc | Electron count at least 8 |
| Electrons, bcc | Electron count below 6.87 |
| High entropy | Entropy above 1.5 R |
| Density 6.5 | Density at most 6.5 g/cm³ |

**seconds per query on 14 metals in steps of one percent, every method** (`table_times.csv`)

| Query | Share (%) | Ours | Corner | Prefix | Scan | Trees | Speedup |
|---|---|---|---|---|---|---|---|
| Designer's six limits | 0.040 | 0.015 | 0.095 | 0.19 | 0.89 | 0.65 | 13 |
| Light fcc alloys | 0.00084 | 0.010 | 0.076 | 0.17 | 0.57 | 0.64 | 17 |
| Light bcc alloys | 0.0027 | 0.018 | 0.087 | 0.28 | 0.84 | 0.70 | 16 |
| Narrow window | 0 | 0.004 | 0.024 | 0.07 | 0.56 | 0.61 | 20 |
| Four solid-solution rules | 0.33 | 0.094 | 0.421 | 0.44 | 0.90 | – | 4.7 |
| Best 100, melting | – | 0.008 | 0.062 | 0.11 | 0.89 | – | 14 |
| Best 100, low mass | – | 0.005 | 0.053 | 0.10 | 0.68 | – | 19 |
| Ω, size | 7.6 | 0.473 | 1.238 | 1.92 | 1.90 | 3.24 | 4.0 |
| Ω, size, fcc | 2.2 | 0.172 | 0.513 | 0.71 | 0.96 | 1.42 | 4.1 |
| Ω, size, bcc | 4.4 | 0.320 | 0.888 | 1.59 | 1.68 | – | 5.0 |
| Enthalpy, size | 6.2 | 0.315 | 0.937 | 1.62 | 1.64 | – | 5.2 |
| Entropy over size | 2.0 | 0.351 | 0.798 | 3.31 | 3.35 | – | 9.4 |
| Packing | 7.1 | 0.075 | 0.102 | 0.10 | 0.59 | – | 1.3 |
| Size alone | 19 | 0.429 | 0.831 | 1.55 | 1.53 | – | 3.6 |
| Enthalpy alone | 21 | 0.547 | 0.935 | 0.92 | 0.94 | – | 1.7 |
| Metallic glasses | 46 | 0.857 | 2.060 | 2.10 | 2.09 | 4.53 | 2.4 |
| Electrons, fcc | 19 | 0.225 | 0.414 | 0.39 | 0.63 | 0.34 | 1.5 |
| Electrons, bcc | 65 | 0.507 | 0.833 | 0.83 | 0.90 | 0.47 | 0.92 |
| High entropy | 10.0 | 0.404 | 0.283 | 0.27 | 0.59 | 0.45 | 0.68 |
| Density 6.5 | 37 | 0.446 | 0.572 | 0.57 | 0.76 | 0.60 | 1.3 |

**our seconds per query, library by library (metals / metals per alloy / step in percent)** (`table_all.csv`)

| question | 10/5/5 | 15/5/5 | 23/5/5 | 33/5/5 | 40/5/5 | 14/5/5 | 14/5/2 | 14/5/1 | 40/4/1 | 23/5/1 | 40/5/1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Designer's six limits | 0.00070 | 0.00087 | 0.0031 | 0.023 | 0.092 | 0.0052 | 0.0060 | 0.015 | 0.17 | 0.11 | 4.1 |
| Light fcc alloys | 0.00062 | 0.0010 | 0.0083 | 0.012 | 0.043 | 0.00085 | 0.0069 | 0.0100 | 0.027 | 0.063 | 1.9 |
| Light bcc alloys | 0.00070 | 0.0010 | 0.0047 | 0.018 | 0.055 | 0.00082 | 0.020 | 0.018 | 0.048 | 0.076 | 2.5 |
| Narrow window | 0.00058 | 0.00065 | 0.0060 | 0.010 | 0.026 | 0.00065 | 0.0032 | 0.0036 | 0.020 | 0.014 | 0.26 |
| Four solid-solution rules | 0.00073 | 0.0018 | 0.0076 | 0.067 | 0.24 | 0.0016 | 0.029 | 0.094 | 1.3 | – | – |
| Best 100, melting | 0.00073 | 0.0013 | 0.0085 | 0.011 | 0.030 | 0.0013 | 0.0053 | 0.0076 | 0.029 | 0.022 | 0.21 |
| Best 100, low mass | 0.00065 | 0.0012 | 0.0080 | 0.011 | 0.021 | 0.00098 | 0.0042 | 0.0051 | 0.033 | 0.017 | 0.38 |
| Ω, size | 0.0011 | 0.0036 | 0.029 | 0.18 | 0.59 | 0.0067 | 0.076 | 0.47 | 3.9 | – | 180 |
| Ω, size, fcc | 0.00085 | 0.0020 | 0.017 | 0.082 | 0.23 | 0.0057 | 0.035 | 0.17 | 1.3 | – | 71 |
| Ω, size, bcc | 0.00080 | 0.0028 | 0.020 | 0.14 | 0.48 | 0.0055 | 0.071 | 0.32 | 2.6 | – | 100 |
| Enthalpy, size | 0.00086 | 0.0028 | 0.023 | 0.14 | 0.45 | 0.0050 | 0.055 | 0.31 | 2.6 | – | – |
| Entropy over size | 0.00066 | 0.0017 | 0.0090 | 0.065 | 0.23 | 0.0058 | 0.086 | 0.35 | 2.4 | – | – |
| Packing | 0.00069 | 0.0012 | 0.0043 | 0.024 | 0.084 | 0.0036 | 0.015 | 0.075 | 0.75 | – | – |
| Size alone | 0.00074 | 0.0024 | 0.020 | 0.12 | 0.39 | 0.0029 | 0.067 | 0.43 | 3.2 | – | – |
| Enthalpy alone | 0.00097 | 0.0036 | 0.035 | 0.22 | 0.61 | 0.0031 | 0.073 | 0.55 | 3.2 | – | – |
| Metallic glasses | 0.0015 | 0.0066 | 0.074 | 0.43 | 1.2 | 0.0054 | 0.14 | 0.86 | 3.2 | – | – |

**the best rival's time divided by ours, library by library** (`table_all.csv`)

| question | 10/5/5 | 15/5/5 | 23/5/5 | 33/5/5 | 40/5/5 | 14/5/5 | 14/5/2 | 14/5/1 | 40/4/1 | 23/5/1 | 40/5/1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Designer's six limits | 0.80 | 1.3 | 1.5 | 2.0 | 1.8 | 1.0 | 2.2 | 13 | 3.2 | 14 | 11 |
| Light fcc alloys | 0.98 | 1.5 | 1.3 | 1.6 | 1.6 | 1.2 | 1.8 | 17 | 2.1 | 25 | 15 |
| Light bcc alloys | 1.1 | 2.0 | 3.5 | 4.1 | 3.8 | 2.1 | 1.2 | 16 | 3.1 | 41 | 21 |
| Narrow window | 1.2 | 1.2 | 1.1 | 2.1 | 2.1 | 1.2 | 1.9 | 20 | 2.5 | 33 | 75 |
| Four solid-solution rules | 1.1 | 1.2 | 1.4 | 1.3 | 1.4 | 1.1 | 1.00 | 4.7 | 2.0 | – | – |
| Best 100, melting | 1.7 | 1.0 | 0.73 | 1.6 | 1.4 | 1.6 | 1.6 | 14 | 3.9 | 28 | 110 |
| Best 100, low mass | 0.98 | 1.2 | 0.80 | 1.6 | 1.5 | 1.2 | 1.9 | 19 | 3.0 | 30 | 49 |
| Ω, size | 1.2 | 1.7 | 1.9 | 2.1 | 1.9 | 1.4 | 1.6 | 4.0 | 1.5 | – | – |
| Ω, size, fcc | 1.2 | 1.4 | 1.3 | 1.4 | 1.3 | 0.96 | 1.4 | 4.1 | 1.3 | – | 3.3 |
| Ω, size, bcc | 1.3 | 1.9 | 2.5 | 2.7 | 2.3 | 2.0 | 1.6 | 5.0 | 2.1 | – | 6.1 |
| Enthalpy, size | 1.4 | 1.8 | 2.2 | 2.4 | 2.1 | 1.3 | 1.9 | 5.2 | 1.9 | – | – |
| Entropy over size | 2.1 | 5.0 | 9.4 | 9.0 | 7.2 | 2.1 | 2.3 | 9.4 | 3.7 | – | – |
| Packing | 0.87 | 1.9 | 2.0 | 0.99 | 1.0 | 0.88 | 0.68 | 1.3 | 0.99 | – | – |
| Size alone | 1.3 | 2.0 | 2.3 | 2.6 | 2.3 | 1.4 | 1.4 | 3.6 | 1.4 | – | – |
| Enthalpy alone | 0.98 | 0.96 | 1.1 | 0.99 | 1.0 | 0.96 | 0.84 | 1.7 | 1.0 | – | – |
| Metallic glasses | 0.90 | 1.00 | 0.95 | 0.97 | 0.99 | 0.88 | 0.97 | 2.4 | 1.6 | – | – |

**seconds per query on 14 metals with 5 to 35 percent of each** (`table_range.csv`)

| Query | Share (%) | Ours | Corner | Prefix | Speedup |
|---|---|---|---|---|---|
| Designer's six limits | 0.0057 | 0.004 | 0.006 | 0.015 | 3.3 |
| Light fcc alloys | 0.00095 | 0.005 | 0.004 | 0.014 | 2.7 |
| Light bcc alloys | 0.0027 | 0.006 | 0.004 | 0.034 | 5.9 |
| Narrow window | 0 | 0.002 | 0.001 | 0.003 | 1.7 |
| Four solid-solution rules | 0.17 | 0.036 | 0.060 | 0.068 | 1.9 |
| Best 100, melting | – | 0.006 | 0.004 | 0.009 | 1.6 |
| Best 100, low mass | – | 0.003 | 0.004 | 0.007 | 2.8 |
| Ω, size | 4.6 | 0.142 | 0.120 | 0.268 | 1.9 |
| Ω, size, fcc | 0.98 | 0.058 | 0.044 | 0.072 | 1.2 |
| Ω, size, bcc | 2.7 | 0.098 | 0.085 | 0.232 | 2.4 |
| Enthalpy, size | 3.0 | 0.083 | 0.103 | 0.266 | 3.2 |
| Entropy over size | 1.1 | 0.057 | 0.044 | 0.522 | 9.1 |
| Packing | 7.1 | 0.038 | 0.017 | 0.018 | 0.48 |
| Metallic glasses | 56 | 0.386 | 0.356 | 0.338 | 0.88 |
| Size alone | 12 | 0.120 | 0.077 | 0.233 | 1.9 |
| Enthalpy alone | 16 | 0.223 | 0.143 | 0.145 | 0.65 |
| Electrons, fcc | 12 | 0.141 | 0.041 | 0.040 | 0.28 |
| Electrons, bcc | 68 | 0.283 | 0.151 | 0.150 | 0.53 |
| High entropy | 62 | 0.665 | 0.110 | 0.108 | 0.16 |
| Density 6.5 | 35 | 0.205 | 0.082 | 0.083 | 0.40 |

**28 drawn queries on 23 metals: their limits and the seconds of every method** (`table_drawn.csv`)

| No. | Limits | Share (%) | Ours (s) | Corner (s) | Prefix (s) | Trees (s) | Speedup |
|---|---|---|---|---|---|---|---|
| 1 | Relative spread of electronegativity at most 10 %; Ω at least 1.1; electron count at least 8 | 6.0 | 3.55 | 9.18 | 13.00 | 20.74 | 3.7 |
| 2 | Electron count below 6.87; melting temperature at least 2,273 K | 3.2 | 1.16 | 2.11 | 2.11 | 2.02 | 1.8 |
| 3 | Enthalpy from −49 to −5.5 kJ/mol; Ω at least 1.1 | 19 | 13.76 | 28.03 | 28.44 | 124.82 | 2.1 |
| 4 | Ω at least 1.1; electron count below 6.87; enthalpy above −11.6 and below 3.2 kJ/mol | 10 | 5.97 | 17.20 | 17.41 | 71.73 | 2.9 |
| 5 | Enthalpy from −49 to −5.5 kJ/mol; entropy at least 1.35 R; melting temperature at least 2,273 K | 1.0 | 1.29 | 1.93 | 1.99 | 5.21 | 1.5 |
| 6 | Entropy at least 7 J/(mol K); Ω at least 1.1 | 41 | 15.08 | 31.36 | 31.55 | 120.00 | 2.1 |
| 7 | Relative spread of electronegativity at most 10 %; melting temperature at least 2,273 K; entropy at least 7 J/(mol K) | 0.21 | 0.36 | 1.55 | 3.02 | 2.43 | 6.8 |
| 8 | Enthalpy from −22 to 7 kJ/mol; spread of electronegativity at most 0.15; electron count below 6.87; density at most 10 g/cm³ | 2.0 | 1.60 | 6.33 | 19.78 | 10.09 | 6.3 |
| 9 | Relative spread of electronegativity at most 10 %; melting temperature at least 2,273 K; density at most 10 g/cm³; enthalpy from −49 to −5.5 kJ/mol | 0.0026 | 0.08 | 0.83 | 1.59 | 2.96 | 20 |
| 10 | Density at most 10 g/cm³; enthalpy from −15 to 5 kJ/mol; entropy above 1.5 R; spread of electronegativity at most 0.15; Ω at least 1.1 | 0.17 | 0.63 | 3.13 | 11.30 | 9.53 | 15 |
| 11 | Enthalpy from −22 to 7 kJ/mol; size mismatch at least 9 %; density at most 9 g/cm³ | 19 | 7.11 | 26.86 | 27.33 | 48.53 | 3.8 |
| 12 | Ω at least 1.1; size mismatch at most 8.5 % | 19 | 10.01 | 29.04 | 36.98 | 69.85 | 3.7 |
| 13 | Ω at least 1.1; density at most 10 g/cm³; enthalpy from −15 to 5 kJ/mol; electron count at least 8 | 5.3 | 3.16 | 9.29 | 9.39 | 27.18 | 3.0 |
| 14 | Size mismatch at most 6.6 %; enthalpy from −15 to 5 kJ/mol | 9.3 | 4.90 | 16.48 | 27.23 | 30.67 | 5.6 |
| 15 | Melting temperature at least 2,273 K; density at most 6.5 g/cm³; size mismatch at most 6.6 %; entropy at least 1.35 R; enthalpy from −49 to −5.5 kJ/mol | 0 | 0.02 | 0.17 | 0.36 | 2.60 | 23 |
| 16 | Spread of electronegativity at most 0.15; enthalpy from −22 to 7 kJ/mol; melting temperature at least 2,273 K | 0.14 | 0.28 | 1.41 | 2.97 | 3.46 | 11 |
| 17 | Size mismatch at most 8.5 %; electron count at least 8; Ω at least 1.1 | 10 | 4.92 | 14.19 | 15.70 | 30.62 | 3.2 |
| 18 | Size mismatch at most 8.5 %; enthalpy from −15 to 5 kJ/mol; electron count below 6.87 | 5.3 | 3.05 | 13.82 | 20.81 | 22.52 | 6.8 |
| 19 | Melting temperature at least 2,273 K; enthalpy from −49 to −5.5 kJ/mol; electron count below 6.87; density at most 6.5 g/cm³ | 0.0000000016 | 0.03 | 0.40 | 0.41 | 2.34 | 15 |
| 20 | Entropy at least 1.35 R; Ω at least 1.1; spread of electronegativity at most 0.15; size mismatch at least 9 %; electron count below 6.87 | 0.24 | 0.81 | 4.94 | 14.91 | 11.80 | 15 |
| 21 | Entropy at least 1.35 R; density at most 9 g/cm³; melting temperature at least 2,273 K | 0.089 | 0.38 | 1.29 | 1.26 | 1.44 | 3.3 |
| 22 | Enthalpy from −22 to 7 kJ/mol; size mismatch at most 8.5 %; electron count below 6.87 | 7.8 | 3.77 | 14.25 | 21.11 | 22.92 | 5.6 |
| 23 | Ω at least 1.1; entropy above 1.5 R; melting temperature at least 2,273 K; electron count at least 8 | 0.0046 | 0.05 | 0.38 | 0.38 | 2.43 | 7.7 |
| 24 | Size mismatch at most 6.6 %; entropy at least 11 J/(mol K); electron count at least 8; melting temperature at least 2,273 K | 0.064 | 0.20 | 0.83 | 1.09 | 1.80 | 5.5 |
| 25 | Electron count below 6.87; melting temperature at least 2,273 K; density at most 9 g/cm³; enthalpy from −22 to 7 kJ/mol | 0.11 | 0.33 | 1.36 | 1.41 | 3.01 | 4.3 |
| 26 | Entropy above 1.5 R; melting temperature at least 2,273 K | 0.19 | 0.44 | 0.84 | 0.83 | 1.32 | 1.9 |
| 27 | Electron count at least 8; spread of electronegativity at most 0.15; melting temperature at least 2,273 K; density at most 6.5 g/cm³ | 0 | 0.01 | 0.07 | 0.13 | 1.30 | 20 |
| 28 | Size mismatch at most 8.5 %; electron count at least 8; melting temperature at least 2,273 K; entropy at least 1.35 R | 0.058 | 0.18 | 0.88 | 1.01 | 1.73 | 5.8 |

**the same queries with 5 to 35 percent of each metal** (`table_drawn.csv`)

| No. | Share (%) | Ours | Corner | Prefix | Speedup |
|---|---|---|---|---|---|
| 1 | 3.6 | 0.835 | 0.713 | 1.382 | 1.7 |
| 2 | 1.4 | 0.449 | 0.195 | 0.194 | 0.43 |
| 3 | 23 | 6.077 | 4.376 | 4.150 | 0.68 |
| 4 | 9.5 | 2.338 | 2.694 | 2.572 | 1.1 |
| 5 | 1.7 | 0.631 | 0.233 | 0.235 | 0.37 |
| 6 | 42 | 6.392 | 4.876 | 4.955 | 0.78 |
| 7 | 0.017 | 0.031 | 0.026 | 0.252 | 8.1 |
| 8 | 0.79 | 0.336 | 0.241 | 3.143 | 9.3 |
| 9 | 0.000081 | 0.020 | 0.019 | 0.129 | 6.4 |
| 10 | 1.0 | 0.750 | 0.554 | 3.719 | 5.0 |
| 11 | 21 | 3.277 | 4.092 | 4.107 | 1.3 |
| 12 | 14 | 3.496 | 3.406 | 5.044 | 1.4 |
| 13 | 3.6 | 1.245 | 0.857 | 0.851 | 0.68 |
| 14 | 4.6 | 1.203 | 1.468 | 3.950 | 3.3 |
| 15 | 0 | 0.007 | 0.006 | 0.019 | 2.8 |
| 16 | 0.0090 | 0.041 | 0.028 | 0.249 | 6.1 |
| 17 | 7.4 | 1.650 | 1.403 | 1.701 | 1.0 |
| 18 | 2.6 | 0.841 | 1.514 | 3.190 | 3.8 |
| 19 | 0 | 0.011 | 0.019 | 0.019 | 1.8 |
| 20 | 0.48 | 0.416 | 0.291 | 2.783 | 6.7 |
| 21 | 0.16 | 0.213 | 0.112 | 0.111 | 0.52 |
| 22 | 4.1 | 1.036 | 1.529 | 3.297 | 3.2 |
| 23 | 0.028 | 0.067 | 0.045 | 0.046 | 0.69 |
| 24 | 0.098 | 0.063 | 0.046 | 0.059 | 0.93 |
| 25 | 0.092 | 0.116 | 0.102 | 0.101 | 0.87 |
| 26 | 1.1 | 0.758 | 0.176 | 0.174 | 0.23 |
| 27 | 0 | 0.004 | 0.003 | 0.003 | 0.75 |
| 28 | 0.10 | 0.080 | 0.054 | 0.058 | 0.73 |

**the join of two halves (paired trees) beside our search: wall-clock and processor seconds** (`table_others.csv`)

| Query | Wall-clock (s): Trees | Wall-clock (s): Ours | Wall-clock (s): Prefix | Processor (s): Trees | Processor (s): Ours | Processor (s): Prefix |
|---|---|---|---|---|---|---|
| Designer's six limits | 0.65 | 0.015 | 0.19 | 1.2 | 0.09 | 1.4 |
| Light fcc alloys | 0.64 | 0.010 | 0.17 | 1.6 | 0.07 | 1.2 |
| Light bcc alloys | 0.70 | 0.018 | 0.28 | 1.5 | 0.10 | 2.2 |
| Narrow window | 0.61 | 0.004 | 0.07 | 1.0 | 0.02 | 0.6 |
| Ω, size | 3.24 | 0.473 | 1.92 | 21.6 | 2.77 | 13.8 |
| Ω, size, fcc | 1.42 | 0.172 | 0.71 | 7.8 | 0.88 | 4.4 |
| Metallic glasses | 4.53 | 0.857 | 2.10 | 31.0 | 5.58 | 15.6 |
| Electrons, fcc | 0.34 | 0.225 | 0.39 | 1.3 | 1.61 | 2.6 |
| Electrons, bcc | 0.47 | 0.507 | 0.83 | 2.3 | 3.40 | 6.5 |
| High entropy | 0.45 | 0.404 | 0.27 | 2.3 | 2.68 | 2.0 |
| Density 6.5 | 0.60 | 0.446 | 0.57 | 3.3 | 2.77 | 4.5 |

**known alloys of five metals that pass the designer's limits** (`table_made.csv`)

| Alloy | Phases | Studies | Ω | Mismatch (%) | Electrons | Density (g/cm³) | Melting (K) | Supply |
|---|---|---|---|---|---|---|---|---|
| \ce{Al0.214Nb0.714Ta0.714TiZr0.929} | bcc | 1 | 6.8 | 4.55 | 4.34 | 8.09 | 2,361 | 3,627 |
| \ce{Al0.25MoNbTiV} | bcc | 1 | 4.8 | 2.45 | 4.88 | 7.07 | 2,354 | 4,251 |
| \ce{Al0.25NbTaTiV} | bcc | 1 | 6.5 | 2.88 | 4.65 | 8.79 | 2,446 | 3,789 |
| \ce{Al0.5MoNbTiV} | bcc | 1 | 3.3 | 2.39 | 4.78 | 6.82 | 2,275 | 4,192 |
| \ce{Al0.5NbTaTiV} | bcc | 1 | 3.7 | 2.80 | 4.56 | 8.46 | 2,362 | 3,750 |
| \ce{Al0.6MoTaTiV} | bcc | 1 | 3.1 | 2.71 | 4.74 | 8.67 | 2,363 | 2,279 |
| \ce{CoCrMoNbTi0.4} | bcc | 1 | 2.4 | 5.29 | 6.27 | 8.31 | 2,357 | 4,342 |
| \ce{HfMoNbTiZr} | bcc | 4 | 20.4 | 5.59 | 4.60 | 8.69 | 2,444 | 3,929 |
| \ce{HfMo0.5NbTiV0.5} | bcc | 2 | 36.1 | 5.57 | 4.62 | 8.97 | 2,434 | 4,198 |
| \ce{Hf0.333Nb0.333Ta0.333TiZr0.667} | bcc | 1 | 15.4 | 4.99 | 4.25 | 8.18 | 2,328 | 3,328 |
| \ce{Hf0.5Nb0.667Ta0.333TiZr0.833} | bcc | 1 | 12.9 | 5.02 | 4.30 | 8.41 | 2,369 | 3,817 |
| \ce{MoNbTiV0.25Zr} | bcc | 1 | 11.8 | 5.28 | 4.76 | 7.26 | 2,414 | 4,182 |
| \ce{MoNbTiV0.3Zr} | bcc | 1 | 11.8 | 5.31 | 4.77 | 7.25 | 2,412 | 4,176 |
| \ce{MoNbTiV0.5Zr} | bcc | 1 | 11.8 | 5.43 | 4.78 | 7.21 | 2,401 | 4,150 |
| \ce{MoNbTiV0.75Zr} | bcc | 1 | 11.8 | 5.54 | 4.79 | 7.16 | 2,390 | 4,121 |
| \ce{MoNb0.5Ti0.5V0.5Zr0.5} | bcc | 1 | 8.7 | 5.26 | 5.00 | 7.59 | 2,466 | 3,751 |
| \ce{MoNb0.588Ti0.588V0.588Zr0.588} | bcc | 1 | 9.3 | 5.36 | 4.95 | 7.47 | 2,443 | 3,838 |
| \ce{MoNb0.667Ti0.667V0.2Zr0.667} | bcc | 1 | 8.9 | 5.19 | 4.90 | 7.52 | 2,462 | 3,958 |
| \ce{MoNb0.667Ti0.667V0.667Zr0.667} | bcc | 1 | 9.7 | 5.43 | 4.91 | 7.37 | 2,426 | 3,903 |
| \ce{MoNb0.769Ti0.769V0.231Zr0.769} | bcc | 1 | 9.7 | 5.24 | 4.85 | 7.41 | 2,443 | 4,038 |
| \ce{MoNb0.769Ti0.769V0.769Zr0.769} | bcc | 1 | 10.3 | 5.50 | 4.87 | 7.28 | 2,409 | 3,974 |
| \ce{Mo0.3NbTiVZr} | bcc | 1 | 23.5 | 5.89 | 4.60 | 6.69 | 2,296 | 4,458 |
| \ce{Mo0.333Nb0.333Ti0.333VZr0.333} | bcc | 1 | 11.3 | 5.66 | 4.86 | 6.88 | 2,323 | 3,925 |
| \ce{Mo0.5NbTiVZr} | bcc | 1 | 17.2 | 5.81 | 4.67 | 6.82 | 2,322 | 4,339 |
| \ce{Mo0.5NbTiV0.3Zr} | bcc | 1 | 26.1 | 5.41 | 4.61 | 6.92 | 2,348 | 4,464 |
| \ce{Mo0.5Nb0.5Ti0.5VZr0.5} | bcc | 1 | 11.4 | 5.72 | 4.83 | 6.99 | 2,347 | 3,999 |
| \ce{Mo0.667Nb0.667Ti0.667VZr0.667} | bcc | 1 | 11.5 | 5.69 | 4.82 | 7.05 | 2,362 | 4,043 |
| \ce{Mo0.7NbTiVZr} | bcc | 1 | 14.1 | 5.73 | 4.72 | 6.95 | 2,347 | 4,232 |
| \ce{Mo0.7NbTiV0.3Zr} | bcc | 1 | 16.7 | 5.38 | 4.67 | 7.06 | 2,375 | 4,338 |
| \ce{Al0.25NbTaTiZr} | bcc + B2 | 1 | 7.9 | 4.37 | 4.41 | 8.59 | 2,433 | 3,763 |
| \ce{CoCrMoNbTi} | bcc + Laves | 1 | 2.3 | 5.22 | 6.00 | 7.77 | 2,307 | 4,074 |
| \ce{CoCrMoNbTi0.2} | bcc + Laves | 1 | 2.4 | 5.30 | 6.38 | 8.54 | 2,377 | 4,443 |
| \ce{CoCrMoNbTi0.5} | bcc + Laves | 1 | 2.4 | 5.28 | 6.22 | 8.21 | 2,348 | 4,294 |
| \ce{CrFeMoNbTi} | bcc + Laves | 1 | 3.3 | 5.22 | 5.80 | 7.63 | 2,316 | 3,970 |
| \ce{CrFeMoNbV} | bcc + Laves | 1 | 4.7 | 4.75 | 6.00 | 8.11 | 2,364 | 4,267 |
| \ce{FeMoNbTiV} | bcc + B2 | 1 | 3.7 | 4.82 | 5.60 | 7.43 | 2,316 | 4,002 |
| \ce{HfNbTiVZr} | bcc; bcc + Laves | 1 | 192.5 | 6.47 | 4.40 | 8.06 | 2,302 | 4,177 |
| \ce{Hf0.5Mo0.5NbTiZr} | bcc; bcc + second phase | 2 | 123.4 | 5.36 | 4.50 | 7.87 | 2,380 | 4,255 |
| \ce{MoNbTiVZr} | bcc; bcc + Laves | 3 | 11.7 | 5.61 | 4.80 | 7.12 | 2,380 | 4,093 |
| \ce{NbTaTiVZr} | two bcc phases | 1 | 102.8 | 5.37 | 4.60 | 8.49 | 2,458 | 3,744 |

**how many alloys of the main library pass each query** (`table_passes.csv`)

| Query | All amounts: Billion | All amounts: Percent | Usual range: Billion | Usual range: Percent |
|---|---|---|---|---|
| Designer's six limits | 2.74 | 0.11 | 0.129 | 0.035 |
| Light fcc alloys | 0.226 | 0.0091 | 0.0434 | 0.012 |
| Light bcc alloys | 0.193 | 0.0078 | 0.0346 | 0.0095 |
| Narrow window | 0.000931 | 0.000038 | 0.0000866 | 0.000024 |
| Ω, size | 404 | 16 | 44.2 | 12 |
| Ω, size, fcc | 136 | 5.5 | 13.2 | 3.6 |
| Ω, size, bcc | 173 | 7.0 | 17.6 | 4.8 |
