# ID2433 key results

Small, tracked copy of the main findings (built 2026-11-16 by
`collect_key_results.py`). The full result folders (several GB) are not in git;
every number here can be rebuilt by rerunning the analyses, then this script.

**Models.** Reference: OpenSees intermediate-fidelity frame (lumped plasticity, IMK
peak-oriented hinges, P-Delta leaning column). ROM: five-storey Python reduced-order
model with the storey-targeted backbones (`storey_targeted_patterns`).
**Records.** FEMA P695 far-field set, horizontal components: 42 of 44
(RSN 829 was not returned by the PEER database).
**IDA.** Each record scaled to Sa(T1 = 1.84 s, 5 %) = 0.05, 0.10, ... 2.00 g. The
reference collapses at the first non-converged run or MIDR >= 10 %; the ROM stops
when a storey reaches the end of its calibrated backbone (not a collapse).

## Headline accuracy of the ROM against the reference IDA
579 Sa levels completed by both models, 42 records.

| Measure | Median error | Within 20 % |
|---|---|---|
| MIDR value | 12.0 % (bias -1.4 %) | 74 % |
| Peak roof drift | 7.1 % | 93 % |
| Peak drift of every storey | 14.1 % | 64 % |

MIDR in the same storey: 53 % of levels exactly,
80 % counting near ties (two storeys within 10 %). Agreement is
high below 2 % drift and poor above 4 %, where the ROM concentrates drift in storey 1
while the reference spreads it over storeys 2-4.

Capacity (42 records, geometric mean and dispersion beta = std(ln Sa)):
reference collapse 0.84 g (beta 0.39); ROM stop
0.72 g (beta 0.34); record-by-record correlation
0.77.

## Files
| File | What it shows |
|---|---|
| `nltha_scale1/peak_drift_profiles_rom_vs_reference.png` | Peak storey drift profiles, every record at scale 1 |
| `nltha_scale1/peak_drift_rom_vs_reference.csv` | The same, per record and storey (mm, %) |
| `ida/reference_midr_vs_sa.png` | Reference IDA curves, all records |
| `ida/rom_vs_reference_midr_vs_sa.png` | ROM and reference MIDR vs Sa, one panel per record |
| `ida/rom_vs_reference_roof_drift_vs_sa.png` | The same for the roof drift ratio |
| `ida/capacity_rom_vs_reference.png` | ROM stop Sa vs reference collapse and backbone-exit Sa |
| `ida/example_RSN953_NORTHR_MUL009_rom_vs_reference.png` | One record in detail (RSN953 Northridge MUL009) |
| `ida/reference_ida_summary.csv`, `ida/rom_ida_summary.csv` | Every IDA run of each model |
| `ida/comparison_summary.csv` | Per record: ROM stop, reference collapse and exit, MIDR agreement |
| `records_Sa/Sa_T1_summary.csv` | PGA and unscaled Sa(T1) of every record |
