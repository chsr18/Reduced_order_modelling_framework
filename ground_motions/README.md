# Ground motions

Every model in this project (high-fidelity and intermediate-fidelity OpenSees
frames, the Simulink and Python reduced-order models, the IDA scripts) reads its
records from this folder. Records are PEER `.AT2` files, acceleration in g.

## Included

- `elCentro.at2`: El Centro 1940 N-S component (Peknold version), the classic
  OpenSees example record (1559 points, dt = 0.02 s).

## Not included: FEMA P695 far-field set (download them yourself)

The 42 records below come from the **PEER NGA-West2 database**. PEER holds the
copyright and does not grant redistribution, so they are not in this repository.
To run the IDA or multi-record NLTHA:

1. Sign in at <https://ngawest2.berkeley.edu/> (free account).
2. Search by RSN (the numbers below; enter them comma-separated) and download the
   unscaled records.
3. Copy the horizontal-component `.AT2` files into this folder, keeping PEER's
   file names (for example `RSN68_SFERN_PEL090.AT2`). The scripts find them by
   name; vertical components (`-UP`, `-V`, `DWN`) are skipped.

This is the FEMA P695 far-field set (22 events, both horizontal components);
RSN 829 (Cape Mendocino) was not returned by the database, so 42 of the 44
components are used.

| RSN | Earthquake | Station | Components (file names) |
|---|---|---|---|
| 68 | San Fernando 1971 | LA - Hollywood Stor FF | `RSN68_SFERN_PEL090.AT2`, `RSN68_SFERN_PEL180.AT2` |
| 125 | Friuli 1976 | Tolmezzo | `RSN125_FRIULI.A_A-TMZ000.AT2`, `RSN125_FRIULI.A_A-TMZ270.AT2` |
| 169 | Imperial Valley 1979 | Delta | `RSN169_IMPVALL.H_H-DLT262.AT2`, `RSN169_IMPVALL.H_H-DLT352.AT2` |
| 174 | Imperial Valley 1979 | El Centro Array #11 | `RSN174_IMPVALL.H_H-E11140.AT2`, `RSN174_IMPVALL.H_H-E11230.AT2` |
| 721 | Superstition Hills 1987 | El Centro Imp. Co. Cent | `RSN721_SUPER.B_B-ICC000.AT2`, `RSN721_SUPER.B_B-ICC090.AT2` |
| 725 | Superstition Hills 1987 | Poe Road | `RSN725_SUPER.B_B-POE270.AT2`, `RSN725_SUPER.B_B-POE360.AT2` |
| 752 | Loma Prieta 1989 | Capitola | `RSN752_LOMAP_CAP000.AT2`, `RSN752_LOMAP_CAP090.AT2` |
| 767 | Loma Prieta 1989 | Gilroy Array #3 | `RSN767_LOMAP_G03000.AT2`, `RSN767_LOMAP_G03090.AT2` |
| 848 | Landers 1992 | Coolwater | `RSN848_LANDERS_CLW-LN.AT2`, `RSN848_LANDERS_CLW-TR.AT2` |
| 900 | Landers 1992 | Yermo Fire Station | `RSN900_LANDERS_YER270.AT2`, `RSN900_LANDERS_YER360.AT2` |
| 953 | Northridge 1994 | Beverly Hills - 14145 Mulhol | `RSN953_NORTHR_MUL009.AT2`, `RSN953_NORTHR_MUL279.AT2` |
| 960 | Northridge 1994 | Canyon Country - W Lost Cany | `RSN960_NORTHR_LOS000.AT2`, `RSN960_NORTHR_LOS270.AT2` |
| 1111 | Kobe 1995 | Nishi-Akashi | `RSN1111_KOBE_NIS000.AT2`, `RSN1111_KOBE_NIS090.AT2` |
| 1116 | Kobe 1995 | Shin-Osaka | `RSN1116_KOBE_SHI000.AT2`, `RSN1116_KOBE_SHI090.AT2` |
| 1148 | Kocaeli 1999 | Arcelik | `RSN1148_KOCAELI_ARE000.AT2`, `RSN1148_KOCAELI_ARE090.AT2` |
| 1158 | Kocaeli 1999 | Duzce | `RSN1158_KOCAELI_DZC180.AT2`, `RSN1158_KOCAELI_DZC270.AT2` |
| 1244 | Chi-Chi 1999 | CHY101 | `RSN1244_CHICHI_CHY101-E.AT2`, `RSN1244_CHICHI_CHY101-N.AT2` |
| 1485 | Chi-Chi 1999 | TCU045 | `RSN1485_CHICHI_TCU045-E.AT2`, `RSN1485_CHICHI_TCU045-N.AT2` |
| 1602 | Duzce 1999 | Bolu | `RSN1602_DUZCE_BOL000.AT2`, `RSN1602_DUZCE_BOL090.AT2` |
| 1633 | Manjil 1990 | Abbar | `RSN1633_MANJIL_ABBAR--L.AT2`, `RSN1633_MANJIL_ABBAR--T.AT2` |
| 1787 | Hector Mine 1999 | Hector | `RSN1787_HECTOR_HEC000.AT2`, `RSN1787_HECTOR_HEC090.AT2` |

RSN list for the PEER search box:
`68,125,169,174,721,725,752,767,848,900,953,960,1111,1116,1148,1158,1244,1485,1602,1633,1787`

## Acknowledgement

Records from the PEER NGA-West2 database, Pacific Earthquake Engineering Research
Center (PEER): Ancheta, T. D., Darragh, R. B., Stewart, J. P., et al. (2013).
*PEER NGA-West2 Database*. PEER Report 2013/03, University of California,
Berkeley. Record set: FEMA P695 (2009), *Quantification of Building Seismic
Performance Factors*, far-field record set.
