# Cycle 12 numerical verification

Python 3.12, python-flint 0.9.0 and FLINT 3.6.0. The block JSON files contain the source enclosures. Numbers in the experiment tables are rounded midpoints. The exact exported decimal midpoints and outward radii appear in [summary_manifest.json](summary_manifest.json).

## Cross-precision comparisons

| Block | Pairs | Max midpoint gap | Max 256-bit radius | Max 320-bit radius |
| --- | --- | --- | --- | --- |
| 1 | 299 | 1.4558854E-61 | 2.2100001E-52 | 1.7700001E-71 |
| 2 | 2885 | 1.1176524E-74 | 6.5900001E-69 | 7.9500001E-84 |
| 3 | 1010 | 2.0677016E-33 | 2.1300001E-29 | 2.0500001E-34 |
| 4 | 192 | 9.0406937E-34 | 2.8000001E-27 | 1.7000001E-32 |
| 4 residue data | 226 | 2.5529530E-75 | 2.2500001E-73 | 1.4600001E-92 |

The primary count compares identical quantities. The raw finite integrals are also compared when both runs use the same cutoff. The Gaussian certificates include the analytic tails and use quadrature tolerances below the working precision.

The serialized decimal endpoints were also checked directly. All 4,612 primary pairs and 370 same-cutoff auxiliary pairs overlap. The auxiliary count is 306 for Block 3 and 64 for Block 4. Across both groups the exact maximum difference of recorded midpoints is `2.06770154702746448407105377599897605348673671146356839431210755434204925E-33`. The maximum stored radii are `2.80e-27` and `1.70e-32` at 256 and 320 bits. The largest auxiliary radii are `1.74e-28` and `1.13e-33`, respectively.

Across the eight coprime cross blocks and three values of σ, all 2,283 serialized Schur pairs enclose zero. The maximum stored radii are `8.47E-77` and `6.08E-96`, both at `0.5/L4/S6,10`. The manifest records each block's maxima. The exact zeros follow from the tensor identity.

L2 uses nodes 1, 2, 3. L2b adds 4 and 9. Block 3 uses `-` for the reciprocal kernel and `+` for the direct kernel. The manifest gives the arithmetic limits for both signs, including the (1,1) entries, and the signed finite-height entry differences. The normalized arithmetic mean $H^{\mathrm{inv,AP}}$ at σ = 1/2 is its tensor extension.

### Explicit bound at σ = 5/4

Every maximum entry difference is strictly below the bound as an Arb comparison. The maxima for L2 and L2b agree at every listed height for each kernel. The table shows rounded midpoints.

| T | Bound | Reciprocal maximum | Direct maximum |
| ---: | ---: | ---: | ---: |
| 2 | 20.96129341152 | 0.2124565211936 | 1.896677634854 |
| 4 | 3.307558463436 | 0.04270201791212 | 0.6738214134328 |
| 8 | 1.201591374393 | 0.02720818193065 | 0.2380429769184 |
| 16 | 0.6007912456604 | 0.003732060019708 | 0.08413273392913 |
| 32 | 0.3003956228302 | 0.001084639670409 | 0.02974268387790 |

## Sturm–Liouville and Schwartz wavefronts

| R | Even eigenvalue × R²/π² | Odd eigenvalue × R²/π² |
| --- | --- | --- |
| 0.001 | 8.182994029979 | 13.46253021473 |
| 0.01 | 8.182990686379 | 13.46252820857 |
| 0.1 | 8.182656310663 | 13.46232759421 |
| 0.5 | 8.174540804378 | 13.45746516974 |
| 1 | 8.149065809997 | 13.44228198493 |
| 2 | 8.045596380781 | 13.38173431951 |
| 4 | 7.615613895914 | 13.14278656226 |
| 8 | 5.992626622884 | 12.25108591167 |
| 20 | 2.529638119476 | 8.710401498375 |
| 50 | 1.413278385037 | 5.608844593870 |

| Lattice | R | Profile | Intra-branch norm | Correlation | B_1A | Post-Schur frequency threshold (ε=0.01) |
| --- | --- | --- | --- | --- | --- | --- |
| L6 | 1 | rescaled | 1.65831627 | 1.00000000 | 0.997085732 | 1.91857893 |
| L6 | 1 | cancelled | 1.65831627 | 1.00000000 | 0.997085732 | 1.91857893 |
| L6 | 0.25 | rescaled | 0.532817177 | 0.961665158 | 0.953902778 | 1.91879649 |
| L6 | 0.25 | cancelled | 0.525360001 | 0.962712889 | 0.946811494 | 1.91879649 |
| L6 | 0.1 | rescaled | 0.00110997451 | 0.729416029 | 0.729413622 | 1.91879649 |
| L6 | 0.1 | cancelled | 0.00165273232 | 0.686729500 | 0.686723336 | 1.91879649 |
| L6 | 0.05 | rescaled | 5.15876772e-18 | 0.439197304 | 0.133165997 | 1.91879649 |
| L6 | 0.05 | cancelled | 7.38281965e-18 | 0.495230758 | 0.00937518449 | 1.91879649 |
| L6 | 0.02 | rescaled | 6.11440544e-126 | 0.344244729 | -0.344244729 | 1.91879649 |
| L6 | 0.02 | cancelled | 8.67547442e-126 | 0.356745696 | -0.356745696 | 1.91879649 |
| L6 | 0.01 | rescaled | 5.75930150e-516 | 0.0247747416 | 0.0247747416 | 1.91879649 |
| L6 | 0.01 | cancelled | 8.16214257e-516 | 0.0397186255 | 0.0397186255 | 1.91879649 |
| L6 | 0.005 | rescaled | 1.07088951e-2079 | 9.69582159e-10 | 9.69582159e-10 | 1.91879649 |
| L6 | 0.005 | cancelled | 1.51723880e-2079 | 1.40187400e-9 | 1.40187400e-9 | 1.91879649 |
| L9 | 1 | rescaled | 2.13996609 | 1.00000000 | 0.999802877 | 7.37951101 |
| L9 | 1 | cancelled | 2.13996609 | 1.00000000 | 0.999802877 | 7.37951101 |
| L9 | 0.25 | rescaled | 0.563480238 | 0.997195219 | 0.996848430 | 7.37951101 |
| L9 | 0.25 | cancelled | 0.557437512 | 0.997040599 | 0.996361406 | 7.37951101 |
| L9 | 0.1 | rescaled | 0.00116666754 | 0.980386272 | 0.980386256 | 7.37951101 |
| L9 | 0.1 | cancelled | 0.00173714724 | 0.977199244 | 0.977199209 | 7.37951101 |
| L9 | 0.05 | rescaled | 5.42225683e-18 | 0.922726711 | 0.922726711 | 7.37951101 |
| L9 | 0.05 | cancelled | 7.75990439e-18 | 0.910159933 | 0.910159933 | 7.37951101 |
| L9 | 0.02 | rescaled | 6.42670468e-126 | 0.565554721 | 0.565554721 | 7.37951101 |
| L9 | 0.02 | cancelled | 9.11858276e-126 | 0.497955975 | 0.497955975 | 7.37951101 |
| L9 | 0.01 | rescaled | 6.05346345e-516 | 0.198341378 | -0.198341378 | 7.37951101 |
| L9 | 0.01 | cancelled | 8.57903198e-516 | 0.350864694 | -0.350864694 | 7.37951101 |
| L9 | 0.005 | rescaled | 1.12558624e-2079 | 0.298939600 | -0.298939600 | 7.37951101 |
| L9 | 0.005 | cancelled | 1.59473325e-2079 | 0.294773204 | -0.294773204 | 7.37951101 |

## Reciprocal arithmetic mean

| σ | Partition | Correlation | Condition number | Max absolute cross-Schur entry |
| --- | --- | --- | --- | --- |
| 1.25 | L1 | 0.223108328 | 2.42569085 | 0.207627074 |
| 1.25 | L2 | 0 | 2.42569085 | 0 exact (enclosure ≤ 1.130e-96) |
| 1.25 | L3 | 0 | 6.15645952 | 0 exact (enclosure ≤ 7.915e-97) |
| 1.25 | L4 | 0 | 8.92863465 | 0 exact (enclosure ≤ 1.051e-96) |
| 1.25 | L5 | 0.460103618 | 8.92863465 | 0.337048056 |
| 1.25 | L6 | 0 | 5.27049094 | 0 exact (enclosure ≤ 1.128e-96) |
| 1.25 | L7a | 0 | 9.91188424 | 0 exact (enclosure ≤ 7.915e-97) |
| 1.25 | L7b | 0 | 9.91188424 | 0 exact (enclosure ≤ 1.404e-97) |
| 1.25 | L8 | 0 | 2.91673370 | 0 exact (enclosure ≤ 2.892e-97) |
| 1.25 | L9 | 0 | 5.82031570 | 0 exact (enclosure ≤ 1.128e-96) |
| 0.75 | L1 | 0.334895121 | 3.31690937 | 0.296896500 |
| 0.75 | L2 | 0 | 3.31690937 | 0 exact (enclosure ≤ 1.740e-96) |
| 0.75 | L3 | 0 | 13.8477697 | 0 exact (enclosure ≤ 1.445e-96) |
| 0.75 | L4 | 0 | 30.7820554 | 0 exact (enclosure ≤ 3.436e-96) |
| 0.75 | L5 | 0.640723232 | 30.7820554 | 0.379835609 |
| 0.75 | L6 | 0 | 11.3748780 | 0 exact (enclosure ≤ 1.731e-96) |
| 0.75 | L7a | 0 | 30.5627799 | 0 exact (enclosure ≤ 1.445e-96) |
| 0.75 | L7b | 0 | 30.5627799 | 0 exact (enclosure ≤ 1.785e-96) |
| 0.75 | L8 | 0 | 7.02507172 | 0 exact (enclosure ≤ 1.074e-96) |
| 0.75 | L9 | 0 | 14.3026612 | 0 exact (enclosure ≤ 1.731e-96) |
| 0.5 | L1 | 0.390094749 | 3.86139633 | 0.336787657 |
| 0.5 | L2 | 0 | 3.86139633 | 0 exact (enclosure ≤ 2.260e-96) |
| 0.5 | L3 | 0 | 21.8552867 | 0 exact (enclosure ≤ 2.092e-96) |
| 0.5 | L4 | 0 | 67.1512756 | 0 exact (enclosure ≤ 6.078e-96) |
| 0.5 | L5 | 0.734282307 | 67.1512756 | 0.433012702 |
| 0.5 | L6 | 0 | 18.9911795 | 0 exact (enclosure ≤ 2.259e-96) |
| 0.5 | L7a | 0 | 59.8409099 | 0 exact (enclosure ≤ 2.092e-96) |
| 0.5 | L7b | 0 | 59.8409099 | 0 exact (enclosure ≤ 5.112e-96) |
| 0.5 | L8 | 0 | 13.0378911 | 0 exact (enclosure ≤ 1.416e-96) |
| 0.5 | L9 | 0 | 28.9857437 | 0 exact (enclosure ≤ 2.259e-96) |

## Gaussian finite-height kernels

| σ | T | Sign | L2 correlation | L2b correlation | L2 max entry difference | L2b max entry difference |
| --- | --- | --- | --- | --- | --- | --- |
| 1.25 | 2 | - | 0.593779054 | 0.925542965 | 0.212456521 | 0.212456521 |
| 1.25 | 2 | + | 0.857683868 | 0.983607514 | 1.89667763 | 1.89667763 |
| 1.25 | 4 | - | 0.127755196 | 0.630573530 | 0.0427020179 | 0.0427020179 |
| 1.25 | 4 | + | 0.481830573 | 0.740979545 | 0.673821413 | 0.673821413 |
| 1.25 | 8 | - | 0.0224040887 | 0.258897228 | 0.0272081819 | 0.0272081819 |
| 1.25 | 8 | + | 0.127438747 | 0.397174380 | 0.238042977 | 0.238042977 |
| 1.25 | 16 | - | 0.0126060710 | 0.0500119608 | 0.00373206002 | 0.00373206002 |
| 1.25 | 16 | + | 0.0545659702 | 0.158371841 | 0.0841327339 | 0.0841327339 |
| 1.25 | 32 | - | 0.000878456978 | 0.0160918846 | 0.00108463967 | 0.00108463967 |
| 1.25 | 32 | + | 0.0200365083 | 0.0480309563 | 0.0297426839 | 0.0297426839 |
| 0.75 | 2 | - | 0.651090216 | 0.943779001 | 0.636571130 | 0.636571130 |
| 0.75 | 2 | + | 0.832317545 | 0.976600061 | 0.741598620 | 0.741598620 |
| 0.75 | 4 | - | 0.230390208 | 0.695599317 | 0.439823613 | 0.439823613 |
| 0.75 | 4 | + | 0.347002508 | 0.636521317 | 1.31437888 | 1.31437888 |
| 0.75 | 8 | - | 0.133537338 | 0.304468746 | 0.368622355 | 0.368622355 |
| 0.75 | 8 | + | 0.0383503277 | 0.289520839 | 1.31022038 | 1.31022038 |
| 0.75 | 16 | - | 0.0250589927 | 0.0844526235 | 0.0654657402 | 0.0654657402 |
| 0.75 | 16 | + | 0.0461144669 | 0.0585164079 | 1.11642583 | 1.11642583 |
| 0.75 | 32 | - | 0.00929891538 | 0.0958546509 | 0.0432169778 | 0.0432169778 |
| 0.75 | 32 | + | 0.0448982418 | 0.0681756384 | 0.884264797 | 0.884264797 |

## Zero sensitivity at T=10

| δ | Function | Sign | G11 | δ G11 | δ S22 | δ S33 | δ trace | S33 given {1,2} |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1 | real | - | 3.08122036796 | 0.308122036796 | 0.0906791375992 | 0.0550629121496 | 0.145742049749 | 0.543067303898 |
| 0.1 | mock | - | 5.99308207238 | 0.599308207238 | 0.0709688536260 | 0.0342448694898 | 0.105213723116 | 0.336554196990 |
| 0.1 | mock | + | 1.61576554177 | 0.161576554177 | 0.0336748392758 | 0.0204376743410 | 0.0541125136168 | 0.204049703267 |
| 0.01 | real | - | 18.9947761294 | 0.189947761294 | 0.0357633716275 | 0.0176056003883 | 0.0533689720157 | 1.65758756654 |
| 0.01 | mock | - | 68.7641326905 | 0.687641326905 | 0.0378414074041 | 0.00853027086324 | 0.0463716782673 | 0.632173472704 |
| 0.01 | mock | + | 1.34547649447 | 0.0134547649447 | 0.00363082468818 | 0.00230166396037 | 0.00593248864854 | 0.229588577004 |
| 0.001 | real | - | 177.372014124 | 0.177372014124 | 0.0278740797228 | 0.0116678331089 | 0.0395419128318 | 8.72548600166 |
| 0.001 | mock | - | 713.178395118 | 0.713178395118 | 0.0340026990645 | 0.00481624698631 | 0.0388189460508 | 0.705050286372 |
| 0.001 | mock | + | 1.33117410935 | 0.00133117410935 | 0.000366597253692 | 0.000233575986129 | 0.000600173239821 | 0.232811842513 |
| 0.0001 | real | - | 1761.06042492 | 0.176106042492 | 0.0270477127961 | 0.0110392323834 | 0.0380869451795 | 77.8431435281 |
| 0.0001 | mock | - | 7160.42406927 | 0.716042406927 | 0.0336188524544 | 0.00443162271578 | 0.0380504751702 | 0.713418903477 |
| 0.0001 | mock | + | 1.32982179413 | 0.000132982179413 | 3.66957027909e-5 | 2.33925202313e-5 | 6.00882230221e-5 | 0.233141270640 |

## Quadrature performance

| Bits | Function | σ | T | Sign | Cutoff range | Max job seconds |
| --- | --- | --- | --- | --- | --- | --- |
| 256 | window | 0.75 | 2 | + | 32–32 | 1.11 |
| 256 | window | 0.75 | 2 | - | 62–62 | 24.23 |
| 256 | window | 0.75 | 4 | + | 64–64 | 2.25 |
| 256 | window | 0.75 | 4 | - | 128–128 | 55.12 |
| 256 | window | 0.75 | 8 | + | 128–128 | 4.53 |
| 256 | window | 0.75 | 8 | - | 272–272 | 111.25 |
| 256 | window | 0.75 | 16 | + | 256–256 | 9.51 |
| 256 | window | 0.75 | 16 | - | 560–560 | 253.39 |
| 256 | window | 0.75 | 32 | + | 512–512 | 22.45 |
| 256 | window | 0.75 | 32 | - | 1120–1120 | 42.50 |
| 256 | window | 1.25 | 2 | + | 44–44 | 1.19 |
| 256 | window | 1.25 | 2 | - | 44–44 | 5.87 |
| 256 | window | 1.25 | 4 | + | 88–88 | 2.39 |
| 256 | window | 1.25 | 4 | - | 88–88 | 12.63 |
| 256 | window | 1.25 | 8 | + | 176–176 | 5.59 |
| 256 | window | 1.25 | 8 | - | 176–176 | 30.90 |
| 256 | window | 1.25 | 16 | + | 352–352 | 12.05 |
| 256 | window | 1.25 | 16 | - | 352–352 | 79.12 |
| 256 | window | 1.25 | 32 | + | 704–704 | 55.08 |
| 256 | window | 1.25 | 32 | - | 704–704 | 371.86 |
| 320 | window | 0.75 | 2 | + | 32–32 | 1.38 |
| 320 | window | 0.75 | 2 | - | 64–64 | 52.07 |
| 320 | window | 0.75 | 4 | + | 64–64 | 2.76 |
| 320 | window | 0.75 | 4 | - | 132–132 | 92.50 |
| 320 | window | 0.75 | 8 | + | 128–128 | 5.75 |
| 320 | window | 0.75 | 8 | - | 272–272 | 212.57 |
| 320 | window | 0.75 | 16 | + | 256–256 | 12.12 |
| 320 | window | 0.75 | 16 | - | 544–544 | 26.63 |
| 320 | window | 0.75 | 32 | + | 512–512 | 27.01 |
| 320 | window | 0.75 | 32 | - | 1120–1120 | 55.40 |
| 320 | window | 1.25 | 2 | + | 44–44 | 1.70 |
| 320 | window | 1.25 | 2 | - | 44–44 | 11.55 |
| 320 | window | 1.25 | 4 | + | 88–88 | 3.54 |
| 320 | window | 1.25 | 4 | - | 88–88 | 25.61 |
| 320 | window | 1.25 | 8 | + | 176–176 | 8.29 |
| 320 | window | 1.25 | 8 | - | 176–176 | 63.11 |
| 320 | window | 1.25 | 16 | + | 352–352 | 18.63 |
| 320 | window | 1.25 | 16 | - | 352–352 | 155.22 |
| 320 | window | 1.25 | 32 | + | 704–704 | 25.41 |
| 320 | window | 1.25 | 32 | - | 704–704 | 165.84 |

| Bits | Function | σ | T | Sign | Cutoff range | Max job seconds |
| --- | --- | --- | --- | --- | --- | --- |
| 256 | mock | 17/20 | 10 | + | 160–160 | 3.89 |
| 256 | mock | 17/20 | 10 | - | 330–330 | 142.53 |
| 256 | mock | 19/25 | 10 | + | 160–160 | 4.01 |
| 256 | mock | 19/25 | 10 | - | 330–330 | 160.17 |
| 256 | mock | 7501/10000 | 10 | + | 160–160 | 3.89 |
| 256 | mock | 7501/10000 | 10 | - | 330–330 | 169.39 |
| 256 | mock | 751/1000 | 10 | + | 160–160 | 3.51 |
| 256 | mock | 751/1000 | 10 | - | 330–330 | 170.08 |
| 256 | real | 3/5 | 10 | - | 371–371 | 482.38 |
| 256 | real | 5001/10000 | 10 | - | 571–571 | 626.77 |
| 256 | real | 501/1000 | 10 | - | 511–511 | 621.41 |
| 256 | real | 51/100 | 10 | - | 451–451 | 601.85 |
| 320 | mock | 17/20 | 10 | + | 160–160 | 5.08 |
| 320 | mock | 17/20 | 10 | - | 320–320 | 189.70 |
| 320 | mock | 19/25 | 10 | + | 160–160 | 5.02 |
| 320 | mock | 19/25 | 10 | - | 330–330 | 269.79 |
| 320 | mock | 7501/10000 | 10 | + | 160–160 | 4.36 |
| 320 | mock | 7501/10000 | 10 | - | 340–340 | 238.43 |
| 320 | mock | 751/1000 | 10 | + | 160–160 | 4.93 |
| 320 | mock | 751/1000 | 10 | - | 340–340 | 284.81 |
| 320 | real | 3/5 | 10 | - | 371–371 | 100.97 |
| 320 | real | 5001/10000 | 10 | - | 571–571 | 98.12 |
| 320 | real | 501/1000 | 10 | - | 511–511 | 98.02 |
| 320 | real | 51/100 | 10 | - | 441–441 | 98.25 |

Times are elapsed durations of the selected concurrent jobs. Some jobs integrate one log ratio, and some integrate a group of ratios.

## Reproduction

From the directory containing these files, use Python 3.12 with `python-flint==0.9.0` (FLINT 3.6.0).

```sh
shasum -a 256 -c SHA256SUMS
python3 -m pip install python-flint==0.9.0
PYTHONDONTWRITEBYTECODE=1 python3 summarize.py | diff -u summary_manifest.json -
```

Run the certificate writers in a scratch copy to preserve the committed files. `algebra.py 1` and `algebra.py 2` recompute Blocks 1 and 2. `assemble.py 0` recomputes residues, and `assemble.py 3` and `assemble.py 4` reproduce the Block 3 and 4 JSON from the archived `certified-integrals-*.jsonl`. All ten block and residue JSON files reproduced byte for byte in the recorded environment. `summarize.py` traces the selected integrals to the corresponding raw engine rows, re-evaluates each analytic tail, reconstructs the infinite-window balls and runs the decimal overlap and explicit bound checks. Its JSON output prints each selected enclosure as `[midpoint, radius]` with both fields stored as decimal strings. Exact products or derived balls missing from the source certificates, such as the odd small-width ratio and direct arithmetic limits, are evaluated at 320 bits. The stored radii include outward rounding during decimal serialization.

Each raw row's `job` lists bit precision, family, σ, T, sign, numerator and denominator. `quadrature.py` produces single-frequency rows. `grouped.py`, `rapid.py`, `rapid_real.py`, `taylor_real.py`, `wide_real.py`, and `taylor_window.py` use grouped quadrature. Their `run` functions accept the job tuple, with a list of frequency pairs in place of the last two fields for grouped engines. To recompute a group, take the complete set of ratios for its first five job fields from the corresponding raw engine file and pass them to the producer in ascending rational order. The original drivers generate those rows with process pools.

`merge.py 3` and `merge.py 4` add the analytic tails to the archived raw candidates, verify that duplicate jobs overlap and select the tighter result. The available raw Block 3 files include late candidates that changed 16 selections after the published snapshot was assembled. All 16 renewed infinite-window balls overlap the original selected balls, and Block 4's selection reproduces exactly. The counts and maxima above refer to the archived snapshot. `SHA256SUMS` lists hashes for every payload file.
