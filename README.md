# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                           |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|----------------------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| MomentRT/\_face\_geometry.py                   |       48 |        2 |       18 |        2 |     93.94% |    51, 54 |
| MomentRT/\_fiber.py                            |      135 |        5 |       52 |        5 |     94.65% |53, 82, 123, 156, 211 |
| MomentRT/boundary.py                           |       43 |        3 |        8 |        2 |     90.20% |108, 111, 122 |
| MomentRT/convergence.py                        |      458 |       41 |      214 |       43 |     87.20% |107, 154, 156, 162, 164, 166, 218, 221, 233, 251, 254, 345, 348, 357, 360, 366, 438-\>454, 454-\>457, 462, 503-\>510, 544-545, 568, 571, 613-614, 626, 685, 687, 689, 691, 705, 711-\>854, 723, 751, 794-\>782, 804, 815-\>809, 818, 822, 841-\>844, 846-848, 851-852, 876, 887 |
| MomentRT/design.py                             |      112 |        8 |       52 |        9 |     89.63% |46, 80, 83, 119, 124, 198, 200, 207, 213-\>215 |
| MomentRT/detector.py                           |      187 |       13 |       60 |       13 |     89.47% |28, 64, 66, 161, 241, 281, 298, 301, 304, 375, 542, 632, 651 |
| MomentRT/fem/kernels.py                        |       70 |        4 |       14 |        0 |     95.24% |   259-265 |
| MomentRT/fields.py                             |       93 |       11 |       28 |       11 |     81.82% |59, 62, 88, 110, 212, 289, 294, 401, 404, 435, 465 |
| MomentRT/geometry.py                           |       69 |        3 |        8 |        3 |     92.21% |29, 32, 313 |
| MomentRT/instrumentation.py                    |       80 |        7 |       28 |        8 |     86.11% |38, 40, 127, 129, 136, 165, 170, 172-\>174 |
| MomentRT/material.py                           |      104 |       13 |       40 |        8 |     84.03% |159, 164, 192, 194-198, 202, 316, 359, 376-377 |
| MomentRT/materials/liquids.py                  |       68 |       46 |       14 |        1 |     28.05% |70, 91-123, 127, 182-246, 250 |
| MomentRT/materials/perfusion.py                |       42 |        1 |        8 |        1 |     96.00% |       139 |
| MomentRT/materials/skin.py                     |       51 |        8 |       12 |        6 |     77.78% |67, 77, 86, 110, 170, 180, 189, 214 |
| MomentRT/materials/tissue.py                   |       46 |       10 |       18 |        6 |     71.88% |97, 99, 101, 103, 108, 113-117 |
| MomentRT/medium.py                             |      126 |        6 |       50 |        7 |     92.61% |179, 199, 277, 336, 339, 503, 517-\>516 |
| MomentRT/mesh.py                               |      360 |       20 |      100 |       19 |     91.52% |56, 182, 198, 260, 293, 394, 451, 460, 492, 610, 626, 642, 761, 778, 783, 809-810, 915, 957, 1002 |
| MomentRT/models/spectrum.py                    |       30 |        1 |        8 |        1 |     94.74% |        28 |
| MomentRT/phase\_function/base.py               |       18 |        3 |        2 |        1 |     80.00% |21, 52, 69 |
| MomentRT/phase\_function/henyey\_greenstein.py |       17 |        2 |        4 |        2 |     80.95% |    35, 58 |
| MomentRT/phase\_function/isotropic.py          |       13 |        1 |        2 |        1 |     86.67% |        57 |
| MomentRT/phase\_function/tabulated.py          |       39 |        1 |       12 |        2 |     94.12% |87, 127-\>130 |
| MomentRT/plotting.py                           |      599 |       61 |      254 |       50 |     86.28% |29, 46, 54, 61-62, 145, 191, 387, 390, 393, 396, 399, 404, 504, 544-\>541, 676, 1009, 1050, 1101-\>1106, 1143, 1176, 1185, 1235, 1240-1248, 1272, 1279, 1284, 1287-1293, 1311, 1416-\>1418, 1439, 1464, 1494, 1497, 1525, 1535, 1544, 1569, 1589, 1598, 1603, 1626, 1635, 1661, 1671, 1672-\>1685, 1680, 1689, 1714, 1717, 1722, 1734 |
| MomentRT/reconstruction.py                     |      114 |       13 |       44 |       12 |     82.91% |70, 74, 84, 87, 95, 128, 135, 154, 164-\>201, 178, 188-\>183, 197-200 |
| MomentRT/results/convergence.py                |      290 |       17 |      100 |       23 |     88.72% |270-\>exit, 334, 389, 393, 401-403, 405-\>408, 410, 417, 418-\>421, 424, 432, 436-437, 517-\>532, 654, 656, 678, 777, 808-\>796, 829-\>exit, 830-\>829, 933-\>935, 987-\>989, 992 |
| MomentRT/results/sensitivity.py                |       69 |        4 |       18 |        7 |     87.36% |82, 124-\>126, 127, 130-\>129, 242, 248, 275-\>277 |
| MomentRT/results/simulation.py                 |      166 |        5 |       56 |       10 |     93.24% |150, 175, 446-\>452, 487-\>490, 492-\>495, 506, 513-\>521, 524-\>527, 561, 567 |
| MomentRT/results/spectral.py                   |       91 |       19 |       30 |        7 |     73.55% |76, 79, 98, 108, 124, 191, 222, 292, 349-378 |
| MomentRT/results/transient.py                  |       29 |        3 |        8 |        3 |     83.78% |73, 75, 115 |
| MomentRT/simulation.py                         |      348 |       63 |      200 |       37 |     79.56% |100, 103-109, 114, 191, 194, 197, 200, 203, 206, 209, 212, 214-\>228, 225-226, 231-\>250, 244, 247-248, 265, 284, 309-314, 333-334, 339-\>467, 349, 383, 391-394, 408, 416-419, 424-\>444, 441-442, 468-475, 502, 507, 509, 514, 557, 598, 600, 604, 665, 760-765, 771-774, 893, 1004, 1035 |
| MomentRT/source.py                             |      203 |       23 |       70 |       18 |     83.52% |52, 64, 115, 119, 173, 190, 195, 333, 336, 434, 443, 446, 644-646, 720, 726, 732, 735, 914, 931, 959-960 |
| MomentRT/studio/\_\_init\_\_.py                |      200 |       16 |      124 |       18 |     89.51% |63, 68, 71, 77, 83, 91, 94, 98, 108, 126, 129, 153, 200, 222, 279, 283, 288-\>303, 355-\>369 |
| MomentRT/studio/\_\_main\_\_.py                |       88 |       88 |       18 |        0 |      0.00% |     3-138 |
| MomentRT/studio/worker.py                      |       13 |       13 |        0 |        0 |      0.00% |      3-30 |
| MomentRT/transport/frequency.py                |       78 |        6 |       16 |        5 |     88.30% |66, 101, 103, 129, 146, 161 |
| MomentRT/transport/infinite\_p1.py             |       22 |        2 |        8 |        2 |     86.67% |    64, 67 |
| MomentRT/transport/interfaces.py               |      116 |        7 |       34 |        6 |     91.33% |36, 54, 84, 87, 105, 196, 210 |
| MomentRT/transport/p1.py                       |      322 |       27 |      112 |       22 |     87.79% |35, 147, 150, 152, 156, 160, 162, 164, 166, 293, 296, 299, 403, 523-524, 528-531, 533, 552-557, 593, 598, 744, 764-\>766, 767 |
| MomentRT/transport/p3.py                       |      300 |        9 |      102 |        9 |     95.02% |194, 196, 307, 552-\>550, 555, 561-562, 567, 574, 576 |
| MomentRT/transport/sp3.py                      |       95 |        2 |       22 |        2 |     96.58% |  206, 211 |
| MomentRT/transport/transient\_p1.py            |      145 |        9 |       42 |       10 |     89.84% |103, 125, 157, 159, 161, 194, 212, 217, 246-\>248, 249 |
| MomentRT/validation.py                         |       22 |        0 |        2 |        1 |     95.83% |   96-\>99 |
| MomentRT/workflows.py                          |       90 |       20 |       34 |       12 |     72.58% |73, 76, 86-87, 89, 94, 97, 100, 106, 136, 146, 148-\>150, 152-157, 162-164 |
| **TOTAL**                                      | **5948** |  **616** | **2068** |  **405** | **86.29%** |           |

16 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/MartinPdeS/MomentRT/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/MartinPdeS/MomentRT/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FMomentRT%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.