# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                           |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|----------------------------------------------- | -------: | -------: | -------: | -------: | ---------: | --------: |
| MomentRT/\_face\_geometry.py                   |       43 |        2 |       14 |        2 |     92.98% |    35, 38 |
| MomentRT/boundary.py                           |       43 |        3 |        8 |        2 |     90.20% |102, 105, 116 |
| MomentRT/convergence.py                        |      272 |       24 |      128 |       25 |     87.75% |105, 151, 153, 159, 161, 163, 215, 218, 230, 248, 251, 342, 345, 354, 357, 363, 435-\>451, 451-\>454, 459, 500-\>507, 541-542, 565, 568, 610-611, 623 |
| MomentRT/detector.py                           |      173 |       12 |       56 |       12 |     89.52% |58, 60, 153, 233, 273, 290, 293, 296, 365, 522, 612, 631 |
| MomentRT/fem/kernels.py                        |       70 |       11 |       14 |        1 |     83.33% |199-213, 259-265 |
| MomentRT/fields.py                             |       85 |       10 |       26 |       10 |     81.98% |56, 59, 86, 187, 262, 267, 370, 373, 403, 433 |
| MomentRT/geometry.py                           |       69 |        3 |        8 |        3 |     92.21% |29, 32, 304 |
| MomentRT/instrumentation.py                    |       77 |        7 |       28 |        8 |     85.71% |38, 40, 127, 129, 136, 165, 167, 169-\>171 |
| MomentRT/material.py                           |       90 |        6 |       32 |        5 |     89.34% |157, 162, 296, 339, 356-357 |
| MomentRT/materials/liquids.py                  |       68 |       46 |       14 |        1 |     28.05% |68, 88-120, 124, 177-241, 245 |
| MomentRT/materials/perfusion.py                |       42 |        1 |        8 |        1 |     96.00% |       139 |
| MomentRT/materials/skin.py                     |       51 |        8 |       12 |        6 |     77.78% |65, 75, 84, 108, 166, 176, 185, 210 |
| MomentRT/medium.py                             |      126 |        6 |       50 |        7 |     92.61% |171, 190, 267, 325, 328, 489, 503-\>502 |
| MomentRT/mesh.py                               |      355 |       52 |       98 |       16 |     83.22% |54, 173-254, 285, 384, 439, 448, 480, 589, 605, 621, 737, 754, 759, 785-786, 890, 932, 977 |
| MomentRT/models/spectrum.py                    |       30 |        1 |        8 |        1 |     94.74% |        28 |
| MomentRT/phase\_function/base.py               |       18 |        3 |        2 |        1 |     80.00% |21, 50, 66 |
| MomentRT/phase\_function/henyey\_greenstein.py |       17 |        2 |        4 |        2 |     80.95% |    33, 55 |
| MomentRT/phase\_function/isotropic.py          |       13 |        1 |        2 |        1 |     86.67% |        55 |
| MomentRT/phase\_function/tabulated.py          |       39 |        1 |       12 |        2 |     94.12% |84, 123-\>126 |
| MomentRT/plotting.py                           |      441 |       41 |      188 |       29 |     87.92% |28, 45, 53, 60-61, 144, 190, 386, 389, 392, 395, 398, 403, 503, 543-\>540, 675, 1008, 1049, 1100-\>1105, 1142, 1175, 1184, 1234, 1239-1247, 1271, 1278, 1283, 1286-1292, 1310, 1415-\>1417, 1438 |
| MomentRT/results/convergence.py                |      290 |       17 |      100 |       23 |     88.72% |268-\>exit, 328, 381, 385, 393-395, 397-\>400, 402, 409, 410-\>413, 416, 424, 428-429, 507-\>522, 644, 646, 668, 765, 796-\>784, 817-\>exit, 818-\>817, 917-\>919, 970-\>972, 975 |
| MomentRT/results/sensitivity.py                |       46 |        2 |       12 |        4 |     89.66% |82, 124-\>126, 127, 130-\>129 |
| MomentRT/results/simulation.py                 |      113 |        2 |       38 |        6 |     94.70% |156, 391-\>394, 396-\>399, 410, 417-\>425, 428-\>431 |
| MomentRT/results/spectral.py                   |       90 |       19 |       30 |        7 |     73.33% |74, 77, 96, 105, 121, 186, 216, 284, 338-367 |
| MomentRT/results/transient.py                  |       29 |        3 |        8 |        3 |     83.78% |71, 73, 112 |
| MomentRT/simulation.py                         |      342 |       69 |      196 |       38 |     77.14% |97, 100-106, 111, 185, 188, 191, 194, 197, 200, 203, 206, 208-\>222, 219-220, 225-\>244, 238, 241-242, 259, 278, 303-308, 326-327, 332-\>460, 342, 364-387, 401, 409-412, 417-\>437, 426, 434-435, 455-\>437, 461-468, 494, 496, 501, 544, 585, 587, 591, 652, 746-751, 757-760, 840, 949, 980 |
| MomentRT/source.py                             |      173 |       17 |       54 |       15 |     85.02% |49, 61, 110, 114, 167, 184, 189, 325, 328, 424, 433, 436, 665, 828, 845, 873-874 |
| MomentRT/transport/infinite\_p1.py             |       22 |        2 |        8 |        2 |     86.67% |    62, 65 |
| MomentRT/transport/p1.py                       |      222 |       16 |       62 |       11 |     89.08% |32, 112, 231, 234, 237, 313-328, 468, 473, 614, 634-\>636, 637 |
| MomentRT/transport/p3.py                       |      154 |        2 |       40 |        2 |     97.94% |  308, 313 |
| MomentRT/transport/sp3.py                      |       82 |        2 |       14 |        2 |     95.83% |  191, 196 |
| MomentRT/transport/transient\_p1.py            |      107 |        6 |       26 |        6 |     90.98% |83, 133, 135, 137, 184, 189 |
| MomentRT/validation.py                         |       22 |        0 |        2 |        1 |     95.83% |   92-\>95 |
| **TOTAL**                                      | **4135** |  **397** | **1324** |  **255** | **86.92%** |           |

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